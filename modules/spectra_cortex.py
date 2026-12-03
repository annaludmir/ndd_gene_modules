"""
spectra_cortex.py

Spectra (Kunes et al., Nat Biotechnol 2023; package scSpectra) gene programmes
on the cortex data, with a prior made of chosen gene sets only, and a cortex
UMAP per programme (factor) showing in which cells it is most active.

Adapted from ai-adata-miner (scripts 24 subsample, 25 fit, 28 projection);
differences: cortex only, one chemistry per run (--chemistry, default v3),
and the prior is config_files/spectra_cortex_prior.json:
  global      Tirosh G1 / S / G2M sets (cytograph-shoji cellcycle.json; the
              750-gene TIROSH_CELLCYCLE set left out), Neftel
              cell states (neftel.json), the cytograph-shoji human cell-type
              markers (species.py), the lab's RG / glioblast / neuronal IPC /
              neuroblast / mature neuron marker lists, and 15 GO BP terms
              (cortical patterning and progenitor signalling; neurogenesis,
              migration and circuit maturation), plus --n-free factors with no
              prior
  cell type   per CellClass: its ai-adata-miner marker panel (radial glia,
              neuronal IPC, neuroblast, neuron, glioblast / OPC, oligo), plus
              one free factor per class
A set enters the prior when >= --min-set-genes of its genes are detected
(>= 10 cells) in the subsample.

Steps (--steps, default all):
  fit      stratified subsample (up to --per-class cells per CellClass with
           >= --min-class cells, at most --max-cells), log1p CP10k, 3000 HVGs;
           Spectra fit on HVGs + prior genes (CPU; the learning rate steps down
           after --plateau epochs without a new best loss, as in ai-adata-miner)
  project  every cell of the chemistry gets each factor's activity: the fitted
           programmes held fixed, cell loadings by Spectra's Poisson data term
           (global factors plus those of the cell's class; classes not in the
           fit get the global ones), checked against the fitted scores on the
           subsample (projection_check.csv)
  check    is a factor technical rather than biological? Per factor: share of
           its variance explained by CellClass, by donor and by age (donor and
           age also within class, i.e. on activity minus its class mean),
           male / female activity ratio, Spearman r with the cell's total UMIs,
           the donor with the highest mean activity; flagged when donor
           explains >= --donor-eta2 (0.2) of the within-class variance and more
           than cell class does, |r UMIs| > 0.5, or the sex ratio is > 3 (or
           < 1/3). Donors and ages are confounded: a donor effect may be
           development, not batch. When several donors share an age and age
           explains most of it, the flag says "donor / age".
           Donor / sex / age columns: --donor-col / --sex-col / --age-col, else
           the first of the usual names found in obs
  plot     per factor: cortex UMAP coloured by activity (most active cells on
           top), the mean activity per CellClass and per donor (by age,
           coloured by sex), the check's flag in the caption; and a factor x
           class heatmap

Outputs (results/additional_analyses/spectra_cortex/<label>/):
  model_state.pt, subsample_cells.csv, prior_sets.csv, fit_summary.csv,
  training_trace.csv
  factor_info.csv          per factor: scope, the prior set it was seeded with
                           (Spectra seeds factor j of a scope with the j-th set)
                           and the overlap coefficient of its top 50 genes with
                           it; label = that set, 'new (from <set>)' when the
                           overlap is < 0.2, 'free' for factors with no set;
                           the best-matching set of all; top genes
  factor_gene_weights.csv  factors x model genes
  cell_scores.csv.gz       all cells x factors (projected activity)
  projection_check.csv, factor_scores_by_class.csv
  factor_technical_check.csv, factor_scores_by_donor.csv
  umaps/<factor>_<label>.png, factor_class_heatmap.png

Usage:
  python modules/spectra_cortex.py \
    --h5ad data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad \
    --umap-from data/full_adata_with_umap.h5ad --chemistry v3 --label cortex_v3
"""

try:
    from modules import svg_export  # noqa: F401  (every .png is also saved as .svg)
except ImportError:
    import svg_export  # noqa: F401

import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("TQDM_MININTERVAL", "60")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp

DEFAULT_OUTPUT_DIR = Path("results/additional_analyses/spectra_cortex")
DEFAULT_PRIOR = Path("config_files/spectra_cortex_prior.json")
TARGET_SUM = 1e4
N_HVG = 3000
MIN_DETECTED_CELLS = 10
N_TOP = 50
OVERLAP_MIN = 0.2
SPECTRA_DELTA = 0.001          # est_spectra's default delta
N_ITER_PROJECT = 150
LR_SCHEDULE = [1.0, 0.5, 0.1, 0.01, 0.001, 0.0001]     # Spectra's default
UMAP_KEYS = ("X_umap", "UMAP")
DONOR_COLS = ("donor_id", "Donor", "donor", "DonorID", "donor_name", "Individual", "individual",
              "subject", "Subject", "sample_id", "SampleID", "Sample", "sample")
SEX_COLS = ("sex", "Sex", "sex_ontology_term_id", "gender", "Gender")
AGE_COLS = ("Age", "age", "age_pcw", "AgeWeeks", "development_stage")
SEX_COLORS = {"M": "#4a72a8", "F": "#c3272b"}


def log(msg: str) -> None:
    print(msg, flush=True)


# ---------------------------------------------------------------- data
def symbols(a, sym_col: str) -> pd.Index:
    s = a.var[sym_col].astype(str) if sym_col in a.var.columns else pd.Series(a.var_names)
    import anndata as ad
    return ad.utils.make_index_unique(pd.Index(s.to_numpy()))


def blocks(a, rows: np.ndarray, chunk: int):
    """(positions in `rows`, CSR counts of those rows), the file read in
    contiguous blocks; rows sorted."""
    t = time.time()
    for lo in range(0, a.n_obs, chunk):
        hi = min(lo + chunk, a.n_obs)
        k0, k1 = np.searchsorted(rows, [lo, hi])
        if k0 == k1:
            continue
        x = a.X[lo:hi]
        x = (sp.csr_matrix(x) if not sp.issparse(x) else x.tocsr())[rows[k0:k1] - lo]
        yield slice(k0, k1), x
        log(f"    {k1:,}/{len(rows):,} cells ({time.time() - t:.0f}s)")


def select_cells(obs, args) -> np.ndarray:
    keep = np.ones(len(obs), dtype=bool)
    if args.chemistry:
        chem = obs[args.chemistry_col].astype(str)
        keep &= (chem == args.chemistry).to_numpy()
        log(f"  {args.chemistry_col} == {args.chemistry}: {int(keep.sum()):,}/{len(obs):,} cells")
        if not keep.any():
            raise ValueError(f"No cells; {args.chemistry_col} values: {sorted(chem.unique())}")
    return np.flatnonzero(keep)


# ---------------------------------------------------------------- fit
def subsample(cls: np.ndarray, rows: np.ndarray, args, rng) -> np.ndarray:
    counts = pd.Series(cls[rows]).value_counts()
    classes = [c for c, k in counts.items() if k >= args.min_class]
    want = {c: min(args.per_class, int(counts[c])) for c in classes}
    total = sum(want.values())
    if total > args.max_cells:
        f = args.max_cells / total
        want = {c: max(args.min_class, int(k * f)) for c, k in want.items()}
    pick = [rng.choice(rows[cls[rows] == c], size=want[c], replace=False) for c in classes]
    left = sorted(set(counts.index) - set(classes))
    log(f"  subsample: " + ", ".join(f"{c} {want[c]}" for c in classes)
        + (f"; not modelled (< {args.min_class} cells): {left}" if left else ""))
    return np.sort(np.concatenate(pick))


def build_prior(prior: dict, genes: pd.Index, classes: list[str], min_genes: int):
    upper = {g.upper(): g for g in genes}

    def mapped(gs):
        return sorted({upper[g.strip().upper()] for g in gs if g.strip().upper() in upper})

    rows, gsd = [], {"global": {}}
    for name, gs in prior["global"].items():
        m = mapped(gs)
        rows.append({"scope": "global", "set": name, "n_input": len(gs), "n_found": len(m)})
        if len(m) >= min_genes:
            gsd["global"][name] = m
    for c in classes:
        gsd[c] = {}
        for name, gs in prior.get("cell_type", {}).get(c, {}).items():
            m = mapped(gs)
            rows.append({"scope": c, "set": name, "n_input": len(gs), "n_found": len(m)})
            if len(m) >= min_genes:
                gsd[c][name] = m
    absent = [c for c in prior.get("cell_type", {}) if c not in classes]
    if absent:
        log(f"  [note] marker panels for classes not in the fit: {absent}")
    sets = pd.DataFrame(rows)
    sets["in_prior"] = [r.set in gsd.get(r.scope, {}) for r in sets.itertuples()]
    return gsd, sets


def plateau_train(plateau: int, rec: dict, rel_tol: float = 1e-4):
    """SPECTRA_Model.train with a plateau rule (from ai-adata-miner script 25):
    the learning rate steps down Spectra's schedule only after `plateau`
    epochs without a new best loss, and training stops when the last rate has
    plateaued or at the epoch limit. (Spectra 0.2.1 counts every epoch whose
    loss is not below the previous one over the whole run and stops after 18,
    which can end a fit after a few hundred epochs.)"""
    import torch

    def train(self, X, labels=None, lr_schedule=LR_SCHEDULE, num_epochs=10000, verbose=False):
        rates, k = list(lr_schedule), 0
        opt = torch.optim.Adam(self.internal_model.parameters(), lr=rates[0])
        best, wait = np.inf, 0
        for _ in range(num_epochs):
            opt.zero_grad()
            loss = (self.internal_model.loss(X, labels) if self.internal_model.use_cell_types
                    else self.internal_model.loss_no_cell_types(X))
            loss.backward()
            opt.step()
            v = float(loss.item())
            rec["loss"].append(v)
            rec["lr"].append(rates[k])
            if not np.isfinite(best) or v < best - rel_tol * abs(best):
                best, wait = v, 0
                continue
            wait += 1
            if wait >= plateau:
                k += 1
                if k == len(rates):
                    rec["stop"] = "converged: no new best at the last learning rate"
                    break
                opt = torch.optim.Adam(self.internal_model.parameters(), lr=rates[k])
                wait = 0
        if self.use_cell_types:
            self._SPECTRA_Model__store_parameters(labels)
        else:
            self._SPECTRA_Model__store_parameters_no_celltypes()

    return train


def fit(a, obs, rows, cls_all, sym, prior, args, out_dir):
    import anndata as ad
    import scanpy as sc
    import torch
    from Spectra import Spectra as S

    rng = np.random.default_rng(args.seed)
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", torch.get_num_threads())))
    pick = subsample(cls_all, rows, args, rng)
    parts = [x for _, x in blocks(a, pick, args.chunk)]
    X = sp.vstack(parts).tocsr().astype(np.float32)
    meta = pd.DataFrame({"cell_class": cls_all[pick]}, index=obs.index[pick].astype(str))
    meta.to_csv(out_dir / "subsample_cells.csv")
    s = ad.AnnData(X=X, obs=meta, var=pd.DataFrame(index=sym))
    sc.pp.normalize_total(s, target_sum=TARGET_SUM)
    sc.pp.log1p(s)
    detected = np.asarray((X > 0).sum(axis=0)).ravel()
    s = s[:, detected >= MIN_DETECTED_CELLS].copy()
    sc.pp.highly_variable_genes(s, n_top_genes=min(N_HVG, s.n_vars - 1), flavor="seurat")
    classes = sorted(set(s.obs["cell_class"]))
    gsd, sets = build_prior(prior, s.var_names, classes, args.min_set_genes)
    sets.to_csv(out_dir / "prior_sets.csv", index=False)
    in_sets = {g for v in gsd.values() for gs in v.values() for g in gs}
    use = s.var["highly_variable"].to_numpy(bool) | s.var_names.isin(list(in_sets))
    s = s[:, use].copy()
    s.X = np.asarray(s.X.todense() if sp.issparse(s.X) else s.X, dtype=np.float32)
    s.var["highly_variable"] = s.var["highly_variable"].astype(bool)
    L = {"global": len(gsd["global"]) + args.n_free}
    L.update({c: len(gsd[c]) + 1 for c in classes})
    log(f"  {s.n_obs:,} cells x {s.n_vars:,} genes; prior: {len(gsd['global'])} global sets "
        f"(+{args.n_free} free), per class " + ", ".join(f"{c} {len(gsd[c])}" for c in classes)
        + f"; {sum(L.values())} factors; {args.epochs} epochs max, "
        f"{torch.get_num_threads()} threads")

    rec = {"loss": [], "lr": [], "stop": "epoch limit"}
    orig = S.SPECTRA_Model.train
    S.SPECTRA_Model.train = plateau_train(args.plateau, rec)
    t = time.time()
    try:
        model = S.est_spectra(adata=s, gene_set_dictionary=gsd, L=L, use_highly_variable=True,
                              cell_type_key="cell_class", use_weights=True, lam=args.lam,
                              use_cell_types=True, n_top_vals=N_TOP, filter_sets=True,
                              label_factors=False, num_epochs=args.epochs,
                              min_gs_num=args.min_set_genes, lr_schedule=LR_SCHEDULE)
    finally:
        S.SPECTRA_Model.train = orig
    tr = rec["loss"]
    log(f"  trained {len(tr)} epochs in {(time.time() - t) / 60:.1f} min ({rec['stop']}); "
        f"loss {tr[0]:.4g} -> {tr[-1]:.4g}")
    step = max(1, len(tr) // 1000)
    pd.DataFrame({"epoch": np.arange(1, len(tr) + 1)[::step], "loss": tr[::step],
                  "learning_rate": rec["lr"][::step]}).to_csv(out_dir / "training_trace.csv",
                                                               index=False)

    factors = np.asarray(s.uns["SPECTRA_factors"])
    scores = np.asarray(s.obsm["SPECTRA_cell_scores"])
    vocab = np.asarray(s.var_names[s.var["spectra_vocab"].to_numpy(bool)])
    im = model.internal_model
    order = next((list(v) for v in (getattr(im, "ct_order", None), getattr(im, "cell_types", None))
                  if v is not None), classes)
    scope = ["global"] * im.L["global"] + [c for c in order if c != "global"
                                           for _ in range(im.L[c])]
    if len(scope) != factors.shape[0]:
        raise RuntimeError(f"factor scopes ({len(scope)}) != factors ({factors.shape[0]})")
    torch.save({"state_dict": im.state_dict(), "scopes": scope, "vocab": list(vocab)},
               out_dir / "model_state.pt")
    # Spectra seeds factor j of a scope with the j-th gene set of that scope
    # (SPECTRA.initialize); the factors after the sets have no prior (free)
    flat = {n: set(g) for v in gsd.values() for n, g in v.items()}
    seed = []
    for scp in dict.fromkeys(scope):
        names = list(gsd.get(scp, {}))
        n_scope = scope.count(scp)
        seed += [names[j] if j < len(names) else "" for j in range(n_scope)]
    overlap = lambda top, g: len(set(top) & g) / min(len(g), N_TOP)
    info = []
    for k in range(factors.shape[0]):
        top = vocab[np.argsort(-factors[k])[:N_TOP]]
        best, coef = "", 0.0
        for n, g in flat.items():
            c = overlap(top, g)
            if c > coef:
                best, coef = n, c
        own = overlap(top, flat[seed[k]]) if seed[k] else np.nan
        label = (seed[k] if own >= OVERLAP_MIN else f"new (from {seed[k]})") if seed[k] else "free"
        info.append({"factor": f"F{k:02d}", "scope": scope[k], "prior_set": seed[k],
                     "prior_set_overlap": own, "label": label, "free": not seed[k],
                     "best_matching_set": best, "best_overlap": coef,
                     "top_genes": "|".join(top[:20])})
    info = pd.DataFrame(info)
    info.to_csv(out_dir / "factor_info.csv", index=False)
    pd.DataFrame(factors, index=info.factor, columns=vocab).to_csv(out_dir / "factor_gene_weights.csv")
    pd.DataFrame(scores, index=s.obs_names, columns=info.factor).to_csv(
        out_dir / "subsample_fitted_scores.csv.gz")
    pd.DataFrame([{"n_cells": s.n_obs, "n_model_genes": len(vocab), "n_factors": len(info),
                   "epochs_run": len(tr), "epochs_max": args.epochs, "stop": rec["stop"],
                   "first_loss": tr[0], "final_loss": tr[-1], "lam": args.lam,
                   "chemistry": args.chemistry}]).to_csv(out_dir / "fit_summary.csv", index=False)
    log(f"  {len(info)} factors: {int((~info.free).sum())} seeded by a prior set "
        f"({int((info.prior_set_overlap >= OVERLAP_MIN).sum())} still overlap it >= {OVERLAP_MIN}), "
        f"{int(info.free.sum())} free")


# ---------------------------------------------------------------- project
def _sigmoid(x):
    return 1.0 / (1.0 + np.exp(-x))


def _softmax_rows(x):
    e = np.exp(x - x.max(axis=1, keepdims=True))
    return e / e.sum(axis=1, keepdims=True)


class Projector:
    """The fitted programmes (from model_state.pt) and a Poisson loading fit for
    new cells (ai-adata-miner script 28): cell score = loading x the
    programme's mean weight, as Spectra reports it."""

    def __init__(self, out_dir: Path, sym: pd.Index):
        import torch
        m = torch.load(out_dir / "model_state.pt", map_location="cpu", weights_only=False)
        sd, scopes, vocab = m["state_dict"], m["scopes"], m["vocab"]
        pos = {g: i for i, g in enumerate(sym)}
        self.cols = np.array([pos.get(g, -1) for g in vocab])
        self.S, self.idx = {}, {}
        for scp in dict.fromkeys(scopes):
            th = _softmax_rows(sd[f"theta.{scp}"].numpy().astype(np.float64))
            gs = _sigmoid(sd[f"gene_scaling.{scp}"].numpy().astype(np.float64)) + SPECTRA_DELTA
            self.S[scp] = (th * gs[:, None]).T                     # L x p
            self.idx[scp] = [i for i, s in enumerate(scopes) if s == scp]
        self.n = len(scopes)
        self.mean_w = np.zeros(self.n)
        for scp in self.S:
            self.mean_w[self.idx[scp]] = self.S[scp].mean(axis=1)

    def project(self, counts, classes) -> np.ndarray:
        tot = np.asarray(counts.sum(axis=1)).ravel()
        X = np.zeros((counts.shape[0], len(self.cols)))
        ok = self.cols >= 0
        X[:, ok] = counts[:, self.cols[ok]].toarray()
        X = np.log1p(X / np.maximum(tot, 1)[:, None] * TARGET_SUM)
        out = np.zeros((X.shape[0], self.n))
        for c in np.unique(classes):
            r = classes == c
            scp = ["global"] + ([c] if c in self.S else [])
            S = np.vstack([self.S[s] for s in scp])
            f = sum((self.idx[s] for s in scp), [])
            out[np.ix_(r, f)] = self._loadings(X[r], S) * self.mean_w[f]
        return out

    @staticmethod
    def _loadings(X, S):
        """argmax_A sum(X log(AS) - AS), A >= 0 (multiplicative updates)."""
        denom = S.sum(axis=1)
        A = np.outer(X.sum(axis=1) / max(S.sum(), 1e-12), np.ones(S.shape[0])) + 1e-6
        for _ in range(N_ITER_PROJECT):
            A *= ((X / np.maximum(A @ S, 1e-12)) @ S.T) / denom
        return A


def project(a, obs, rows, cls_all, sym, args, out_dir):
    info = pd.read_csv(out_dir / "factor_info.csv")
    pj = Projector(out_dir, sym)
    if (pj.cols < 0).any():
        log(f"  [warning] {int((pj.cols < 0).sum())} model genes not in the h5ad")
    out = np.zeros((len(rows), pj.n), dtype=np.float32)
    tot = np.zeros(len(rows))
    for sl, x in blocks(a, rows, args.chunk):
        out[sl] = pj.project(x, cls_all[rows[sl]])
        tot[sl] = np.asarray(x.sum(axis=1)).ravel()
    names = obs.index[rows].astype(str)
    df = pd.DataFrame(out, index=names, columns=info.factor)
    df.insert(0, "cell_class", cls_all[rows])
    df.insert(1, "total_umis", tot)
    df.to_csv(out_dir / "cell_scores.csv.gz")
    fitted_p = out_dir / "subsample_fitted_scores.csv.gz"
    if fitted_p.exists():
        fitted = pd.read_csv(fitted_p, index_col=0)
        proj = df.loc[df.index.intersection(fitted.index), info.factor]
        fitted = fitted.loc[proj.index]
        chk = []
        for f in info.factor:
            p_, q_ = proj[f].to_numpy(), fitted[f].to_numpy()
            r = float(np.corrcoef(p_, q_)[0, 1]) if p_.std() > 0 and q_.std() > 0 else np.nan
            chk.append({"factor": f, "n_cells": len(p_), "pearson_r": r})
        chk = pd.DataFrame(chk)
        chk.to_csv(out_dir / "projection_check.csv", index=False)
        log(f"  projected vs fitted on {len(proj):,} subsample cells: median r "
            f"{chk.pearson_r.median():.3f} (min {chk.pearson_r.min():.3f})")
    log(f"  scores of {len(df):,} cells -> {out_dir / 'cell_scores.csv.gz'}")


# ---------------------------------------------------------------- check
def find_col(obs, given, candidates, what):
    if given:
        if given not in obs.columns:
            raise KeyError(f"--{what}-col '{given}' not in obs")
        return given
    col = next((c for c in candidates if c in obs.columns), None)
    log(f"  {what}: " + (f"obs['{col}']" if col else f"no column found (tried {list(candidates)})"))
    return col


def sex_code(v) -> str:
    s = str(v).strip().lower()
    if s in ("f", "female", "pato:0000383", "woman"):
        return "F"
    if s in ("m", "male", "pato:0000384", "man"):
        return "M"
    return "?"


def eta2(X: pd.DataFrame, g) -> pd.Series:
    """Share of each column's variance explained by the groups g (SS between / SS total)."""
    mu = X.mean()
    grp = X.groupby(np.asarray(g), observed=True)
    ssb = (grp.mean() - mu).pow(2).mul(grp.size(), axis=0).sum()
    sst = (X - mu).pow(2).sum()
    return ssb / sst.replace(0, np.nan)


def technical_check(a, args, out_dir):
    info = pd.read_csv(out_dir / "factor_info.csv")
    f = list(info.factor)
    df = pd.read_csv(out_dir / "cell_scores.csv.gz", index_col=0)
    obs = a.obs
    pos = obs.index.astype(str).get_indexer(df.index.astype(str))
    if (pos < 0).any():
        raise ValueError(f"{int((pos < 0).sum())} cells of cell_scores not in the h5ad")
    if "total_umis" not in df.columns:
        log("  total UMIs not stored (older projection): reading them")
        order = np.argsort(pos)
        tot = np.zeros(len(pos))
        for sl, x in blocks(a, pos[order], args.chunk):
            tot[order[sl]] = np.asarray(x.sum(axis=1)).ravel()
        df["total_umis"] = tot
    X = df[f].astype(np.float64)
    cls = df["cell_class"].astype(str).to_numpy()
    resid = X - X.groupby(cls).transform("mean")               # activity minus class mean
    res = pd.DataFrame(index=f)
    res["eta2_cell_class"] = eta2(X, cls)
    dcol = find_col(obs, args.donor_col, DONOR_COLS, "donor")
    scol = find_col(obs, args.sex_col, SEX_COLS, "sex")
    acol = find_col(obs, args.age_col, AGE_COLS, "age")
    donor = obs[dcol].astype(str).to_numpy()[pos] if dcol else None
    sex = np.array([sex_code(v) for v in obs[scol].to_numpy()[pos]]) if scol else None
    age = obs[acol].astype(str).to_numpy()[pos] if acol else None
    if donor is not None:
        res["eta2_donor"] = eta2(X, donor)
        res["eta2_donor_within_class"] = eta2(resid, donor)
        dm = X.groupby(donor).mean()
        ratio = dm / X.mean().replace(0, np.nan)
        res["top_donor"] = ratio.idxmax()
        res["top_donor_mean_ratio"] = ratio.max()
        tab = dm.T.copy()                                       # factors x donors
        meta = pd.DataFrame({"donor": donor}).groupby("donor").size().rename("n_cells").to_frame()
        if sex is not None:
            meta["sex"] = pd.Series(sex).groupby(donor).agg(lambda s: s.mode().iat[0])
        if age is not None:
            meta["age"] = pd.Series(age).groupby(donor).agg(lambda s: s.mode().iat[0])
        long = dm.join(meta)
        long.index.name = "donor"
        long.to_csv(out_dir / "factor_scores_by_donor.csv")
    if age is not None:
        res["eta2_age"] = eta2(X, age)
        res["eta2_age_within_class"] = eta2(resid, age)
    if sex is not None and {"M", "F"} <= set(sex):
        res["male_female_ratio"] = (X[sex == "M"].mean() / X[sex == "F"].mean().replace(0, np.nan))
    age_separable = (donor is not None and age is not None
                     and len(set(age)) < len(set(donor)))
    if donor is not None and age is not None and not age_separable:
        log("  every donor has its own age: a donor effect cannot be told apart from age")
    lu = np.log1p(df["total_umis"].to_numpy())
    rk = pd.Series(lu).rank().to_numpy()
    res["spearman_r_total_umis"] = [np.corrcoef(pd.Series(X[c].to_numpy()).rank().to_numpy(), rk)[0, 1]
                                    for c in f]
    flags = []
    for c in f:
        r, why = res.loc[c], []
        if "eta2_donor_within_class" in res and r.eta2_donor_within_class >= args.donor_eta2 \
                and r.eta2_donor_within_class > r.eta2_cell_class:
            # age can only be told apart from donor when donors share ages
            agey = (age_separable and r.eta2_age_within_class >= 0.7 * r.eta2_donor_within_class)
            why.append("donor / age" if agey else "donor")
        if abs(r.spearman_r_total_umis) > 0.5:
            why.append("UMIs")
        if "male_female_ratio" in res and pd.notna(r.male_female_ratio) and \
                (r.male_female_ratio > 3 or r.male_female_ratio < 1 / 3):
            why.append("sex")
        flags.append(", ".join(why))
    res["technical_flag"] = flags
    res.insert(0, "label", info.set_index("factor").label)
    res.index.name = "factor"
    res.to_csv(out_dir / "factor_technical_check.csv")
    n = int((res.technical_flag != "").sum())
    log(f"  {n}/{len(res)} factors flagged as possibly technical -> factor_technical_check.csv")
    for c, r in res[res.technical_flag != ""].iterrows():
        log(f"    {c} {r.label}: {r.technical_flag}")


# ---------------------------------------------------------------- plot
def umap_coords(a, names: pd.Index, umap_from: str | None):
    import anndata as ad
    key = next((k for k in UMAP_KEYS if k in a.obsm), None)
    if key is not None:
        log(f"  UMAP: obsm['{key}'] of the input")
        pos = a.obs_names.get_indexer(names)
        return np.asarray(a.obsm[key])[:, :2][pos], np.ones(len(names), bool)
    if not umap_from:
        raise KeyError("No obsm['X_umap'] in --h5ad; pass --umap-from")
    src = ad.read_h5ad(umap_from, backed="r")
    try:
        key = next((k for k in UMAP_KEYS if k in src.obsm), None)
        if key is None:
            raise KeyError(f"No obsm['X_umap'] in {umap_from}")
        pos = src.obs_names.get_indexer(names)
        found = pos >= 0
        log(f"  UMAP from {umap_from}: {int(found.sum()):,}/{len(names):,} cells matched")
        xy = np.full((len(names), 2), np.nan)
        xy[found] = np.asarray(src.obsm[key])[:, :2][pos[found]]
        return xy, found
    finally:
        src.file.close()


def _age_key(v):
    """Sortable age from e.g. '12', 'pcw12', '12 pcw', 'Carnegie stage 20'."""
    import re
    m = re.search(r"[-+]?\d+(\.\d+)?", str(v))
    return float(m.group()) if m else np.inf


def donor_panel(ax, don, factor, chk):
    y = np.arange(len(don))
    cols = [SEX_COLORS.get(s, "#999999") for s in don["sex"]] if "sex" in don else "#999999"
    ax.barh(y, don[factor].to_numpy(), color=cols)
    lab = [f"{d} ({a})" if "age" in don else str(d)
           for d, a in zip(don.index, don["age"] if "age" in don else don.index)]
    ax.set_yticks(y, lab, fontsize=6 if len(don) > 25 else 8)
    ax.invert_yaxis()
    ax.set_xlabel("mean activity")
    ax.spines[["top", "right"]].set_visible(False)
    t = "Per donor (by age)" if "age" in don else "Per donor"
    if chk is not None:
        c = chk.loc[factor]
        bits = [f"class {c.eta2_cell_class:.2f}"]
        if "eta2_donor_within_class" in c:
            bits.append(f"donor in class {c.eta2_donor_within_class:.2f}")
        if "eta2_age_within_class" in c:
            bits.append(f"age in class {c.eta2_age_within_class:.2f}")
        t += "\nvariance explained: " + ", ".join(bits)
        t += f"\nr with total UMIs {c.spearman_r_total_umis:.2f}"
        if "male_female_ratio" in c and pd.notna(c.male_female_ratio):
            t += f"; male / female {c.male_female_ratio:.2f}"
    ax.set_title(t, fontsize=8.5, fontweight="bold", loc="left")
    if "sex" in don:
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(color=SEX_COLORS["M"], label="male"),
                           Patch(color=SEX_COLORS["F"], label="female")],
                  fontsize=7, frameon=False, loc="lower right")


def plot(a, args, out_dir):
    info = pd.read_csv(out_dir / "factor_info.csv")
    df = pd.read_csv(out_dir / "cell_scores.csv.gz", index_col=0)
    xy, found = umap_coords(a, df.index, args.umap_from)
    cls = df["cell_class"].astype(str)
    by_class = df.groupby(cls)[list(info.factor)].mean()
    by_class.T.to_csv(out_dir / "factor_scores_by_class.csv")
    classes = list(cls.value_counts().index)
    pal = plt.get_cmap("tab10")
    ccol = {c: pal(k % 10) for k, c in enumerate(classes)}
    plot_idx = np.flatnonzero(found)
    if args.subsample and args.subsample < len(plot_idx):
        plot_idx = np.sort(np.random.default_rng(args.seed).choice(plot_idx, int(args.subsample),
                                                                   replace=False))
    udir = out_dir / "umaps"
    udir.mkdir(exist_ok=True)
    chk_p, don_p = out_dir / "factor_technical_check.csv", out_dir / "factor_scores_by_donor.csv"
    chk = pd.read_csv(chk_p, index_col=0) if chk_p.exists() else None
    don = pd.read_csv(don_p, index_col=0) if don_p.exists() else None
    if don is not None:
        key = don["age"].map(_age_key) if "age" in don else don["n_cells"] * 0
        don = don.assign(_k=key).sort_values(["_k", "n_cells"]).drop(columns="_k")
    for r in info.itertuples():
        v = df[r.factor].to_numpy()[plot_idx]
        o = np.argsort(v)                                        # most active on top
        ncol = 3 if don is not None else 2
        fig, axes = plt.subplots(1, ncol, figsize=(15 + 5 * (ncol - 2), 6.5),
                                 gridspec_kw={"width_ratios": [1.25, 0.75, 0.9][:ncol]})
        ax, bx = axes[0], axes[1]
        vmax = float(np.percentile(v, 99.5)) or float(v.max()) or 1.0
        ax.scatter(xy[plot_idx, 0], xy[plot_idx, 1], c="#cfcfcf", s=args.point_size,
                   linewidths=0, rasterized=True)              # all cells, grey
        o = o[v[o] > 0.02 * vmax]                              # active cells on top
        sca = ax.scatter(xy[plot_idx[o], 0], xy[plot_idx[o], 1], c=v[o], s=args.point_size,
                         cmap="magma_r", vmin=0, vmax=vmax, linewidths=0, rasterized=True)
        fig.colorbar(sca, ax=ax, fraction=0.04, pad=0.01).set_label(
            "factor activity (99.5th pct. cap)", fontsize=8)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(f"{r.factor}: {r.label}", fontsize=12, fontweight="bold", loc="left")
        m = by_class[r.factor].reindex(classes)
        bx.barh(range(len(m)), m.to_numpy(), color=[ccol[c] for c in classes])
        bx.set_yticks(range(len(m)), classes, fontsize=9)
        bx.invert_yaxis()
        bx.set_xlabel("mean activity")
        bx.spines[["top", "right"]].set_visible(False)
        bx.set_title("Per CellClass", fontsize=10, fontweight="bold", loc="left")
        if don is not None:
            donor_panel(axes[2], don, r.factor, chk)
        genes = str(r.top_genes).split("|")[:15]
        seed = ("no prior set (free factor)" if r.free else
                f"prior set {r.prior_set} (overlap {r.prior_set_overlap:.2f})")
        best = r.best_matching_set if isinstance(r.best_matching_set, str) and r.best_matching_set else "-"
        flag = ""
        if chk is not None and isinstance(chk.at[r.factor, "technical_flag"], str):
            flag = f"; POSSIBLY TECHNICAL: {chk.at[r.factor, 'technical_flag']}"
        fig.suptitle(f"scope: {r.scope}; {seed}; best matching set {best} "
                     f"(overlap {r.best_overlap:.2f}){flag}\ntop genes: "
                     + ", ".join(genes), fontsize=9, y=0.02, va="bottom",
                     color="#b2182b" if flag else "black")
        fig.tight_layout(rect=(0, 0.07, 1, 1))
        safe = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in str(r.label))[:60]
        fig.savefig(udir / f"{r.factor}_{safe}.png", dpi=200)
        plt.close(fig)
    log(f"  {len(info)} factor UMAPs -> {udir}")

    z = by_class.T                                               # factors x classes
    z = z.div(z.max(axis=1).replace(0, np.nan), axis=0)
    fig, ax = plt.subplots(figsize=(1.0 * len(classes) + 4, 0.22 * len(z) + 2))
    im = ax.imshow(z.to_numpy(), aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(z.columns)), z.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(z)), [f"{f}: {l}"[:55] for f, l in zip(info.factor, info.label)],
                  fontsize=6.5)
    fig.colorbar(im, ax=ax, fraction=0.03).set_label("mean activity / factor max", fontsize=8)
    ax.set_title("Spectra factors: mean activity per CellClass", fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_dir / "factor_class_heatmap.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description="Spectra on the cortex, factor UMAPs.")
    p.add_argument("--h5ad", required=True, help="Cortex h5ad, raw counts in X.")
    p.add_argument("--prior", default=str(DEFAULT_PRIOR))
    p.add_argument("--label", required=True)
    p.add_argument("--steps", nargs="+", default=["fit", "project", "check", "plot"],
                   choices=["fit", "project", "check", "plot"])
    p.add_argument("--donor-col", default=None, help="obs column for donors (default: guessed).")
    p.add_argument("--sex-col", default=None)
    p.add_argument("--age-col", default=None)
    p.add_argument("--donor-eta2", type=float, default=0.2,
                   help="check: share of within-class variance explained by donor to flag a factor.")
    p.add_argument("--chemistry", default="v3", help="'' for all cells.")
    p.add_argument("--chemistry-col", default="Chemistry")
    p.add_argument("--class-col", default="CellClass")
    p.add_argument("--sym-col", default="Gene")
    p.add_argument("--per-class", type=int, default=2500)
    p.add_argument("--max-cells", type=int, default=25000)
    p.add_argument("--min-class", type=int, default=200)
    p.add_argument("--min-set-genes", type=int, default=2,
                   help="Genes of a set detected in the subsample for it to enter the prior "
                        "(2 keeps the small cytograph marker sets).")
    p.add_argument("--n-free", type=int, default=5, help="Global factors with no prior.")
    p.add_argument("--epochs", type=int, default=10000)
    p.add_argument("--plateau", type=int, default=50)
    p.add_argument("--lam", type=float, default=0.01)
    p.add_argument("--umap-from", default=None)
    p.add_argument("--subsample", type=int, default=None, help="Cells plotted on the UMAPs.")
    p.add_argument("--point-size", type=float, default=0.5)
    p.add_argument("--chunk", type=int, default=20000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--output-dir", default=str(DEFAULT_OUTPUT_DIR))
    args = p.parse_args()

    import anndata as ad
    out_dir = Path(args.output_dir) / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    prior = json.load(open(args.prior))
    log(f"Loading (backed): {args.h5ad}")
    a = ad.read_h5ad(args.h5ad, backed="r")
    obs = a.obs
    rows = select_cells(obs, args)
    cls_all = obs[args.class_col].astype(str).to_numpy()
    sym = symbols(a, args.sym_col)
    log("  CellClass: " + ", ".join(f"{c} {n:,}" for c, n in
                                    pd.Series(cls_all[rows]).value_counts().items()))
    if "fit" in args.steps:
        log("Fit")
        fit(a, obs, rows, cls_all, sym, prior, args, out_dir)
    if "project" in args.steps:
        log("Project onto all cells")
        project(a, obs, rows, cls_all, sym, args, out_dir)
    if "check" in args.steps:
        log("Technical check (donor / sex / age / UMIs)")
        technical_check(a, args, out_dir)
    if "plot" in args.steps:
        log("Plots")
        plot(a, args, out_dir)
    a.file.close()
    log(f"Outputs: {out_dir}")


if __name__ == "__main__":
    main()
