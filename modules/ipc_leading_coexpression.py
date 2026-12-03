"""
ipc_leading_coexpression.py

Split the GSEA leading-edge genes of a gene list in Neuronal IPCs (e.g.
microcephaly, cortex + all layers runs) by co-expression with two anchor genes
(default SOX2 = progenitor side, NEUROD6 = neuronal side) in the cortex, then
compare the two resulting gene lists by GSEA on the Neuronal IPC GES ranking of
each run.

1. Leading genes: Lead_genes of the CellClass / Neuronal IPC row of each run's
   data/enrichment_results/GSEA/GSEA_final_summary.csv (union of the runs).
2. Co-expression: in the cortex h5ad (raw counts in X; --chemistry, default v3),
   cells of --cells (default Neuronal IPC; "all" for every cortex cell),
   log1p CP10k, Pearson r of each leading gene with each anchor over the cells,
   p from the t distribution, BH over the genes (per anchor). A gene
   co-expresses with an anchor if r >= --min-r and q < 0.05; genes detected in
   fewer than --min-pct of the cells are left out. A gene co-expressing with
   both anchors goes to the one with the higher r.
3. Gene lists (column "gene", the pipeline's gene list format):
     data/genes_for_analyses/<label>_<ANCHOR>_coexpressed.csv
4. Comparison: gseapy prerank (as search_enrichment_gsea.py: seed 6, 1000
   permutations, min_size 2) of the two lists on each run's Neuronal IPC GES
   ranking (the GES run and threshold of that run's config).
   Both lists are subsets of the leading edge of the same ranking, so both are
   expected to be enriched: the comparison is which side carries more of it.
5. Direct comparison of the two lists (NES compares each list with random
   sets, not with the other list), per run:
   - ES difference, label permutation: ES(A) - ES(B) against --n-perm-diff
     random splits of the pooled genes into sets of the same sizes (two-sided).
   - GES ranks: Mann-Whitney of the lists' GES scores in the condition, with
     the rank-biserial effect size (> 0: list A higher) and median percentiles.
   - Specific genes: share of each list with GES >= --specific-ges (default 1,
     "specifically expressed" as in the hypergeometric analysis), Fisher test.

Outputs (results/additional_analyses/ipc_leading_coexpression/<label>/):
  leading_genes_coexpression.csv   per leading gene: source runs, % detected,
                                   r / q with each anchor, assigned list
  coexpression_scatter.png         r with anchor A vs r with anchor B
  gsea_comparison.csv              per run x list: NES, nominal p, size, lead genes
  gsea_comparison.png              running ES of both lists per run
  list_comparison.csv / .png       the direct comparison (5.), GES percentiles

Usage:
  python modules/ipc_leading_coexpression.py \
    --runs "results/enrichment_results/microcephaly_genes_cortex_threshold_0_20261115=Cortex" \
           "results/enrichment_results/microcephaly_genes_all_layers_threshold_0_20261115=All layers" \
    --h5ad data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad --label microcephaly_IPC
"""

try:
    from modules import svg_export  # noqa: F401  (every .png is also saved as .svg)
except ImportError:
    import svg_export  # noqa: F401

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml
from scipy import stats
from statsmodels.stats.multitest import multipletests

from enrichment_columns import column_ges_folder
from leading_edge_overlap import running_es, split_genes

SUMMARY = Path("data") / "enrichment_results" / "GSEA" / "GSEA_final_summary.csv"
TARGET_SUM = 1e4
LIST_COLORS = ["#2f62e0", "#d07a2a"]


def log(msg):
    print(msg, flush=True)


def split_label(item):
    p, lab = (item.split("=", 1) + [None])[:2] if "=" in item else (item, None)
    return Path(p.strip()), (lab or Path(p).name).strip()


# ---------------------------------------------------------------- runs
def run_config(run_dir: Path) -> dict:
    meta = run_dir / "metadata"
    path = meta / "config_used.yaml"
    if not path.exists():
        found = sorted(meta.glob("*.yaml"))
        if not found:
            raise FileNotFoundError(f"no config yaml in {meta}")
        path = found[0]
    return yaml.safe_load(open(path)) or {}


def leading_genes(run_dir: Path, column: str, condition: str) -> list[str]:
    df = pd.read_csv(run_dir / SUMMARY)
    r = df[(df["column"].astype(str) == column) & (df["condition"].astype(str) == condition)]
    if r.empty:
        raise ValueError(f"{column} / {condition} not in {run_dir / SUMMARY}")
    return split_genes(r.iloc[0]["Lead_genes"])


def ges_ranking(run_dir: Path, column: str, condition: str) -> tuple[pd.Series, pd.Series]:
    """(the GES ranking GSEA used for this condition in this run, i.e. above the
    run's min_ges_score_threshold; all GES scores of the condition), descending."""
    cfg = run_config(run_dir)
    root = Path(cfg.get("ndd_gene_modules_folder_root", "."))
    spec = (cfg.get("column_conditions_for_gsea") or {}).get(column)
    folder = Path(column_ges_folder(spec, cfg.get("ges_results_folder", "")))
    folder = folder if folder.is_absolute() else root / folder
    g = pd.read_csv(folder / "data" / f"ges_spec_{column}_{condition}.csv")
    full = (g.drop_duplicates("gene").set_index("gene")["ges_score"].astype(float)
            .sort_values(ascending=False))
    thr = (cfg.get("gsea") or {}).get("min_ges_score_threshold")
    return (full[full > thr] if thr is not None else full), full


# ---------------------------------------------------------------- expression
def expression(h5ad, genes, args) -> tuple[pd.DataFrame, int]:
    """log1p CP10k of `genes` in the selected cortex cells (cells x genes)."""
    import anndata as ad
    a = ad.read_h5ad(h5ad, backed="r")
    obs = a.obs
    keep = np.ones(a.n_obs, dtype=bool)
    if args.chemistry:
        keep &= (obs[args.chemistry_col].astype(str) == args.chemistry).to_numpy()
    if args.cells != "all":
        keep &= (obs[args.class_col].astype(str) == args.cells).to_numpy()
    rows = np.flatnonzero(keep)
    if rows.size == 0:
        raise ValueError("no cells selected (check --cells / --chemistry)")
    sym = (a.var[args.sym_col].astype(str) if args.sym_col in a.var.columns
           else pd.Series(a.var_names, index=a.var_names)).to_numpy()
    pos = {}
    for i, s in enumerate(sym):
        pos.setdefault(s, i)
    present = [g for g in genes if g in pos]
    missing = [g for g in genes if g not in pos]
    if missing:
        log(f"  not in the h5ad: {', '.join(missing)}")
    cols = np.array([pos[g] for g in present])
    log(f"  {rows.size:,} cells ({args.cells}, {args.chemistry or 'all chemistries'}), "
        f"{len(present)} genes")
    out = np.zeros((rows.size, len(present)), dtype=np.float32)
    for lo in range(0, a.n_obs, args.chunk):
        hi = min(lo + args.chunk, a.n_obs)
        k0, k1 = np.searchsorted(rows, [lo, hi])
        if k0 == k1:
            continue
        x = a.X[lo:hi]
        x = (sp.csr_matrix(x) if not sp.issparse(x) else x.tocsr())[rows[k0:k1] - lo]
        tot = np.asarray(x.sum(axis=1)).ravel()
        sub = x[:, cols].toarray()
        out[k0:k1] = np.log1p(sub / np.maximum(tot, 1)[:, None] * TARGET_SUM)
    a.file.close()
    return pd.DataFrame(out, columns=present), rows.size


def correlate(X: pd.DataFrame, anchor: str) -> tuple[np.ndarray, np.ndarray]:
    n = len(X)
    Z = X.to_numpy(np.float64)
    Z = Z - Z.mean(0)
    sd = np.sqrt((Z ** 2).sum(0))
    a = Z[:, X.columns.get_loc(anchor)]
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (Z * a[:, None]).sum(0) / (sd * sd[X.columns.get_loc(anchor)])
        t = r * np.sqrt((n - 2) / np.maximum(1 - r ** 2, 1e-12))
    p = 2 * stats.t.sf(np.abs(t), n - 2)
    return r, p


# ---------------------------------------------------------------- GSEA
def compare(rankings: dict, lists: dict, args) -> pd.DataFrame:
    import gseapy as gp
    rows = []
    for run, rank in rankings.items():
        sets = {name: [g for g in genes if g in rank.index] for name, genes in lists.items()}
        sets = {k: v for k, v in sets.items() if len(v) >= 2}
        if not sets:
            log(f"  {run}: no list has >= 2 genes in the ranking")
            continue
        res = gp.prerank(rnk=rank, gene_sets=sets, min_size=2, max_size=2500,
                         permutation_num=args.n_perm, seed=6, outdir=None,
                         verbose=False).res2d
        for _, r in res.iterrows():
            rows.append({"run": run, "gene_list": r["Term"],
                         "n_genes_in_list": len(lists[r["Term"]]),
                         "n_in_ranking": len(sets[r["Term"]]),
                         "NES": float(r["NES"]), "ES": float(r["ES"]),
                         "NOM p-val": float(r["NOM p-val"]),
                         "permutation_num": args.n_perm,
                         "Lead_genes": r["Lead_genes"]})
    return pd.DataFrame(rows)


def es_figure(rankings, lists, comp, title, path):
    fig, axes = plt.subplots(2, len(rankings), figsize=(5.2 * len(rankings), 4.6),
                             gridspec_kw={"height_ratios": [4, 1]}, squeeze=False)
    for j, (run, rank) in enumerate(rankings.items()):
        ax, hx = axes[0, j], axes[1, j]
        for k, (name, genes) in enumerate(lists.items()):
            es, hits, nh = running_es(rank, genes)
            if es is None:
                continue
            c = comp[(comp["run"] == run) & (comp["gene_list"] == name)]
            if c.empty:
                lab = name
            else:
                pv, n_perm = c.iloc[0]["NOM p-val"], int(c.iloc[0]["permutation_num"])
                ptxt = f"p < {1 / n_perm:.3g}" if pv == 0 else f"p = {pv:.3g}"
                lab = f"{name} (n={nh}): NES {c.iloc[0]['NES']:.2f}, {ptxt}"
            ax.plot(es, color=LIST_COLORS[k % 2], lw=1.6, label=lab)
            hx.vlines(hits, k, k + 0.8, color=LIST_COLORS[k % 2], lw=0.6)
        ax.axhline(0, color="black", lw=0.6)
        ax.set_title(f"{run}: Neuronal IPC GES ranking", fontsize=10, fontweight="bold")
        ax.set_ylabel("Running ES")
        ax.set_xticks([])
        ax.legend(fontsize=7.5, frameon=False, loc="upper right")
        ax.spines[["top", "right"]].set_visible(False)
        hx.set_xlim(ax.get_xlim())
        hx.set_yticks([])
        hx.set_xlabel(f"Gene rank (of {len(rank):,})")
        hx.spines[["top", "right", "left"]].set_visible(False)
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- direct comparisons
def _es_many(scores: np.ndarray, hits: np.ndarray) -> np.ndarray:
    """GSEA ES (weight 1, signed peak) of each row of a boolean hit matrix."""
    w = np.abs(scores)
    hw = hits * w
    p_hit = hw / hw.sum(1, keepdims=True)
    p_miss = (~hits) / (scores.size - hits.sum(1, keepdims=True))
    run = np.cumsum(p_hit - p_miss, axis=1)
    i = np.abs(run).argmax(1)
    return run[np.arange(len(run)), i]


def es_difference_test(rank: pd.Series, ga: list, gb: list, n_perm: int, seed: int = 6,
                       chunk: int = 250) -> dict:
    """ES(A) - ES(B) on the ranking, against random splits of the pooled genes
    of A and B into sets of the same sizes (label permutation). Two-sided p."""
    ga = [g for g in ga if g in rank.index]
    gb = [g for g in gb if g in rank.index]
    pooled = np.array([rank.index.get_loc(g) for g in dict.fromkeys(ga + gb)])
    na, nb = len(ga), len(gb)
    if na < 2 or nb < 2 or na + nb > len(pooled):   # overlapping lists: no clean split
        return {"ES_A": np.nan, "ES_B": np.nan, "ES_diff": np.nan, "p_ES_diff": np.nan}
    scores = rank.to_numpy(float)
    n = scores.size

    def es_of(idx_sets):
        hits = np.zeros((len(idx_sets), n), dtype=bool)
        for k, ix in enumerate(idx_sets):
            hits[k, ix] = True
        return _es_many(scores, hits)

    es_a, es_b = es_of([pooled[:na], pooled[na:]])
    obs = es_a - es_b
    rng = np.random.default_rng(seed)
    null = []
    for start in range(0, n_perm, chunk):
        m = min(chunk, n_perm - start)
        perms = [rng.permutation(pooled) for _ in range(m)]
        null.append(es_of([p[:na] for p in perms]) - es_of([p[na:] for p in perms]))
    null = np.concatenate(null)
    p = (np.sum(np.abs(null) >= abs(obs)) + 1) / (n_perm + 1)
    return {"ES_A": es_a, "ES_B": es_b, "ES_diff": obs, "p_ES_diff": p}


def percentile(full: pd.Series) -> pd.Series:
    """GES percentile of each gene in the condition (100 = top score)."""
    r = full.rank(ascending=False, method="average")
    return 100 * (1 - (r - 1) / max(len(full) - 1, 1))


def direct_comparison(rankings, fulls, lists, args) -> pd.DataFrame:
    (na_, ga), (nb_, gb) = list(lists.items())
    rows = []
    for run in rankings:
        rank, full = rankings[run], fulls[run]
        pct = percentile(full)
        sa, sb = full.reindex(ga).dropna(), full.reindex(gb).dropna()
        rec = {"run": run, "list_A": na_, "list_B": nb_,
               "n_A_with_GES": len(sa), "n_B_with_GES": len(sb)}
        # 1. label permutation of the ES difference
        rec.update(es_difference_test(rank, ga, gb, args.n_perm_diff))
        # 2. ranks: GES scores of A vs B (Mann-Whitney), effect size rank-biserial
        if len(sa) and len(sb):
            u, p = stats.mannwhitneyu(sa, sb, alternative="two-sided")
            rec.update({"median_GES_A": sa.median(), "median_GES_B": sb.median(),
                        "median_pct_A": pct[sa.index].median(),
                        "median_pct_B": pct[sb.index].median(),
                        "rank_biserial": 2 * u / (len(sa) * len(sb)) - 1,
                        "p_mannwhitney": p})
        # 3. share of condition-specific genes (GES >= --specific-ges): Fisher
        ka, kb = int((sa >= args.specific_ges).sum()), int((sb >= args.specific_ges).sum())
        if len(sa) and len(sb):
            odds, p = stats.fisher_exact([[ka, len(sa) - ka], [kb, len(sb) - kb]])
            rec.update({"n_specific_A": ka, "n_specific_B": kb,
                        "frac_specific_A": ka / len(sa), "frac_specific_B": kb / len(sb),
                        "odds_ratio_specific": odds, "p_fisher_specific": p})
        rows.append(rec)
    return pd.DataFrame(rows)


def _p(p) -> str:
    return "NA" if pd.isna(p) else (f"{p:.2g}" if p >= 0.001 else f"{p:.1e}")


def direct_figure(fulls, lists, dc, args, path):
    names = list(lists)
    short = [n.rsplit("_", 2)[-2] if n.endswith("_coexpressed") else n for n in names]
    fig, axes = plt.subplots(1, len(fulls), figsize=(4.6 * len(fulls), 4.8), squeeze=False)
    rng = np.random.default_rng(0)
    for ax, run in zip(axes[0], fulls):
        pct = percentile(fulls[run])
        data = [pct.reindex(lists[n]).dropna() for n in names]
        ax.boxplot(data, positions=[0, 1], widths=0.5, showfliers=False,
                   medianprops={"color": "black"})
        for k, d in enumerate(data):
            ax.scatter(k + rng.uniform(-0.15, 0.15, len(d)), d, s=14, alpha=0.8,
                       color=LIST_COLORS[k], zorder=3)
        r = dc[dc["run"] == run]
        if not r.empty:
            r = r.iloc[0]
            ax.set_title(
                f"{run}\n"
                f"ES {r.get('ES_A', np.nan):.2f} vs {r.get('ES_B', np.nan):.2f}: "
                f"permutation p {_p(r.get('p_ES_diff'))}\n"
                f"GES ranks: Mann-Whitney p {_p(r.get('p_mannwhitney'))} "
                f"(rank-biserial {r.get('rank_biserial', np.nan):+.2f})\n"
                f"GES >= {args.specific_ges:g}: {r.get('frac_specific_A', np.nan):.0%} vs "
                f"{r.get('frac_specific_B', np.nan):.0%}, Fisher p {_p(r.get('p_fisher_specific'))}",
                fontsize=8.5, loc="left")
        ax.set_xticks([0, 1], [f"{s}\n(n={len(d)})" for s, d in zip(short, data)])
        ax.set_ylabel(f"{args.condition} GES percentile (100 = top)")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"Co-expressed lists compared directly (rank-biserial > 0: "
                 f"{short[0]} higher)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def scatter_figure(tab, a, b, args, path):
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    col = {a: LIST_COLORS[0], b: LIST_COLORS[1], "": "#bbbbbb"}
    for lst, d in tab.groupby("list"):
        ax.scatter(d[f"r_{a}"], d[f"r_{b}"], s=18, color=col.get(lst, "#bbbbbb"),
                   label=(f"{lst} ({len(d)})" if lst else f"neither ({len(d)})"), zorder=3)
    for _, r in tab[tab["list"] != ""].iterrows():
        ax.annotate(r["gene"], (r[f"r_{a}"], r[f"r_{b}"]), fontsize=6, xytext=(2, 2),
                    textcoords="offset points")
    for v in (args.min_r,):
        ax.axvline(v, color="#888", ls="--", lw=0.7)
        ax.axhline(v, color="#888", ls="--", lw=0.7)
    lim = [min(tab[f"r_{a}"].min(), tab[f"r_{b}"].min(), 0) - 0.02,
           max(tab[f"r_{a}"].max(), tab[f"r_{b}"].max(), args.min_r) + 0.02]
    ax.plot(lim, lim, color="#ccc", lw=0.7)
    ax.set_xlim(lim), ax.set_ylim(lim)
    ax.set_xlabel(f"Pearson r with {a}")
    ax.set_ylabel(f"Pearson r with {b}")
    ax.set_title(f"Leading genes: co-expression in cortex {args.cells} cells",
                 fontsize=10, fontweight="bold")
    ax.legend(fontsize=8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description="Leading IPC genes split by co-expression with two anchors.")
    p.add_argument("--runs", nargs="+", required=True, help="Enrichment run folders, each =Label.")
    p.add_argument("--h5ad", required=True, help="Cortex h5ad, raw counts in X.")
    p.add_argument("--label", required=True)
    p.add_argument("--anchors", nargs=2, default=["SOX2", "NEUROD6"])
    p.add_argument("--column", default="CellClass")
    p.add_argument("--condition", default="Neuronal IPC")
    p.add_argument("--cells", default="Neuronal IPC",
                   help="CellClass of the cells for the co-expression, or 'all'.")
    p.add_argument("--class-col", default="CellClass")
    p.add_argument("--chemistry", default="v3", help="'' for all cells.")
    p.add_argument("--chemistry-col", default="Chemistry")
    p.add_argument("--sym-col", default="Gene")
    p.add_argument("--min-r", type=float, default=0.1)
    p.add_argument("--min-pct", type=float, default=1.0,
                   help="Min %% of the cells a gene is detected in.")
    p.add_argument("--n-perm", type=int, default=1000)
    p.add_argument("--n-perm-diff", type=int, default=10000,
                   help="Label permutations for the ES difference between the two lists.")
    p.add_argument("--specific-ges", type=float, default=1.0,
                   help="GES at or above which a gene counts as specific to the condition.")
    p.add_argument("--chunk", type=int, default=20000)
    p.add_argument("--genes-dir", default="data/genes_for_analyses")
    p.add_argument("--output-dir", default="results/additional_analyses/ipc_leading_coexpression")
    args = p.parse_args()
    a, b = args.anchors
    out = Path(args.output_dir) / args.label
    out.mkdir(parents=True, exist_ok=True)

    # 1. leading genes
    runs = [split_label(r) for r in args.runs]
    source: dict[str, list[str]] = {}
    for run_dir, lab in runs:
        g = leading_genes(run_dir, args.column, args.condition)
        log(f"{lab}: {len(g)} leading genes in {args.column} / {args.condition}")
        for x in g:
            source.setdefault(x, []).append(lab)
    lead = list(source)
    log(f"Union: {len(lead)} leading genes")

    # 2. co-expression
    log(f"Expression: {args.h5ad}")
    X, n_cells = expression(args.h5ad, list(dict.fromkeys(lead + [a, b])), args)
    for anc in (a, b):
        if anc not in X.columns:
            raise ValueError(f"anchor {anc} not in the h5ad")
    pct = (X > 0).mean(0) * 100
    tab = pd.DataFrame({"gene": lead})
    tab["leading_in"] = ["; ".join(source[g]) for g in lead]
    tab["in_h5ad"] = tab["gene"].isin(X.columns)
    tab["pct_detected"] = tab["gene"].map(pct).round(2)
    for anc in (a, b):
        r, pv = correlate(X, anc)
        r, pv = pd.Series(r, index=X.columns), pd.Series(pv, index=X.columns)
        tested = [g for g in lead if g in X.columns and g != anc and pct[g] >= args.min_pct]
        q = pd.Series(np.nan, index=X.columns)
        if tested:
            q[tested] = multipletests(pv[tested].fillna(1), method="fdr_bh")[1]
        tab[f"r_{anc}"] = tab["gene"].map(r).round(4)
        tab[f"q_{anc}"] = tab["gene"].map(q)
        tab[f"coexpr_{anc}"] = (tab[f"r_{anc}"] >= args.min_r) & (tab[f"q_{anc}"] < 0.05)
        tab.loc[tab["gene"] == anc, f"coexpr_{anc}"] = True   # the anchor itself
    ca, cb = tab[f"coexpr_{a}"], tab[f"coexpr_{b}"]
    tab["list"] = ""
    tab.loc[ca & (~cb | (tab[f"r_{a}"] >= tab[f"r_{b}"])), "list"] = a
    tab.loc[cb & (~ca | (tab[f"r_{b}"] > tab[f"r_{a}"])), "list"] = b
    tab.loc[tab["gene"] == a, "list"] = a
    tab.loc[tab["gene"] == b, "list"] = b
    tab["coexpr_both"] = ca & cb
    tab = tab.sort_values(["list", f"r_{a}"], ascending=[True, False])
    tab.to_csv(out / "leading_genes_coexpression.csv", index=False)
    log(f"  {n_cells:,} cells; co-expressed with {a}: {int((tab['list'] == a).sum())}, "
        f"with {b}: {int((tab['list'] == b).sum())}, with both (assigned by higher r): "
        f"{int(tab['coexpr_both'].sum())}, neither: {int((tab['list'] == '').sum())}")
    scatter_figure(tab[tab["in_h5ad"]], a, b, args, out / "coexpression_scatter.png")

    # 3. gene lists
    gdir = Path(args.genes_dir)
    gdir.mkdir(parents=True, exist_ok=True)
    lists = {}
    for anc in (a, b):
        name = f"{args.label}_{anc}_coexpressed"
        d = tab[tab["list"] == anc][["gene", "leading_in", f"r_{a}", f"r_{b}"]]
        d.to_csv(gdir / f"{name}.csv", index=False)
        lists[name] = d["gene"].tolist()
        log(f"  {gdir / (name + '.csv')}: {len(d)} genes")

    # 4. GSEA comparison
    log("GSEA of the two lists on the Neuronal IPC rankings")
    both = {lab: ges_ranking(run_dir, args.column, args.condition) for run_dir, lab in runs}
    rankings = {lab: v[0] for lab, v in both.items()}
    fulls = {lab: v[1] for lab, v in both.items()}
    comp = compare(rankings, lists, args)
    comp.to_csv(out / "gsea_comparison.csv", index=False)
    if not comp.empty:
        log(comp[["run", "gene_list", "n_in_ranking", "NES", "NOM p-val"]].to_string(index=False))
    es_figure(rankings, lists, comp,
              f"Leading {args.condition} genes co-expressed with {a} vs {b}",
              out / "gsea_comparison.png")

    # 5. the two lists against each other (not each against random sets)
    log("Direct comparison: ES difference (label permutation), GES ranks, specific genes")
    dc = direct_comparison(rankings, fulls, lists, args)
    dc.to_csv(out / "list_comparison.csv", index=False)
    if not dc.empty:
        cols = [c for c in ["run", "ES_diff", "p_ES_diff", "median_pct_A", "median_pct_B",
                            "rank_biserial", "p_mannwhitney", "frac_specific_A",
                            "frac_specific_B", "p_fisher_specific"] if c in dc.columns]
        log(dc[cols].round(4).to_string(index=False))
    direct_figure(fulls, lists, dc, args, out / "list_comparison.png")
    log(f"Outputs: {out}")


if __name__ == "__main__":
    main()
