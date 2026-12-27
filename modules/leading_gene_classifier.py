"""
leading_gene_classifier.py

Learn what the GSEA leading genes of a gene list (or the whole list) look like,
then score other genes by how much they look like them.

1. train: the positives are either (--positives leading, the default) the
   leading genes (lead_genes) of one gene list (e.g. microcephaly_genes) in a set
   of column: conditions (e.g. CellCyclePhase: S, CellCyclePhase: G2M,
   CellClass: Neuronal IPC) of one or more batch summaries, merged into one
   list; or (--positives list, with --gene-list-file) every gene of the list,
   named as in the GES data; or (--positives list_minus_leading) the list's genes
   that are not leading genes, with the leading genes left out of the training
   altogether (as negatives they would teach "not proliferating"): they are not
   in the metrics or top candidates, and get the mean score of the fold models
   (none of which saw them). Every other gene in the GES files is a negative.
   The features and the no_defining set (below) are the same either way, so
   the two can be compared (3.).
   Each gene is described by its profile in every GES file of the runs' GES
   folders (data/ges_spec_<column>_<condition>.csv): ges_score,
   mean_expression_target, per_expressed_target and per_expressed_other.
   A gene missing from a file (filtered out there) gets the file's minimum
   ges_score and 0 expression.

   Two feature sets:
     all          every GES file
     no_defining  without the files of the given conditions. Leading genes are
                  by definition high in those, so "all" partly learns the
                  definition back; the difference between the two shows how much
                  of the pattern lies elsewhere in the gene's profile.
   and two models: logistic regression (L2, standardized features; its
   probabilities are on the scale of the real share of leading genes) and a
   random forest (class-balanced; read its scores as ranks, not probabilities).
   Each is assessed by stratified 5-fold cross-validation (ROC AUC, average
   precision vs. the share of positives, share of positives in the top 5%), then
   fitted on all genes. --repeats R repeats the cross-validation with other
   random splits: the metrics are then the mean and SD over the R repeats, and
   each gene's score is the mean of its R out-of-fold scores.

2. predict: genes (--genes, one list) and / or gene list files (--gene-file,
   each its own list). Genes are first named as in the GES data (gene_symbols.py:
   HGNC previous / alias symbols, e.g. AARS1 -> AARS, CPAP -> CENPJ). Per gene and
   model: its out-of-fold score and percentile among all genes (every gene of
   the GES data was in the training, so it is scored by the fold model that did
   not see it). Per list (2 or more genes found): its mean percentile (also for
   its known leading genes and the others apart) vs. random gene sets of the
   same size (permutation p-values; p_higher: more like the leading genes than
   random sets, p_lower: less), and the number in the top 5%; and the same vs.
   random sets matched on expression breadth and level (--match-bins: per list
   gene a random gene of its bin of a 10 x 10 grid of the mean % expressing and
   mean expression over the GES files; p_higher_matched / p_lower_matched): is
   the list more like the positives than genes as broadly and highly expressed?
   all_lists_summary.csv for all lists.

3. compare: two trained classifiers (e.g. leading genes vs the full list): their
   cross-validation, how alike their gene rankings are (Spearman r, shared top
   5%), their top candidates, and how each scores the gene lists both predicted.

Usage:
  python modules/leading_gene_classifier.py train \\
    --batch-summaries "results/enrichment_results/batch_summary_X.csv::Cortex" \\
                      "results/enrichment_results/batch_summary_X.csv::Cell Phase" \\
    --gene-list microcephaly_genes \\
    --conditions "CellCyclePhase: S" "CellCyclePhase: G2M" "CellClass: Neuronal IPC" \\
    --output-dir results/additional_analyses/leading_gene_classifier/microcephaly_genes

  python modules/leading_gene_classifier.py predict \\
    --model-dir results/additional_analyses/leading_gene_classifier/microcephaly_genes \\
    --genes ASPM WDR62 [--gene-file genes.csv] [--name my_list]

  python modules/leading_gene_classifier.py compare \
    --model-dirs <dir A> <dir B> --names leading full_list --output-dir <dir>

--batch-summaries: path[::scope], as in gsea_heatmap_followup.py: ::Cortex keeps
the runs named "<gene list> Cortex" (or "... Cortex v2") of a folder script's
summary. --ges-folders adds or replaces (--only-given-ges-folders) the GES
folders; by default they are the ones of the training rows' runs
(ges_config_path = <GES folder>/metadata/<config>.yaml).

Outputs (train, --output-dir):
  positives.csv            the positive genes (and the conditions they lead in)
  leading_genes.csv        the leading genes and the conditions they lead in
  training_rows.csv        the batch summary rows used (NES, FDR, number of lead genes)
  features.csv.gz          the gene x feature matrix
  cv_metrics.csv           per feature set and model (mean, _sd over --repeats)
  cv_metrics_per_repeat.csv  the same per repeat
  cv_scores.csv.gz         out-of-fold score and percentile of every gene
  top_candidates.csv       the --top-candidates (200) non-positive genes most like
                           the positives (mean percentile of the 4 models)
  top_features_<set>.csv   logistic regression coefficients / forest importances
  cv_curves.png            ROC and precision-recall curves
  model.joblib             everything predict needs
Outputs (predict, --model-dir/predictions/): <name>_genes.csv, <name>_summary.csv,
all_lists_summary.csv
Outputs (compare, --output-dir): compare_cv_metrics.csv, compare_gene_rankings.csv,
compare_gene_scores.csv.gz, compare_lists.csv
"""

try:
    from modules import svg_export  # noqa: F401  (every .png is also saved as .svg)
except ImportError:
    import svg_export  # noqa: F401

import argparse
import re
import sys
from pathlib import Path

import joblib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gsea_heatmap import stem                          # noqa: E402
from gsea_heatmap_followup import load_scoped          # noqa: E402
from gene_symbols import summary as symbol_summary, translate  # noqa: E402

FEATURES = ["ges_score", "mean_expression_target", "per_expressed_target", "per_expressed_other"]
FILL_ZERO = ["mean_expression_target", "per_expressed_target", "per_expressed_other"]
TOP = 0.05                      # "top 5%" in the metrics and predictions
SEP = " | "                     # feature name: "<column>: <condition> | <feature>"


# --------------------------------------------------------------------------- input

def parse_condition(s: str) -> tuple[str, str]:
    if ":" not in s:
        raise SystemExit(f"--conditions: expected 'Column: Condition', got {s!r}")
    t, c = s.split(":", 1)
    return t.strip(), c.strip()


def split_genes(text) -> list[str]:
    if pd.isna(text):
        return []
    return [g for g in re.split(r"[;,\s]+", str(text)) if g]


def resolve(path: str, repo: Path) -> Path:
    """A path as written on the cluster or relative to the repo: the part from
    'results/' on is tried under the repo when the path itself does not exist."""
    p = Path(path)
    if p.exists():
        return p
    if not p.is_absolute() and (repo / p).exists():
        return repo / p
    m = re.search(r"(?:^|/)(results/.*)$", str(path))
    if m and (repo / m.group(1)).exists():
        return repo / m.group(1)
    return p


def ges_file_key(f: Path, folder_columns: set[str]) -> tuple[str, str]:
    """ges_spec_<column>_<condition>.csv -> (column, condition); the column is
    the longest known column name that fits (columns may contain '_')."""
    name = f.stem[len("ges_spec_"):]
    for col in sorted(folder_columns, key=len, reverse=True):
        if name.startswith(col + "_"):
            return col, name[len(col) + 1:]
    col, _, cond = name.partition("_")
    return col, cond


def build_features(folders: list[Path], known_columns: set[str]):
    """gene x feature matrix from every ges_spec_*.csv of the folders; and
    feature -> (column, condition)."""
    blocks, origin = [], {}
    for folder in folders:
        # the GES run's own column names (they may contain "_", e.g. Proliferation_CellCycle)
        cols = set(known_columns)
        for y in list((folder / "metadata").glob("*.y*ml")):
            try:
                cols |= set((yaml.safe_load(open(y)) or {}).get("column_conditions") or {})
            except yaml.YAMLError:
                pass
        files = sorted((folder / "data").glob("ges_spec_*.csv"))
        if not files:
            print(f"  [warning] no ges_spec_*.csv in {folder / 'data'}")
        for f in files:
            col, cond = ges_file_key(f, cols)
            if f.stat().st_size == 0:
                print(f"  [warning] {f}: empty, skipped")
                continue
            d = pd.read_csv(f).drop_duplicates("gene").set_index("gene")
            miss = [x for x in FEATURES if x not in d.columns]
            if miss:
                print(f"  [warning] {f.name}: no {miss}, skipped")
                continue
            d = d[FEATURES].astype(float)
            name = f"{col}: {cond}"
            if any(o == (col, cond) for o in origin.values()):
                name = f"{name} ({folder.name})"          # the same condition in two folders
            d.columns = [f"{name}{SEP}{x}" for x in FEATURES]
            for c in d.columns:
                origin[c] = (col, cond)
            blocks.append(d)
        print(f"  {folder}: {len(files)} GES files")
    X = pd.concat(blocks, axis=1)
    for c in X.columns:                                  # genes filtered out of a file
        X[c] = X[c].fillna(0.0 if c.split(SEP)[1] in FILL_ZERO else X[c].min())
    return X, origin


# --------------------------------------------------------------------------- models

def make_models(seed: int) -> dict:
    return {
        "logistic": make_pipeline(StandardScaler(),
                                  LogisticRegression(C=0.1, max_iter=5000)),
        "forest": RandomForestClassifier(n_estimators=500, min_samples_leaf=3,
                                         class_weight="balanced_subsample",
                                         n_jobs=-1, random_state=seed),
    }


def percentile(scores: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """Share of the reference genes scoring below (ties half), in %."""
    ref = np.sort(ref)
    lo = np.searchsorted(ref, scores, side="left")
    hi = np.searchsorted(ref, scores, side="right")
    return 100.0 * (lo + hi) / 2 / len(ref)


def cv_metrics(y, oof) -> dict:
    """ROC AUC, average precision and the positives in the top 5% of one set of
    out-of-fold scores."""
    top = oof >= np.quantile(oof, 1 - TOP)
    return {"roc_auc": roc_auc_score(y, oof),
            "average_precision": average_precision_score(y, oof),
            "baseline_precision": float(np.mean(y)),
            f"positives_in_top_{int(TOP * 100)}pct": int(np.asarray(y)[top].sum()),
            f"share_of_positives_in_top_{int(TOP * 100)}pct": np.asarray(y)[top].sum() / np.sum(y)}


def importance(model, cols) -> pd.Series:
    if hasattr(model, "feature_importances_"):
        return pd.Series(model.feature_importances_, index=cols)
    return pd.Series(model[-1].coef_[0], index=cols)


def train(args):
    repo = Path(__file__).resolve().parent.parent
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    conds = [parse_condition(c) for c in args.conditions]

    # 1. leading genes
    df = load_scoped([f"{s}=s{i}" for i, s in enumerate(args.batch_summaries)])
    rows = df[(df["_list"] == stem(args.gene_list))
              & df[["column_condition_title", "column_condition_value"]]
              .apply(tuple, axis=1).isin(conds)].copy()
    found = set(zip(rows["column_condition_title"], rows["column_condition_value"]))
    missing = [f"{t}: {c}" for t, c in conds if (t, c) not in found]
    if missing:
        raise SystemExit(f"{args.gene_list}: no rows for {missing} in the batch summaries")
    rows["_genes"] = rows["lead_genes"].map(split_genes)
    keep = [c for c in ["run_name", "column_condition_title", "column_condition_value", "NES",
                        "FDR_qval_BH", "num_of_lead_genes", "ges_config_path"] if c in rows]
    rows[keep].to_csv(out / "training_rows.csv", index=False)
    print(f"\n{args.gene_list}: {len(rows)} batch summary rows")
    for _, r in rows.iterrows():
        print(f"  {r['run_name']} / {r['column_condition_title']}: {r['column_condition_value']}: "
              f"NES {r['NES']:.2f}, FDR {r['FDR_qval_BH']:.3g}, {len(r['_genes'])} lead genes")
    lead = {}
    for _, r in rows.iterrows():
        for g in r["_genes"]:
            lead.setdefault(g, []).append(f"{r['column_condition_title']}: {r['column_condition_value']}")

    # 2. features
    folders = [] if args.only_given_ges_folders else [
        resolve(p, repo).parent.parent for p in rows.get("ges_config_path", pd.Series()).dropna().unique()]
    folders += [resolve(p, repo) for p in args.ges_folders]
    folders = list(dict.fromkeys(f for f in folders))
    bad = [str(f) for f in folders if not (f / "data").is_dir()]
    if bad or not folders:
        raise SystemExit(f"GES folders not found: {bad or '(none)'}; give them with --ges-folders")
    print("\nFeatures:")
    known_columns = set(df["column_condition_title"])
    X, origin = build_features(folders, known_columns)
    absent = sorted(set(lead) - set(X.index))
    pd.DataFrame({"gene": list(lead), "conditions": ["; ".join(v) for v in lead.values()],
                  "in_ges_data": [g in X.index for g in lead]}) \
        .sort_values("gene").to_csv(out / "leading_genes.csv", index=False)
    print(f"  {X.shape[0]:,} genes x {X.shape[1]} features; {len(set(lead) & set(X.index))} "
          f"leading genes" + (f"; not in the GES data: {absent}" if absent else ""))
    excluded = set()           # genes in no class: not trained on, scored by every fold model
    if args.positives in ("list", "list_minus_leading"):
        # every gene of the list, named as in the GES data
        if not args.gene_list_file:
            raise SystemExit(f"--positives {args.positives} needs --gene-list-file")
        d = pd.read_csv(args.gene_list_file)
        col = "gene" if "gene" in d.columns else d.columns[0]
        names, tr = translate(d[col].dropna().astype(str).tolist(), X.index)
        pos = set(names)
        tr.assign(leading_in=tr["symbol_used"].map(lambda g: "; ".join(lead.get(g, [])))) \
            .to_csv(out / "positives.csv", index=False)
        print(f"  {args.gene_list} genes in the GES data: {len(pos)} of {len(tr)} "
              f"({symbol_summary(tr)}); {len(pos & set(lead))} of them leading genes")
        if args.positives == "list_minus_leading":
            # the leading genes are neither positives nor negatives: as negatives they
            # would teach the model "not proliferating" instead of what the rest share
            excluded = set(lead) & set(X.index)
            pos -= excluded
            print(f"  positives: the {len(pos)} non-leading {args.gene_list} genes; the "
                  f"{len(excluded)} leading genes left out of the training (scored only)")
    else:
        pos = set(lead) & set(X.index)
        pd.DataFrame({"gene": sorted(pos)}).assign(
            leading_in=lambda d: d["gene"].map(lambda g: "; ".join(lead[g]))) \
            .to_csv(out / "positives.csv", index=False)
        print(f"  positives: the {len(pos)} leading genes")
    y = pd.Series(X.index.isin(list(pos)), index=X.index).astype(int)
    inc = ~X.index.isin(list(excluded))                 # the genes trained and assessed on
    print(f"  {int(y.sum())} positives ({100 * y[inc].mean():.2f}% of the {int(inc.sum()):,} "
          f"genes trained on)")
    if y.sum() < args.folds:
        raise SystemExit(f"only {int(y.sum())} positives: too few for {args.folds}-fold CV")
    X.to_csv(out / "features.csv.gz")

    sets = {"all": list(X.columns),
            "no_defining": [c for c in X.columns if origin[c] not in set(conds)]}
    print(f"  no_defining: {len(sets['all']) - len(sets['no_defining'])} features of "
          f"{', '.join(f'{t}: {c}' for t, c in conds)} left out")

    # 3. cross-validation (--repeats times, other random splits each), then the final models
    metrics, per_repeat, scores, final = [], [], pd.DataFrame(index=X.index), {}
    scores["positive"] = y
    scores["leading_gene"] = X.index.isin(list(lead)).astype(int)
    scores["excluded"] = (~inc).astype(int)
    Xi, yi = X[inc], y[inc]
    Xe = X[~inc]
    fig, axes = plt.subplots(1, 2, figsize=(11, 5))
    for fs, cols in sets.items():
        imp = {}
        for name in make_models(args.seed):
            oofs, reps = [], []
            for r in range(args.repeats):
                cv = StratifiedKFold(n_splits=args.folds, shuffle=True, random_state=args.seed + r)
                oi, oe = np.zeros(len(Xi)), np.zeros(len(Xe))
                for tr, te in cv.split(Xi, yi):
                    m = make_models(args.seed + r)[name].fit(Xi.iloc[tr][cols], yi.iloc[tr])
                    oi[te] = m.predict_proba(Xi.iloc[te][cols])[:, 1]
                    if len(Xe):                         # left-out genes: no fold model saw them
                        oe += m.predict_proba(Xe[cols])[:, 1] / args.folds
                o = np.zeros(len(X))
                o[inc], o[~inc] = oi, oe
                oofs.append(o)
                reps.append({"feature_set": fs, "model": name, "repeat": r + 1} | cv_metrics(yi, oi))
            per_repeat += reps
            # each gene's score: the mean of its out-of-fold scores (never from a model that saw it)
            oof = np.mean(oofs, axis=0)
            key = f"{fs}_{name}"
            rp = pd.DataFrame(reps)
            row = {"feature_set": fs, "model": name, "n_features": len(cols),
                   "n_genes": int(inc.sum()), "n_positives": int(y.sum()), "repeats": args.repeats}
            for k in cv_metrics(yi, oofs[0][inc]):      # mean (and SD) over the repeats
                row[k] = rp[k].mean()
                if args.repeats > 1 and k != "baseline_precision":
                    row[f"{k}_sd"] = rp[k].std()
            metrics.append(row)
            scores[f"{key}_score"] = oof
            scores[f"{key}_percentile"] = percentile(oof, oof)
            fpr, tpr, _ = roc_curve(yi, oof[inc])
            prec, rec, _ = precision_recall_curve(yi, oof[inc])
            lab = f"{fs} / {name} (AUC {row['roc_auc']:.2f}, AP {row['average_precision']:.2f})"
            axes[0].plot(fpr, tpr, label=lab)
            axes[1].plot(rec, prec, label=lab)
            m = make_models(args.seed)[name].fit(Xi[cols], yi)
            final[key] = {"model": m, "columns": cols}
            imp[name] = importance(m, cols)
        t = pd.DataFrame(imp)
        t["feature"] = t.index
        t = t.reindex(t["logistic"].abs().sort_values(ascending=False).index)
        t[["feature", "logistic", "forest"]].rename(
            columns={"logistic": "logistic_coefficient", "forest": "forest_importance"}) \
            .to_csv(out / f"top_features_{fs}.csv", index=False)
        print(f"\nTop features, {fs} (logistic coefficient, standardized):")
        for f, v in t["logistic"].head(10).items():
            print(f"  {v:+.3f}  {f}")
    axes[0].plot([0, 1], [0, 1], "k:", lw=0.8)
    axes[0].set(xlabel="False positive rate", ylabel="True positive rate", title="ROC (out-of-fold)")
    axes[1].axhline(yi.mean(), color="k", ls=":", lw=0.8, label=f"baseline {yi.mean():.3f}")
    axes[1].set(xlabel="Recall", ylabel="Precision", title="Precision-recall (out-of-fold)")
    for a in axes:
        a.legend(fontsize=7, loc="lower right" if a is axes[0] else "upper right")
    what = {"list": f"all {args.gene_list} genes",
            "list_minus_leading": f"the non-leading {args.gene_list} genes (leading genes left out)",
            }.get(args.positives,
                  f"{args.gene_list} leading genes in {', '.join(f'{t}: {c}' for t, c in conds)}")
    fig.suptitle(f"Positives: {what}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "cv_curves.png", dpi=200)
    plt.close(fig)

    met = pd.DataFrame(metrics)
    met.to_csv(out / "cv_metrics.csv", index=False)
    pd.DataFrame(per_repeat).to_csv(out / "cv_metrics_per_repeat.csv", index=False)
    scores.index.name = "gene"
    scores.to_csv(out / "cv_scores.csv.gz")
    # the genes most like the positives that are not positives (out-of-fold)
    pcols = [c for c in scores.columns if c.endswith("_percentile")]
    cand = scores[(scores["positive"] == 0) & (scores["excluded"] == 0)][pcols] \
        .assign(mean_percentile=lambda d: d.mean(axis=1))
    cand = cand.sort_values("mean_percentile", ascending=False).head(args.top_candidates)
    cand.round(2).to_csv(out / "top_candidates.csv")
    print(f"\nTop non-positive genes (mean percentile of the 4 models; all {len(cand)} in "
          f"top_candidates.csv):\n  " + ", ".join(cand.index[:40]))
    print(f"\nCross-validation ({args.folds}-fold" + (f", {args.repeats} repeats: mean, SD" if
          args.repeats > 1 else "") + "):")
    print(met.drop(columns=["n_genes", "n_positives", "repeats"]).to_string(index=False, float_format="%.3f"))
    joblib.dump({"gene_list": args.gene_list, "conditions": conds, "features": X,
                 "positives_mode": args.positives, "positives": sorted(pos),
                 "leading": sorted(lead), "models": final, "cv_scores": scores},
                out / "model.joblib")
    print(f"\nSaved to {out}")


# --------------------------------------------------------------------------- predict

def expression_bins(X: pd.DataFrame, n_bins: int) -> pd.Series:
    """Each gene's bin on a n_bins x n_bins grid of expression breadth (mean
    per_expressed_target over the GES files) and level (mean
    mean_expression_target), each cut at its quantiles: the matched random
    sets draw from a list gene's bin."""
    breadth = X[[c for c in X.columns if c.endswith(f"{SEP}per_expressed_target")]].mean(axis=1)
    level = X[[c for c in X.columns if c.endswith(f"{SEP}mean_expression_target")]].mean(axis=1)
    qb = pd.qcut(breadth.rank(method="first"), n_bins, labels=False)
    ql = pd.qcut(level.rank(method="first"), n_bins, labels=False)
    return (qb * n_bins + ql).astype(int)


def score_list(b, genes, name, od, args):
    """Score one gene list; returns its summary rows (one per model) or []."""
    X, cv_scores = b["features"], b["cv_scores"]
    positives = set(b.get("positives", b["leading"]))       # models trained before: the leading genes
    # under the GES data's names (HGNC approved / previous / alias symbols)
    _, tr = translate(genes, X.index)
    hit = {g: (u or None) for g, u in zip(tr["gene"], tr["symbol_used"])}
    genes = list(tr["gene"])
    found = [g for g in genes if hit[g]]
    print(f"\n=== {name}: {len(found)} of {len(genes)} genes in the GES data ({symbol_summary(tr)})")

    # Every gene of the GES data was in the training (a non-leading gene as a
    # negative), so each gets its out-of-fold score: from a model that did not see it.
    rows = []
    for g in genes:
        r = {"gene": g, "symbol_in_data": hit[g] or "", "in_ges_data": bool(hit[g]),
             "known_positive": hit[g] in positives, "known_leading_gene": hit[g] in b["leading"]}
        if hit[g]:
            for key in b["models"]:
                r[f"{key}_score"] = cv_scores.at[hit[g], f"{key}_score"]
                r[f"{key}_percentile"] = cv_scores.at[hit[g], f"{key}_percentile"]
        rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv(od / f"{name}_genes.csv", index=False)
    show = ["gene", "symbol_in_data", "known_positive"] + [
        c for c in res.columns if c.endswith("_percentile")]
    if len(found) <= 50:
        print("Percentile among all genes (100 = most like the positives):")
        print(res[res["in_ges_data"]][show].to_string(index=False, float_format="%.1f"))
    if len(found) < 2:
        return []

    rng = np.random.default_rng(args.seed)
    n, summary = len(found), []
    inr = res[res["in_ges_data"]]
    known = inr["known_positive"]
    # matched control: per list gene, a random gene of the same expression
    # breadth x level bin (are the list's scores more than its genes being,
    # e.g., broadly and highly expressed?)
    if args.match_bins:
        if "_bins" not in b:                       # once per classifier
            b["_bins"] = expression_bins(X, args.match_bins)
        bins = b["_bins"]
        pos_of = {g: i for i, g in enumerate(cv_scores.index)}
        pools = {k: np.array([pos_of[g] for g in v]) for k, v in
                 bins.groupby(bins).groups.items()}
        list_bins = bins.loc[[hit[g] for g in found]].value_counts()
    for key in b["models"]:
        pct = cv_scores[f"{key}_percentile"].to_numpy()
        obs = inr[f"{key}_percentile"].mean()
        null = np.array([pct[rng.choice(len(pct), n, replace=False)].mean()
                         for _ in range(args.permutations)])
        matched = {}
        if args.match_bins:
            tot = np.zeros(args.permutations)
            for k, m in list_bins.items():
                pool = pools[k]
                tot += pct[pool[rng.integers(0, len(pool), size=(args.permutations, m))]].sum(axis=1)
            mnull = tot / n
            matched = {"matched_random_mean_percentile": mnull.mean(),
                       "p_higher_matched": (1 + (mnull >= obs).sum()) / (1 + args.permutations),
                       "p_lower_matched": (1 + (mnull <= obs).sum()) / (1 + args.permutations)}
        summary.append({"gene_list": name, "model": key, "n_genes": n,
                        "n_known_positive": int(known.sum()),
                        "mean_percentile": obs,
                        "mean_percentile_known_positive": inr.loc[known, f"{key}_percentile"].mean(),
                        "mean_percentile_other": inr.loc[~known, f"{key}_percentile"].mean(),
                        "random_mean_percentile": null.mean(),
                        # higher: more like the positives than random sets; lower: less
                        "p_higher": (1 + (null >= obs).sum()) / (1 + args.permutations),
                        "p_lower": (1 + (null <= obs).sum()) / (1 + args.permutations),
                        f"n_in_top_{int(TOP * 100)}pct":
                            int((inr[f"{key}_percentile"] >= 100 * (1 - TOP)).sum()),
                        f"expected_in_top_{int(TOP * 100)}pct": n * TOP} | matched)
    s = pd.DataFrame(summary)
    s.to_csv(od / f"{name}_summary.csv", index=False)
    print(f"vs. {args.permutations:,} random gene sets of {n}"
          + (f" (and sets matched on expression breadth x level, {args.match_bins}x"
             f"{args.match_bins} bins)" if args.match_bins else "") + ":")
    print(s.drop(columns="gene_list").to_string(index=False, float_format="%.3g"))
    return summary


def predict(args):
    md = Path(args.model_dir)
    b = joblib.load(md / "model.joblib")
    od = md / "predictions"
    od.mkdir(exist_ok=True)
    pd.set_option("display.width", 250)
    lists = []                                    # (name, genes): --genes as one list, each file as one
    if args.genes:
        g = list(dict.fromkeys(args.genes))
        lists.append((args.name or (g[0] if len(g) == 1 else "genes"), g))
    for f in args.gene_file or []:
        d = pd.read_csv(f)
        col = "gene" if "gene" in d.columns else d.columns[0]
        g = list(dict.fromkeys(d[col].dropna().astype(str).str.strip()))
        lists.append((Path(f).stem, [x for x in g if x and x not in ("nan", "None")]))
    if not lists:
        raise SystemExit("give --genes and/or --gene-file")
    print(f"{b['gene_list']} classifier, positives: {b.get('positives_mode', 'leading')} "
          f"({len(b.get('positives', b['leading']))} genes) ({md})")
    summary = []
    for name, genes in lists:
        summary += score_list(b, genes, name, od, args)
    if len(summary) > 1:
        s = pd.DataFrame(summary)
        s.to_csv(od / "all_lists_summary.csv", index=False)
        print("\n=== All lists vs. random gene sets of the same size (random: 50)")
        for v, t in [("mean_percentile", "Mean percentile"),
                     ("p_higher", "p, higher than random (like the positives)"),
                     ("p_lower", "p, lower than random (unlike them)"),
                     ("matched_random_mean_percentile",
                      "Mean percentile of random sets matched on expression breadth x level"),
                     ("p_higher_matched", "p, higher than the matched random sets"),
                     ("p_lower_matched", "p, lower than the matched random sets")]:
            if v not in s.columns:
                continue
            print(f"\n{t}:")
            print(s.pivot(index="gene_list", columns="model", values=v)
                  .to_string(float_format="%.1f" if v == "mean_percentile" else "%.3g"))
    print(f"\nSaved to {od}")


# --------------------------------------------------------------------------- compare

def compare(args):
    """Two trained classifiers (e.g. leading genes vs the full list) side by side."""
    dirs, names = [Path(d) for d in args.model_dirs], args.names or [Path(d).name for d in args.model_dirs]
    if len(dirs) != 2 or len(names) != 2:
        raise SystemExit("--model-dirs: exactly two; --names: one per model dir")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    A, B = names
    pd.set_option("display.width", 250)

    # 1. cross-validation
    met = pd.concat([pd.read_csv(d / "cv_metrics.csv").assign(classifier=n)
                     for d, n in zip(dirs, names)], ignore_index=True)
    met.to_csv(out / "compare_cv_metrics.csv", index=False)
    cols = ["classifier", "feature_set", "model", "n_positives", "repeats", "roc_auc", "roc_auc_sd",
            "average_precision", "average_precision_sd", "baseline_precision"]
    print("=== Cross-validation (each on its own positives)")
    print(met[[c for c in cols if c in met]].to_string(index=False, float_format="%.3f"))

    # 2. how similar the gene rankings are
    sc = {n: pd.read_csv(d / "cv_scores.csv.gz", index_col=0) for d, n in zip(dirs, names)}
    keys = [c[:-len("_percentile")] for c in sc[A].columns if c.endswith("_percentile")]
    genes = sc[A].index.intersection(sc[B].index)
    rows = []
    for k in keys:
        a, b = sc[A].loc[genes, f"{k}_percentile"], sc[B].loc[genes, f"{k}_percentile"]
        ta, tb = set(a[a >= 100 * (1 - TOP)].index), set(b[b >= 100 * (1 - TOP)].index)
        rows.append({"model": k, "spearman_r": a.corr(b, method="spearman"),
                     f"top_{int(TOP * 100)}pct_{A}": len(ta), f"top_{int(TOP * 100)}pct_{B}": len(tb),
                     "top_shared": len(ta & tb), "top_jaccard": len(ta & tb) / len(ta | tb)})
    sim = pd.DataFrame(rows)
    sim.to_csv(out / "compare_gene_rankings.csv", index=False)
    print(f"\n=== Gene rankings, {A} vs {B} (all {len(genes):,} genes, out-of-fold percentiles)")
    print(sim.to_string(index=False, float_format="%.3f"))
    g = pd.DataFrame({f"{A}_{k}": sc[A].loc[genes, f"{k}_percentile"] for k in keys}
                     | {f"{B}_{k}": sc[B].loc[genes, f"{k}_percentile"] for k in keys})
    g.insert(0, f"positive_{B}", sc[B].loc[genes, "positive"])
    g.insert(0, f"positive_{A}", sc[A].loc[genes, "positive"])
    g.round(2).to_csv(out / "compare_gene_scores.csv.gz")

    # 3. the top candidates (non-positives) of each, and which only one ranks high
    cand = {n: pd.read_csv(d / "top_candidates.csv", index_col=0) for d, n in zip(dirs, names)}
    ca, cb = list(cand[A].index), list(cand[B].index)
    print(f"\n=== Top candidates: {len(set(ca) & set(cb))} of {len(ca)} / {len(cb)} shared")
    print(f"  only {A} (first 30): {', '.join([x for x in ca if x not in set(cb)][:30])}")
    print(f"  only {B} (first 30): {', '.join([x for x in cb if x not in set(ca)][:30])}")

    # 4. the gene lists both scored
    ls = {}
    for d, n in zip(dirs, names):
        f = d / "predictions" / "all_lists_summary.csv"
        if f.exists():
            ls[n] = pd.read_csv(f)
    if len(ls) == 2:
        keep = ["gene_list", "model", "n_genes", "n_known_positive", "mean_percentile",
                "mean_percentile_other", "p_higher", "p_lower", f"n_in_top_{int(TOP * 100)}pct",
                "matched_random_mean_percentile", "p_higher_matched", "p_lower_matched"]
        m = ls[A][[c for c in keep if c in ls[A]]].merge(
            ls[B][[c for c in keep if c in ls[B]]], on=["gene_list", "model"], suffixes=(f"_{A}", f"_{B}"))
        m.to_csv(out / "compare_lists.csv", index=False)
        for v, t, fmt in [("mean_percentile", "Mean percentile (random: 50)", "%.1f"),
                          ("p_higher", "p, higher than random", "%.3g"),
                          ("p_lower", "p, lower than random", "%.3g"),
                          ("matched_random_mean_percentile",
                           "Mean percentile of the expression-matched random sets", "%.1f"),
                          ("p_higher_matched", "p, higher than the matched random sets", "%.3g"),
                          ("p_lower_matched", "p, lower than the matched random sets", "%.3g")]:
            if f"{v}_{A}" not in m.columns or f"{v}_{B}" not in m.columns:
                continue
            print(f"\n=== Gene lists: {t}")
            w = m.set_index(["gene_list", "model"])[[f"{v}_{A}", f"{v}_{B}"]]
            w.columns = [A, B]
            print(w.to_string(float_format=fmt))
    else:
        print("\n(no predictions/all_lists_summary.csv in both: run predict with each first)")
    print(f"\nSaved to {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("train", help="learn the pattern of the leading genes")
    t.add_argument("--batch-summaries", nargs="+", required=True, help="path[::scope]")
    t.add_argument("--gene-list", required=True, help="gene list file name, e.g. microcephaly_genes")
    t.add_argument("--conditions", nargs="+", required=True, help="'Column: Condition'")
    t.add_argument("--positives", choices=["leading", "list", "list_minus_leading"],
                   default="leading",
                   help="leading: the leading genes in --conditions; list: every gene of the "
                        "list (--gene-list-file); list_minus_leading: the list's non-leading "
                        "genes, the leading genes left out of the training. Same features.")
    t.add_argument("--gene-list-file", default=None,
                   help="the gene list CSV ('gene' column, else the first), for --positives list")
    t.add_argument("--ges-folders", nargs="+", default=[],
                   help="more GES run folders for the features")
    t.add_argument("--only-given-ges-folders", action="store_true",
                   help="features from --ges-folders only, not the runs' own")
    t.add_argument("--folds", type=int, default=5)
    t.add_argument("--repeats", type=int, default=1,
                   help="repeated cross-validation: metrics as mean / SD over the repeats, each "
                        "gene's score the mean of its out-of-fold scores")
    t.add_argument("--seed", type=int, default=6)
    t.add_argument("--output-dir", required=True)
    t.add_argument("--top-candidates", type=int, default=200,
                   help="non-leading genes in top_candidates.csv")
    p = sub.add_parser("predict", help="score genes with a trained classifier")
    p.add_argument("--model-dir", required=True)
    p.add_argument("--genes", nargs="+")
    p.add_argument("--gene-file", nargs="+",
                   help="CSV(s) with a 'gene' column (else the first); each scored as its own list")
    p.add_argument("--name", default=None, help="output file prefix for --genes")
    p.add_argument("--permutations", type=int, default=10000)
    p.add_argument("--match-bins", type=int, default=10,
                   help="matched control: random sets drawn per list gene from its bin of a "
                        "N x N grid of expression breadth and level; 0 = off")
    p.add_argument("--seed", type=int, default=6)
    c = sub.add_parser("compare", help="two trained classifiers side by side")
    c.add_argument("--model-dirs", nargs=2, required=True)
    c.add_argument("--names", nargs=2, default=None, help="short names, e.g. leading full_list")
    c.add_argument("--output-dir", required=True)
    args = ap.parse_args()
    {"train": train, "predict": predict, "compare": compare}[args.cmd](args)


if __name__ == "__main__":
    main()
