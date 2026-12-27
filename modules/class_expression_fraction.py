"""
class_expression_fraction.py

Neuron vs Neuroblast (or any two cell classes): is a gene list's leading genes'
higher % of expressing cells in one class a property of the genes, or of that
class's cells detecting more genes overall? The analyses of
region_expression_fraction.py (there: two regions of one class), between two
classes, drawn as neuron_neuroblast_expression_scatter.py:

  1. depth: genes detected and UMIs per cell, per class.
  2. every gene: % of cells expressing it (UMI > 0) in each class, raw and after
     downsampling every cell to the same UMI depth (binomial thinning to
     --downsample-to UMIs, default the 10% quantile; cells with fewer UMIs are
     left out of this part). The depth-matched difference is the one to read.
     Two-proportion z-test, BH FDR (cells are not independent: a guide only).
     Scatter, raw and depth-matched: every gene in grey, the leading genes
     coloured by where they lead (<Y> only / <X> only / both), y = x, the
     least-squares fit of the leading genes with its 95% band, Pearson r, the
     --n-label leading genes furthest from the fit labelled; the legend gives
     per group n and the median <Y> - <X> difference.
  3. the leading genes (all, and each group): is their mean <Y> - <X>
     depth-matched difference larger than that of random gene sets with the
     same detection levels (genes binned by overall % expressing; --n-random)?
     The same for the median expression: log1p CP10k over the cells that
     express the gene (raw, and in the depth-matched cells).
  4. the --n-top genes most different each way (depth-matched), leading genes
     highlighted in their group's colour.

Leading genes: the lead_genes of the gene list's --column rows <Y> and <X>
(default CellClass: Neuron / Neuroblast) in a batch summary, of one scope
(path::Cortex keeps the runs named "<list> Cortex", as the folder scripts
name them; the summaries of the folder scripts hold every scope).

Outputs (results/additional_analyses/class_expression_fraction/<label>/):
  leading_genes.csv                   gene, group, and the conditions it leads in
  cell_depth_by_class.csv / .png
  gene_fraction_by_class.csv          every gene: pct_<Y>, pct_<X>, diff, depth-matched
                                      pct_*_ds, diff_ds, fdr_ds, median_<Y> / _<X>
                                      (+ _ds), median_diff(_ds), group (leading genes)
  scatter_pct_expressing_raw.png / _depth_matched.png
  scatter_median_expression_raw.png / _depth_matched.png
  gene_set_vs_matched_random.csv / .png   all leading genes and each group
  gene_set_genes_percentiles.csv      each leading gene's percentile in its detection bin
  top_<Y>_over_<X>.csv, top_<X>_over_<Y>.csv, top_genes.png

Usage:
  python modules/class_expression_fraction.py \\
    --batch-summary "results/enrichment_results/batch_summary_20261224_final_genes_to_run_on.csv::Cortex" \\
    --gene-list autism_strong --h5ad data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad \\
    --label cortex_v3_autism_strong --title "Cortex (V3)"
"""

try:
    from modules import svg_export  # noqa: F401  (every .png is also saved as .svg)
except ImportError:
    import svg_export  # noqa: F401

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from region_expression_fraction import bh, detected_counts, downsample, two_proportion_p  # noqa: E402
from gsea_heatmap_followup import load_scoped          # noqa: E402

DEFAULT_OUTPUT_DIR = Path("results/additional_analyses/class_expression_fraction")
GREY = "#c9cdd3"
TARGET_SUM = 1e4
CLASS_COLORS = ("#2f62e0", "#2e9461")          # Y (Neuron), X (Neuroblast)
GROUP_ORDER = ("only_x", "only_y", "both")
GROUP_COLOR = {"only_x": "#2e9461", "only_y": "#2f62e0", "both": "#d07a2a"}


def log(msg):
    print(msg, flush=True)


def group_names(Y, X):
    return {"only_x": f"{X} only", "only_y": f"{Y} only", "both": "both"}


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9)


# ---------------------------------------------------------------- genes
def leading_groups(summary, gene_list, column, Y, X) -> pd.DataFrame:
    """Leading genes of one gene list in <column>: Y / X, grouped."""
    df = load_scoped([f"{summary}=s"])
    lists = sorted(df["_list"].unique())
    d = df[(df["_list"] == gene_list) & (df["column_condition_title"] == column)
           & df["column_condition_value"].isin([Y, X])]
    if d.empty:
        raise SystemExit(f"no {column}: {Y} / {X} rows for '{gene_list}' in {summary}; "
                         f"gene lists there: {lists}")
    lead_col = "lead_genes" if "lead_genes" in d.columns else "Lead_genes"
    where = {}
    for _, r in d.iterrows():
        genes = [g.strip() for g in str(r[lead_col]).replace(",", ";").split(";")
                 if g.strip() and str(r[lead_col]) != "nan"]
        log(f"  {r['run_name']} / {column}: {r['column_condition_value']}: NES {r['NES']:.2f}, "
            f"FDR {r['FDR_qval_BH']:.3g}, {len(genes)} lead genes")
        for g in genes:
            where.setdefault(g, set()).add(r["column_condition_value"])
    rows = [{"gene": g, "group": "both" if s == {Y, X} else "only_y" if s == {Y} else "only_x",
             "leads_in": "; ".join(sorted(s))} for g, s in where.items()]
    out = pd.DataFrame(rows)
    names = group_names(Y, X)
    log("  leading genes: " + ", ".join(f"{names[k]} {int((out['group'] == k).sum())}"
                                        for k in GROUP_ORDER))
    return out


# ---------------------------------------------------------------- cells
def load_cells(args, Y, X):
    import anndata as ad
    log(f"Loading (backed): {args.h5ad}")
    a = ad.read_h5ad(args.h5ad, backed="r")
    obs = a.obs
    cls = obs[args.class_col].astype(str)
    mask = cls.isin([Y, X]).to_numpy()
    if args.chemistry:
        mask &= (obs[args.chemistry_col].astype(str) == args.chemistry).to_numpy()
    rows = np.flatnonzero(mask)
    labels = cls.to_numpy()[rows]
    log(f"  {len(rows):,} cells: {Y} {int((labels == Y).sum()):,}, {X} {int((labels == X).sum()):,}"
        + (f" ({args.chemistry_col} == '{args.chemistry}')" if args.chemistry else ""))
    if not (labels == Y).any() or not (labels == X).any():
        raise SystemExit(f"no cells of {Y} or {X} in {args.class_col}")
    Xm = sp.csr_matrix(a[rows].to_memory().X)
    sym = (a.var[args.sym_col].astype(str).to_numpy() if args.sym_col in a.var.columns
           else a.var_names.astype(str).to_numpy())
    return Xm, labels, sym


# ---------------------------------------------------------------- 1. depth
def cell_depth(Xm, labels, Y, X, title, out):
    df = pd.DataFrame({"class": labels,
                       "n_genes_detected": np.asarray((Xm > 0).sum(axis=1)).ravel(),
                       "total_umis": np.asarray(Xm.sum(axis=1)).ravel()})
    summ = df.groupby("class").agg(
        n_cells=("total_umis", "size"),
        median_genes=("n_genes_detected", "median"), mean_genes=("n_genes_detected", "mean"),
        median_umis=("total_umis", "median"), mean_umis=("total_umis", "mean")).loc[[Y, X]]
    summ.to_csv(out / "cell_depth_by_class.csv")
    log("\n  Depth per cell:\n" + summ.round(1).to_string())
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.4))
    for ax, col, t in zip(axes, ["n_genes_detected", "total_umis"],
                          ["Genes detected per cell", "UMIs per cell"]):
        vals = [df.loc[df["class"] == c, col] for c in (Y, X)]
        bp = ax.boxplot(vals, tick_labels=[f"{Y}\n(n={len(vals[0]):,})", f"{X}\n(n={len(vals[1]):,})"],
                        showfliers=False, patch_artist=True, widths=0.55,
                        medianprops=dict(color="black", lw=1.5))
        for patch, c in zip(bp["boxes"], CLASS_COLORS):
            patch.set_facecolor(c), patch.set_alpha(0.65)
        ax.set_title(t, fontsize=11, fontweight="bold")
        style(ax)
    fig.suptitle(f"{title}: sequencing depth, {Y} vs {X}", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out / "cell_depth_by_class.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------- 2. fractions
def median_expressing(Xm, mask) -> np.ndarray:
    """Per gene: median log1p CP10k over the cells in `mask` that express it
    (UMI > 0); NaN where none does."""
    sub = Xm[mask].astype(np.float64)
    tot = np.asarray(sub.sum(axis=1)).ravel()
    sub = sp.csr_matrix(sub.multiply(1.0 / np.maximum(tot, 1)[:, None]))
    sub.data = np.log1p(sub.data * TARGET_SUM)
    sub = sub.tocsc()
    out = np.full(sub.shape[1], np.nan)
    for j in range(sub.shape[1]):
        v = sub.data[sub.indptr[j]:sub.indptr[j + 1]]
        if v.size:
            out[j] = np.median(v)
    return out


def gene_fractions(Xm, labels, sym, Y, X, target, rng) -> pd.DataFrame:
    y, x = labels == Y, labels == X
    nY, nX = int(y.sum()), int(x.sum())
    kY, kX = detected_counts(Xm, y), detected_counts(Xm, x)
    Xd, keep = downsample(Xm, target, rng)
    ld = labels[keep]
    nYd, nXd = int((ld == Y).sum()), int((ld == X).sum())
    log(f"\n  Depth-matched: every cell thinned to {target:,} UMIs; kept {nYd:,}/{nY:,} {Y} "
        f"and {nXd:,}/{nX:,} {X} cells")
    kYd, kXd = detected_counts(Xd, ld == Y), detected_counts(Xd, ld == X)
    df = pd.DataFrame({"gene": sym,
                       f"pct_{Y}": 100 * kY / nY, f"pct_{X}": 100 * kX / nX,
                       f"pct_{Y}_ds": 100 * kYd / max(nYd, 1), f"pct_{X}_ds": 100 * kXd / max(nXd, 1)})
    df["diff"] = df[f"pct_{Y}"] - df[f"pct_{X}"]
    df["diff_ds"] = df[f"pct_{Y}_ds"] - df[f"pct_{X}_ds"]
    df["pct_all_ds"] = 100 * (kYd + kXd) / max(nYd + nXd, 1)
    df["fdr_ds"] = bh(two_proportion_p(kYd, max(nYd, 1), kXd, max(nXd, 1)))
    # median expression over the expressing cells (log1p CP10k), raw and depth-matched
    df[f"median_{Y}"], df[f"median_{X}"] = median_expressing(Xm, y), median_expressing(Xm, x)
    df[f"median_{Y}_ds"] = median_expressing(Xd, ld == Y)
    df[f"median_{X}_ds"] = median_expressing(Xd, ld == X)
    df["median_diff"] = df[f"median_{Y}"] - df[f"median_{X}"]
    df["median_diff_ds"] = df[f"median_{Y}_ds"] - df[f"median_{X}_ds"]
    return df


def label_points(ax, d, xcol, ycol, resid, n_label):
    """Boxed labels for the n_label points furthest from the fit, placed so
    they do not cover each other (as neuron_neuroblast_expression_scatter.py)."""
    fig = ax.figure
    fig.canvas.draw()
    placed = []
    offsets = [(10, 10), (10, -18), (-45, 10), (-45, -18), (10, 28), (-45, 28),
               (10, -36), (-45, -36), (30, 0), (-65, 0)]
    for i in np.argsort(resid)[::-1][:n_label]:
        r = d.iloc[i]
        px, py = ax.transData.transform((r[xcol], r[ycol]))
        w = 7.5 * len(str(r["gene"])) + 10
        for ox, oy in offsets:
            box = (px + ox * 1.4, py + oy * 1.4, w * 1.4)
            if not any(abs(box[0] - b[0]) < max(box[2], b[2]) and abs(box[1] - b[1]) < 22 * 1.4
                       for b in placed):
                break
        placed.append(box)
        ax.annotate(r["gene"], (r[xcol], r[ycol]), xytext=(ox, oy), textcoords="offset points",
                    fontsize=8.5, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.25", fc="#fff4d6", ec="#e0a030", lw=0.8),
                    arrowprops=dict(arrowstyle="->", color="#b0701a", lw=0.8), zorder=5)


METRICS = {"pct": ("fraction expressing (%)", "fraction expressing", "{:+.1f}"),
           "median": ("median expression (expressing cells)", "median expression", "{:+.2f}")}


def scatter(df, Y, X, suffix, title, n_label, path, metric="pct"):
    xcol, ycol = f"{metric}_{X}{suffix}", f"{metric}_{Y}{suffix}"
    axis, what, fmt = METRICS[metric]
    df = df.dropna(subset=[xcol, ycol])
    lead = df[df["group"].notna()]
    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    if metric == "pct":
        lim = (-2, 102)
    else:
        lo, hi = min(df[xcol].min(), df[ycol].min()), max(df[xcol].max(), df[ycol].max())
        lim = (lo - 0.04 * (hi - lo), hi + 0.04 * (hi - lo))
    ax.scatter(df[xcol], df[ycol], s=3, c=GREY, lw=0, alpha=0.6, rasterized=True, zorder=0,
               label=f"all genes (n={len(df):,})")
    ax.plot(lim, lim, ls="--", color="#5b6472", lw=1.4, label="y = x", zorder=1)
    x, y = lead[xcol].to_numpy(float), lead[ycol].to_numpy(float)
    fit = None
    if len(lead) >= 3:
        fit = stats.linregress(x, y)
        xs = np.linspace(x.min(), x.max(), 100)
        n = len(x)
        se = np.sqrt(np.sum((y - (fit.intercept + fit.slope * x)) ** 2) / (n - 2))
        band = stats.t.ppf(0.975, n - 2) * se * np.sqrt(1 / n + (xs - x.mean()) ** 2
                                                       / np.sum((x - x.mean()) ** 2))
        yfit = fit.intercept + fit.slope * xs
        ax.fill_between(xs, yfit - band, yfit + band, color="#d73a3a", alpha=0.15, lw=0, zorder=1)
        ax.plot(xs, yfit, color="#d0342c", lw=1.8, label="Regression fit (leading genes)", zorder=2)
    names = group_names(Y, X)
    for g in GROUP_ORDER:
        s = lead[lead["group"] == g]
        if s.empty:
            continue
        med = (s[ycol] - s[xcol]).median()
        ax.scatter(s[xcol], s[ycol], s=30, color=GROUP_COLOR[g], alpha=0.8, edgecolor="white",
                   lw=0.4, zorder=3,
                   label=f"{names[g]} (n={len(s)}, median {Y} - {X} {fmt.format(med)})")
    ax.set_xlim(lim), ax.set_ylim(lim)
    if fit is not None:
        label_points(ax, lead.reset_index(drop=True), xcol, ycol,
                     np.abs(y - (fit.intercept + fit.slope * x)), n_label)
        r_, p_ = stats.pearsonr(x, y)
        ptxt = "p < 0.001" if p_ < 0.001 else f"p = {p_:.3f}"
        ax.text(0.04, 0.96, f"Pearson r = {r_:.3f}\n{ptxt}\n{len(lead)} genes",
                transform=ax.transAxes, va="top", fontsize=10, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="#c8cdd6"))
    ax.set_xlim(lim), ax.set_ylim(lim)
    ax.set_xlabel(f"{X} {axis}", fontsize=11, fontweight="bold")
    ax.set_ylabel(f"{Y} {axis}", fontsize=11, fontweight="bold")
    ax.set_title(f"{title}: {Y} vs {X} ({what}, "
                 + ("depth-matched)" if suffix else "raw)"), fontsize=12, fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.5, frameon=True, markerscale=1.2)
    style(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 3. vs random
def gene_set_test(df, Y, X, n_bins, n_random, rng, title, set_label, out, names=None, tag=""):
    """names: group key -> label (default <Y> only / <X> only / both); tag:
    appended to the file names (e.g. _Forebrain_vs_Midbrain)."""
    df = df.copy()
    df["bin"] = pd.qcut(df["pct_all_ds"].rank(method="first"), n_bins, labels=False)
    bins = df.groupby("bin").indices
    diff = df["diff_ds"].to_numpy()
    names = names or group_names(Y, X)
    sets = [("all", f"all leading genes", df["group"].notna().to_numpy())] + [
        (g, names[g], (df["group"] == g).to_numpy()) for g in GROUP_ORDER]
    rows, draws_of = [], {}
    for key, name, m in sets:
        if m.sum() == 0:
            continue
        s = df[m]
        obs = float(s["diff_ds"].mean())
        draws = np.zeros(n_random)
        for b, n in s["bin"].value_counts().items():
            draws += diff[rng.choice(bins[b], size=(n_random, n), replace=True)].sum(axis=1)
        draws /= len(s)
        draws_of[key] = (name, obs, draws)
        rows.append({"gene_set": f"{set_label}: {name}", "n_genes": int(m.sum()),
                     f"mean_diff_ds ({Y} - {X})": obs,
                     "mean_diff_ds_random_matched": float(draws.mean()),
                     "random_p2.5": float(np.percentile(draws, 2.5)),
                     "random_p97.5": float(np.percentile(draws, 97.5)),
                     f"p_more_{Y}_than_random": (1 + (draws >= obs).sum()) / (n_random + 1),
                     f"p_more_{X}_than_random": (1 + (draws <= obs).sum()) / (n_random + 1),
                     "n_random": n_random})
    summ = pd.DataFrame(rows)
    summ.to_csv(out / f"gene_set_vs_matched_random{tag}.csv", index=False)
    log("\n  Leading genes vs random detection-matched gene sets (depth-matched):\n"
        + summ.drop(columns="n_random").to_string(index=False, float_format="%.4g"))
    pct = df.groupby("bin")["diff_ds"].rank(pct=True)
    lead = df["group"].notna()
    df.loc[lead, ["gene", "group", f"pct_{Y}_ds", f"pct_{X}_ds", "diff_ds", "fdr_ds"]].assign(
        group=lambda d: d["group"].map(names),
        percentile_in_detection_bin=100 * pct[lead].to_numpy()) \
        .sort_values("diff_ds", ascending=False) \
        .to_csv(out / f"gene_set_genes_percentiles{tag}.csv", index=False)

    fig, axes = plt.subplots(1, len(draws_of), figsize=(3.6 * len(draws_of), 3.8), sharey=False)
    axes = np.atleast_1d(axes)
    for ax, (key, (name, obs, draws)) in zip(axes, draws_of.items()):
        ax.hist(draws, bins=50, color=GREY, edgecolor="white")
        col = GROUP_COLOR.get(key, "#d0342c")
        ax.axvline(obs, color=col, lw=2.5, label=f"observed {obs:+.2f}")
        ax.axvline(0, color="black", lw=0.8)
        r = summ.iloc[list(draws_of).index(key)]
        p = min(r[f"p_more_{Y}_than_random"], r[f"p_more_{X}_than_random"])
        ax.set_title(f"{name} (n={int(r['n_genes'])})\np = {p:.3g}", fontsize=9.5, fontweight="bold")
        ax.set_xlabel(f"mean % expressing, {Y} − {X}", fontsize=9)
        ax.legend(fontsize=7.5, frameon=False)
        style(ax)
    axes[0].set_ylabel("random detection-matched sets", fontsize=9)
    fig.suptitle(f"{title}: {set_label} leading genes vs {n_random:,} random sets "
                 "(depth-matched)", fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out / f"gene_set_vs_matched_random{tag}.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------- 4. top genes
def top_genes(df, Y, X, n_top, min_pct, title, out):
    ok = df[[f"pct_{Y}_ds", f"pct_{X}_ds"]].max(axis=1) >= min_pct
    d = df[ok]
    up = d.sort_values("diff_ds", ascending=False).head(n_top)
    down = d.sort_values("diff_ds").head(n_top)
    up.to_csv(out / f"top_{Y}_over_{X}.csv", index=False)
    down.to_csv(out / f"top_{X}_over_{Y}.csv", index=False)
    show = min(n_top, 30)
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 0.24 * show + 1.8), sharex=True)
    for ax, part, t in zip(axes, (up.head(show), down.head(show)),
                           (f"higher in {Y}", f"higher in {X}")):
        yy = np.arange(len(part))[::-1]
        ax.hlines(yy, part[f"pct_{X}_ds"], part[f"pct_{Y}_ds"], color="#999999", lw=1)
        ax.scatter(part[f"pct_{Y}_ds"], yy, color=CLASS_COLORS[0], s=20, label=Y, zorder=3)
        ax.scatter(part[f"pct_{X}_ds"], yy, color=CLASS_COLORS[1], s=20, label=X, zorder=3)
        ax.set_yticks(yy)
        ax.set_yticklabels(part["gene"], fontsize=7.5)
        for tl, g in zip(ax.get_yticklabels(), part["group"]):
            if isinstance(g, str):
                tl.set_color(GROUP_COLOR[g]), tl.set_fontweight("bold")
        ax.set_title(t, fontsize=10, fontweight="bold")
        ax.set_xlabel("% cells expressing (depth-matched)", fontsize=9)
        style(ax)
    axes[0].legend(fontsize=8, frameon=False, loc="lower right")
    fig.suptitle(f"{title}: top genes, {Y} vs {X} (leading genes in colour)",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out / "top_genes.png", dpi=200)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    p.add_argument("--batch-summary", required=True, help="path[::scope], e.g. ...csv::Cortex")
    p.add_argument("--gene-list", required=True, help="gene list file name stem, e.g. autism_strong")
    p.add_argument("--h5ad", required=True, help="Raw counts in X.")
    p.add_argument("--label", required=True, help="output subfolder")
    p.add_argument("--title", default=None, help="dataset name in the titles")
    p.add_argument("--column", default="CellClass")
    p.add_argument("--condition-y", default="Neuron")
    p.add_argument("--condition-x", default="Neuroblast")
    p.add_argument("--class-col", default="CellClass")
    p.add_argument("--chemistry", default="v3", help="'' for all cells")
    p.add_argument("--chemistry-col", default="Chemistry")
    p.add_argument("--sym-col", default="Gene")
    p.add_argument("--downsample-to", type=int, default=None,
                   help="UMIs per cell for the depth-matched part (default: 10%% quantile)")
    p.add_argument("--n-random", type=int, default=10000)
    p.add_argument("--n-bins", type=int, default=20)
    p.add_argument("--n-top", type=int, default=50)
    p.add_argument("--min-pct", type=float, default=1.0)
    p.add_argument("--n-label", type=int, default=6)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--output-dir", default=str(DEFAULT_OUTPUT_DIR))
    args = p.parse_args()
    Y, X = args.condition_y, args.condition_x
    rng = np.random.default_rng(args.seed)
    out = Path(args.output_dir) / args.label
    out.mkdir(parents=True, exist_ok=True)
    title = args.title or args.label

    log(f"Leading genes of {args.gene_list}: {args.batch_summary}")
    groups = leading_groups(args.batch_summary, args.gene_list, args.column, Y, X)
    groups.assign(group=groups["group"].map(group_names(Y, X))) \
        .to_csv(out / "leading_genes.csv", index=False)

    Xm, labels, sym = load_cells(args, Y, X)
    cell_depth(Xm, labels, Y, X, title, out)
    total = np.asarray(Xm.sum(axis=1)).ravel()
    target = args.downsample_to or int(np.quantile(total, 0.1))
    df = gene_fractions(Xm, labels, sym, Y, X, target, rng)
    df = df.groupby("gene", as_index=False, sort=False).first()        # duplicate symbols
    df = df.merge(groups[["gene", "group"]], on="gene", how="left")
    expressed = df[df[[f"pct_{Y}_ds", f"pct_{X}_ds"]].max(axis=1) > 0].copy()
    expressed.sort_values("diff_ds", ascending=False).assign(
        group=lambda d: d["group"].map(group_names(Y, X))) \
        .to_csv(out / "gene_fraction_by_class.csv", index=False)
    missing = sorted(set(groups["gene"]) - set(expressed["gene"]))
    log(f"\n  Genes expressed in either class (depth-matched): {len(expressed):,}; median "
        f"diff_ds {expressed['diff_ds'].median():+.3f} pct points, "
        f"{(expressed['diff_ds'] > 0).mean():.1%} higher in {Y}")
    log(f"  Leading genes expressed here: {len(groups) - len(missing)}/{len(groups)}"
        + (f"; not: {missing[:15]}" if missing else ""))

    for suffix, name in (("", "raw"), ("_ds", "depth_matched")):
        scatter(expressed, Y, X, suffix, title, args.n_label,
                out / f"scatter_pct_expressing_{name}.png")
        scatter(expressed, Y, X, suffix, title, args.n_label,
                out / f"scatter_median_expression_{name}.png", metric="median")
    lead = expressed[expressed["group"].notna()]
    log(f"  Leading genes, median {Y} - {X}: % expressing {lead['diff'].median():+.2f} "
        f"(depth-matched {lead['diff_ds'].median():+.2f}); median expression "
        f"{lead['median_diff'].median():+.3f} (depth-matched {lead['median_diff_ds'].median():+.3f})")
    gene_set_test(expressed, Y, X, args.n_bins, args.n_random, rng, title, args.gene_list, out)
    top_genes(expressed, Y, X, args.n_top, args.min_pct, title, out)
    log(f"\nOutputs: {out}")


if __name__ == "__main__":
    main()
