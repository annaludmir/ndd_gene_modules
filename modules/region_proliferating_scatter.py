"""
region_proliferating_scatter.py

Per gene, region vs region (Forebrain / Midbrain / Hindbrain), in proliferating
cells only: median expression and % of cells expressing, for the GSEA leading
genes of a gene list in two conditions (default microcephaly_genes,
CellCyclePhase S and G2M), coloured by where they lead (S only / G2M only /
both). One figure per region pair, three panels:
  median expression (log1p CP10k, over the expressing cells; --median-over all)
  % expressing (raw)
  % expressing, depth-matched: every cell thinned to the same number of UMIs
      (binomial thinning to --downsample-to, default the 10% quantile of the
      selected cells; fewer-UMI cells left out), so a difference is not just
      one region's cells detecting more genes.
Each panel: y = x, the least-squares fit with its 95% band, Pearson r, the
--n-label genes furthest from the fit labelled ("outliers", orange boxes) and
--target-genes highlighted (green boxes); the legend gives per group n and the
median difference.

Cells: --cell-class-col in --proliferating-classes (Radial glia, Neuronal IPC,
Glioblast) with --cycle-col > --cycle-threshold (0.004): the
"Proliferating_Cycling" cells of the GES runs (--all-proliferating: the
classes, cycling or not), --chemistry (v3), --region-col collapsed into
meta-regions (Forebrain = Forebrain + Telencephalon + Diencephalon, Hindbrain
= Hindbrain + Cerebellum + Pons + Medulla).

Leading genes: the lead_genes of --gene-list's --column rows --condition-a /
--condition-b of a batch summary, one scope (path::All Layers Cell Phase: the
all-layers cell-phase runs, i.e. the same dataset as the regions).

Per region pair also: are the leading genes (all, and each group) more often
expressed in one region than random genes of the same detection level
(depth-matched; genes binned by % expressing in the two regions, --n-bins;
--n-random sets)? As in region_expression_fraction.py / class_expression_fraction.py.

Outputs (results/additional_analyses/region_proliferating_scatter/<label>/):
  leading_genes.csv, cell_depth_by_region.csv / .png (genes and UMIs per cell),
  all_genes_detection_by_region.csv  every gene: cells detecting it per region (raw, depth-matched)
  gene_set_vs_matched_random_<A>_vs_<B>.csv / .png, gene_set_genes_percentiles_<A>_vs_<B>.csv,
  gene_stats_by_region.csv   per gene and region: n cells, % expressing (raw,
                             depth-matched), median / mean log1p CP10k
  scatter_<A>_vs_<B>.png     for each region pair

Usage:
  python modules/region_proliferating_scatter.py \\
    --batch-summary "results/enrichment_results/batch_summary_20261224_final_genes_to_run_on.csv::All Layers Cell Phase" \\
    --gene-list microcephaly_genes --h5ad data/human_dev_without_week_5.h5ad \\
    --label all_layers_v3_microcephaly_S_G2M --target-genes NDE1
"""

try:
    from modules import svg_export  # noqa: F401  (every .png is also saved as .svg)
except ImportError:
    import svg_export  # noqa: F401

import argparse
import itertools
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
from class_expression_fraction import (GROUP_COLOR, GROUP_ORDER, gene_set_test,  # noqa: E402
                                       group_names, leading_groups, log, style)
from region_expression_fraction import bh, detected_counts, downsample, two_proportion_p  # noqa: E402
from gene_expression_summary import collapse_region                       # noqa: E402

TARGET_SUM = 1e4
REGIONS = ("Forebrain", "Midbrain", "Hindbrain")
CYCLE_COLS = ("CellCycleFraction", "cell_cycle_score")


# ---------------------------------------------------------------- cells x genes
def region_stats(args, genes):
    """Per region x gene: % expressing (raw, depth-matched), median / mean
    log1p CP10k; and per cell depth. Reads X in row blocks, keeping only the
    genes' columns (the totals come from every gene)."""
    import anndata as ad
    rng = np.random.default_rng(args.seed)
    a = ad.read_h5ad(args.h5ad, backed="r")
    obs = a.obs
    region = (obs[args.region_col].map(collapse_region) if not args.no_collapse
              else obs[args.region_col].astype(str))
    keep = region.isin(args.regions).to_numpy()
    keep &= obs[args.cell_class_col].astype(str).isin(args.proliferating_classes).to_numpy()
    what = f"{args.cell_class_col} in {args.proliferating_classes}"
    if not args.all_proliferating:
        col = args.cycle_col or next((c for c in CYCLE_COLS if c in obs.columns), None)
        if col is None or col not in obs.columns:
            raise SystemExit(f"no cell-cycle score column ({args.cycle_col or CYCLE_COLS}) in obs; "
                             "give --cycle-col or use --all-proliferating")
        keep &= (pd.to_numeric(obs[col], errors="coerce") > args.cycle_threshold).to_numpy()
        what += f", {col} > {args.cycle_threshold:g}"
    if args.chemistry:
        keep &= (obs[args.chemistry_col].astype(str) == args.chemistry).to_numpy()
        what += f", {args.chemistry_col} == '{args.chemistry}'"
    rows = np.flatnonzero(keep)
    reg = region.to_numpy()[rows].astype(str)
    log(f"  cells: {what}: {rows.size:,} ("
        + ", ".join(f"{r} {int((reg == r).sum()):,}" for r in args.regions) + ")")
    sym = (a.var[args.sym_col].astype(str) if args.sym_col in a.var.columns
           else pd.Series(a.var_names)).to_numpy()
    pos = {}
    for i, s in enumerate(sym):
        pos.setdefault(s, i)
    present = [g for g in genes if g in pos]
    miss = [g for g in genes if g not in pos]
    if miss:
        log(f"  not in the h5ad ({len(miss)}): {', '.join(miss[:20])}")
    cols = np.array([pos[g] for g in present])

    # the selected cells, every gene (sparse): the matched-random test needs every
    # gene's depth-matched detection
    parts = []
    for lo in range(0, a.n_obs, args.chunk):
        hi = min(lo + args.chunk, a.n_obs)
        k0, k1 = np.searchsorted(rows, [lo, hi])
        if k0 == k1:
            continue
        r = rows[k0:k1]
        x = a.X[lo:hi]
        parts.append((sp.csr_matrix(x) if not sp.issparse(x) else x.tocsr())[r - lo])
    a.file.close()
    Xm = sp.vstack(parts).tocsr()
    del parts
    tot = np.asarray(Xm.sum(axis=1)).ravel()
    depth = pd.DataFrame({"region": reg, "total_umis": tot,
                          "n_genes_detected": np.asarray((Xm > 0).sum(axis=1)).ravel()})
    target = args.downsample_to or int(np.quantile(tot, 0.1))
    Xd, ok = downsample(Xm, target, rng)                     # every cell thinned to `target` UMIs
    log(f"  depth-matched: thinned to {target:,} UMIs; kept "
        + ", ".join(f"{r} {int((ok & (reg == r)).sum()):,}/{int((reg == r).sum()):,}"
                    for r in args.regions))
    # every gene: cells detecting it per region, raw and depth-matched
    every = pd.DataFrame({"gene": sym})
    for r in args.regions:
        m, md = reg == r, reg[ok] == r
        every[f"k_{r}"], every[f"n_{r}"] = detected_counts(Xm, m), int(m.sum())
        every[f"k_ds_{r}"], every[f"n_ds_{r}"] = detected_counts(Xd, md), int(md.sum())
    every = every.groupby("gene", as_index=False, sort=False).first()   # duplicate symbols
    C = Xm[:, cols].toarray().astype(np.int64)
    Cd = Xd[:, cols].toarray().astype(np.int64)
    L = np.log1p(C / np.maximum(tot, 1)[:, None] * TARGET_SUM)
    out = pd.DataFrame({"gene": present})
    for r in args.regions:
        m = reg == r
        md = reg[ok] == r
        Lr = L[m]
        ex = Lr > 0
        nz = ex.sum(0)
        out[f"n_cells_{r}"] = int(m.sum())
        out[f"pct_{r}"] = 100 * nz / max(m.sum(), 1)
        out[f"pct_ds_{r}"] = 100 * (Cd[md] > 0).sum(0) / max(md.sum(), 1)
        out[f"median_expressing_{r}"] = [float(np.median(Lr[ex[:, j], j])) if nz[j] else np.nan
                                         for j in range(Lr.shape[1])]
        out[f"median_all_{r}"] = np.median(Lr, axis=0) if m.any() else np.nan
        out[f"mean_all_{r}"] = Lr.mean(0) if m.any() else np.nan
    return out, depth, target, every


# ---------------------------------------------------------------- plot
REGION_COLORS = ("#c0392b", "#2c7fb8", "#7b5ea7")


def depth_plot(depth, regions, title, out):
    """Genes detected and UMIs per cell, per region (box plots)."""
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.4))
    for ax, col, t in zip(axes, ["n_genes_detected", "total_umis"],
                          ["Genes detected per cell", "UMIs per cell"]):
        vals = [depth.loc[depth["region"] == r, col] for r in regions]
        bp = ax.boxplot(vals, tick_labels=[f"{r}\n(n={len(v):,})" for r, v in zip(regions, vals)],
                        showfliers=False, patch_artist=True, widths=0.55,
                        medianprops=dict(color="black", lw=1.5))
        for patch, c in zip(bp["boxes"], REGION_COLORS):
            patch.set_facecolor(c), patch.set_alpha(0.6)
        ax.set_title(t, fontsize=11, fontweight="bold")
        style(ax)
    fig.suptitle(f"{title}: sequencing depth per region", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out / "cell_depth_by_region.png", dpi=200)
    plt.close(fig)


def panel(ax, d, xcol, ycol, A, B, what, targets, n_label, names):
    d = d.dropna(subset=[xcol, ycol]).reset_index(drop=True)
    x, y = d[xcol].to_numpy(float), d[ycol].to_numpy(float)
    lo, hi = min(x.min(), y.min()), max(x.max(), y.max())
    pad = 0.06 * (hi - lo)
    lim = (lo - pad, hi + pad)
    ax.plot(lim, lim, ls="--", color="#5b6472", lw=1.3, label="f(x) = x", zorder=1)
    fit = stats.linregress(x, y)
    xs = np.linspace(x.min(), x.max(), 100)
    n = len(x)
    se = np.sqrt(np.sum((y - (fit.intercept + fit.slope * x)) ** 2) / (n - 2))
    band = stats.t.ppf(0.975, n - 2) * se * np.sqrt(1 / n + (xs - x.mean()) ** 2
                                                   / np.sum((x - x.mean()) ** 2))
    yfit = fit.intercept + fit.slope * xs
    ax.fill_between(xs, yfit - band, yfit + band, color="#d73a3a", alpha=0.15, lw=0, zorder=1)
    ax.plot(xs, yfit, color="#d0342c", lw=1.8, label="Regression fit", zorder=2)
    for g in GROUP_ORDER:
        s = d[d["group"] == g]
        if s.empty:
            continue
        med = (s[ycol] - s[xcol]).median()
        ax.scatter(s[xcol], s[ycol], s=28, color=GROUP_COLOR[g], alpha=0.75, edgecolor="white",
                   lw=0.4, zorder=3, label=f"{names[g]} (n={len(s)}, median {A} - {B} {med:+.2g})")
    ax.set_xlim(lim), ax.set_ylim(lim)
    # outliers: furthest from the fit; targets: always, in green
    resid = np.abs(y - (fit.intercept + fit.slope * x))
    is_t = d["gene"].isin(targets).to_numpy()
    order = [i for i in np.argsort(resid)[::-1] if not is_t[i]][:n_label]
    ax.figure.canvas.draw()
    placed = []
    offsets = [(10, 10), (10, -18), (-50, 10), (-50, -18), (10, 28), (-50, 28),
               (10, -36), (-50, -36), (30, 0), (-70, 0)]

    def put(i, text, fc, ec, ac):
        r = d.iloc[i]
        px, py = ax.transData.transform((r[xcol], r[ycol]))
        w = 7.5 * len(text) + 10
        for ox, oy in offsets:
            box = (px + ox * 1.4, py + oy * 1.4, w * 1.4)
            if not any(abs(box[0] - b[0]) < max(box[2], b[2]) and abs(box[1] - b[1]) < 30
                       for b in placed):
                break
        placed.append(box)
        ax.annotate(text, (r[xcol], r[ycol]), xytext=(ox, oy), textcoords="offset points",
                    fontsize=8, fontweight="bold", zorder=5,
                    bbox=dict(boxstyle="round,pad=0.25", fc=fc, ec=ec, lw=0.8),
                    arrowprops=dict(arrowstyle="->", color=ac, lw=0.8))

    for i in np.flatnonzero(is_t):
        r = d.iloc[i]
        ax.scatter([r[xcol]], [r[ycol]], s=70, color="#16a37a", edgecolor="black", lw=0.6, zorder=4)
        put(i, r["gene"], "#d9f5ea", "#16a37a", "#0f7a5a")
    for i in order:
        put(i, d.iloc[i]["gene"], "#fff4d6", "#e0a030", "#b0701a")
    if is_t.any():
        ax.scatter([], [], s=70, color="#16a37a", edgecolor="black", lw=0.6,
                   label="Target: " + ", ".join(d.loc[is_t, "gene"]))
    r_, p_ = stats.pearsonr(x, y)
    ptxt = "p < 0.001" if p_ < 0.001 else f"p = {p_:.3f}"
    ax.text(0.04, 0.96, f"Pearson r = {r_:.3f}\n{ptxt}\n{n} genes", transform=ax.transAxes,
            va="top", fontsize=9.5, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="#c8cdd6"))
    ax.set_xlim(lim), ax.set_ylim(lim)
    ax.set_xlabel(f"{B} {what}", fontsize=10, fontweight="bold")
    ax.set_ylabel(f"{A} {what}", fontsize=10, fontweight="bold")
    ax.legend(loc="lower right", fontsize=7, frameon=True)
    style(ax)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    p.add_argument("--batch-summary", required=True, help="path[::scope]")
    p.add_argument("--gene-list", default="microcephaly_genes")
    p.add_argument("--column", default="CellCyclePhase")
    p.add_argument("--condition-a", default="S")
    p.add_argument("--condition-b", default="G2M")
    p.add_argument("--h5ad", required=True, help="raw counts in X")
    p.add_argument("--label", required=True)
    p.add_argument("--title", default="Proliferating cells")
    p.add_argument("--regions", nargs="+", default=list(REGIONS))
    p.add_argument("--region-col", default="Region")
    p.add_argument("--no-collapse", action="store_true", help="raw --region-col values")
    p.add_argument("--cell-class-col", default="CellClass")
    p.add_argument("--proliferating-classes", nargs="+",
                   default=["Radial glia", "Neuronal IPC", "Glioblast"])
    p.add_argument("--cycle-col", default=None, help=f"default: the first of {CYCLE_COLS} in obs")
    p.add_argument("--cycle-threshold", type=float, default=0.004)
    p.add_argument("--all-proliferating", action="store_true",
                   help="the proliferating classes, cycling or not")
    p.add_argument("--chemistry", default="v3", help="'' for all cells")
    p.add_argument("--chemistry-col", default="Chemistry")
    p.add_argument("--sym-col", default="Gene")
    p.add_argument("--median-over", choices=["expressing", "all"], default="expressing")
    p.add_argument("--downsample-to", type=int, default=None)
    p.add_argument("--target-genes", nargs="*", default=[])
    p.add_argument("--n-label", type=int, default=5, help="outlier genes labelled per panel")
    p.add_argument("--chunk", type=int, default=20000)
    p.add_argument("--n-random", type=int, default=10000,
                   help="random detection-matched gene sets per region pair")
    p.add_argument("--n-bins", type=int, default=20, help="detection bins for the matching")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--output-dir", default="results/additional_analyses/region_proliferating_scatter")
    args = p.parse_args()
    out = Path(args.output_dir) / args.label
    out.mkdir(parents=True, exist_ok=True)
    ca, cb = args.condition_a, args.condition_b
    names = group_names(ca, cb)                 # only_y = <a> only, only_x = <b> only

    log(f"Leading genes of {args.gene_list}: {args.batch_summary}")
    groups = leading_groups(args.batch_summary, args.gene_list, args.column, ca, cb)
    groups.assign(group=groups["group"].map(names)).to_csv(out / "leading_genes.csv", index=False)
    log(f"Expression: {args.h5ad}")
    st, depth, target, every = region_stats(args, groups["gene"].tolist())
    summ = depth.groupby("region").agg(
        n_cells=("total_umis", "size"), median_umis=("total_umis", "median"),
        median_genes=("n_genes_detected", "median")).reindex(args.regions)
    summ.to_csv(out / "cell_depth_by_region.csv")
    log("\n  Depth per cell:\n" + summ.round(1).to_string())
    depth_plot(depth, args.regions, args.title, out)
    tab = groups.merge(st, on="gene", how="inner")
    tab.assign(group=tab["group"].map(names)).to_csv(out / "gene_stats_by_region.csv", index=False)
    missing_t = [t for t in args.target_genes if t not in set(tab["gene"])]
    if missing_t:
        log(f"  [note] target genes not among the leading genes here: {missing_t}")

    med = f"median_{args.median_over}"
    med_lab = "median expression" + (" (expressing cells)" if args.median_over == "expressing" else "")
    for A, B in itertools.combinations(args.regions, 2):
        fig, axes = plt.subplots(1, 3, figsize=(20, 6.6))
        for ax, (key, what, t) in zip(axes, [
                (med, med_lab, "Median Expression"),
                ("pct", "fraction expressing (%)", "Fraction Expressing"),
                ("pct_ds", "fraction expressing (%)", f"Fraction Expressing, depth-matched\n(every cell thinned to {target:,} UMIs)")]):
            panel(ax, tab, f"{key}_{B}", f"{key}_{A}", A, B, what, args.target_genes,
                  args.n_label, names)
            ax.set_title(t, fontsize=11, fontweight="bold")
        fig.suptitle(f"{args.title}: {A} vs {B} — {args.gene_list} leading genes "
                     f"({args.column} {ca} / {cb})", fontsize=13, fontweight="bold")
        fig.tight_layout()
        fig.savefig(out / f"scatter_{A}_vs_{B}.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        log(f"  {A} vs {B}: median {A} - {B}: median expression "
            f"{(tab[f'{med}_{A}'] - tab[f'{med}_{B}']).median():+.3f}, % expressing "
            f"{(tab[f'pct_{A}'] - tab[f'pct_{B}']).median():+.2f} (depth-matched "
            f"{(tab[f'pct_ds_{A}'] - tab[f'pct_ds_{B}']).median():+.2f})")
    # leading genes vs random genes of the same detection level, per region pair
    for A, B in itertools.combinations(args.regions, 2):
        log(f"\n  {A} vs {B}:")
        d = every[["gene"]].copy()
        nA, nB = every[f"n_ds_{A}"].iloc[0], every[f"n_ds_{B}"].iloc[0]
        kA, kB = every[f"k_ds_{A}"].to_numpy(), every[f"k_ds_{B}"].to_numpy()
        d[f"pct_{A}_ds"], d[f"pct_{B}_ds"] = 100 * kA / max(nA, 1), 100 * kB / max(nB, 1)
        d["diff_ds"] = d[f"pct_{A}_ds"] - d[f"pct_{B}_ds"]
        d["pct_all_ds"] = 100 * (kA + kB) / max(nA + nB, 1)
        d["fdr_ds"] = bh(two_proportion_p(kA, max(nA, 1), kB, max(nB, 1)))
        d = d[d[[f"pct_{A}_ds", f"pct_{B}_ds"]].max(axis=1) > 0]
        d = d.merge(groups[["gene", "group"]], on="gene", how="left")
        gene_set_test(d, A, B, args.n_bins, args.n_random, np.random.default_rng(args.seed),
                      args.title, args.gene_list, out, names=names, tag=f"_{A}_vs_{B}")
    every.to_csv(out / "all_genes_detection_by_region.csv", index=False)
    log(f"\nOutputs: {out}")


if __name__ == "__main__":
    main()
