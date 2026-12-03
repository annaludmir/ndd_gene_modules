"""
neuron_neuroblast_expression_scatter.py

Per gene, Neuron vs Neuroblast: % of cells expressing it and its median
expression, as two scatter plots (one point per gene), for the GSEA leading
genes of a set of gene lists, coloured by where they lead:
  Neuroblast only / Neuron only / both.

Genes: from a batch summary (one dataset, e.g. cortex V3), the lead_genes of
the CellClass rows Neuron and Neuroblast of the gene lists matched by
--gene-lists (file name stems; a trailing * matches a prefix, e.g. ASD* for
every ASD list), united over the lists: a gene leading in Neuron for one list
and in Neuroblast for another counts as "both".

Expression: the dataset's h5ad (raw counts in X), --chemistry cells (default
v3) of the two classes, log1p CP10k (as the GES), read in row blocks:
  pct_expressing   % of the class's cells with UMI > 0
  median_expr      median log1p CP10k over the cells that express the gene
                   (--median-over all: over every cell of the class; that is
                   0 for every gene expressed in under half of the cells)
Both medians, and the means, are in the CSV whichever is plotted.

Each plot: the genes, the y = x line, the least-squares fit with its 95% band
(all genes), Pearson r, and the --n-label genes furthest from the fit
labelled. The legend gives, per group, n and the median Neuron - Neuroblast
difference.

Outputs (results/additional_analyses/neuron_neuroblast_expression_scatter/<label>/):
  gene_stats.csv               per gene: group, lists it leads in, n cells,
                               pct / median / mean (expressing, all) per class
  scatter_pct_expressing.png
  scatter_median_expression.png

Usage:
  python modules/neuron_neuroblast_expression_scatter.py \
    --batch-summary results/enrichment_results/batch_summary_20261115_final_genes_to_run_on_cortex.csv \
    --h5ad data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad \
    --gene-lists "ASD*" autism_strong --label cortex_v3 --title "Cortex (V3)"
"""

try:
    from modules import svg_export  # noqa: F401  (every .png is also saved as .svg)
except ImportError:
    import svg_export  # noqa: F401

import argparse
import fnmatch
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

TARGET_SUM = 1e4
GROUP_COLORS = {"Neuroblast only": "#2e9461", "Neuron only": "#2f62e0", "both": "#d07a2a"}


def log(msg):
    print(msg, flush=True)


def stem(name) -> str:
    s = str(name)
    return s[:-4] if s.lower().endswith(".csv") else s


def split_genes(s) -> list[str]:
    if pd.isna(s) or not str(s).strip():
        return []
    return [g.strip() for g in str(s).replace(",", ";").split(";") if g.strip()]


# ---------------------------------------------------------------- genes
def leading_groups(summary_path, patterns, column, cond_y, cond_x) -> pd.DataFrame:
    df = pd.read_csv(summary_path)
    df["_list"] = df["gene_list_file_name"].map(stem)
    lists = sorted({l for l in df["_list"].unique()
                    if any(fnmatch.fnmatchcase(l, p) for p in patterns)})
    if not lists:
        raise ValueError(f"no gene list matches {patterns} in {summary_path}")
    log(f"  gene lists: {', '.join(lists)}")
    df = df[df["_list"].isin(lists) & (df["column_condition_title"].astype(str) == column)]
    lead_col = "lead_genes" if "lead_genes" in df.columns else "Lead_genes"
    where: dict[str, dict[str, set]] = {}
    for _, r in df.iterrows():
        cond = str(r["column_condition_value"])
        if cond not in (cond_y, cond_x):
            continue
        for g in split_genes(r[lead_col]):
            where.setdefault(g, {cond_y: set(), cond_x: set()})[cond].add(r["_list"])
    rows = []
    for g, d in where.items():
        in_y, in_x = bool(d[cond_y]), bool(d[cond_x])
        rows.append({"gene": g,
                     "group": "both" if in_y and in_x else f"{cond_y} only" if in_y
                     else f"{cond_x} only",
                     f"leading_in_{cond_y}": "; ".join(sorted(d[cond_y])),
                     f"leading_in_{cond_x}": "; ".join(sorted(d[cond_x]))})
    out = pd.DataFrame(rows)
    log("  " + ", ".join(f"{k}: {v}" for k, v in out["group"].value_counts().items()))
    return out


# ---------------------------------------------------------------- expression
def class_stats(h5ad, genes, classes, args) -> pd.DataFrame:
    """Per class x gene: n cells, % expressing, median and mean log1p CP10k
    (over the expressing cells and over all cells). The selected genes' values
    are kept per class (float32) for the medians."""
    import anndata as ad
    a = ad.read_h5ad(h5ad, backed="r")
    obs = a.obs
    cls = obs[args.class_col].astype(str).to_numpy()
    keep = np.isin(cls, classes)
    if args.chemistry:
        keep &= (obs[args.chemistry_col].astype(str) == args.chemistry).to_numpy()
    rows = np.flatnonzero(keep)
    sym = (a.var[args.sym_col].astype(str) if args.sym_col in a.var.columns
           else pd.Series(a.var_names, index=a.var_names)).to_numpy()
    pos = {}
    for i, s in enumerate(sym):
        pos.setdefault(s, i)
    present = [g for g in genes if g in pos]
    miss = [g for g in genes if g not in pos]
    if miss:
        log(f"  not in the h5ad ({len(miss)}): {', '.join(miss[:20])}{' ...' if len(miss) > 20 else ''}")
    cols = np.array([pos[g] for g in present])
    log(f"  {rows.size:,} cells ({', '.join(f'{c} {int((cls[rows] == c).sum()):,}' for c in classes)}), "
        f"{len(present)} genes")
    blocks = {c: [] for c in classes}
    done = 0
    for lo in range(0, a.n_obs, args.chunk):
        hi = min(lo + args.chunk, a.n_obs)
        k0, k1 = np.searchsorted(rows, [lo, hi])
        if k0 == k1:
            continue
        r = rows[k0:k1]
        x = a.X[lo:hi]
        x = (sp.csr_matrix(x) if not sp.issparse(x) else x.tocsr())[r - lo]
        tot = np.asarray(x.sum(axis=1)).ravel()
        sub = x[:, cols].toarray().astype(np.float64)
        lx = np.log1p(sub / np.maximum(tot, 1)[:, None] * TARGET_SUM)
        for c in classes:
            m = cls[r] == c
            if m.any():
                blocks[c].append(lx[m].astype(np.float32))
        done += r.size
        if (lo // args.chunk) % 20 == 0:
            log(f"    {done:,}/{rows.size:,} cells")
    a.file.close()
    out = pd.DataFrame({"gene": present})
    for c in classes:
        L = (np.vstack(blocks[c]) if blocks[c]
             else np.zeros((0, len(present)), dtype=np.float32))
        n = L.shape[0]
        expressing = L > 0
        nz = expressing.sum(0)
        out[f"n_cells_{c}"] = n
        out[f"pct_expressing_{c}"] = 100 * nz / max(n, 1)
        out[f"median_expr_expressing_{c}"] = [
            float(np.median(L[expressing[:, j], j])) if nz[j] else np.nan
            for j in range(L.shape[1])]
        out[f"median_expr_all_{c}"] = np.median(L, axis=0) if n else np.nan
        out[f"mean_expr_expressing_{c}"] = np.where(nz > 0, L.sum(0) / np.maximum(nz, 1), np.nan)
        out[f"mean_expr_all_{c}"] = L.mean(0) if n else np.nan
        del L, expressing
    return out


# ---------------------------------------------------------------- plot
def scatter(tab, xcol, ycol, cond_x, cond_y, what, title, n_label, path):
    d = tab.dropna(subset=[xcol, ycol])
    x, y = d[xcol].to_numpy(float), d[ycol].to_numpy(float)
    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    lo = min(x.min(), y.min())
    hi = max(x.max(), y.max())
    pad = 0.05 * (hi - lo)
    lim = (lo - pad, hi + pad)
    ax.plot(lim, lim, ls="--", color="#5b6472", lw=1.4, label="y = x", zorder=1)
    # least-squares fit with a 95% confidence band
    fit = stats.linregress(x, y)
    xs = np.linspace(x.min(), x.max(), 100)
    n = len(x)
    se = np.sqrt(np.sum((y - (fit.intercept + fit.slope * x)) ** 2) / (n - 2))
    band = stats.t.ppf(0.975, n - 2) * se * np.sqrt(1 / n + (xs - x.mean()) ** 2
                                                   / np.sum((x - x.mean()) ** 2))
    yfit = fit.intercept + fit.slope * xs
    ax.fill_between(xs, yfit - band, yfit + band, color="#d73a3a", alpha=0.15, lw=0, zorder=1)
    ax.plot(xs, yfit, color="#d0342c", lw=1.8, label="Regression fit", zorder=2)
    for grp, col in GROUP_COLORS.items():
        g = d[d["group"] == grp]
        if g.empty:
            continue
        diff = (g[ycol] - g[xcol]).median()
        ax.scatter(g[xcol], g[ycol], s=30, color=col, alpha=0.75, edgecolor="white",
                   lw=0.4, zorder=3,
                   label=f"{grp} (n={len(g)}, median {cond_y} - {cond_x} {diff:+.2g})")
    # label the genes furthest from the fit
    resid = np.abs(y - (fit.intercept + fit.slope * x))
    ax.set_xlim(lim), ax.set_ylim(lim)
    fig.canvas.draw()
    placed = []   # label boxes in display pixels, so labels do not cover each other
    offsets = [(10, 10), (10, -18), (-45, 10), (-45, -18), (10, 28), (-45, 28),
               (10, -36), (-45, -36), (30, 0), (-65, 0)]
    for i in np.argsort(resid)[::-1][:n_label]:
        r = d.iloc[i]
        px, py = ax.transData.transform((r[xcol], r[ycol]))
        w = 7.5 * len(str(r["gene"])) + 10
        for ox, oy in offsets:
            box = (px + ox * 1.4, py + oy * 1.4, w * 1.4, 22 * 1.4)
            if not any(abs(box[0] - b[0]) < max(box[2], b[2]) and abs(box[1] - b[1]) < 22 * 1.4
                       for b in placed):
                break
        placed.append(box)
        ax.annotate(r["gene"], (r[xcol], r[ycol]), xytext=(ox, oy), textcoords="offset points",
                    fontsize=8.5, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.25", fc="#fff4d6", ec="#e0a030", lw=0.8),
                    arrowprops=dict(arrowstyle="->", color="#b0701a", lw=0.8), zorder=4)
    r_, p_ = stats.pearsonr(x, y)
    ptxt = "p < 0.001" if p_ < 0.001 else f"p = {p_:.3f}"
    ax.text(0.04, 0.96, f"Pearson r = {r_:.3f}\n{ptxt}\n{n} genes", transform=ax.transAxes,
            va="top", fontsize=10, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="#c8cdd6"))
    ax.set_xlim(lim), ax.set_ylim(lim)
    ax.set_xlabel(f"{cond_x} {what}", fontsize=11, fontweight="bold")
    ax.set_ylabel(f"{cond_y} {what}", fontsize=11, fontweight="bold")
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.legend(loc="lower right", fontsize=8, frameon=True)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description="Neuron vs Neuroblast expression of leading genes.")
    p.add_argument("--batch-summary", required=True)
    p.add_argument("--h5ad", required=True, help="Raw counts in X.")
    p.add_argument("--gene-lists", nargs="+", default=["ASD*", "autism_strong"],
                   help="Gene list file name stems; a trailing * matches a prefix.")
    p.add_argument("--label", required=True)
    p.add_argument("--title", default=None, help="Dataset name in the plot titles.")
    p.add_argument("--column", default="CellClass")
    p.add_argument("--condition-y", default="Neuron")
    p.add_argument("--condition-x", default="Neuroblast")
    p.add_argument("--class-col", default="CellClass")
    p.add_argument("--chemistry", default="v3", help="'' for all cells.")
    p.add_argument("--chemistry-col", default="Chemistry")
    p.add_argument("--sym-col", default="Gene")
    p.add_argument("--median-over", choices=["expressing", "all"], default="expressing")
    p.add_argument("--n-label", type=int, default=6, help="Genes labelled (furthest from the fit).")
    p.add_argument("--chunk", type=int, default=20000)
    p.add_argument("--output-dir",
                   default="results/additional_analyses/neuron_neuroblast_expression_scatter")
    args = p.parse_args()
    cy, cx = args.condition_y, args.condition_x
    out = Path(args.output_dir) / args.label
    out.mkdir(parents=True, exist_ok=True)
    title = args.title or args.label

    log(f"Leading genes: {args.batch_summary}")
    groups = leading_groups(args.batch_summary, args.gene_lists, args.column, cy, cx)
    log(f"Expression: {args.h5ad}")
    st = class_stats(args.h5ad, groups["gene"].tolist(), [cy, cx], args)
    tab = groups.merge(st, on="gene", how="left")
    tab.to_csv(out / "gene_stats.csv", index=False)

    scatter(tab, f"pct_expressing_{cx}", f"pct_expressing_{cy}", cx, cy,
            "fraction expressing (%)",
            f"{title}: {cy} vs {cx} (fraction expressing)", args.n_label,
            out / "scatter_pct_expressing.png")
    m = args.median_over
    scatter(tab, f"median_expr_{m}_{cx}", f"median_expr_{m}_{cy}", cx, cy,
            "median expression" + (" (expressing cells)" if m == "expressing" else ""),
            f"{title}: {cy} vs {cx} (median expression)", args.n_label,
            out / "scatter_median_expression.png")
    log(f"Outputs: {out}")


if __name__ == "__main__":
    main()
