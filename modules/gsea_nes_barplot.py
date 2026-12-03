"""
gsea_nes_barplot.py

Grouped bar plot of GSEA NES from batch summaries: one group of bars per
condition (e.g. Neuron, Neuroblast) x batch summary (e.g. All layers,
Cortex), one bar per gene list, a star above the bar for significance
(FDR_qval_BH of the batch summary: ** < 0.01, * < 0.05), and a dashed line
at --nes-line. The groups of one condition sit next to each other, with a
gap between conditions.

Inputs (as for gsea_heatmap.py):
  --batch-summaries  batch summary CSVs, each =Label; the label goes under
                     the condition name ("Neuron\\n(Cortex)").
  --gene-lists       gene lists in legend / bar order: the file name as in
                     gene_list_file_name (with or without .csv), optionally
                     =Legend label (e.g. autism_strong=ASD_SFARI_1).
  --column / --conditions   e.g. CellClass, Neuron Neuroblast.
  --colors           one colour per gene list (default: dark-to-light reds,
                     then blue, as in the reference figure).

Output: --output (.png and .pdf).

Usage:
  python modules/gsea_nes_barplot.py \
    --batch-summaries "results/.../all_layers.csv=All layers" "results/.../cortex.csv=Cortex" \
    --gene-lists ASD_HC autism_strong=ASD_SFARI_1 ASD_SFARI_2 ASD_SFARI_3 ASD_SFARI_syndromic \
    --conditions Neuron Neuroblast --output results/.../nes_barplot.png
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

DEFAULT_COLORS = ["#8b2a2e", "#b23b3b", "#cf6262", "#e9a7a7", "#4a72a8",
                  "#7fa3cf", "#5a9e6f", "#a0a0a0"]
BAR_W = 0.8          # width of one group, in x units (group spacing 1)
COND_GAP = 0.8       # extra space between conditions


def split_label(item: str) -> tuple[str, str | None]:
    if "=" in item:
        a, b = item.split("=", 1)
        return a.strip(), b.strip()
    return item.strip(), None


def stem(name) -> str:
    s = str(name)
    return s[:-4] if s.lower().endswith(".csv") else s


def stars(q) -> str:
    if pd.isna(q):
        return ""
    return "**" if q < 0.01 else "*" if q < 0.05 else ""


def main():
    ap = argparse.ArgumentParser(description="GSEA NES grouped bar plot.")
    ap.add_argument("--batch-summaries", nargs="+", required=True,
                    help="Batch summary CSVs, each =Label.")
    ap.add_argument("--gene-lists", nargs="+", required=True,
                    help="Gene lists in bar order, each optionally =Legend label.")
    ap.add_argument("--column", default="CellClass")
    ap.add_argument("--conditions", nargs="+", default=["Neuron", "Neuroblast"])
    ap.add_argument("--colors", nargs="+", default=None,
                    help="One colour per gene list (hex).")
    ap.add_argument("--nes-line", type=float, default=1.5)
    ap.add_argument("--title", default=None)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    frames, summaries = [], []
    for it in args.batch_summaries:
        path, label = split_label(it)
        label = label or Path(path).stem
        df = pd.read_csv(path)
        df["_summary"] = label
        frames.append(df)
        summaries.append(label)
        print(f"  {label}: {path} ({len(df):,} rows)")
    df = pd.concat(frames, ignore_index=True)
    df["_list"] = df["gene_list_file_name"].map(stem)
    df = df[df["column_condition_title"].astype(str) == args.column]
    df["column_condition_value"] = df["column_condition_value"].astype(str)

    lists = [split_label(g) for g in args.gene_lists]
    lists = [(stem(n), lab or stem(n)) for n, lab in lists]
    colors = args.colors or DEFAULT_COLORS
    if len(colors) < len(lists):
        colors = (colors * len(lists))[:len(lists)]

    # x positions: groups (condition, summary), a gap between conditions
    groups, xs, x = [], [], 0.0
    for ci, cond in enumerate(args.conditions):
        if ci:
            x += COND_GAP
        for s in summaries:
            groups.append((cond, s))
            xs.append(x)
            x += 1
    w = BAR_W / len(lists)

    fig, ax = plt.subplots(figsize=(max(7, 1.5 * len(groups) + 2), 4.8))
    top, missing = 0.0, []
    for k, (name, lab) in enumerate(lists):
        for (cond, s), gx in zip(groups, xs):
            r = df[(df["_list"] == name) & (df["_summary"] == s)
                   & (df["column_condition_value"] == cond)]
            if r.empty or pd.isna(r.iloc[0]["NES"]):
                missing.append(f"{name} / {s} / {cond}")
                continue
            nes, q = float(r.iloc[0]["NES"]), r.iloc[0]["FDR_qval_BH"]
            bx = gx - BAR_W / 2 + (k + 0.5) * w
            ax.bar(bx, nes, width=w, color=colors[k], edgecolor="none",
                   label=lab if (cond, s) == groups[0] else None)
            st = stars(q)
            if st:
                ax.text(bx, nes + (0.03 if nes >= 0 else -0.03), st, ha="center",
                        va="bottom" if nes >= 0 else "top", fontsize=10)
            top = max(top, nes)
    if missing:
        print(f"  [warning] not in the batch summaries: {missing}")
    # legend entries for lists with no bar in the first group
    handles, labels = ax.get_legend_handles_labels()
    have = set(labels)
    for k, (_, lab) in enumerate(lists):
        if lab not in have:
            handles.append(plt.Rectangle((0, 0), 1, 1, color=colors[k]))
            labels.append(lab)
    order = [labels.index(lab) for _, lab in lists]
    ax.legend([handles[i] for i in order], [labels[i] for i in order],
              loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=len(lists),
              frameon=False, fontsize=9)

    ax.axhline(args.nes_line, color="#666", ls="--", lw=0.9)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(xs, [f"{c}\n({s})" for c, s in groups], fontsize=9)
    ax.set_xlim(xs[0] - 0.6, xs[-1] + 0.6)
    ax.set_ylim(min(0, ax.get_ylim()[0]), max(top, args.nes_line) * 1.18)
    ax.set_ylabel("NES")
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(1.0, -0.16, "* FDR<0.05, ** FDR<0.01", transform=ax.transAxes,
            ha="right", va="top", fontsize=8, color="#666")
    if args.title:
        ax.set_title(args.title, fontsize=11, fontweight="bold", pad=28)
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out} (+ .pdf)")


if __name__ == "__main__":
    main()
