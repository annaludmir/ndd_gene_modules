"""
gsea_heatmap_followup.py

GSEA NES heatmaps in two steps, drawn as in gsea_heatmap.py:

1. primary.png: the primary summaries only (e.g. Cortex V3 and All layers V3),
   every column (or --columns), each column one block per summary.
2. followup_<Column>.png, one per column with a significant result in step 1:
   only the gene lists and conditions significant in that column in at least
   one primary summary, and every summary side by side, primary and the rest
   (e.g. Cortex V3 / V2, All V3 / V2, Wang et al. T1, Wang et al. T2+3), in the
   order of --batch-summaries. Where a summary lacks a condition, its
   substitute from --substitutes (e.g. Wang T2+3 has no CellClass: Subclass
   IPC-EN for Neuronal IPC) is shown in its place, marked with a dagger and
   listed under the figure and in substitutes_used.csv. A summary with none of
   the conditions and no substitute is left out of that figure.

Significant: FDR_qval_BH < --sig-q (0.05) and NES > --sig-nes (1.5), i.e. the
positive side of the batch summaries' is_significant.

Inputs:
  --batch-summaries  every summary, each =Label (the label under its block),
                     in the order the blocks are drawn
  --primary          the labels of the primary summaries (step 1)
  --gene-lists       optional: only these lists (file name, optional =Row label)
  --columns          optional: only these columns, in this order

Outputs (--output-dir): primary.png, followup_<Column>.png (+ .pdf, .svg), and
significant_primary.csv (the significant results of step 1).

Usage:
  python modules/gsea_heatmap_followup.py \
    --batch-summaries "cortex_v3.csv=Cortex V3" "cortex_v2.csv=Cortex V2" \
                      "all_v3.csv=All V3" "all_v2.csv=All V2" \
                      "wang_t1.csv=Wang T1" "wang_t23.csv=Wang T2+3" \
    --primary "Cortex V3" "All V3" --output-dir results/additional_analyses/gsea_heatmap_followup
"""

try:
    from modules import svg_export  # noqa: F401  (every .png is also saved as .svg)
except ImportError:
    import svg_export  # noqa: F401

import argparse
import re
from pathlib import Path

import pandas as pd
import yaml

from gsea_heatmap import load, plot, split_label, stem


def row_labels(df: pd.DataFrame, lists: list[str], names: dict) -> list[tuple[str, str]]:
    n = (df.dropna(subset=["num_genes_in_gene_list"]).groupby("_list")["num_genes_in_gene_list"]
         .first() if "num_genes_in_gene_list" in df.columns else pd.Series(dtype=float))
    out = []
    for l in lists:
        lab = names.get(l, l)
        if l in n.index and pd.notna(n[l]):
            lab = f"{lab}\n(n={int(n[l])})"
        out.append((l, lab))
    return out


def main():
    ap = argparse.ArgumentParser(description="Primary GSEA heatmap + follow-up per significant column.")
    ap.add_argument("--batch-summaries", nargs="+", required=True,
                    help="All summaries, each path=Label, in block order.")
    ap.add_argument("--primary", nargs="+", required=True,
                    help="Labels of the primary summaries (e.g. 'Cortex V3' 'All V3').")
    ap.add_argument("--gene-lists", nargs="+", default=None)
    ap.add_argument("--columns", nargs="+", default=None)
    ap.add_argument("--sig-q", type=float, default=0.05)
    ap.add_argument("--sig-nes", type=float, default=1.5)
    ap.add_argument("--nes-cutoff", type=float, default=1.5,
                    help="Black border: NES above this and FDR < 0.01 (as gsea_heatmap.py).")
    ap.add_argument("--trend-q", type=float, default=0.25)
    ap.add_argument("--vmax", type=float, default=3.0)
    ap.add_argument("--substitutes", default=None,
                    help="YAML: per summary label, column, condition -> 'column: condition' "
                         "shown instead when the summary lacks it (e.g. "
                         "config_files/gsea_heatmap_substitutes.yaml).")
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args()

    labels = [split_label(s)[1] for s in args.batch_summaries]
    if any(l is None for l in labels):
        ap.error("every --batch-summaries entry needs =Label")
    missing = [p for p in args.primary if p not in labels]
    if missing:
        ap.error(f"--primary labels not in --batch-summaries: {missing}")
    df = load(args.batch_summaries)
    df["_sub"] = df["_summary"]                       # always one block per summary
    df["NES"] = pd.to_numeric(df["NES"], errors="coerce")
    df["FDR_qval_BH"] = pd.to_numeric(df["FDR_qval_BH"], errors="coerce")

    names = {}
    if args.gene_lists:
        keep = []
        for g in args.gene_lists:
            name, lab = split_label(g)
            keep.append(stem(name))
            if lab:
                names[stem(name)] = lab
        df = df[df["_list"].isin(keep)]
        list_order = [l for l in keep if l in set(df["_list"])]
    else:
        list_order = sorted(df["_list"].unique())
    if args.columns:
        df = df[df["column_condition_title"].isin(args.columns)]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    prim = df[df["_summary"].isin(args.primary)]
    if prim.empty:
        raise ValueError("no rows in the primary summaries (after --gene-lists / --columns)")
    col_order = args.columns or list(dict.fromkeys(prim["column_condition_title"]))
    cond_order = {t: list(dict.fromkeys(df.loc[df["column_condition_title"] == t,
                                               "column_condition_value"]))
                  for t in df["column_condition_title"].unique()}

    # 1. primary heatmap: every column, one block per primary summary
    groups = []
    for t in col_order:
        for s in args.primary:
            present = set(prim.loc[(prim["column_condition_title"] == t) & (prim["_summary"] == s),
                                   "column_condition_value"])
            conds = [c for c in cond_order.get(t, []) if c in present]
            if conds:
                groups.append((t, s, conds))
    rows = row_labels(df, [l for l in list_order if l in set(prim["_list"])], names)
    print(f"\nPrimary: {len(rows)} gene lists, {len(col_order)} columns")
    plot(df, rows, groups, args.nes_cutoff, args.trend_q, args.vmax,
         f"{' and '.join(args.primary)}", out / "primary.png")

    # 2. significant results of the primary summaries, per column
    sig = prim[(prim["FDR_qval_BH"] < args.sig_q) & (prim["NES"] > args.sig_nes)]
    sig[["_summary", "_list", "column_condition_title", "column_condition_value", "NES",
         "FDR_qval_BH"]].rename(columns={"_summary": "summary", "_list": "gene_list"}) \
        .sort_values(["column_condition_title", "gene_list", "column_condition_value"]) \
        .to_csv(out / "significant_primary.csv", index=False)
    print(f"\nSignificant in the primary summaries (FDR < {args.sig_q:g}, NES > {args.sig_nes:g}): "
          f"{len(sig)} results in {sig['column_condition_title'].nunique()} columns")
    subs = {}
    if args.substitutes:
        raw = yaml.safe_load(open(args.substitutes)) or {}
        subs = {str(s): {str(c): {str(k): str(v) for k, v in (m or {}).items()}
                         for c, m in (cols or {}).items()} for s, cols in raw.items()}
    order = labels                                   # blocks in --batch-summaries order
    used = []
    for t in [c for c in col_order if c in set(sig["column_condition_title"])]:
        st = sig[sig["column_condition_title"] == t]
        conds = [c for c in cond_order[t] if c in set(st["column_condition_value"])]
        lists = [l for l in list_order if l in set(st["_list"])]
        groups, extra, marks, notes = [], [], set(), {}
        for s in order:
            have = set(df.loc[(df["column_condition_title"] == t) & (df["_summary"] == s),
                              "column_condition_value"])
            # a condition missing here: its substitute in this summary, if one is set
            for c in conds:
                spec = subs.get(s, {}).get(t, {}).get(c)
                if c in have or not spec:
                    continue
                s_col, s_cond = [x.strip() for x in spec.split(":", 1)]
                r = df[(df["_summary"] == s) & (df["column_condition_title"] == s_col)
                       & (df["column_condition_value"] == s_cond)].copy()
                if r.empty:
                    print(f"  {t} / {c}: substitute {s_col}: {s_cond} not in {s}")
                    continue
                r["column_condition_title"], r["column_condition_value"] = t, c
                extra.append(r)
                marks |= {(l, t, s, c) for l in r["_list"]}
                notes.setdefault(s, []).append(f"{c} = {s_col} {s_cond}")
                used.append({"column": t, "condition": c, "summary": s,
                             "substitute_column": s_col, "substitute_condition": s_cond})
                have.add(c)
            if have & set(conds):
                groups.append((t, s, conds))
            else:
                print(f"  {t}: no {', '.join(conds)} in {s} (and no substitute) -> left out")
        print(f"  {t}: {len(lists)} gene lists x {len(conds)} conditions, {len(groups)} summaries"
              + (f", substitutes in {', '.join(notes)}" if notes else ""))
        note = ("\n".join(["† substitute (the dataset has no such condition):"]
                          + [f"   {s}: {'; '.join(v)}" for s, v in notes.items()])
                if notes else None)
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", t)
        plot(pd.concat([df] + extra, ignore_index=True) if extra else df,
             row_labels(df, lists, names), groups, args.nes_cutoff, args.trend_q, args.vmax,
             f"{t}: significant in {' / '.join(args.primary)}, in every dataset",
             out / f"followup_{safe}.png", marks=marks, note=note)
    if used:
        pd.DataFrame(used).to_csv(out / "substitutes_used.csv", index=False)


if __name__ == "__main__":
    main()
