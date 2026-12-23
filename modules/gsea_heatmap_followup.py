"""
gsea_heatmap_followup.py

GSEA NES heatmaps in two steps, drawn as in gsea_heatmap.py, per gene list group
(--gene-list-groups, e.g. microcephaly, ASD, ASD_Satterstrom, MoodDisorders,
Others; without it, all gene lists form one group):

1. primary/<group>/primary_<group>_<Column>.png: the primary summaries only
   (e.g. Cortex V3 and All layers V3), one figure per group and column: the
   group's gene lists as rows, the column's conditions in one block per primary
   summary.
2. followup/<group>/followup_<gene list>.png, one per gene list with a
   significant result in step 1: a row per column: condition significant for
   that gene list in at least one primary summary, a column per summary (every
   --batch-summaries entry, in that order: e.g. Cortex V3 / V2, All V3 / V2,
   Wang T1, Wang T2+3, Lattke T1). Where a summary lacks a condition, its
   substitute from --substitutes (e.g. Wang T2+3 has no CellClass: Subclass
   IPC-EN for Neuronal IPC) is shown in its place, marked with a dagger and
   listed under the figure and in substitutes_used.csv; with no substitute the
   cell is left empty.

Significant: FDR_qval_BH < --sig-q (0.05) and NES > --sig-nes (1.5), i.e. the
positive side of the batch summaries' is_significant.

Inputs:
  --batch-summaries   every summary, each path[::scope]=Label, in the order of
                      the columns. ::scope keeps only the runs of that scope of a
                      folder script's summary (Cortex, Cell Phase, All Layers,
                      All Layers Cell Phase; "... v2" runs included); entries
                      may share a label (e.g. final_genes and ID_SYNDD files)
  --primary           the labels of the primary summaries (step 1)
  --gene-list-groups  optional YAML: group -> gene lists (file name, optional
                      =Label, or re:<regex> for every matching list), e.g.
                      config_files/gsea_heatmap_gene_list_groups.yaml
  --columns           optional: only these columns, in this order
  --substitutes       optional YAML, e.g. config_files/gsea_heatmap_substitutes.yaml
  --followup-exclude  summary labels in the primary figures only (e.g. 'All V3'
                      'All V2'): not in the follow-up, nor making its rows
  --followup-exclude-columns  columns in the primary figures only (e.g.
                      Proliferation_CellCycle)
  --followup-separate columns whose follow-up rows get their own figure,
                      followup_<gene list>_<Column>.png (e.g. CellCyclePhase).
                      Each follow-up figure shows only the datasets with data
                      for its rows.
  --opposite-from     labels of the other datasets (e.g. 'Wang T1' 'Lattke T1'
                      'Wang T2+3'): step 3.

3. opposite/<group>/opposite_<gene list>.png, the other way round: one per gene
   list with a significant result in an --opposite-from dataset, a row per such
   column: condition, the same datasets as in step 2. A row is named as in our
   data where it can be: the same column: condition, or the one whose substitute
   it is (e.g. Lattke InhibitoryGroup: IN_SST -> InhibitorySubtype: MGE); else
   by the dataset's own name (our datasets then have no cell there). Rows in
   --followup-exclude-columns are left out, --followup-separate ones get a
   figure of their own, as in step 2.

Outputs (--output-dir): the figures above (+ .pdf, .svg), significant_primary.csv
(the significant results of step 1), significant_opposite.csv (of step 3,
with the row each result is shown in) and substitutes_used.csv.

Usage:
  python modules/gsea_heatmap_followup.py \
    --batch-summaries "cortex_v3.csv=Cortex V3" "cortex_v2.csv=Cortex V2" \
                      "all_v3.csv=All V3" "all_v2.csv=All V2" \
                      "wang_t1.csv=Wang T1" "wang_t23.csv=Wang T2+3" \
    --primary "Cortex V3" "All V3" \
    --gene-list-groups config_files/gsea_heatmap_gene_list_groups.yaml \
    --output-dir results/additional_analyses/gsea_heatmap_followup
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

from gsea_heatmap import plot, split_label, stem

DATASET = "Dataset"          # the single column block of the follow-up figures


def safe(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s)).strip("_")


def gene_count(df: pd.DataFrame) -> dict:
    if "num_genes_in_gene_list" not in df.columns:
        return {}
    n = pd.to_numeric(df["num_genes_in_gene_list"], errors="coerce")
    return n.groupby(df["_list"]).first().dropna().astype(int).to_dict()


def load_scoped(items: list[str]) -> pd.DataFrame:
    """Batch summaries, each path[::scope]=Label. With ::scope only the runs of
    that scope: run_name ending in "<gene list> <scope>" (or "... <scope> v2"),
    as the folder scripts name them, e.g. "autism_strong All Layers v2"; so
    "Cell Phase" is not "All Layers Cell Phase". Several entries may share a
    label (e.g. two folders of gene lists of the same run)."""
    frames = []
    for item in items:
        path, label = split_label(item)
        path, _, scope = path.partition("::")
        d = pd.read_csv(path)
        d["_list"] = d["gene_list_file_name"].map(stem)
        if scope:
            rn = d["run_name"].astype(str).str.strip()
            ends = [f"{l} {scope.strip()}" for l in d["_list"]]
            keep = [r.endswith(e) or r.endswith(e + " v2") for r, e in zip(rn, ends)]
            d = d[keep]
        # the same run more than once in one summary (e.g. built from the run
        # folders of two days): keep the newest, by the date in its folder name
        key = ["_list", "column_condition_title", "column_condition_value"]
        if d.duplicated(key).any():
            src = d.get("enrichment_config_path", pd.Series("", index=d.index)).astype(str)
            d = d.assign(_date=src.str.extract(r"_threshold_[^/]*_(\d{8})(?:/|$)")[0].fillna(""))
            n0 = len(d)
            d = d.sort_values("_date", kind="stable").drop_duplicates(key, keep="last")
            runs = d.loc[:, "_date"].value_counts().to_dict()
            print(f"  [warning] {path}{' [' + scope + ']' if scope else ''}: {n0 - len(d)} rows "
                  f"of the same gene list x condition more than once; kept the newest run "
                  f"(run dates kept: {runs})")
            d = d.drop(columns="_date")
        d["_summary"] = label
        print(f"  {path}{' [' + scope + ']' if scope else ''}: {len(d):,} rows, "
              f"{d['_list'].nunique()} gene lists -> {label}")
        if d.empty:
            print(f"  [warning] no rows for {item}")
        frames.append(d)
    df = pd.concat(frames, ignore_index=True)
    df["column_condition_title"] = df["column_condition_title"].astype(str)
    df["column_condition_value"] = df["column_condition_value"].astype(str)
    dup = df.duplicated(["_summary", "_list", "column_condition_title", "column_condition_value"])
    if dup.any():
        ex = df[dup].iloc[0]
        raise ValueError(f"{ex['_summary']}: {ex['_list']} / {ex['column_condition_title']}: "
                         f"{ex['column_condition_value']} more than once; give each file a "
                         "::scope (e.g. ::Cortex) or separate labels")
    return df


def read_groups(path: str | None, all_lists: list[str]) -> tuple[dict, dict]:
    """group -> gene lists (in order), and gene list -> label."""
    if not path:
        return {"all": all_lists}, {}
    raw = yaml.safe_load(open(path)) or {}
    groups, names, missing = {}, {}, []
    for g, items in raw.items():
        keep = []
        for it in items or []:
            name, lab = split_label(str(it))
            if name.startswith("re:"):               # every gene list matching a regex
                hits = [l for l in all_lists if re.search(name[3:], l)]
                if not hits:
                    missing.append(name)
                keep += [l for l in hits if l not in keep]
                continue
            name = stem(name)
            if lab:
                names[name] = lab
            (keep if name in all_lists else missing).append(name)
        if keep:
            groups[str(g)] = keep
    if missing:
        print(f"  [warning] gene lists of {path} not in the batch summaries: {missing}")
    left = [l for l in all_lists if not any(l in v for v in groups.values())]
    if left:
        print(f"  Gene lists in no group (left out): {left}")
    return groups, names


def main():
    ap = argparse.ArgumentParser(description="Primary GSEA heatmaps + follow-up per significant gene list.")
    ap.add_argument("--batch-summaries", nargs="+", required=True,
                    help="All summaries, each path=Label, in column order.")
    ap.add_argument("--primary", nargs="+", required=True,
                    help="Labels of the primary summaries (e.g. 'Cortex V3' 'All V3').")
    ap.add_argument("--gene-list-groups", default=None,
                    help="YAML: group -> gene lists (NAME[=Label]); one set of figures per group.")
    ap.add_argument("--columns", nargs="+", default=None)
    ap.add_argument("--sig-q", type=float, default=0.05)
    ap.add_argument("--sig-nes", type=float, default=1.5)
    ap.add_argument("--nes-cutoff", type=float, default=1.5,
                    help="Black border: NES above this and FDR < 0.01 (as gsea_heatmap.py).")
    ap.add_argument("--vmax", type=float, default=3.0)
    ap.add_argument("--substitutes", default=None,
                    help="YAML: per summary label, column, condition -> 'column: condition' "
                         "shown instead when the summary lacks it (e.g. "
                         "config_files/gsea_heatmap_substitutes.yaml).")
    ap.add_argument("--followup-exclude", nargs="+", default=[],
                    help="Summary labels left out of the follow-up figures (still in the "
                         "primary ones), e.g. 'All V3' 'All V2'; their significant results "
                         "do not make follow-up rows either.")
    ap.add_argument("--followup-exclude-columns", nargs="+", default=[],
                    help="Columns left out of the follow-up figures (still in the primary "
                         "ones), e.g. Proliferation_CellCycle.")
    ap.add_argument("--followup-separate", nargs="+", default=[],
                    help="Columns whose follow-up rows get a figure of their own "
                         "(followup_<list>_<Column>.png), e.g. CellCyclePhase.")
    ap.add_argument("--opposite-from", nargs="+", default=[],
                    help="Labels of the other datasets (e.g. 'Wang T1' 'Lattke T1' 'Wang T2+3'): "
                         "opposite/<group>/: per gene list, their significant results in "
                         "every follow-up dataset.")
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args()

    labels = [split_label(s)[1] for s in args.batch_summaries]
    if any(l is None for l in labels):
        ap.error("every --batch-summaries entry needs =Label")
    labels = list(dict.fromkeys(labels))            # entries may share a label
    missing = [p for p in args.primary if p not in labels]
    if missing:
        ap.error(f"--primary labels not in --batch-summaries: {missing}")
    missing = [p for p in args.opposite_from if p not in labels]
    if missing:
        ap.error(f"--opposite-from labels not in --batch-summaries: {missing}")
    df = load_scoped(args.batch_summaries)
    df["_sub"] = df["_summary"]                       # always one block per summary
    df["NES"] = pd.to_numeric(df["NES"], errors="coerce")
    df["FDR_qval_BH"] = pd.to_numeric(df["FDR_qval_BH"], errors="coerce")
    if args.columns:
        df = df[df["column_condition_title"].isin(args.columns)]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    groups_of, names = read_groups(args.gene_list_groups, sorted(df["_list"].unique()))
    n_genes = gene_count(df)

    def row_label(l):
        lab = names.get(l, l)
        return f"{lab}\n(n={n_genes[l]})" if l in n_genes else lab

    prim = df[df["_summary"].isin(args.primary)]
    if prim.empty:
        raise ValueError("no rows in the primary summaries (after --columns)")
    col_order = args.columns or list(dict.fromkeys(prim["column_condition_title"]))
    cond_order = {t: list(dict.fromkeys(df.loc[df["column_condition_title"] == t,
                                               "column_condition_value"]))
                  for t in df["column_condition_title"].unique()}

    # 1. primary: per group and column, one block per primary summary
    for grp, lists in groups_of.items():
        lists = [l for l in lists if l in set(prim["_list"])]
        if not lists:
            continue
        print(f"\nPrimary, {grp}: {len(lists)} gene lists")
        for t in col_order:
            blocks = []
            for s in args.primary:
                present = set(prim.loc[(prim["column_condition_title"] == t)
                                       & (prim["_summary"] == s), "column_condition_value"])
                conds = [c for c in cond_order.get(t, []) if c in present]
                if conds:
                    blocks.append((t, s, conds))
            if blocks:
                plot(df, [(l, row_label(l)) for l in lists], blocks, args.nes_cutoff,
                     args.vmax, f"{grp}: {t} ({' and '.join(b[1] for b in blocks)})",
                     out / "primary" / safe(grp) / f"primary_{safe(grp)}_{safe(t)}.png")

    # 2. significant results of the primary summaries
    sig = prim[(prim["FDR_qval_BH"] < args.sig_q) & (prim["NES"] > args.sig_nes)]
    sig[["_summary", "_list", "column_condition_title", "column_condition_value", "NES",
         "FDR_qval_BH"]].rename(columns={"_summary": "summary", "_list": "gene_list"}) \
        .sort_values(["gene_list", "column_condition_title", "column_condition_value"]) \
        .to_csv(out / "significant_primary.csv", index=False)
    print(f"\nSignificant in the primary summaries (FDR < {args.sig_q:g}, NES > {args.sig_nes:g}): "
          f"{len(sig)} results, {sig['_list'].nunique()} gene lists")

    subs = {}
    if args.substitutes:
        raw = yaml.safe_load(open(args.substitutes)) or {}
        subs = {str(s): {str(c): {str(k): str(v) for k, v in (m or {}).items()}
                         for c, m in (cols or {}).items()} for s, cols in raw.items()}
    idx = df.set_index(["_list", "_summary", "column_condition_title", "column_condition_value"])
    idx = idx[~idx.index.duplicated()]
    have = set(zip(df["_summary"], df["column_condition_title"], df["column_condition_value"]))
    used = []

    # 3. follow-up: per gene list, its significant conditions x every summary
    #    (but --followup-exclude), --followup-separate columns in figures of their own
    fu_labels = [s for s in labels if s not in args.followup_exclude]
    fu_primary = [s for s in args.primary if s not in args.followup_exclude]
    fu_sig = sig[sig["_summary"].isin(fu_primary)
                 & ~sig["column_condition_title"].isin(args.followup_exclude_columns)]
    print(f"\nFollow-up: significant in {' / '.join(fu_primary)}; datasets {', '.join(fu_labels)}")

    def followup_figure(l, conds, grp, suffix, kind="followup"):
        recs, marks, notes = [], set(), {}
        for t, c in conds:
            key = f"{t}\u241f{c}"
            for s in fu_labels:
                src = (t, c)
                if (s, t, c) not in have:          # the dataset lacks the condition
                    spec = subs.get(s, {}).get(t, {}).get(c)
                    if not spec:
                        continue
                    src = tuple(x.strip() for x in spec.split(":", 1))
                    if (l, s) + src not in idx.index:
                        print(f"  {l}: substitute {src[0]}: {src[1]} for {t}: {c} not in {s}")
                        continue
                    marks.add((key, DATASET, "", s))
                    notes.setdefault(s, []).append(f"{t} {c} = {src[0]} {src[1]}")
                    used.append({"gene_list": l, "column": t, "condition": c, "summary": s,
                                 "substitute_column": src[0], "substitute_condition": src[1]})
                if (l, s) + src not in idx.index:
                    continue
                r = idx.loc[(l, s) + src]
                recs.append({"_list": key, "column_condition_title": DATASET, "_sub": "",
                             "column_condition_value": s, "NES": r["NES"],
                             "FDR_qval_BH": r["FDR_qval_BH"]})
        # datasets with none of these conditions (e.g. the cortex run for the
        # CellCyclePhase rows) are left out of this figure
        shown = [s for s in fu_labels if any(r["column_condition_value"] == s for r in recs)]
        note = ("\n".join(["\u2020 substitute (the dataset has no such condition):"]
                          + [f"   {s}: {'; '.join(v)}" for s, v in notes.items()])
                if notes else None)
        print(f"  {kind}: {grp} / {l}{' ' + suffix if suffix else ''}: {len(conds)} significant "
              f"conditions, datasets {', '.join(shown)}"
              + (f", substitutes in {', '.join(notes)}" if notes else ""))
        name = safe(names.get(l, l)) + (f"_{safe(suffix)}" if suffix else "")
        plot(pd.DataFrame(recs), [(f"{t}\u241f{c}", f"{t}: {c}") for t, c in conds],
             [(DATASET, "", shown)], args.nes_cutoff, args.vmax,
             f"{row_label(l).replace(chr(10), ' ')}{': ' + suffix if suffix else ''}",
             out / kind / safe(grp) / f"{kind}_{name}.png", marks=marks, note=note)

    for grp, lists in groups_of.items():
        for l in [l for l in lists if l in set(fu_sig["_list"])]:
            sl = fu_sig[fu_sig["_list"] == l]
            conds = [(t, c) for t in col_order for c in cond_order[t]
                     if ((sl["column_condition_title"] == t)
                         & (sl["column_condition_value"] == c)).any()]
            main_conds = [x for x in conds if x[0] not in args.followup_separate]
            if main_conds:
                followup_figure(l, main_conds, grp, "")
            for t in args.followup_separate:
                sep = [x for x in conds if x[0] == t]
                if sep:
                    followup_figure(l, sep, grp, t)

    # 4. opposite: per gene list, the significant results of the other datasets
    #    (--opposite-from), shown in every follow-up dataset as in step 3
    if args.opposite_from:
        ours = [s for s in fu_labels if s not in args.opposite_from]
        # (dataset, its column, its condition) -> our (column, condition) it substitutes
        rev = {}
        for s, cols in subs.items():
            for t, m in cols.items():
                for c, spec in m.items():
                    src = tuple(x.strip() for x in spec.split(":", 1))
                    rev.setdefault((s,) + src, []).append((t, c))
        in_ours = lambda t, c: any((o, t, c) in have for o in ours)
        pos = lambda t, c: (col_order.index(t) if t in col_order else len(col_order),
                            cond_order.get(t, []).index(c) if c in cond_order.get(t, []) else 0)

        osig = df[df["_summary"].isin(args.opposite_from)
                  & (df["FDR_qval_BH"] < args.sig_q) & (df["NES"] > args.sig_nes)].copy()
        shown_as = []
        for s, t, c in zip(osig["_summary"], osig["column_condition_title"],
                           osig["column_condition_value"]):
            row = (t, c)
            if not in_ours(t, c):
                # (not into an excluded column: Lattke IN_SST is the substitute of
                # both InhibitorySubtype and NeuronLineage MGE)
                cands = sorted((x for x in rev.get((s, t, c), [])
                                if in_ours(*x) and x[0] not in args.followup_exclude_columns),
                               key=lambda x: pos(*x))
                if cands:
                    row = cands[0]
            shown_as.append(row)
        osig["_row_title"] = [r[0] for r in shown_as]
        osig["_row_value"] = [r[1] for r in shown_as]
        osig = osig[~osig["_row_title"].isin(args.followup_exclude_columns)]
        osig[["_summary", "_list", "column_condition_title", "column_condition_value",
              "_row_title", "_row_value", "NES", "FDR_qval_BH"]].rename(columns={
            "_summary": "summary", "_list": "gene_list", "_row_title": "shown_as_column",
            "_row_value": "shown_as_condition"}) \
            .sort_values(["gene_list", "summary", "column_condition_title",
                          "column_condition_value"]) \
            .to_csv(out / "significant_opposite.csv", index=False)
        print(f"\nOpposite: significant in {' / '.join(args.opposite_from)}: {len(osig)} results, "
              f"{osig['_list'].nunique()} gene lists; datasets {', '.join(fu_labels)}")

        for grp, lists in groups_of.items():
            for l in [l for l in lists if l in set(osig["_list"])]:
                sl = osig[osig["_list"] == l]
                conds = sorted(dict.fromkeys(zip(sl["_row_title"], sl["_row_value"])),
                               key=lambda x: pos(*x))
                main_conds = [x for x in conds if x[0] not in args.followup_separate]
                if main_conds:
                    followup_figure(l, main_conds, grp, "", kind="opposite")
                for t in args.followup_separate:
                    sep = [x for x in conds if x[0] == t]
                    if sep:
                        followup_figure(l, sep, grp, t, kind="opposite")

    if used:
        pd.DataFrame(used).drop_duplicates() \
            .to_csv(out / "substitutes_used.csv", index=False)


if __name__ == "__main__":
    main()
