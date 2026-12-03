"""
recompute_gsea_bh.py

Redo the BH FDR of finished GSEA runs within each column (as
search_enrichment_gsea.py now does, see bh_within_column), without rerunning
GSEA: the nominal p-values do not change (fixed seed), only the correction.

For every batch summary given:
  1. its run folders (from enrichment_config_path: <run>/metadata/<config>.yaml)
     get their data/enrichment_results/GSEA/GSEA_final_summary.csv rewritten:
     "FDR q-val (BH corrected)" (+ "reported") = BH of "NOM p-val" within each
     column. The original is kept once as GSEA_final_summary.before_bh_within_column.csv.
  2. the batch summary's FDR_qval_BH, FDR_qval_BH_reported and is_significant
     (|NES| > 1.5 and q <= 0.05, as in build_batch_summary.py) are updated from
     them. The original is kept once as <name>.before_bh_within_column.csv.

Run it again on the same files: it is idempotent (it always starts from NOM p-val).

Usage:
  python modules/recompute_gsea_bh.py \
      --batch-summaries results/enrichment_results/batch_summary_20261115_*.csv
"""

import argparse
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from create_figs_ges_for_presentation import bh_within_column, format_q, permutation_num_of

BACKUP_TAG = ".before_bh_within_column"
GSEA_SUMMARY = Path("data") / "enrichment_results" / "GSEA" / "GSEA_final_summary.csv"
P_COLS = ["NOM p-val", "FDR q-val", "FWER p-val", "FDR q-val (BH corrected)"]


def backup_once(path: Path) -> None:
    bak = path.with_name(path.stem + BACKUP_TAG + path.suffix)
    if not bak.exists():
        shutil.copy2(path, bak)


def run_dir_of(cfg_path: str) -> Path | None:
    if not isinstance(cfg_path, str) or not cfg_path:
        return None
    p = Path(cfg_path)
    return p.parent.parent if p.parent.name == "metadata" else None


def redo_run(run_dir: Path) -> pd.DataFrame | None:
    """Rewrite one run's GSEA_final_summary.csv; return column, condition, q."""
    path = run_dir / GSEA_SUMMARY
    if not path.exists():
        print(f"  [skip] no {GSEA_SUMMARY} in {run_dir}")
        return None
    df = pd.read_csv(path)
    if "NOM p-val" not in df.columns or "column" not in df.columns:
        print(f"  [skip] no NOM p-val / column in {path}")
        return None
    n_perm = permutation_num_of(df)
    q = bh_within_column(df)
    df["FDR q-val (BH corrected)"] = q
    df["FDR q-val (BH corrected) reported"] = [format_q(v, n_perm) for v in q]
    backup_once(path)
    out = df.copy()
    for c in P_COLS:   # same text format as the pipeline writes
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce").map(
                lambda v: f"{v:.6e}" if pd.notna(v) else v)
    out.to_csv(path, index=False)
    return pd.DataFrame({"column": df["column"].astype(str),
                         "condition": df["condition"].astype(str),
                         "q": q, "n_perm": n_perm})


def main():
    ap = argparse.ArgumentParser(description="Redo GSEA BH FDR within each column.")
    ap.add_argument("--batch-summaries", nargs="+", required=True)
    args = ap.parse_args()

    done: dict[Path, pd.DataFrame | None] = {}
    for bs in map(Path, args.batch_summaries):
        if BACKUP_TAG in bs.name:
            continue
        b = pd.read_csv(bs)
        print(f"\n{bs.name}: {len(b):,} rows")
        new_q, old_q = [], b["FDR_qval_BH"].astype(float).to_numpy()
        n_perms = []
        for _, r in b.iterrows():
            rd = run_dir_of(r.get("enrichment_config_path"))
            if rd is not None and rd not in done:
                done[rd] = redo_run(rd)
            t = done.get(rd) if rd is not None else None
            hit = (t[(t["column"] == str(r["column_condition_title"]))
                     & (t["condition"] == str(r["column_condition_value"]))]
                   if t is not None else pd.DataFrame())
            new_q.append(float(hit["q"].iloc[0]) if len(hit) else np.nan)
            n_perms.append(int(hit["n_perm"].iloc[0]) if len(hit) else 1000)
        new_q = np.array(new_q)
        missing = int(np.isnan(new_q).sum() - np.isnan(old_q).sum())
        if missing > 0:
            print(f"  [warning] {missing} rows not found in their run folder: left as NaN")
        b["FDR_qval_BH"] = new_q
        if "FDR_qval_BH_reported" in b.columns:
            b["FDR_qval_BH_reported"] = [format_q(q, n) for q, n in zip(new_q, n_perms)]
        nes = b["NES"].astype(float)
        b["is_significant"] = (nes.abs() > 1.5) & (pd.Series(new_q) <= 0.05)
        backup_once(bs)
        b.to_csv(bs, index=False)
        both = ~np.isnan(old_q) & ~np.isnan(new_q)
        print(f"  q lower in {int((new_q[both] < old_q[both] - 1e-12).sum())}, "
              f"higher in {int((new_q[both] > old_q[both] + 1e-12).sum())}, "
              f"same in {int(np.isclose(new_q[both], old_q[both]).sum())} rows; "
              f"significant now {int(b['is_significant'].sum())}")
    print(f"\n{sum(v is not None for v in done.values())} run folders updated")


if __name__ == "__main__":
    main()
