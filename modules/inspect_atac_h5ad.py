"""
inspect_atac_h5ad.py

Print what an ATAC h5ad holds, to set up its config (config_files/
atac_seq_config_*.yaml), and whether its cells are the RNA h5ad's (multiome):

  - X (cells x peaks): shape, type, a few values; peak names (chr:start-end?)
  - obs: every column with its type, number of values and the most common ones
    (cell type, age / trimester, sample columns to use in the config)
  - var, layers, obsm, uns keys
  - --rna: the share of ATAC barcodes found among the RNA h5ad's barcodes, as
    they are and after stripping common prefixes / suffixes (sample_, -1, #),
    and the RNA's obs columns (CellClass, Subclass, CellCyclePhase, Age ...)
    that could be copied to the ATAC cells
  - --fragments: the first lines of the fragments file (chromosome naming,
    barcode format)

Files are opened backed (read-only, matrices not loaded).

Usage:
  python modules/inspect_atac_h5ad.py --atac atac.h5ad [--rna rna.h5ad] [--fragments f.tsv.bgz]
"""

import argparse
import gzip
import re

import anndata as ad
import numpy as np
import pandas as pd


def show_obs(obs: pd.DataFrame, name: str, top: int = 8):
    print(f"\n--- {name} obs: {obs.shape[0]:,} cells, {obs.shape[1]} columns")
    for c in obs.columns:
        s = obs[c]
        n = s.nunique(dropna=True)
        head = ", ".join(f"{k} ({v:,})" for k, v in s.astype(str).value_counts().head(top).items())
        print(f"  {c} [{s.dtype}, {n:,} values]: {head}{' ...' if n > top else ''}")


def barcode_keys(names) -> dict:
    """Ways to write a barcode: as is, without a sample prefix/suffix, core 16-mer."""
    names = pd.Index(names).astype(str)
    core = names.str.extract(r"([ACGT]{16})", expand=False)
    return {
        "as is": names,
        "without -1 / _1 suffix": names.str.replace(r"[-_]\d+$", "", regex=True),
        "after the last '#' / ':' / '_'": names.str.split(r"[#:_]").str[-1],
        "16-mer core only": core.fillna(""),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    ap.add_argument("--atac", required=True)
    ap.add_argument("--rna", default=None)
    ap.add_argument("--fragments", default=None)
    args = ap.parse_args()

    a = ad.read_h5ad(args.atac, backed="r")
    print(f"=== ATAC: {args.atac}\n{a}")
    X = a.X
    print(f"\nX: {type(X).__name__}, shape {a.shape}")
    try:
        blk = X[:200]
        blk = blk.toarray() if hasattr(blk, "toarray") else np.asarray(blk)
        nz = blk[blk != 0]
        print(f"  first 200 cells: {np.count_nonzero(blk) / blk.size:.2%} non-zero; "
              f"non-zero values: min {nz.min() if nz.size else 'n/a'}, "
              f"max {nz.max() if nz.size else 'n/a'}, integers: {bool(np.all(np.mod(nz, 1) == 0))}")
    except Exception as e:                       # noqa: BLE001
        print(f"  (could not read values: {e})")
    vn = pd.Index(a.var_names).astype(str)
    print(f"\nvar_names (first 5): {list(vn[:5])}")
    print(f"  look like chr:start-end: {vn[:1000].str.match(r'^(chr)?[0-9XYM]+[:_-]\d+[-_]\d+$').mean():.0%}")
    print(f"var columns: {list(a.var.columns)}")
    print(a.var.head().to_string())
    print(f"\nlayers: {list(a.layers.keys())}\nobsm: {list(a.obsm.keys())}\nuns: {list(a.uns.keys())}")
    print(f"obs_names (first 5): {list(a.obs_names[:5])}")
    show_obs(a.obs, "ATAC")

    if args.rna:
        r = ad.read_h5ad(args.rna, backed="r")
        print(f"\n=== RNA: {args.rna}\n  {r.n_obs:,} cells; obs_names (first 5): {list(r.obs_names[:5])}")
        ka, kr = barcode_keys(a.obs_names), barcode_keys(r.obs_names)
        print("\nATAC barcodes found among the RNA barcodes:")
        best = None
        for k in ka:
            ra = set(kr[k]) - {""}
            hit = np.mean([x in ra for x in ka[k]])
            uniq = kr[k][kr[k] != ""].is_unique
            print(f"  {k:32s} {hit:6.1%}   (RNA barcodes unique this way: {uniq})")
            if best is None or hit > best[1]:
                best = (k, hit)
        if best[1] > 0.5:
            print(f"  -> multiome likely: {best[1]:.0%} matched ({best[0]}). Cell annotations can be "
                  "copied from the RNA by barcode (check uniqueness above: the 16-mer alone "
                  "repeats across samples).")
        else:
            print("  -> few or no shared barcodes: probably separate cells (or another barcode format; "
                  "compare the first barcodes above).")
        keep = [c for c in r.obs.columns if re.search(
            r"class|type|phase|cycle|age|trimester|stage|week|pcw|region|tissue|sample|donor|individual",
            c, re.I)]
        show_obs(r.obs[keep], "RNA (annotation-like columns)")

    if args.fragments:
        op = gzip.open if args.fragments.endswith(("gz", "bgz")) else open
        print(f"\n=== Fragments: {args.fragments}")
        with op(args.fragments, "rt") as f:
            shown = 0
            for line in f:
                if line.startswith("#"):
                    continue
                print("  " + line.rstrip())
                shown += 1
                if shown == 5:
                    break


if __name__ == "__main__":
    main()
