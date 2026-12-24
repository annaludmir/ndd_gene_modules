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
  - --fragments: the first lines of the fragments file, its chromosome naming
    (chr1 or 1), and the barcodes of its first --fragment-lines lines: how many
    of them are RNA cells (--rna), as they are and rewritten as above.
    --atac is optional: with only fragments (e.g. a CELLxGENE multiome dataset,
    whose h5ad is the RNA) this says whether they are the RNA's nuclei

Files are opened backed (read-only, matrices not loaded).

Usage:
  python modules/inspect_atac_h5ad.py [--atac atac.h5ad] [--rna rna.h5ad] [--fragments f.tsv.bgz]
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
    ap.add_argument("--atac", default=None)
    ap.add_argument("--rna", default=None)
    ap.add_argument("--fragments", default=None)
    ap.add_argument("--rna-sample-col", default="Sample_ID",
                    help="RNA obs column of the sample, to pair with the fragment prefixes")
    ap.add_argument("--fragment-lines", type=int, default=20_000_000,
                    help="fragments read for the barcode check (the file is sorted by position)")
    args = ap.parse_args()
    if not args.atac and not args.fragments:
        ap.error("give --atac and / or --fragments")
    r = ad.read_h5ad(args.rna, backed="r") if args.rna else None
    if args.atac:
        inspect_atac(args, r)
    if r is not None:
        keep = [c for c in r.obs.columns if re.search(
            r"class|type|phase|cycle|age|trimester|stage|week|pcw|region|tissue|sample|donor|individual",
            c, re.I)]
        show_obs(r.obs[keep], f"RNA {args.rna} (annotation-like columns)")
    if args.fragments:
        inspect_fragments(args, r)


def match_report(atac_names, r, what):
    """Share of `atac_names` among the RNA barcodes, as is and rewritten."""
    print(f"\n{what} found among the {r.n_obs:,} RNA barcodes "
          f"(RNA obs_names, first 3: {list(r.obs_names[:3])}):")
    ka, kr = barcode_keys(atac_names), barcode_keys(r.obs_names)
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


def inspect_fragments(args, r):
    op = gzip.open if args.fragments.endswith(("gz", "bgz")) else open
    print(f"\n=== Fragments: {args.fragments}")
    counts, chroms, n = {}, {}, 0
    with op(args.fragments, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 4)
            if n < 5:
                print("  " + line.rstrip())
            counts[p[3]] = counts.get(p[3], 0) + 1
            chroms[p[0]] = chroms.get(p[0], 0) + 1
            n += 1
            if n >= args.fragment_lines:
                break
    print(f"\nFirst {n:,} fragments: {len(counts):,} barcodes; chromosomes reached: "
          f"{list(chroms)[:30]}{' ...' if len(chroms) > 30 else ''}")
    main_chr = [c for c in chroms if re.fullmatch(r"(chr)?([0-9]+|X|Y)", c)]
    style = ("UCSC (chr1)" if any(c.startswith("chr") for c in main_chr)
             else "Ensembl (1, no chr)" if main_chr else "not reached yet: raise --fragment-lines")
    print(f"Chromosome naming: {style}")
    bc = pd.Series(counts).sort_values(ascending=False)
    print(f"Barcodes (most fragments first): {list(bc.index[:5])}")
    samples = bc.index.str.extract(r"^(.*)_[ACGT]{16}", expand=False).dropna()
    if len(samples):
        print(f"Sample prefixes: {samples.nunique()} ({', '.join(samples.value_counts().index[:10])} ...)")
    if r is not None:
        # barcodes with >= 20 fragments so far: mostly real nuclei, not background
        real = bc[bc >= 20].index
        match_report(real if len(real) else bc.index,
                     r, f"Fragment barcodes with >= 20 fragments so far ({len(real):,})")
        if args.rna_sample_col in r.obs.columns:
            pair_samples(real if len(real) else bc.index, r, args.rna_sample_col)


WHITELIST = 736_320          # 10x multiome ATAC barcodes: the chance of a 16-mer match


def pair_samples(frag_barcodes, r, sample_col):
    """Same nuclei under other sample names? Per RNA sample, the fragment sample
    prefix holding most of its 16-mers. By chance a prefix holds about
    (its barcodes / WHITELIST) of them; the same library holds nearly all."""
    fb = pd.Series(frag_barcodes)
    f = pd.DataFrame({"prefix": fb.str.extract(r"^(.*)_[ACGT]{16}", expand=False),
                      "core": fb.str.extract(r"([ACGT]{16})", expand=False)}).dropna()
    rn = pd.Series(r.obs_names.astype(str))
    rr = pd.DataFrame({"sample": r.obs[sample_col].astype(str).to_numpy(),
                       "core": rn.str.extract(r"([ACGT]{16})", expand=False).to_numpy()}).dropna()
    if f.empty or rr.empty:
        print("\n(sample pairing: no sample_16-mer barcodes to pair)")
        return
    fsets = {p: set(g["core"]) for p, g in f.groupby("prefix")}
    rows = []
    for smp, g in rr.groupby("sample"):
        cores = set(g["core"])
        share = {p: len(cores & s) / len(cores) for p, s in fsets.items()}
        ranked = sorted(share.items(), key=lambda x: -x[1])
        best, second = ranked[0], (ranked[1] if len(ranked) > 1 else ("", 0.0))
        rows.append({"rna_sample": smp, "rna_cells": len(cores), "best_prefix": best[0],
                     "share_found": best[1], "chance": len(fsets[best[0]]) / WHITELIST,
                     "second_prefix": second[0], "second_share": second[1]})
    t = pd.DataFrame(rows).sort_values("share_found", ascending=False)
    print(f"\nPairing samples (RNA '{sample_col}' vs fragment prefixes): the share of an RNA "
          "sample's barcodes (16-mer) among one prefix's, vs chance:")
    print(t.to_string(index=False, float_format=lambda x: f"{x:.1%}"))
    good = t[t["share_found"] > 0.5]
    print(f"  -> {len(good)} of {len(t)} RNA samples have a fragment prefix holding > 50% of their "
          "barcodes" + (": the same nuclei, renamed; the fragments of those prefixes can be "
                        "matched to the RNA cells as <prefix>_<16-mer>." if len(good) else
                        ": no sample pairs; the fragments are other nuclei."))


def inspect_atac(args, r):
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
    peak_like = vn[:1000].str.match(r"^(chr)?[0-9XYM]+[:_-]\d+[-_]\d+$").mean()
    print(f"  look like chr:start-end: {peak_like:.0%}")
    print(f"var columns: {list(a.var.columns)}")
    print(a.var.head().to_string())
    print(f"\nlayers: {list(a.layers.keys())}\nobsm: {list(a.obsm.keys())}\nuns: {list(a.uns.keys())}")
    print(f"obs_names (first 5): {list(a.obs_names[:5])}")
    show_obs(a.obs, "ATAC")

    if r is not None:
        match_report(a.obs_names, r, "ATAC h5ad barcodes")



if __name__ == "__main__":
    main()
