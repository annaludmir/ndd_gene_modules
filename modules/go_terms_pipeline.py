import argparse
import re
import sys
from pathlib import Path

import pandas as pd
import gseapy as gp

DEFAULT_GENE_SETS = [
    "GO_Biological_Process_2021",
    "GO_Molecular_Function_2021",
    "GO_Cellular_Component_2021",
    "KEGG_2016",
    "KEGG_2021_Human",
    "WikiPathway_2021_Human",
]


def derive_outdir(summary_csv: str | Path) -> Path:
    # Expected path: .../{run_name}/data/enrichment_results/GSEA/GSEA_final_summary.csv
    run_name = Path(summary_csv).parents[3].name
    return Path("results/GO_terms") / f"{run_name}_GO_enrichment"


def get_gene_lists_from_gsea_summary(
    summary_csv: str | Path,
    column_conditions: list[str] | None = None,
) -> dict:
    df = pd.read_csv(summary_csv)

    if column_conditions:
        df = df[df["column"].isin(column_conditions)]
        if df.empty:
            raise ValueError(
                f"No rows matched column_conditions={column_conditions}. "
                f"Available columns: {pd.read_csv(summary_csv)['column'].unique().tolist()}"
            )

    df["condition"] = df["column"] + " - " + df["condition"]

    gene_lists = {}
    for cond, sub in df.groupby("condition"):
        genes = (
            sub["Lead_genes"]
            .dropna()
            .str.split(";")
            .explode()
            .str.strip()
            .unique()
        )
        gene_lists[cond] = list(genes)

    return gene_lists


def read_gene_file(path: Path) -> list[str]:
    """A gene list file: a CSV with a 'gene' column, or plain text with one
    gene per line (a header line 'gene' and empty lines are skipped; on a line
    with commas / tabs the first field is the gene)."""
    if path.suffix.lower() == ".csv":
        df = pd.read_csv(path)
        if "gene" in df.columns:
            return df["gene"].dropna().astype(str).str.strip().tolist()
    genes = []
    for line in path.read_text().splitlines():
        g = re.split(r"[,\t]", line.strip())[0].strip().strip('"')
        if g and g.lower() != "gene":
            genes.append(g)
    return genes


def get_gene_lists_from_files(gene_list_dir: str | Path, name_regex: str,
                              recursive: bool = False) -> dict:
    """{file stem: genes} for every .txt / .csv file in gene_list_dir whose file
    name matches name_regex (re.search, so it may match any part of the name)."""
    folder = Path(gene_list_dir)
    if not folder.is_dir():
        raise FileNotFoundError(f"Gene list folder not found: {folder}")
    pattern = re.compile(name_regex)
    files = sorted(p for p in (folder.rglob("*") if recursive else folder.iterdir())
                   if p.is_file() and p.suffix.lower() in (".txt", ".csv")
                   and pattern.search(p.name))
    if not files:
        names = sorted(p.name for p in folder.iterdir() if p.is_file())[:30]
        raise ValueError(f"No .txt / .csv file in {folder} matches {name_regex!r}. "
                         f"Files there: {names}")
    gene_lists = {}
    for p in files:
        key = str(p.relative_to(folder).with_suffix("")) if recursive else p.stem
        gene_lists[key] = read_gene_file(p)
        print(f"  {p.name}: {len(gene_lists[key])} genes")
    return gene_lists


def write_combined_summary(results_by_condition: dict, outdir: Path, cutoff: float) -> None:
    """All significant terms of all lists / conditions in one CSV."""
    frames = []
    for name, res in results_by_condition.items():
        if res is not None and not res.empty and "Adjusted P-value" in res.columns:
            sig = res[res["Adjusted P-value"] <= cutoff].copy()
            sig.insert(0, "gene_list", name)
            frames.append(sig)
    if frames:
        allsig = pd.concat(frames, ignore_index=True).sort_values(["gene_list", "Adjusted P-value"])
        path = Path(outdir) / f"all_significant_hits_fdr_{cutoff}.csv"
        allsig.to_csv(path, index=False)
        print(f"\nAll significant terms ({len(allsig)} rows): {path}")
    else:
        print("\nNo significant terms in any list.")


def run_go_enrichment_per_condition(
    gene_lists: dict,
    outdir: str | Path,
    organism: str = "Human",
    gene_sets: list | None = None,
    cutoff: float = 0.05,
    min_genes: int = 5,
) -> dict:
    if gene_sets is None:
        gene_sets = DEFAULT_GENE_SETS

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    results_by_condition = {}

    for condition, genes in gene_lists.items():
        genes = [g for g in genes if isinstance(g, str) and g.strip()]
        genes = list(dict.fromkeys(genes))

        safe_name = re.sub(r"[^A-Za-z0-9._-]+", "_", condition).strip("_")
        cond_outdir = outdir / safe_name
        cond_outdir.mkdir(parents=True, exist_ok=True)

        if len(genes) < min_genes:
            print(f"Skipping {condition} (too few genes: {len(genes)})")
            results_by_condition[condition] = pd.DataFrame()
            continue

        print(f"Running enrichment: {condition} (n_genes={len(genes)})")

        enr = gp.enrichr(
            gene_list=genes,
            organism=organism,
            gene_sets=gene_sets,
            outdir=None,
            cutoff=cutoff,
            no_plot=True,
        )

        res = enr.results if enr is not None and hasattr(enr, "results") else pd.DataFrame()
        results_by_condition[condition] = res

        res.to_csv(cond_outdir / "enrichr_results.csv", index=False)
        pd.Series(genes, name="gene").to_csv(cond_outdir / "leading_genes_used.csv", index=False)

        if not res.empty and "Adjusted P-value" in res.columns:
            sig = res[res["Adjusted P-value"] <= cutoff].copy()
            sig.to_csv(cond_outdir / f"significant_hits_fdr_{cutoff}.csv", index=False)
            if sig.empty:
                print(f"  No significant terms at cutoff={cutoff}")
        else:
            print("  No results returned (or unexpected format).")

    return results_by_condition


def build_arg_parser():
    parser = argparse.ArgumentParser(
        description="Run GO / pathway enrichment (Enrichr ORA) per condition from a GSEA summary CSV."
    )
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--summary-csv",
        help="Path to GSEA_final_summary.csv containing Lead_genes, column, and condition columns.",
    )
    src.add_argument(
        "--gene-list-dir",
        help="Folder of gene list files (.txt one gene per line, or .csv with a 'gene' "
             "column); the ones whose file name matches --name-regex are used.",
    )
    parser.add_argument(
        "--name-regex",
        default=".*",
        help="With --gene-list-dir: Python regex searched in each file name, e.g. "
             "'^ASD_.*neuroblasts' or 'v2_and_v3\\.txt$' (default: every file).",
    )
    parser.add_argument(
        "--recursive",
        action="store_true",
        help="With --gene-list-dir: also look in its subfolders.",
    )
    parser.add_argument(
        "--label",
        default=None,
        help="With --gene-list-dir: output folder name results/GO_terms/<label>_GO_enrichment "
             "(default: the folder's name).",
    )
    parser.add_argument(
        "--outdir",
        default=None,
        help=(
            "Output directory for enrichment results. "
            "If omitted, derived automatically as results/GO_terms/{run_name}_GO_enrichment "
            "where run_name is taken from the summary CSV path."
        ),
    )
    parser.add_argument(
        "--column-conditions",
        nargs="+",
        default=None,
        metavar="COLUMN",
        help=(
            "One or more values from the 'column' field of the summary CSV to include. "
            "E.g. --column-conditions CellCyclePhase Region. "
            "If omitted, all columns are included."
        ),
    )
    parser.add_argument(
        "--organism",
        default="Human",
        help="Organism passed to gseapy Enrichr (default: Human).",
    )
    parser.add_argument(
        "--cutoff",
        type=float,
        default=0.05,
        help="Adjusted p-value cutoff for significant hits (default: 0.05).",
    )
    parser.add_argument(
        "--min-genes",
        type=int,
        default=5,
        help="Minimum number of genes required to run enrichment for a condition (default: 5).",
    )
    return parser


if __name__ == "__main__":
    args = build_arg_parser().parse_args()

    if args.summary_csv:
        outdir = Path(args.outdir) if args.outdir else derive_outdir(args.summary_csv)
        gene_lists = get_gene_lists_from_gsea_summary(
            args.summary_csv,
            column_conditions=args.column_conditions,
        )
        print(f"Found {len(gene_lists)} conditions in {args.summary_csv}")
    else:
        label = args.label or Path(args.gene_list_dir).resolve().name
        outdir = (Path(args.outdir) if args.outdir
                  else Path("results/GO_terms") / f"{label}_GO_enrichment")
        print(f"Gene lists in {args.gene_list_dir} matching {args.name_regex!r}:")
        gene_lists = get_gene_lists_from_files(args.gene_list_dir, args.name_regex,
                                               recursive=args.recursive)
        print(f"Found {len(gene_lists)} gene lists")
    print(f"Output directory: {outdir}")

    results = run_go_enrichment_per_condition(
        gene_lists,
        outdir=outdir,
        organism=args.organism,
        cutoff=args.cutoff,
        min_genes=args.min_genes,
    )
    write_combined_summary(results, outdir, args.cutoff)

    print(f"\nDone. Results saved to: {outdir}")
    sys.exit(0)
