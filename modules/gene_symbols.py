"""
gene_symbols.py

Translate gene symbols to the names a dataset uses, through HGNC (approved
symbol, previous symbols, aliases): a gene list may name a gene by its current
symbol (AARS1, H1-4, SEPTIN3, CPAP) while the data still uses an older one
(AARS, HIST1H1E, SEPT3, CENPJ), or the other way round.

translate(genes, universe) -> (symbols in the universe, report). Per gene:
  exact     the gene is in the universe as written
  case      the same, ignoring case
  hgnc      the gene's HGNC record (found by approved, else previous, else alias
            symbol) has exactly one name in the universe: its approved symbol,
            else a previous symbol, else an alias. A name that is the approved
            symbol of another HGNC gene is not used (it is that other gene).
  ambiguous several names of the record(s) are in the universe: not used
  not_found none is
  duplicate the name it maps to is already in the list
The HGNC table: reference/hgnc_symbols.tsv.gz (approved genes; hgnc_id, symbol,
prev_symbol, alias_symbol, "|"-separated), from
https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
"""

from functools import lru_cache
from pathlib import Path

import pandas as pd

HGNC_TABLE = Path(__file__).resolve().parent.parent / "reference" / "hgnc_symbols.tsv.gz"


@lru_cache(maxsize=2)
def _hgnc(path: str = str(HGNC_TABLE)):
    """Records [(symbol, [prev], [alias])] and indexes NAME (upper) -> record ids
    by approved / previous / alias symbol."""
    d = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    split = lambda s: [x.strip() for x in s.split("|") if x.strip()]
    recs = [(s, split(p), split(a)) for s, p, a in zip(d["symbol"], d["prev_symbol"], d["alias_symbol"])]
    by_sym, by_prev, by_alias = {}, {}, {}
    for i, (s, prev, alias) in enumerate(recs):
        by_sym.setdefault(s.upper(), []).append(i)
        for x in prev:
            by_prev.setdefault(x.upper(), []).append(i)
        for x in alias:
            by_alias.setdefault(x.upper(), []).append(i)
    return recs, by_sym, by_prev, by_alias


def translate(genes, universe, table: str | Path = HGNC_TABLE):
    """genes (list order kept) -> (list of names in `universe`, report DataFrame:
    gene, symbol_used, how)."""
    universe = list(dict.fromkeys(str(u) for u in universe))
    uni = set(universe)
    upper = {}
    for u in universe:
        upper.setdefault(u.upper(), u)
    recs, by_sym, by_prev, by_alias = _hgnc(str(table))

    out, used, rows = [], set(), []
    for g in genes:
        g = str(g).strip()
        if not g or g.lower() in ("nan", "none"):
            continue
        G = g.upper()
        name, how = None, "not_found"
        if g in uni:
            name, how = g, "exact"
        elif G in upper:
            name, how = upper[G], "case"
        else:
            ids = by_sym.get(G) or by_prev.get(G) or by_alias.get(G) or []
            for tier in (0, 1, 2):                    # approved, previous, alias names
                hits = set()
                for i in ids:
                    s, prev, alias = recs[i]
                    names = [s] if tier == 0 else prev if tier == 1 else alias
                    for n in names:
                        u = upper.get(n.upper())
                        # a name that is another gene's approved symbol is that gene
                        if u and not (tier and any(recs[j][0].upper() == n.upper()
                                                   for j in by_sym.get(n.upper(), [])
                                                   if j not in ids)):
                            hits.add(u)
                if len(hits) == 1:
                    name, how = hits.pop(), "hgnc"
                    break
                if len(hits) > 1:
                    how = "ambiguous"
                    break
        if name and name in used:
            name, how = None, "duplicate"
        if name:
            used.add(name)
            out.append(name)
        rows.append({"gene": g, "symbol_used": name or "", "how": how})
    return out, pd.DataFrame(rows, columns=["gene", "symbol_used", "how"])


def summary(report: pd.DataFrame) -> str:
    """One line: counts per kind, and the renamed genes."""
    n = report["how"].value_counts()
    ren = report[report["how"] == "hgnc"]
    txt = ", ".join(f"{k} {n[k]}" for k in ["exact", "case", "hgnc", "ambiguous", "duplicate",
                                           "not_found"] if k in n)
    if len(ren):
        txt += "; renamed: " + ", ".join(f"{a}->{b}" for a, b in zip(ren["gene"], ren["symbol_used"]))
    return txt
