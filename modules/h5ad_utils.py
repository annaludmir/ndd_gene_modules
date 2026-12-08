"""
h5ad_utils.py

make_writable(adata): convert pandas' nullable string columns / indices
(pd.StringDtype, e.g. in the CELLxGENE-style processed files' raw.var) to plain
object strings, in obs, var and raw.var, so write_h5ad works with anndata's
default allow_write_nullable_strings = False and the file stays readable by
older anndata versions.
"""

import pandas as pd


def _plain(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    if isinstance(df.index.dtype, pd.StringDtype):
        df.index = df.index.astype(object)
    for c in df.columns:
        if isinstance(df[c].dtype, pd.StringDtype):
            df[c] = df[c].astype(object)
        elif isinstance(df[c].dtype, pd.CategoricalDtype) and \
                isinstance(df[c].cat.categories.dtype, pd.StringDtype):
            df[c] = df[c].cat.rename_categories(df[c].cat.categories.astype(object))
    return df


def make_writable(adata):
    """In place; returns adata."""
    adata.obs = _plain(adata.obs)
    adata.var = _plain(adata.var)
    if adata.raw is not None:
        import anndata as ad
        raw = adata.raw
        adata.raw = ad.AnnData(X=raw.X, var=_plain(raw.var), varm=dict(raw.varm))
    return adata
