"""
svg_export.py

Importing this module makes every matplotlib figure saved as .png also be saved
as .svg next to it (same name, same bbox_inches / facecolor / dpi), whether the
code calls fig.savefig, plt.savefig or a library that calls them (scanpy's
sc.pl.* with save=, seaborn).

Large scatter layers (UMAPs with many cells) would make an SVG of hundreds of
MB that illustrators cannot open, so in the SVG any collection with more than
RASTERIZE_ABOVE points is embedded as an image (at the PNG's dpi); text, axes,
legends and everything else stay vector.

Usage, near the top of a plotting module:
    try:
        from modules import svg_export  # noqa: F401  (also save every .png as .svg)
    except ImportError:
        import svg_export  # noqa: F401

Turn it off for one run with NO_SVG=1 in the environment.
"""

import os
from pathlib import Path

from matplotlib.collections import Collection
from matplotlib.figure import Figure

RASTERIZE_ABOVE = 5000   # points in one scatter collection

_original_savefig = Figure.savefig


def _is_png(fname, kwargs) -> bool:
    fmt = kwargs.get("format")
    if fmt is not None:
        return str(fmt).lower() == "png"
    if isinstance(fname, (str, os.PathLike)):
        return Path(fname).suffix.lower() == ".png"
    return False


def _svg_path(fname) -> Path | None:
    if not isinstance(fname, (str, os.PathLike)):
        return None   # file object: nothing to put an .svg next to
    p = Path(fname)
    return p.with_suffix(".svg") if p.suffix.lower() == ".png" else Path(str(p) + ".svg")


def _savefig_png_and_svg(self, fname, *args, **kwargs):
    result = _original_savefig(self, fname, *args, **kwargs)
    if os.environ.get("NO_SVG") or not _is_png(fname, kwargs):
        return result
    svg = _svg_path(fname)
    if svg is None:
        return result
    kw = dict(kwargs)
    kw["format"] = "svg"
    big = [c for c in self.findobj(Collection)
           if not c.get_rasterized() and len(c.get_offsets()) > RASTERIZE_ABOVE]
    for c in big:
        c.set_rasterized(True)
    try:
        _original_savefig(self, svg, *args, **kw)
    except Exception as e:   # never lose the PNG run because of the SVG
        print(f"  [svg_export] could not write {svg}: {e}")
    finally:
        for c in big:
            c.set_rasterized(False)
    return result


if not getattr(Figure.savefig, "_svg_export", False):
    _savefig_png_and_svg._svg_export = True
    Figure.savefig = _savefig_png_and_svg
