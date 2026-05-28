import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from shapely.ops import unary_union

from .. import model, rast
from . import slope
from .u import _polys


def _clip_patch(geom, ax):
    paths = []
    for p in _polys(geom):
        coords = list(p.exterior.coords)
        codes = [Path.MOVETO] + [Path.LINETO] * (len(coords) - 2) + [Path.CLOSEPOLY]
        paths.append(Path(coords, codes))
    return PathPatch(
        Path.make_compound_path(*paths),
        transform=ax.transData,
        facecolor="none",
        edgecolor="none",
    )


def imshow(ax, s, x0, z0, dx, r, label="", cmap="RdYlBu_r"):
    nz, nx = r.shape
    extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]

    vmin, vmax = np.quantile(r, [0.02, 0.98])
    im = ax.imshow(
        r,
        extent=extent,
        origin="lower",
        cmap=cmap,
        interpolation="nearest",
        zorder=2,
        vmin=vmin,
        vmax=vmax,
    )

    clip = _clip_patch(outline(s), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)

    cbar = ax.figure.colorbar(im, ax=ax)
    if label:
        cbar.set_label(label)
    return im


def make(args):
    s = model.load(args.cfg.slope)
    # slope
    fig, ax = plt.subplots(dpi=300, figsize=(10, 5))
    slope.plot(ax, s)
    plt.savefig("slope.pdf", dpi=300)
    plt.close()

    fig, ax = plt.subplots(dpi=300, figsize=(10, 5))
    slope.plot(ax, s, labels=False)
    imshow(ax, s, *rast.load("u.asc"), label="Pore pressure")
    plt.savefig("hydro.pdf", dpi=300)
    plt.close()

    fig, ax = plt.subplots(dpi=300, figsize=(10, 5))
    slope.plot(ax, s, labels=False)
    imshow(ax, s, *rast.load("critical.asc"), label="mu")
    plt.savefig("crit.pdf", dpi=300)
    plt.close()
    return 0


def outline(s):
    polys = [L.polygon for L in s.layers.values() if not L.polygon.is_empty]
    return unary_union(polys)
