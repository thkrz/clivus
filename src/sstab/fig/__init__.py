from matplotlib.path import Path
from matplotlib.patches import PathPatch
from shapely.ops import unary_union


def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]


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


def imshow(x0, z0, dx, r, ax, slope, label="", cmap="RdYlBu_r"):
    nz, nx = r.shape
    extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]

    im = ax.imshow(r, extent=extent, origin="lower", cmap=cmap, interpolation="nearest")

    clip = _clip_patch(outline(slope), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)

    cbar = ax.figure.colorbar(im, ax=ax)
    if label:
        cbar.set_label(label)
    return im


def outline(slope):
    polys = [L.polygon for L in slope.layers.values() if not L.polygon.is_empty]
    return unary_union(polys)
