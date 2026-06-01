import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Polygon as MplPolygon
from shapely.geometry import box, Polygon
from shapely.ops import unary_union

from . import bezier, data

matplotlib.use("Agg")
BOX = dict(facecolor="white", edgecolor="white", boxstyle="square,pad=0.2")
LINESTYLES = ["--", "-.", ":"]


def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]


def _outline(slope):
    polys = [L.polygon for L in slope.layers.values() if not L.polygon.is_empty]
    return unary_union(polys)


def _under_surface(slope, ymin):
    xs, zs = slope.surface.x, slope.surface.z
    coords = list(zip(xs, zs)) + [(xs[-1], ymin), (xs[0], ymin)]
    return Polygon(coords)


def _bedrock(slope, below):
    union = _outline(slope)
    minx, miny, maxx, maxy = union.bounds
    bed = box(minx, miny - below, maxx, maxy)
    return bed.intersection(_under_surface(slope, miny - below)).difference(union)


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


def _draw(ax, geom, **kw):
    if geom.is_empty:
        return
    for p in _polys(geom):
        ax.add_patch(MplPolygon(list(p.exterior.coords), closed=True, zorder=3, **kw))


def _imshow(ax, s, x0, z0, dx, r, label="", cmap="RdYlBu_r", vmin=None, vmax=None):
    nz, nx = r.shape
    extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]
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
    clip = _clip_patch(_outline(s), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)
    cbar = ax.figure.colorbar(im, ax=ax)
    if label:
        cbar.set_label(label)
    return im


def _slope(ax, slope, below=2, overlay=False, labels=True, phreatic=True):
    if overlay:
        labels = False
    y0, y1 = slope.z0 - below, slope.zN
    pad = 0.04 * max(y1 - y0, 1.0)

    kw = dict(facecolor="white", edgecolor="black", linewidth=0.9)
    _draw(ax, _bedrock(slope, below), hatch="//", **kw)
    for layer in slope.layers.values():
        if overlay:
            kw["facecolor"] = "none"
        _draw(ax, layer.polygon, **kw)
        if labels and not layer.polygon.is_empty:
            p = layer.polygon.representative_point()
            ax.text(
                p.x, p.y, layer.name, ha="center", va="center", fontsize=8, bbox=BOX
            )

    ax.plot(
        slope.surface.x,
        slope.surface.z,
        color="black",
        linewidth=1.6,
        solid_capstyle="round",
    )

    if phreatic:
        z1 = slope.phreatic_surface
        x1 = _phreatic_exit(slope.surface.x, slope.surface.z, z1)
        ax.plot(
            [slope.surface.x[0], x1],
            [z1, z1],
            linestyle="dashed",
            linewidth=1.0,
            alpha=0.9,
            color="#3a6ea5",
            label="phreatic surface",
            zorder=3.5,
        )
        ax.text(
            x1 + 1,
            z1,
            "Phreatic surface",
            ha="left",
            va="center",
            fontsize=8,
            color="#3a6ea5",
        )

    ax.set_xlim(slope.x0, slope.xN)
    ax.set_ylim(y0, y1 + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Length [m]")
    ax.set_ylabel("Height [m]")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="0.85", linewidth=0.6)
    ax.set_axisbelow(True)


def _save(path, **kw):
    plt.savefig(path, dpi=300, **kw)
    plt.close()


def slope(s):
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s)
    _save("slope.pdf")


def _phreatic_exit(x, z, z1):
    for i in range(len(x) - 1):
        z0, z2 = z[i], z[i + 1]
        if (z0 - z1) * (z2 - z1) <= 0 and z0 != z2:  # bracket the crossing
            f = (z1 - z0) / (z2 - z0)
            return x[i] + f * (x[i + 1] - x[i])
    return x[-1]


def pore_pressure(s):
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s, overlay=True)
    _imshow(ax, s, *data.aaigrid.read(data.PP_PATH), label="u [kPa]")
    _save("u.pdf")


def density(results, s, dx=0.5):
    x0, z0, nx, nz, x, z = s.grid(dx)
    c = data.prepare.density(results, dx, x0, z0, nx, nz, x, z)
    data.aaigrid.write(data.CRIT_PATH, x0, z0, dx, c)
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s, overlay=True, phreatic=False)
    _imshow(
        ax,
        s,
        x0,
        z0,
        dx,
        c,
        label="weighted density",
        vmin=0,
        vmax=np.quantile(c[c > 0], 0.98),
    )
    _save("dens.pdf")


def critical(results, s):
    t = np.linspace(0, 1, 200)
    curves = np.array([p for p, _ in results])
    labels, th, dist = data.prepare.cluster(curves)

    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s, labels=False, phreatic=False)

    n = 0
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        i = np.argmin(D.sum(axis=1))
        medoid = idx[i]
        pts = bezier.curve(t, curves[medoid])
        ax.plot(
            pts[:, 0],
            pts[:, 1],
            color="black",
            linestyle=LINESTYLES[n % len(LINESTYLES)],
            linewidth=1.4,
            label=f"M{n + 1} (n={len(idx)})",
            zorder=4,
        )
        n += 1

    pts = bezier.curve(t, results[0][0])
    ax.plot(
        pts[:, 0], pts[:, 1], color="black", linewidth=2.4, label="Critical", zorder=5
    )

    ax.legend()
    _save("crit.pdf", bbox_inches="tight")
    return n, th
