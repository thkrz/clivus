import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Polygon as MplPolygon
from shapely.geometry import box, Polygon
from shapely.ops import unary_union

from . import bezier, data, model


matplotlib.use("TkAgg")
BOX = dict(facecolor="white", edgecolor="white", boxstyle="square,pad=0.2")


def _bedrock(slope, below):
    union = _outline(slope)
    minx, miny, maxx, maxy = union.bounds
    bed = box(minx, miny - below, maxx, maxy)
    return bed.intersection(_under_surface(slope, miny - below)).difference(union)


def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]


def _outline(slope):
    polys = [L.polygon for L in slope.layers.values() if not L.polygon.is_empty]
    return unary_union(polys)


def _under_surface(slope, ymin):
    xs, zs = slope.surface.x, slope.surface.z
    coords = list(zip(xs, zs)) + [(xs[-1], ymin), (xs[0], ymin)]
    return Polygon(coords)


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


def _imshow(ax, s, x0, z0, dx, r, label="", cmap="RdYlBu_r"):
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

    clip = _clip_patch(_outline(s), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)

    cbar = ax.figure.colorbar(im, ax=ax)
    if label:
        cbar.set_label(label)
    return im


def _slope(ax, slope, below=2, overlay=False, labels=True):
    if overlay:
        labels = False
    y0, y1 = slope.z0 - below, slope.zN
    pad = 0.04 * max(y1 - y0, 1.0)

    kw = dict(facecolor="white", edgecolor="black", linewidth=0.9)
    _draw(ax, _bedrock(slope, below), hatch="//", **kw)
    for i, (_, layer) in enumerate(slope.layers.items()):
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

    if not overlay:
        z1 = slope.phreatic_surface
        x1 = np.interp(z1, slope.surface.z, slope.surface.x)
        ax.plot(
            [slope.surface.x[0], x1],
            [slope.surface.z[0], z1],
            linestyle="dashed",
            color="blue",
            linewidth=2,
        )

    # ax.text(
    #     0.5 * (slope.x0 + slope.xN),
    #     y0 + pad,
    #     "Bedrock",
    #     ha="center",
    #     va="center",
    #     fontsize=8,
    #     bbox=BOX,
    # )

    ax.set_xlim(slope.x0, slope.xN)
    ax.set_ylim(y0, y1 + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Length [m]")
    ax.set_ylabel("Height [m]")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="0.85", linewidth=0.6)
    ax.set_axisbelow(True)
    return ax


def fig1(slope):
    fig, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, slope)
    plt.savefig("slope.pdf", dpi=300)
    plt.close()


def fig2(slope):
    fig, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, slope, overlay=True)
    _imshow(ax, slope, *data.aaigrid.read(data.PP_PATH))
    plt.savefig("u.pdf", dpi=300)
    plt.close()


def fig3(results, slope):
    dx = 0.5
    x0, z0, nx, nz, x, z = slope.grid(dx)
    c = data.prepare.density(results, dx, x0, z0, nx, nz, x, z)
    data.aaigrid.write(data.CRIT_PATH, x0, z0, dx, c)

    fig, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, slope, overlay=True)
    _imshow(ax, slope, x0, z0, dx, c)
    plt.savefig("dens.pdf", dpi=300)
    plt.close()


def fig4(results, slope):
    t = np.linspace(0, 1, 200)
    p_crit = results[0][0]

    p, mu = zip(*results)
    curves = np.array(p)
    labels, th = data.prepare.cluster(curves)

    fig, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, slope, labels=False)
    pts = bezier.curve(t, p_crit)
    ax.plot(pts[:, 0], pts[:, 1], color="red", label="Crit.", zorder=4)

    for k in np.unique(labels):
        cluster = curves[labels == k]
        p_mean = cluster.mean(axis=0)
        diff = cluster - p_mean
        dists = np.linalg.norm(diff, axis=-1).mean(axis=-1)
        i = np.argmin(dists)
        p_med = cluster[i]
        pts = bezier.curve(t, p_med)
        ax.plot(pts[:, 0], pts[:, 1], label=f"N: {len(cluster)}", zorder=4)

    plt.savefig("crit.pdf", dpi=300)
    plt.close()


def show(args):
    s = model.load(args.config.slope)
    fig1(s)
    fig2(s)
    results = data.load()
    fig3(results, s)
    fig4(results, s)
    return 0
