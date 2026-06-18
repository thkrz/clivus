import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Polygon as MplPolygon
from shapely.geometry import Polygon
from shapely.ops import unary_union

from . import bezier

BOX = dict(facecolor="white", edgecolor="white", boxstyle="square,pad=0.2")
LINESTYLES = ["--", ":", "-.", (0, (9, 3)), (0, (5, 2, 1, 2)), (0, (3, 2, 1, 2, 1, 2))]


def _arrow(ax, x, z0, z1):
    ax.annotate(
        "",
        xy=(x, z0),
        xytext=(x, z1),
        arrowprops=dict(arrowstyle="->", color="red", linewidth=1.0),
        zorder=6,
    )


def _band_polygons(strata, floor):
    x, z, layers = strata.x, strata.z, strata.layers
    # soil bands bounded below by the next band top; base bounded by `floor`
    bots = list(z[1:]) + [np.full_like(x, floor)]
    out = []
    for top, bot, L in zip(z, bots, layers):
        polys = _polygon_segments(x, top, bot)
        poly = unary_union(polys) if polys else Polygon()
        out.append((L, poly if poly.is_valid else poly.buffer(0)))
    return out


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


def _draw_surfaces(ax, s, surfaces):
    t = np.linspace(0, 1, 200)
    for n, (pts, eta, crack_x) in enumerate(surfaces):
        xy = bezier.curve(t, pts)
        ax.plot(
            xy[:, 0],
            xy[:, 1],
            color="black",
            linestyle=LINESTYLES[n % len(LINESTYLES)],
            linewidth=2.4 if n == 0 else 1.4,
            label=f"η={eta:.2f}" if eta is not None else None,
            zorder=4,
        )
        if crack_x is not None:
            z_bot = float(np.interp(crack_x, xy[:, 0], xy[:, 1]))
            ax.plot(
                [crack_x, crack_x],
                [z_bot, float(s.surface(crack_x))],
                color="gray",
                linestyle="--",
                linewidth=0.8,
                zorder=4,
            )
    ax.legend()


def _draw_loads(ax, s, h):
    qmax = max(
        (ld.get("q", max(ld.get("q0", 0), ld.get("q1", 0))) for ld in s.loads),
        default=1.0,
    )
    for ld in s.loads:
        if "x" in ld:  # point load
            x = ld["x"]
            _arrow(ax, x, s.surface(x), s.surface(x) + h * ld["q"] / qmax)
        else:  # distributed load, linearly varying q0->q1
            xs = np.linspace(ld["x0"], ld["x1"], max(2, int(ld["x1"] - ld["x0"]) + 1))
            qs = np.interp(xs, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
            tops = s.surface(xs) + h * qs / qmax
            ax.plot(xs, tops, color="red", linewidth=1.2, zorder=6)
            for x, top in zip(xs, tops):
                _arrow(ax, x, s.surface(x), top)


def _draw_water(ax, wt):
    ax.plot(wt.x, wt.z, color="blue", linewidth=1, solid_capstyle="round", zorder=4)
    px = wt.x[0] + 0.9 * (wt.x[-1] - wt.x[0])
    pz = wt(px)
    z = 5
    ax.fill(
        [px - 0.4, px + 0.4, px],
        [pz + 0.4, pz + 0.4, pz],
        facecolor="blue",
        edgecolor="blue",
        linewidth=1,
        zorder=z,
    )
    ax.plot(
        [px - 0.7, px + 0.7],
        [pz - 0.3, pz - 0.3],
        color="blue",
        linewidth=0.8,
        zorder=z,
    )
    ax.plot(
        [px - 0.35, px + 0.35],
        [pz - 0.6, pz - 0.6],
        color="blue",
        linewidth=0.8,
        zorder=z,
    )
    ax.text(
        px,
        pz + 0.9,
        "W",
        color="blue",
        ha="center",
        va="bottom",
        fontsize=9,
        fontweight="bold",
        zorder=z,
    )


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
    # clip the heatmap to the real slope mass; a shallow base floor suffices here
    clip = _clip_patch(_outline(s.strata, s.z0 - 1e-3), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)
    cbar = ax.figure.colorbar(im, ax=ax)
    if label:
        cbar.set_label(label)
    return im


def _outline(strata, floor):
    polys = [poly for _, poly in _band_polygons(strata, floor)]
    return unary_union(polys)


def _polygon_segments(x, top, bot):
    EPS = 1e-12
    thick = top - bot
    n = len(x)
    polys = []
    i = 0
    while i < n:
        while i < n and thick[i] <= EPS:
            i += 1
        if i >= n:
            break
        lo = i - 1 if (i > 0 and abs(thick[i - 1]) <= EPS) else i
        j = i
        while j < n and thick[j] > EPS:
            j += 1
        hi = j if (j < n and abs(thick[j]) <= EPS) else j - 1
        if hi > lo:
            xs = x[lo : hi + 1]
            ts = top[lo : hi + 1]
            bs = bot[lo : hi + 1]
            coords = list(zip(xs, ts)) + list(zip(xs[::-1], bs[::-1]))
            poly = Polygon(coords)
            if not poly.is_empty:
                polys.append(poly)
        i = j + 1 if hi == j else j
    return polys


def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]


def _slope(ax, s, below=None, overlay=False, labels=True):
    if overlay:
        labels = False
    if below is None:
        below = max(0.15 * (s.zN - s.z0), 2.0)

    y0, y1 = s.z0 - below, s.zN
    pad = 0.04 * max(y1 - y0, 1.0)
    floor = y0 - 1.0  # base fills past the bottom axis limit

    base_layer = s.strata.layers[-1]
    bands = _band_polygons(s.strata, floor)

    # draw base-first (bottom-to-top) so pinch-out gaps reveal the layer beneath
    for layer, poly in reversed(bands):
        kw = dict(edgecolor="black", linewidth=0.9)
        kw["facecolor"] = "none" if overlay else "white"
        if layer is base_layer:
            kw["hatch"] = "//"
        _draw(ax, poly, **kw)
        if labels and not poly.is_empty:
            minx, miny, maxx, maxy = poly.bounds
            padx = 0.01 * (s.xN - s.x0)
            pady = 0.01 * (s.zN - s.z0)
            ax.text(
                minx + padx,
                miny + pady,
                layer.name,
                ha="left",
                va="bottom",
                fontsize=8,
                bbox=BOX,
                zorder=4,
            )

    ax.plot(
        s.surface.x,
        s.surface.z,
        color="black",
        linewidth=1.6,
        solid_capstyle="round",
    )

    if s.water_table:
        _draw_water(ax, s.water_table)

    if s.loads:
        _draw_loads(ax, s, 0.12 * (s.zN - s.z0))

    ax.set_xlim(s.x0, s.xN)
    ax.set_ylim(y0, y1 + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Length [m]")
    ax.set_ylabel("Height [m]")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="0.85", linewidth=0.6)
    ax.set_axisbelow(True)


def slope(s, raster=None, label="", surfaces=None):
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s, overlay=raster is not None)
    if raster is not None:
        x0, z0, dx, r = raster
        vmin, vmax = np.quantile(r, [0.02, 0.98])
        _imshow(ax, s, x0, z0, dx, r, label=label, vmin=vmin, vmax=vmax)
    if surfaces:
        _draw_surfaces(ax, s, surfaces)
    return ax


def save(path, **kw):
    plt.savefig(path, dpi=300, **kw)
    plt.close()


def show():
    plt.show()
    plt.close()
