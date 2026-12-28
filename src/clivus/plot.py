import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch, PathPatch
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.path import Path
from mpl_toolkits.axes_grid1 import make_axes_locatable
from shapely.geometry import Polygon
from shapely.ops import unary_union

from . import slip

LINESTYLES = ["--", "-.", (0, (9, 3)), (0, (5, 2, 1, 2)), (0, (3, 2, 1, 2, 1, 2))]
# Slide2
FILLS = [
    "#F2CE00",
    "#3CB371",
    "#FF6820",
    "#7B7BC0",
    "#8B8B00",
    "#A52A00",
    "#A222FF",
]
STYLES = {
    "ensemble": dict(
        color="0.55",
        linestyle="-",
        linewidth=0.5,
        alpha=0.20,
        zorder=3,
    ),
    "deepest": dict(
        color="#0072B2",
        linestyle="-",
        linewidth=0.5,
        alpha=0.20,
        zorder=3,
    ),
    "medoid": dict(
        color="black",
        linestyle="cycle",
        linewidth=1.4,
        zorder=4,
    ),
    "critical": dict(
        color="#009E73",
        linestyle="-",
        linewidth=2.2,
        zorder=6,
    ),
    "reference": dict(
        # color="#882255",
        color="#E69F00",
        linestyle="-",
        linewidth=1.8,
        zorder=5,
    ),
    "contour": dict(
        color="#1A1A1A",
        linestyle=":",
        linewidth=1.4,
        zorder=4,
    ),
}
plt.rcParams["font.family"] = "monospace"


def _draw_arrow(ax, x, z0, z1):
    ax.annotate(
        "",
        xy=(x, z0),
        xytext=(x, z1),
        arrowprops=dict(arrowstyle="->", color="black", linewidth=0.75),
        zorder=6,
    )


def _band_polygons(strata, floor):
    x, z, layers = strata.x, strata.z, strata.layers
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


def _draw_polygon(ax, geom, **kw):
    if geom.is_empty:
        return
    for p in _polys(geom):
        ax.add_patch(MplPolygon(list(p.exterior.coords), closed=True, zorder=2, **kw))


def _draw_loads(ax, s, h):
    qmax = max(
        (ld.get("q", max(ld.get("q0", 0), ld.get("q1", 0))) for ld in s.loads),
        default=1.0,
    )
    for ld in s.loads:
        if "x" in ld:
            x = ld["x"]
            _draw_arrow(ax, x, s.surface(x), s.surface(x) + h * ld["q"] / qmax)
        else:
            xs = np.linspace(ld["x0"], ld["x1"], max(2, int(ld["x1"] - ld["x0"]) + 1))
            qs = np.interp(xs, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
            tops = s.surface(xs) + h * qs / qmax
            ax.plot(xs, tops, color="black", linewidth=0.75, zorder=6)
            for x, top in zip(xs, tops):
                _draw_arrow(ax, x, s.surface(x), top)


def _draw_water(ax, x, z, color="#0000FF", label="W", ls="-"):
    ax.plot(
        x, z, color=color, linewidth=2, linestyle=ls, solid_capstyle="round", zorder=4
    )
    px = x[0] + 0.9 * (x[-1] - x[0])
    pz = float(np.interp(px, x, z))
    zord = 5
    ax.fill(
        [px - 0.4, px + 0.4, px],
        [pz + 0.4, pz + 0.4, pz],
        facecolor=color,
        edgecolor=color,
        linewidth=1,
        zorder=zord,
    )
    ax.plot(
        [px - 0.7, px + 0.7],
        [pz - 0.3, pz - 0.3],
        color=color,
        linewidth=0.8,
        zorder=zord,
    )
    ax.plot(
        [px - 0.35, px + 0.35],
        [pz - 0.6, pz - 0.6],
        color=color,
        linewidth=0.8,
        zorder=zord,
    )
    ax.text(
        px,
        pz + 0.9,
        label,
        color=color,
        ha="center",
        va="bottom",
        fontsize=9,
        fontweight="bold",
        zorder=zord,
    )


def _draw_raster(ax, s, raster, label=""):
    x0, z0, dx, r = raster
    nz, nx = r.shape
    extent = [
        x0 - dx / 2,
        x0 + (nx - 0.5) * dx,
        z0 - dx / 2,
        z0 + (nz - 0.5) * dx,
    ]
    # vmin, vmax = np.quantile(r, [0.02, 0.98])
    vmin, vmax = 0, 1
    cmap = plt.get_cmap("YlOrRd")
    im = ax.imshow(
        r,
        extent=extent,
        origin="lower",
        cmap=cmap,
        interpolation="nearest",
        zorder=3,
        vmin=vmin,
        vmax=vmax,
    )
    clip = _clip_patch(_outline(s.strata, ax.get_ylim()[0] - 1.0), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)
    cbar = ax.figure.colorbar(im, ax=ax, format="%g")
    if label:
        cbar.set_label(label)
    return cmap(0.0)


def _outline(strata, floor):
    x, top = strata.x, strata.z[0]
    return Polygon(list(zip(x, top)) + [(x[-1], floor), (x[0], floor)])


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


def _label(r):
    tag = r.get("tag")
    if tag in ("ensemble", "deepest", "contour"):
        return None
    parts = []
    for key, sym in (("eta", "\u03b7"), ("fos", "F"), ("area", "A [m²]")):
        if key not in r:
            continue
        v = r[key]
        vs = f"{v:.3g}" if v is not None and np.isfinite(v) else "\u2014"
        parts.append(f"{sym} = {vs}")
    return ", ".join(parts) if parts else tag


def _draw_bands(ax, bands, rgba=None, color=False):
    for i, (layer, poly) in reversed(list(enumerate(bands))):
        fc = FILLS[i % len(FILLS)] if color else (rgba if rgba else "white")
        _draw_polygon(ax, poly, facecolor=fc, edgecolor="black", linewidth=0.9)
    if color:
        ax.legend(
            handles=[
                Patch(facecolor=FILLS[i % len(FILLS)], edgecolor="black", label=L.name)
                for i, (L, _) in enumerate(bands)
            ],
            fontsize=8,
            framealpha=0.9,
        )


def _draw_slope(ax, s, below=0.0, rgba=None, color=False):
    y0, y1 = below, s.zN
    pad = 0.04 * max(y1 - y0, 1.0)
    bands = _band_polygons(s.strata, y0 - 1.0)
    _draw_bands(ax, bands, rgba=rgba, color=color and rgba is None)

    ax.plot(
        s.surface.x,
        s.surface.z,
        color="black",
        linewidth=1.6,
        solid_capstyle="round",
    )
    if s.water_table:
        _draw_water(ax, s.water_table.x, s.water_table.z)
    if s.aquitard is not None:
        i = next(j for j, L in enumerate(s.strata.layers) if L.id == s.aquitard)
        _draw_water(
            ax, s.strata.x, s.strata.z[i + 1], color="#0072B2", label="A", ls="--"
        )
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


def _draw_surfaces(ax, s, surfaces):
    t = np.linspace(0, 1, 200)
    order = {"deepest": 0, "ensemble": 0}
    n_dash = 0
    for r in sorted(surfaces, key=lambda r: order.get(r.get("tag"), 1)):
        x_crack = r.get("crack")
        xy = slip.surface(t, r["points"], x_crack)
        kw = dict(STYLES.get(r.get("tag"), STYLES["reference"]))
        if kw["linestyle"] == "cycle":
            kw["linestyle"] = LINESTYLES[n_dash % len(LINESTYLES)]
            n_dash += 1
        if r.get("tag") == "contour":
            kw["linewidth"] = 0.9 + r["threshold"]
        if x_crack is not None and r.get("tag") not in order:
            ax.plot(
                [x_crack, x_crack],
                [xy[0, 1], float(s.surface(x_crack))],
                color=kw["color"],
                linestyle="--",
                linewidth=max(0.8, 0.75 * kw["linewidth"]),
                alpha=0.8,
                zorder=kw["zorder"],
            )
        ax.plot(xy[:, 0], xy[:, 1], label=_label(r), **kw)
    handles, _ = ax.get_legend_handles_labels()
    if 0 < len(handles) < 8:
        ax.legend()


def slope(s, below=0.0, raster=None, label="", surfaces=None):
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    bg = None if raster is None else _draw_raster(ax, s, raster, label=label)
    _draw_slope(ax, s, below=below, rgba=bg, color=not surfaces and raster is None)
    if surfaces:
        _draw_surfaces(ax, s, surfaces)
    return ax


def profile(ax, x, now, then):
    bx = make_axes_locatable(ax).append_axes("bottom", 1.2, pad=0.15, sharex=ax)
    ax.tick_params(labelbottom=False)
    ax.set_xlabel("")
    bx.plot(x, now, color="black", linewidth=1.4, label="at x")
    bx.plot(x, then, color="#009E73", linewidth=2.2, label="mean after a gate at x")
    bx.set_xlabel("Length [m]")
    bx.set_ylabel("Spread [m]")
    bx.set_ylim(bottom=0.0)
    bx.spines["top"].set_visible(False)
    bx.spines["right"].set_visible(False)
    bx.grid(color="0.85", linewidth=0.6)
    bx.legend(fontsize=8)


def save(path):
    plt.savefig(path, dpi=300)
    plt.close()


def show():
    plt.show()
    plt.close()
