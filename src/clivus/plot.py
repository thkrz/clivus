import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Polygon as MplPolygon
from shapely.geometry import Polygon
from shapely.ops import unary_union

from . import bezier, slip

LINESTYLES = ["--", ":", "-.", (0, (9, 3)), (0, (5, 2, 1, 2)), (0, (3, 2, 1, 2, 1, 2))]
STYLES = {
    "ensemble": dict(color="0.6", linestyle="-", linewidth=0.6, alpha=0.25, zorder=3),
    "medoid": dict(color="black", linestyle="cycle", linewidth=1.4, zorder=4),
    "critical": dict(color="green", linestyle="-", linewidth=2.4, zorder=5),
    "reference": dict(color="tab:blue", linestyle="-", linewidth=1.8, zorder=5),
    "contour": dict(color="tab:red", linestyle=":", linewidth=1.8, zorder=4),
}
plt.rcParams["font.family"] = "monospace"


def _label(r, a: float) -> str | None:
    tag = r.get("tag")
    if tag == "ensemble":
        return None
    mag = f", M = {a:.1f} m\u00b2"
    if tag == "contour":
        return f"Thresh. > {r['threshold']:g}{mag}"
    key = "eta" if "eta" in r else "fos"
    v = r.get(key)
    if v is None:
        return tag
    sym = "\u03b7" if key == "eta" else "F"
    vs = f"{v:.3g}" if np.isfinite(v) else "\u2014"
    sz = f", N = {r['size']}" if tag == "medoid" else ""
    return f"{sym} = {vs}{sz}{mag}"


def _draw_arrow(ax, x: float, z0: float, z1: float) -> None:
    ax.annotate(
        "",
        xy=(x, z0),
        xytext=(x, z1),
        arrowprops=dict(arrowstyle="->", color="black", linewidth=0.75),
        zorder=6,
    )


def _band_polygons(strata, floor: float) -> list:
    x, z, layers = strata.x, strata.z, strata.layers
    bots = list(z[1:]) + [np.full_like(x, floor)]
    out = []
    for top, bot, L in zip(z, bots, layers):
        polys = _polygon_segments(x, top, bot)
        poly = unary_union(polys) if polys else Polygon()
        out.append((L, poly if poly.is_valid else poly.buffer(0)))
    return out


def _clip_patch(geom, ax) -> PathPatch:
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


def _draw_polygon(ax, geom, **kw) -> None:
    if geom.is_empty:
        return
    for p in _polys(geom):
        ax.add_patch(MplPolygon(list(p.exterior.coords), closed=True, zorder=2, **kw))


def _draw_loads(ax, s, h: float) -> None:
    qmax = max(
        (ld.get("q", max(ld.get("q0", 0), ld.get("q1", 0))) for ld in s.loads),
        default=1.0,
    )
    for ld in s.loads:
        if "x" in ld:  # point load
            x = ld["x"]
            _draw_arrow(ax, x, s.surface(x), s.surface(x) + h * ld["q"] / qmax)
        else:  # distributed load, linearly varying q0->q1
            xs = np.linspace(ld["x0"], ld["x1"], max(2, int(ld["x1"] - ld["x0"]) + 1))
            qs = np.interp(xs, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
            tops = s.surface(xs) + h * qs / qmax
            ax.plot(xs, tops, color="black", linewidth=0.75, zorder=6)
            for x, top in zip(xs, tops):
                _draw_arrow(ax, x, s.surface(x), top)


def _draw_water(ax, wt) -> None:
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


def _draw_raster(ax, s, raster: tuple, label: str = ""):
    x0, z0, dx, r = raster
    nz, nx = r.shape
    extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]
    vmin, vmax = np.quantile(r, [0.02, 0.98])
    cmap = plt.get_cmap("RdYlBu_r")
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


def _outline(strata, floor: float):
    x, top = strata.x, strata.z[0]
    return Polygon(list(zip(x, top)) + [(x[-1], floor), (x[0], floor)])


def _polygon_segments(x: np.ndarray, top: np.ndarray, bot: np.ndarray) -> list:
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


def _polys(geom) -> list:
    return geom.geoms if hasattr(geom, "geoms") else [geom]


def _draw_slope(ax, s, below: float = 0.0, rgba: tuple | None = None) -> None:
    y0, y1 = below, s.zN
    pad = 0.04 * max(y1 - y0, 1.0)
    floor = y0 - 1.0

    bands = _band_polygons(s.strata, floor)

    phis = [L.material.phi for L, _ in bands]
    pmin = np.min(phis) if phis else 0
    pmax = np.max(phis) if phis else 1
    # cmap = plt.cm.viridis
    cmap = plt.cm.cividis

    for layer, poly in reversed(bands):
        kw = dict(edgecolor="black", linewidth=0.9)
        if rgba is not None:
            kw["facecolor"] = rgba
        else:
            p = layer.material.phi
            v = 0.5 if pmax <= pmin else (p - pmin) / (pmax - pmin)
            kw["facecolor"] = cmap(v)
            kw["alpha"] = 0.5
        _draw_polygon(ax, poly, **kw)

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


def _draw_surfaces(ax, s, surfaces: list) -> None:
    t = np.linspace(0, 1, 200)
    order = {"ensemble": 0}
    n_dash = 0
    for r in sorted(surfaces, key=lambda r: order.get(r.get("tag"), 1)):
        x_crack = r.get("crack")
        xy = bezier.curve(t, r["points"])
        xy_full = xy
        if x_crack is not None:
            xy = slip.surface(t, r["points"], x_crack)
        kw = dict(STYLES.get(r.get("tag"), STYLES["reference"]))
        if kw["linestyle"] == "cycle":
            kw["linestyle"] = LINESTYLES[n_dash % len(LINESTYLES)]
            n_dash += 1
        if r.get("tag") == "contour":
            kw["color"] = plt.cm.Reds(0.4 + 0.6 * r["threshold"])
        if x_crack is not None and r.get("tag") != "ensemble":
            i = np.searchsorted(xy_full[:, 0], x_crack)
            if i > 0:
                xy_b = xy_full[:i]
                if len(xy) > 0:
                    xy_b = np.vstack([xy_b, xy[:1]])
                bkw = dict(kw)
                bkw.pop("label", None)
                bkw["linestyle"] = ":"
                ax.plot(xy_b[:, 0], xy_b[:, 1], **bkw)
            ax.plot(
                [x_crack, x_crack],
                [xy[0, 1], float(s.surface(x_crack))],
                color="0.7",
                linestyle="--",
                linewidth=1.4,
                zorder=4,
            )
        label = _label(r, slip.area(s.surface, xy))
        ax.plot(xy[:, 0], xy[:, 1], label=label, **kw)
    handles, _ = ax.get_legend_handles_labels()
    if 0 < len(handles) < 8:
        ax.legend()


def slope(s, below: float = 0.0, raster=None, label: str = "", surfaces=None):
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    bg = None if raster is None else _draw_raster(ax, s, raster, label=label)
    _draw_slope(ax, s, below=below, rgba=bg)
    if surfaces:
        _draw_surfaces(ax, s, surfaces)
    return ax


def save(path) -> None:
    plt.savefig(path, dpi=300)
    plt.close()


def show() -> None:
    plt.show()
    plt.close()
