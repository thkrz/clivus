import matplotlib

matplotlib.use("TKAgg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPolygon
from shapely.geometry import Polygon, MultiPolygon
from shapely.ops import unary_union

from . import grid, model


# def crit():
#     r = cfg.grid.resolution
#     x0, z0, nx, nz, xs, zs = grid.pgrid(slope, r, bottom=1)
#     xx, yy = np.meshgrid(xs, zs)
#     pts = [Point(x, z) for z in zs for x in xs]
#     nx, nz = int(np.ceil(nx)), int(np.ceil(nz))
#     c = np.zeros((nz, nx), dtype=np.uint16)
#     t = np.linspace(0, 1, 200)
#     for p in results:
#         if p is None:
#             continue
#         line = LineString(bezier.curve(t, p))
#         tube = line.buffer(r / 2, cap_style="flat", join_style="mitre")
#         tube_prep = prep(tube)
#         mask = np.fromiter(
#             (tube_prep.intersects(p) for p in pts), dtype=bool, count=len(pts)
#         )
#         c += mask.reshape(nz, nx).astype(np.uint16)
#     grid.save("critical.asc", x0, z0, r, c)


def _parts(geom):
    if geom.is_empty:
        return
    if isinstance(geom, Polygon):
        yield geom
        return
    if isinstance(geom, MultiPolygon):
        yield from geom.geoms
        return
    raise TypeError(type(geom))


def _add(ax, geom, **kw):
    for poly in _parts(geom):
        ax.add_patch(MplPolygon(poly.exterior.coords[:], closed=True, **kw))


def _y_limits(slope):
    sy = slope.surface.z
    y0 = min(
        [float(sy.min())]
        + [
            layer.polygon.bounds[1]
            for layer in slope.layers.values()
            if not layer.polygon.is_empty
        ]
    )
    y1 = float(sy.max())
    dy = max(y1 - y0, 1.0)
    pad = 0.04 * dy
    return y0, y1, pad


def _slope_geom(slope):
    polys = [
        layer.polygon for layer in slope.layers.values() if not layer.polygon.is_empty
    ]
    return unary_union(polys)


def _style(ax, slope, y0, y1, pad):
    ax.set_xlim(slope.x0, slope.xn)
    ax.set_ylim(y0 - pad, y1 + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Length")
    ax.set_ylabel("Height")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="0.85", linewidth=0.6)
    ax.set_axisbelow(True)


def plot_slope(slope, path=None, ax=None, labels=True, figsize=(10, 4.8)):
    if ax is None or path is not None:
        fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)

    hatches = ("/", "|", "-", "+", "x", ".", "\\\\")
    box = dict(facecolor="white", edgecolor="white", boxstyle="square,pad=0.2")
    y0, y1, pad = _y_limits(slope)

    for i, (name, layer) in enumerate(slope.layers.items()):
        _add(
            ax,
            layer.polygon,
            facecolor="white",
            edgecolor="black",
            linewidth=0.9,
            hatch=hatches[i % len(hatches)],
            joinstyle="round",
        )
        if labels and not layer.polygon.is_empty:
            p = layer.polygon.representative_point()
            ax.text(
                p.x,
                p.y,
                str(name),
                ha="center",
                va="center",
                fontsize=8,
                color="black",
                bbox=box,
            )

    ax.plot(
        slope.surface.x,
        slope.surface.z,
        color="black",
        linewidth=1.6,
        solid_capstyle="round",
    )

    if labels:
        ax.text(
            0.5 * (slope.x0 + slope.xn),
            y0 - 0.5 * pad,
            "bedrock",
            ha="center",
            va="center",
            fontsize=8,
            color="black",
            bbox=box,
        )

    _style(ax, slope, y0, y1, pad)

    if path:
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)
    if ax is None:
        return fig, ax
    return ax


def plot_hydro(rast, slope, path=None, figsize=(10, 4.8)):
    fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)

    y0, y1, pad = _y_limits(slope)
    geom = _slope_geom(slope)

    x0, z0, dx, u = grid.load(rast)
    nz, nx = u.shape
    extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]

    im = ax.imshow(
        u,
        extent=extent,
        origin="upper",
        aspect="equal",
        cmap="RdYlBu_r",
        interpolation="nearest",
    )

    for poly in _parts(geom):
        patch = MplPolygon(poly.exterior.coords[:], closed=True, transform=ax.transData)
        im.set_clip_path(patch)
        break

    _add(
        ax,
        geom,
        facecolor="none",
        edgecolor="black",
        linewidth=1.0,
        joinstyle="round",
    )

    ax.plot(
        slope.surface.x,
        slope.surface.z,
        color="black",
        linewidth=1.6,
        solid_capstyle="round",
    )

    _style(ax, slope, y0, y1, pad)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Pore Pressure [Pa]")

    if path:
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)
    return fig, ax


from matplotlib.patches import PathPatch
from matplotlib.path import Path


def _clip_patch(geom, ax):
    paths = []
    for poly in _parts(geom):
        coords = poly.exterior.coords[:]
        codes = [Path.MOVETO] + [Path.LINETO] * (len(coords) - 2) + [Path.CLOSEPOLY]
        paths.append(Path(coords, codes))
    compound = Path.make_compound_path(*paths)
    return PathPatch(
        compound, transform=ax.transData, facecolor="none", edgecolor="none"
    )


def drape(name, slope, path=None, figsize=(10, 4.8)):
    fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)

    y0, y1, pad = _y_limits(slope)
    geom = _slope_geom(slope)

    x0, z0, dx, rast = grid.load(name)
    nz, nx = rast.shape
    extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]

    im = ax.imshow(
        rast,
        extent=extent,
        origin="lower",
        aspect="equal",
        cmap="RdYlBu_r",
        interpolation="nearest",
    )

    patch = _clip_patch(geom, ax)
    ax.add_patch(patch)
    im.set_clip_path(patch)

    _add(
        ax, geom, facecolor="none", edgecolor="black", linewidth=1.0, joinstyle="round"
    )
    ax.plot(
        slope.surface[:, 0],
        slope.surface[:, 1],
        color="black",
        linewidth=1.6,
        solid_capstyle="round",
    )

    _style(ax, slope, y0, y1, pad)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Pore Pressure [Pa]")

    if path:
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)
    return fig, ax


def run(args):
    slope = model.load(args.cfg.slope)
    plot_slope(slope, path="slope.pdf")
    drape("examples/critical.asc", slope, path="crit.pdf")
    return 0
