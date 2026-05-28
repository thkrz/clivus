from matplotlib.patches import Polygon as MplPolygon

from .fig import _polys

HATCHES = ("/", "|", "-", "+", "x", ".", "\\")
BOX = dict(facecolor="white", edgecolor="white", boxstyle="square,pad=0.2")


def _draw(ax, geom, **kw):
    if geom.is_empty:
        return
    for p in _polys(geom):
        ax.add_patch(MplPolygon(list(p.exterior.coords), closed=True, **kw))


def plot(ax, slope, labels=True, hatch=True):
    y0, y1 = slope.z0, slope.zN
    pad = 0.04 * max(y1 - y0, 1.0)

    for i, (name, layer) in enumerate(slope.layers.items()):
        kw = dict(facecolor="white", edgecolor="black", linewidth=0.9)
        if hatch:
            kw["hatch"] = HATCHES[i % len(HATCHES)]
        _draw(ax, layer.polygon, **kw)
        if labels and not layer.polygon.is_empty:
            p = layer.polygon.representative_point()
            ax.text(p.x, p.y, str(name), ha="center", va="center", fontsize=8, bbox=BOX)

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
            bbox=BOX,
        )

    ax.set_xlim(slope.x0, slope.xn)
    ax.set_ylim(y0 - pad, y1 + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Length")
    ax.set_ylabel("Height")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="0.85", linewidth=0.6)
    ax.set_axisbelow(True)
    return ax
