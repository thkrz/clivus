from matplotlib.patches import Polygon as MplPolygon

from .u import _polys, _bedrock

BOX = dict(facecolor="white", edgecolor="white", boxstyle="square,pad=0.2")


def _draw(ax, geom, **kw):
    if geom.is_empty:
        return
    for p in _polys(geom):
        ax.add_patch(MplPolygon(list(p.exterior.coords), closed=True, zorder=3, **kw))


def plot(ax, slope, below=2, overlay=False, labels=True):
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
    ax.set_xlabel("Length")
    ax.set_ylabel("Height")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="0.85", linewidth=0.6)
    ax.set_axisbelow(True)
    return ax
