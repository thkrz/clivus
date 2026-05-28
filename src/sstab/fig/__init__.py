#import matplotlib

#matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch

from .. import bezier, model, rast
from . import slope
from .u import _polys, _outline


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

    clip = _clip_patch(_outline(s), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)

    cbar = ax.figure.colorbar(im, ax=ax)
    if label:
        cbar.set_label(label)
    return im


def make(args):
    s = model.load(args.cfg.slope)

    fig, axs = plt.subplots(2, 2, sharex=True, sharey=True, dpi=300, figsize=(10, 5))

    ax = axs[0, 0]
    slope.plot(ax, s)
    ax.set_xlabel("(a)")
    ax.set_ylabel("")

    ax = axs[0, 1]
    slope.plot(ax, s, overlay=True)
    imshow(ax, s, *rast.load("u.asc"))
    ax.set_xlabel("(b)")
    ax.set_ylabel("")

    ax = axs[1, 0]
    slope.plot(ax, s, overlay=True)
    imshow(ax, s, *rast.load("critical.asc"))
    ax.set_xlabel("(c)")
    ax.set_ylabel("")

    ax = axs[1, 1]
    data = np.loadtxt("results.csv", delimiter=",")
    mu = []
    p = []
    for row in data:
        mu.append(row[0])
        p_flat = row[1:]
        p.append(p_flat.reshape(-1, 2))  # reconstruct (n, 2) shape

    slope.plot(ax, s, labels=False)

    mu = np.array(mu)
    idx = np.argsort(mu)
    t = np.linspace(0, 1, 200)
    p_crit = p[idx[0]]
    pts = bezier.curve(t, p_crit)
    ax.plot(pts[:, 0], pts[:, 1], color="red", linewidth=2, label="Critical", zorder=4)

    p_mean = np.average(p, axis=0, weights=1 - mu)
    pts = bezier.curve(t, p_mean)
    ax.plot(
        pts[:, 0],
        pts[:, 1],
        color="green",
        linewidth=2,
        label="Weighted mean",
        zorder=4,
    )
    ax.legend()
    ax.set_xlabel("(d)")
    ax.set_ylabel("")

    plt.savefig("results.pdf", dpi=300)
    plt.close()
    return 0
