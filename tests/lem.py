import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import numpy as np
import sys
from sstab.cli import load_cfg
from sstab import bezier, lem, model, hydro, fig


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.analysis.search.slices.width))
    N = max(N, cfg.analysis.search.slices.n_min)
    N = min(N, cfg.analysis.search.slices.n_max)
    return np.linspace(0, 1, N)


def candidates(slope):
    n = cfg.analysis.control_points
    sag = (
        cfg.analysis.search.depth.max_ratio + cfg.analysis.search.depth.min_ratio
    ) * 0.5
    x1 = slope.x0
    while x1 < slope.xN:
        x2 = x1 + cfg.analysis.search.length.min
        while x2 < slope.xN:
            a = np.stack([x1, slope.surface(x1)])
            b = np.stack([x2, slope.surface(x2)])
            if a[1] > b[1] + cfg.analysis.search.depth.min_drop:
                yield (
                    anchors(a, b),
                    bezier.arc(a, b, n, sag),
                    bezier.line(a, b, n),
                )
            x2 += cfg.analysis.search.length.step
        x1 += cfg.analysis.search.length.step


if __name__ == "__main__":
    cfg = load_cfg(sys.argv[-1])

    try:
        r = cfg.pore_pressure.raster
        pp = hydro.sampler(r)
    except Exception:
        pp = None

    slope = model.load(cfg.slope)
    f = cfg.analysis.FOS

    for ts, arc0, line0 in candidates(slope):
        pts = bezier.curve(ts, line0)
        slices = slope.cut(pts, pp)
        e, t = lem.razdolsky(slices, f, return_forces=True)
        x = np.arange(len(e))

        fig0, axs = plt.subplots(2, 1)
        fig.slope.plot(axs[0], slope, labels=False)
        axs[0].plot(pts[:, 0], pts[:, 1], color="red", zorder=4)

        axs[1].plot(x, e)
        axs[1].plot(x, t)
        plt.show()
        plt.close()
