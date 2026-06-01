import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import numpy as np
import sys
from sstab.cli import load_cfg
from sstab import bezier, model, plot, search


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.analysis.search.slices.width))
    N = max(N, cfg.analysis.search.slices.n_min)
    N = min(N, cfg.analysis.search.slices.n_max)
    return np.linspace(0, 1, N)


if __name__ == "__main__":
    cfg = load_cfg(sys.argv[-1])

    search.cfg = cfg
    slope = model.load(cfg.slope)

    for ts, init in search.candidates(slope):
        fig, ax = plt.subplots()
        plot._slope(ax, slope, labels=False)
        for p0 in init:
            pts = bezier.curve(ts, p0)
            ax.plot(pts[:, 0], pts[:, 1], zorder=10)
        plt.show()
        plt.close()
