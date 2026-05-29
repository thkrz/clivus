import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import numpy as np
import sys
from sstab.cli import load_cfg
from sstab import bezier, model, fig, data


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.analysis.search.slices.width))
    N = max(N, cfg.analysis.search.slices.n_min)
    N = min(N, cfg.analysis.search.slices.n_max)
    return np.linspace(0, 1, N)


if __name__ == "__main__":
    cfg = load_cfg(sys.argv[-1])

    slope = model.load(cfg.slope)
    results = data()

    N = len(results)
    n = 1
    step = 5
    for p, mu in results[::step]:
        head, tail = p[0, :], p[-1, :]
        ts = anchors(head, tail)
        pts = bezier.curve(ts, p)

        fig0, ax = plt.subplots()
        fig.slope.plot(ax, slope, labels=False)
        ax.plot(pts[:, 0], pts[:, 1], color="red", marker="x", zorder=4)
        ax.scatter(p[:, 0], p[:, 1], color="blue", marker="X", zorder=4)
        ax.set_title(f"{n}/{N} (mu: {mu:.3f})")
        plt.show()
        plt.close()
        n += step
