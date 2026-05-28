import matplotlib.pyplot as plt
import numpy as np
import sys
from sstab.cli import load_cfg
from sstab import bezier, model, show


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
    while x1 < slope.xn:
        x2 = x1 + cfg.analysis.search.length.min
        while x2 < slope.xn:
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
    print(cfg)
    exit(0)

    slope = model.load(cfg.slope)
    f = cfg.analysis.FOS
    t = np.linspace(0, 1, 200)

    df = np.loadtxt("results.csv", delimiter=",")


    fig, ax = plt.subplots()
    show.plot_slope(slope, ax=ax)
    for data in df:
        mu = data[0]
        p = data[1:].reshape(4, 2)
        pts = bezier.curve(t, p)

        if 0.001 < mu < 0.01:
            ax.plot(pts[:, 0], pts[:, 1], color="red")

    plt.show()
