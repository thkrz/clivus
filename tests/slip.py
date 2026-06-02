import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from clivus import bezier, data, config, model, lem, plot
from clivus.search import anchors

matplotlib.use("TkAgg")

if __name__ == "__main__":
    config.init(data.CONF_TOML)
    cfg = config.cfg
    slope = model.load(cfg.slope)
    results = data.load()
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    plot._slope(ax, slope, labels=False)
    for res in results:
        p, mu = res
        if mu < 0.2:
            continue
        ts = anchors(p[0, :], p[-1, :])
        pts = bezier.curve(ts, p)
        # e, t = lem.razdolsky(slope.cut(pts), 1.3, 10)
        # for ee in e:
        #     print(ee)
        # exit(0)

        # plt.title(f"MU = {mu}, BAND = {v:.3f}")
        # plt.plot(t)
        # plt.show()
        # exit(0)
        ax.plot(pts[:, 0], pts[:, 1], zorder=5)
    plt.show()
