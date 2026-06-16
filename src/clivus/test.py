import numpy as np

from . import bezier, data, log, model, plot, search, slip
from .config import cfg


def ftest(slope, p0, fcrit, tol=1e-2):
    from . import lem

    n_min = cfg.search.slices.n_min

    head, tail = p0[0], p0[-1]
    ts = search.anchors(head, tail)
    xy = bezier.curve(ts, p0)
    slices = slope.cut(xy)
    eta = lem.razdolsky(slices, fcrit, n_min)
    return np.abs(eta - 1) < tol


def run(args):
    slope = model.load(cfg.slope)

    return 0
