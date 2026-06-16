from . import bezier, model, search, slip
from .config import cfg


def ftest(slope, p0, fcrit, tol=1e-2):
    from . import lem

    n_min = cfg.search.slices.n_min

    head, tail = p0[0], p0[-1]
    ts = search.anchors(head, tail)
    xy = bezier.curve(ts, p0)
    slices = slope.cut(xy)
    eta = lem.razdolsky(slices, fcrit, n_min)
    return eta


def run(args):
    slope = model.load(cfg.slope)
    p_crit = slip.arc(slope.surface, cfg.search.control_points, (-19.814, 20.872), r=33.062)
    eta = ftest(slope, p_crit, 1.109)
    print(eta)

    return 0
