import numpy as np
import sys
from scipy.optimize import brentq
from . import bezier, data, lem, log, model, search, slip
from .config import cfg


def shape(s, spec):
    mode, rest = spec.split(":", 1)
    coords = [float(c) for c in rest.split(",")]
    N = cfg.search.control_points
    if mode == "arc":
        cx, cy = coords[:2]
        r = coords[2] if len(coords) > 2 else None
        return slip.arc(s, N, (cx, cy), r=r)
    if mode == "polyline":
        return slip.line(s, N, np.array(coords).reshape(-1, 2))
    if mode == "bez":
        return np.array(coords).reshape(-1, 2)
    log.fatal(f"unknown mode: {mode} (use 'arc', 'polyline', or 'bez')")


def run(args):
    slope = model.load(cfg.slope)
    points = shape(slope.surface, args.slip)
    xy = bezier.curve(search.anchors(points[0], points[-1]), points)
    cut = slope.cut(xy)
    n_min = cfg.search.slices.n_min
    if args.factor is not None:
        eta, crack = lem.razdolsky(cut, args.factor, n_min)
    else:

        def func(f):
            eta, _ = lem.razdolsky(cut, f, n_min)
            if np.isinf(eta):
                return 1000 if f > 1 else -1000
            return eta

        lo, hi = 0.05, 5.0
        for _ in range(5):
            if np.sign(func(lo)) != np.sign(func(hi)):
                break
            lo = max(0.001, lo / 2)
            hi *= 2
        eta = brentq(func, lo, hi)
        _, crack = lem.razdolsky(cut, eta, n_min)
    data.dump([[points, eta, xy[crack, 0] if crack is not None else None]], sys.stdout)
    return 0
