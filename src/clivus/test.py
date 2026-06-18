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
    elif mode == "polyline":
        xy = np.array(coords).reshape(-1, 2)
        return slip.line(s, N, xy)
    elif mode == "bez":
        return np.array(coords).reshape(-1, 2)
    else:
        log.fatal(f"unknown mode: {mode} (use 'arc', 'polyline', or 'bez')")


def run(args):
    slope = model.load(cfg.slope)
    points = shape(slope.surface, args.slip)
    head, tail = points[0], points[-1]
    ts = search.anchors(head, tail)
    xy = bezier.curve(ts, points)
    cut = slope.cut(xy)
    n_min = cfg.search.slices.n_min

    results = [[points, None, None]]
    if args.factor is not None:
        eta, crack = lem.razdolsky(cut, args.factor, n_min)
        results[0][1] = eta
        results[0][2] = xy[crack, 0] if crack is not None else None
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
        f = brentq(func, lo, hi)
        _, crack = lem.razdolsky(cut, f, n_min)
        results[0][1] = f
        results[0][2] = xy[crack, 0] if crack is not None else None
    data.dump(results, sys.stdout)
    return 0
