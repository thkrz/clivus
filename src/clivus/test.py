import numpy as np
import sys
from scipy.optimize import brentq
from . import bezier, data, lem, log, model, search, slip
from .config import cfg


def shape(s, spec: str) -> np.ndarray:
    """Parse a --slip spec string and return Bezier control points.

    Supported formats:
        arc:cx,cy[,r]        circular arc through the slope surface
        pwl:x1,y1,...        piecewise-linear surface clipped to slope
        bez:x0,z0,x1,z1,...  raw Bezier control points

    Args:
        s:    slope Surface instance.
        spec: slip surface specification string.

    Returns:
        (n, 2) array of Bezier control points.
    """
    mode, rest = spec.split(":", 1)
    coords = [float(c) for c in rest.split(",")]
    if cfg.flip:
        sumx = s.x[0] + s.x[-1]
        if mode == "arc":
            coords[0] = sumx - coords[0]
        else:
            pts = np.array(coords).reshape(-1, 2)
            pts[:, 0] = sumx - pts[:, 0]
            coords = pts[::-1].ravel().tolist()
    N = cfg.search.control_points
    if mode == "arc":
        cx, cy = coords[:2]
        r = coords[2] if len(coords) > 2 else None
        return slip.arc(s, N, (cx, cy), r=r)
    if mode == "pwl":
        return slip.pwl(s, N, np.array(coords).reshape(-1, 2))
    if mode == "bez":
        return np.array(coords).reshape(-1, 2)
    log.fatal(f"unknown mode: {mode} (use 'arc', 'pwl', or 'bez')")


def run(args) -> int:
    """Evaluate a user-defined slip surface and print results to stdout.

    If args.factor is given, computes η at that FOS value.
    Otherwise solves for the FOS at which η = 1 (equilibrium) using Brent's method.
    """
    slope = model.load(cfg.slope, flip=cfg.flip)
    points = shape(slope.surface, args.slip)
    xy = bezier.curve(search.anchors(points[0], points[-1]), points)
    cut = slope.cut(xy)
    n_min = cfg.search.slices.n_min
    if args.factor is not None:
        eta, crack = lem.razdolsky(cut, args.factor, n_min)
    else:

        def func(f: float) -> float:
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
