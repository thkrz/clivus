import sys

import numpy as np

from . import analysis, model, plot
from .config import cfg


def _spread(d):
    lo, hi = np.percentile(d, [10, 90], axis=0)
    return hi - lo


def remaining(d, tol):
    """Expected mean spread after a gate of half-height tol at each column.

    Every trace in turn is taken as the true one; the traces within tol of
    its depth at the gate are kept.
    """
    out = np.empty(d.shape[1])
    for k, c in enumerate(d.T):
        keep, n = np.unique(np.abs(c[:, None] - c) <= tol, axis=0, return_counts=True)
        out[k] = np.average([_spread(d[m]).mean() for m in keep], weights=n)
    return out


def run(args):
    slope = model.load(cfg.slope)
    cs = [analysis._curve(r["points"], r["crack"]) for r in args.RESULTS]
    step = cfg.search.length.step
    x = np.arange(slope.x0, slope.xN + step / 2, step)
    z = np.array([np.interp(x, *c.T, left=np.inf, right=np.inf) for c in cs])
    on = np.isfinite(z).any(axis=0)
    x, z = x[on], z[:, on]
    # depth below ground, zero where a trace does not reach
    d = np.maximum(slope.surface(x) - z, 0.0)
    now, then = _spread(d), remaining(d, args.tol)
    for row in zip(x, now, then):
        sys.stdout.write("%.3f %.3f %.3f\n" % row)
    if args.out:
        ax = plot.slope(slope, below=np.floor(z.min()), surfaces=args.RESULTS)
        plot.profile(ax, x, now, then)
        plot.save(args.out)
    return 0
