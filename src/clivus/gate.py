import sys

import numpy as np

from . import analysis, model, plot
from .config import cfg


def _spread(d):
    """10-90% depth range at each station of the traces that reach it (NaN: does not)"""
    out = np.zeros(d.shape[1])
    on = np.isfinite(d).any(axis=0)
    if on.any():
        lo, hi = np.nanpercentile(d[:, on], [10, 90], axis=0)
        out[on] = hi - lo
    return out


def remaining(d, tol):
    # a borehole that meets no slip surface keeps the traces that do not reach it
    out = np.empty(d.shape[1])
    for k, c in enumerate(d.T):
        miss = np.isnan(c)
        same = (np.abs(c[:, None] - c) <= tol) | (miss[:, None] & miss)
        keep, n = np.unique(same, axis=0, return_counts=True)
        out[k] = np.average([_spread(d[m]).mean() for m in keep], weights=n)
    return out


def run(args):
    slope = model.load(cfg.slope)
    cs = [analysis._curve(r["points"], r["crack"]) for r in args.RESULTS]
    step = cfg.search.length.step
    x = np.arange(slope.x0, slope.xN + step / 2, step)
    z = np.array([np.interp(x, *c.T, left=np.nan, right=np.nan) for c in cs])
    on = np.isfinite(z).any(axis=0)
    x, z = x[on], z[:, on]
    d = np.maximum(slope.surface(x) - z, 0.0)
    now, then = _spread(d), remaining(d, args.tol)
    for row in zip(x, now, then):
        sys.stdout.write("%.3f %.3f %.3f\n" % row)
    if args.out:
        ax = plot.slope(slope, below=np.floor(np.nanmin(z)), surfaces=args.RESULTS)
        plot.profile(ax, x, now, then)
        plot.save(args.out)
    return 0
