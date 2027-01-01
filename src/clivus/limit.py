import sys

import numpy as np

from . import analysis, model
from .config import cfg


def run(args):
    slope = model.load(cfg.slope)
    cs = [analysis._curve(r["points"], r["crack"]) for r in args.RESULTS]
    step = cfg.search.length.step
    x = np.arange(slope.x0, slope.xN + step / 2, step)
    z = np.min([np.interp(x, *c.T, left=np.inf, right=np.inf) for c in cs], axis=0)
    on = np.isfinite(z)
    # depth below ground of the lowest surface, where any surface reaches
    d = np.maximum(slope.surface(x[on]) - z[on], 0.0)
    np.savetxt(sys.stdout, np.column_stack((x[on], d)), fmt="%.3f")
    return 0
