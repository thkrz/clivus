import sys

import numpy as np

from . import data, model, slip
from .config import cfg


def run(args):
    slope = model.load(cfg.slope)
    t = np.linspace(0.0, 1.0, 200)

    records = []
    for i, r in enumerate(args.FILE):
        pts = np.asarray(r["points"], float).reshape(-1, 2)
        crack = r.get("crack")
        A = slip.area(slope.surface, slip.surface(t, pts, crack))
        r["area"] = A
        records.append(r)
    sys.stdout.write(data.dumps(records))
    return 0
