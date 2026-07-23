import numpy as np
from . import log, model, slip
from .config import cfg


def run(args):
    slope = model.load(cfg.slope)
    t = np.linspace(0.0, 1.0, 200)

    for r in args.FILE:
        pts = np.asarray(r["points"], float).reshape(-1, 2)
        crack = r.get("crack")
        xy = slip.surface(t, pts, crack)
        A = slip.area(slope.surface, xy)
        tag = r.get("tag", "")
        log.info(f"{tag}  A = {A:.2f} m²")

    return 0
