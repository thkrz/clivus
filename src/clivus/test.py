import numpy as np
import sys
from . import bezier, data, lem, log, model, search, slip
from .config import cfg


def shape(s, spec):
    """arc:cx,cy[,r] | pwl:x,y,... | bez:x,z,..."""
    mode, rest = spec.split(":", 1)
    if mode == "arc":
        c = [float(x) for x in rest.split(",")]
        if cfg.flip:
            sumx = s.x[0] + s.x[-1]
            c[0] = sumx - c[0]
        cx, cy = c[:2]
        r = c[2] if len(c) > 2 else None
        return slip.arc(s, cfg.search.control_points, (cx, cy), r=r)
    pts = np.array([float(x) for x in rest.split(",")]).reshape(-1, 2)
    if cfg.flip:
        sumx = s.x[0] + s.x[-1]
        pts[:, 0] = sumx - pts[:, 0]
        pts = pts[::-1]
    N = cfg.search.control_points
    if mode == "pwl":
        return slip.pwl(s, N, pts)
    if mode == "bez":
        return pts
    log.fatal(f"unknown mode: {mode} (use 'arc', 'pwl', or 'bez')")


def run(args):
    slope = model.load(cfg.slope, flip=cfg.flip)
    with open(args.FILE) as f:
        for ln in f:
            if not ln.strip():
                continue
            tok = ln.split(";", 1)
            slipdef = tok[0].strip()
            fos = float(tok[1]) if len(tok) > 1 and tok[1].strip() else None

            points = shape(slope.surface, slipdef)
            xy = bezier.curve(search.anchors(points[0], points[-1]), points)
            cut = slope.cut(xy, crack=cfg.search.crack)
            n_min = cfg.search.slices.n_min
            if fos is not None:
                eta, crack = lem.razdolsky(cut, fos, n_min)
            else:
                eta, crack = lem.razdolsky_(cut, n_min)
            data.dump(
                [[points, eta, xy[crack, 0] if crack is not None else None]], sys.stdout
            )
    return 0
