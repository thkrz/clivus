import numpy as np
import sys
from . import bezier, data, lem, log, model, search, slip
from .config import cfg


def shape(s, spec: str) -> np.ndarray:
    """arc:cx,cy[,r] | pwl:x,y,... | bez:x,z,..."""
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
    slope = model.load(cfg.slope, flip=cfg.flip)
    points = shape(slope.surface, args.slip)
    xy = bezier.curve(search.anchors(points[0], points[-1]), points)
    cut = slope.cut(xy)
    n_min = cfg.search.slices.n_min
    if cfg.search.method == "razdolsky":
        if args.factor is not None:
            eta, crack = lem.razdolsky(cut, args.factor, n_min)
        else:
            eta, crack = lem.razdolsky_(cut, n_min)
    elif cfg.search.method == "spencer":
        eta, crack = lem.spencer(cut)
        if args.factor is not None:
            eta /= args.factor
    else:
        log.fatal(f"unknown method: {cfg.search.method}")
    data.dump([[points, eta, xy[crack, 0] if crack is not None else None]], sys.stdout)
    return 0
