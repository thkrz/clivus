import numpy as np
import sys
from . import bezier, data, lem, log, model, search, slip
from .config import cfg


def match(pts, cands):
    dists = [np.linalg.norm(pts - c[0], axis=1) for c in cands]
    ds = [d.mean() for d in dists]
    i = np.argmin(ds)
    return i, ds[i], dists[i].max()


def stats(sl, xy):
    head = xy[0]
    tail = xy[-1]
    L = np.linalg.norm(head - tail)
    t = (tail - head) / L
    n = np.array([t[1], -t[0]])
    dn = (xy - head) @ n
    dr = dn.max() / L
    return L, sl.b.mean(), len(sl), dr


def shape(s, spec):
    """arc:cx,cy[,r] | pwl:x,y,... | bez:x,z,..."""
    mode, rest = spec.split(":", 1)
    if mode == "arc":
        c = [float(x) for x in rest.split(",")]
        cx, cy = c[:2]
        r = c[2] if len(c) > 2 else None
        return slip.arc(s, cfg.search.control_points, (cx, cy), r=r)
    pts = np.array([float(x) for x in rest.split(",")]).reshape(-1, 2)
    N = cfg.search.control_points
    if mode == "pwl":
        return slip.pwl(s, N, pts)
    if mode == "bez":
        return pts
    log.fatal(f"unknown mode: {mode} (use 'arc', 'pwl', or 'bez')")


def run(args):
    slope = model.load(cfg.slope)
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
            if args.refine and np.isinf(eta) and fos is not None:
                rp, reta, rx = search.refine(points, slope)
                if np.isinf(reta):
                    log.alert(f"{slipdef}: inadmissible, refine failed")
                else:
                    points, eta = rp, reta
                    xy = bezier.curve(search.anchors(points[0], points[-1]), points)
                    cut = slope.cut(xy, crack=cfg.search.crack)
                    crack = (
                        None if rx is None else int(np.argmin(np.abs(xy[:, 0] - rx)))
                    )
                    pts = ",".join(f"{v:.6g}" for v in points.flatten())
                    log.alert(f"bez:{pts}: refined (eta={eta:.3f})")

            results = [[points, eta, xy[crack, 0] if crack is not None else None]]
            s = ""
            if args.match is not None and len(args.match) > 0:
                i, d, dmax = match(points, args.match)
                s = f"\tmatch #{i + 1} d={d:.3g} m (max. d={dmax:.3g} m)"
                results.append(args.match[i])
            L, mw, n, dr = stats(cut, xy)
            log.info(
                f"{slipdef}:\n"
                f"\tL={L:.3g} m, depth={dr * L:.3g} m ({dr:.3g} L,\n"
                f"\tlimits [{cfg.search.depth.min_ratio:.3g}, {cfg.search.depth.max_ratio:.3g}] L), "
                f"{n} slices, mean width={mw:.3g} m\n" + s
            )
            data.dump(results, sys.stdout)
    return 0
