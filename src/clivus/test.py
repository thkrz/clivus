import sys

import numpy as np

from . import bezier, data, lem, log, model, search, slip, trial
from .config import cfg


def stats(sl, xy):
    head = xy[0]
    tail = xy[-1]
    L = np.linalg.norm(head - tail)
    t = (tail - head) / L
    n = np.array([t[1], -t[0]])
    dn = (xy - head) @ n
    dr = dn.max() / L
    return L, sl[0].mean(), len(sl[0]), dr


def shape(s, ref):
    N = cfg.search.control_points
    if "arc" in ref:
        cx, cy, *r = ref["arc"]
        return slip.arc(s, N, (cx, cy), r=r[0] if r else None)
    if "pwl" in ref:
        return slip.pwl(s, N, np.reshape(ref["pwl"], (-1, 2)))
    if "points" in ref:
        return np.asarray(ref["points"])
    log.fatal(f"no shape in {ref} (use 'arc', 'pwl', or 'points')")


def slices(slope, points):
    xy = bezier.curve(trial.anchors(points[0], points[-1]), points)
    return xy, lem.cut(xy, slope.arrays(), cfg.search.crack)


def run(args):
    slope = model.load(cfg.slope)
    for ref in args.FILE:
        fos = ref.get("fos")
        points = shape(slope.surface, ref)
        spec = next(k for k in ("arc", "pwl", "points") if k in ref)
        label = f"{spec}: {data._v(ref[spec])}"
        xy, cut = slices(slope, points)
        n_min = cfg.search.slices.n_min
        if fos is not None:
            eta, ok, crack = lem.razdolsky(cut, fos, n_min)
            if not ok:
                refined, eta, _ = search.refine(points, slope, args.delta)
                if np.isinf(eta):
                    log.alert(f"{label}: inadmissible, refine failed")
                else:
                    points = refined
                    xy, cut = slices(slope, points)
                    eta, _, crack = lem.razdolsky(cut, fos, n_min)
                    log.alert(f"refined (eta={eta:.3f})")
        else:
            eta, crack = lem.razdolsky_(cut, n_min)
        records = [
            {
                "tag": ref.get("tag", "reference"),
                **{k: list(ref[k]) for k in ("arc", "pwl") if k in ref},
                **({"eta": eta, "fos": fos} if fos is not None else {"fos": eta}),
                "crack": xy[crack, 0] if crack else None,
                "points": points,
            }
        ]
        L, mw, n, dr = stats(cut, xy)
        log.info(
            f"{label}\n"
            f"\tL={L:.3g} m, depth={dr * L:.3g} m ({dr:.3g} L), "
            f"{n} slices, mean width={mw:.3g} m"
        )
        sys.stdout.write(data.dumps(records))
    return 0
