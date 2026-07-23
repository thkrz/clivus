import numpy as np
import sys
from . import bezier, data, lem, log, model, search, slip, u
from .config import cfg


def match(pts, cands):
    dists = [np.linalg.norm(pts - c["points"], axis=1) for c in cands]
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


def run(args):
    if not args.match and args.tags:
        log.fatal("--tags requires --match")
    matches = args.match or []
    if args.tags:
        matches = u._select(matches, args.tags)

    slope = model.load(cfg.slope)
    for ref in data.load(args.FILE):
        fos = ref.get("fos")
        points = shape(slope.surface, ref)
        spec = next(k for k in ("arc", "pwl", "points") if k in ref)
        label = f"{spec}: {data._v(ref[spec])}"
        xy = bezier.curve(search.anchors(points[0], points[-1]), points)
        cut = slope.cut(xy, crack=cfg.search.crack)
        n_min = cfg.search.slices.n_min
        if fos is not None:
            eta, crack = lem.razdolsky(cut, fos, n_min)
            if np.isinf(eta):
                rp, reta, rx = search.refine(points, slope, args.delta)
                if np.isinf(reta):
                    log.alert(f"{label}: inadmissible, refine failed")
                else:
                    points, eta = rp, reta
                    xy = bezier.curve(search.anchors(points[0], points[-1]), points)
                    cut = slope.cut(xy, crack=cfg.search.crack)
                    crack = (
                        None if rx is None else int(np.argmin(np.abs(xy[:, 0] - rx)))
                    )
                    log.alert(f"refined (eta={eta:.3f})")
        else:
            eta, crack = lem.razdolsky_(cut, n_min)
        records = [
            {
                "tag": ref.get("tag", "reference"),
                **{k: list(ref[k]) for k in ("arc", "pwl") if k in ref},
                **({"eta": eta, "fos": fos} if fos is not None else {"fos": eta}),
                "crack": xy[crack, 0] if crack is not None else None,
                "points": points,
            }
        ]
        s = ""
        if matches:
            i, d, dmax = match(points, matches)
            s = f"\tmatch #{i + 1} d={d:.3g} m (max. d={dmax:.3g} m)"
            matches[i]["tag"] = "match"
            records.append(matches[i])
        L, mw, n, dr = stats(cut, xy)
        log.info(
            f"{label}:\n"
            f"\tL={L:.3g} m, depth={dr * L:.3g} m ({dr:.3g} L,\n"
            f"\tlimits [{cfg.search.depth.min_ratio:.3g}, "
            f"{cfg.search.depth.max_ratio:.3g}] L), "
            f"{n} slices, mean width={mw:.3g} m\n" + s
        )
        sys.stdout.write(data.dumps(records))
    return 0
