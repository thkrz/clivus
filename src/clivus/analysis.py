import numpy as np
import yaml
from scipy.cluster.hierarchy import cophenet, fcluster, linkage
from scipy.spatial.distance import squareform

from . import bezier, data, log, model, search, slip
from .config import cfg
from .trial import Trial

FILM = 0.01
SLACK = 0.005


def _body(pts, crack, surf):
    """the part of a surface up to where it comes back to the ground, or None"""
    xy = bezier.curve(np.linspace(0, 1, 4001), pts)
    x, z = xy.T
    start = x[0] if crack is None else crack
    inside = np.minimum(x - start, x[-1] - x) >= cfg.search.length.step
    thin = np.flatnonzero(inside & (surf(x) - z < FILM))
    if not len(thin):
        return None
    xy = xy[: thin[0] + 1]
    body = bezier.fit(xy, xy[0], xy[-1], len(pts))
    body[-1, 1] = surf(body[-1, 0])
    return body


def _constraints(path, slope):
    with open(path) as f:
        raw = yaml.safe_load(f) or {}
    head, toe = _span(raw, "head"), _span(raw, "toe")
    c = None
    if gates := raw.get("gates"):
        mode = raw.get("mode")
        if mode not in ("z", "depth"):
            log.fatal(f"bad mode: {mode!r}")
        g = np.atleast_2d(np.asarray(gates, float))
        if g.ndim != 2 or g.shape[1] != 4:
            log.fatal("a gate is [x_lo, x_hi, lo, hi]")
        if np.any(g[:, 0] > g[:, 1]) or np.any(g[:, 2] > g[:, 3]):
            log.fatal("a gate needs x_lo < x_hi and lo < hi")
        if mode == "depth":
            s = slope.surface(0.5 * (g[:, 0] + g[:, 1]))
            c = np.column_stack((g[:, 0], g[:, 1], s - g[:, 3], s - g[:, 2]))
        else:
            c = g
    if head is None and toe is None and c is None:
        log.fatal("empty constraints")
    return head, toe, c


def _curve(pts, crack):
    c = slip.surface(np.linspace(0, 1, 200), pts, crack)
    return c if c[0, 0] <= c[-1, 0] else c[::-1]


def _samples(results, m=100):
    out = []
    for pts, _, crack in results:
        c = _curve(pts, crack)
        x = np.linspace(c[0, 0], c[-1, 0], m)
        out.append(np.column_stack((x, np.interp(x, c[:, 0], c[:, 1]))))
    return out


def _span(raw, key):
    if key not in raw or raw[key] is None:
        return None
    v = raw[key]
    if isinstance(v, (list, tuple)):
        return float(v[0]), float(v[1])
    x = float(v)
    return x, x


def _silhouette(dist, labels):
    s = np.empty(len(labels))
    for i, li in enumerate(labels):
        same = labels == li
        a = dist[i, same].sum() / max(same.sum() - 1, 1)
        b = min(dist[i, labels == k].mean() for k in np.unique(labels) if k != li)
        s[i] = (b - a) / max(a, b)
    return s.mean()


def cluster(p, k_max=4):
    p = np.asarray(p)
    dist = np.array([np.linalg.norm(p - q, axis=-1).mean(-1) for q in p])
    n = len(p)
    if n < 3:
        return np.ones(n, dtype=int), float("nan"), dist, float("nan")
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")
    coph = cophenet(Z, condensed)[0]
    best = None
    for k in range(2, min(k_max, n - 1) + 1):
        labels = fcluster(Z, t=k, criterion="maxclust")
        if np.unique(labels, return_counts=True)[1].min() < 2:
            continue
        score = _silhouette(dist, labels)
        if best is None or score > best[0]:
            best = (score, labels)
    if best is None:
        return np.ones(n, dtype=int), float("nan"), dist, coph
    return best[1], best[0], dist, coph


def trim(results, slope, toe=None, gates=None):
    """cut thin films off and keep the least stable surface per head and toe"""
    length = cfg.search.length
    gates = np.zeros((0, 4)) if gates is None else gates
    reach = max([toe[0] if toe else slope.x0, *gates[:, :2].mean(axis=1)])
    gates = gates + [0.0, 0.0, -SLACK, SLACK]
    best = {}
    for p, eta, crack in results:
        a, b = p[0, 0], p[-1, 0]
        body = _body(p, crack, slope.surface)
        if body is not None:
            p, end = body, body[-1, 0]
            v, eta, _, crack, ok = Trial(p[0], p[-1], slope, gates)([p[1:-1]])[0]
            if end < max(reach, a + length.min) or v > SLACK or not ok or eta >= 1.0:
                continue
            eta, crack = float(eta), None if np.isnan(crack) else float(crack)
            b += length.step * round((end - b) / length.step)
        key = round(a, 3), round(b, 3)
        if key not in best or eta < best[key][1]:
            best[key] = p, eta, crack
    return sorted(best.values(), key=lambda r: r[1])


def run(args):
    if data.RES_YAML.exists() and not args.overwrite:
        log.fatal(f"{data.RES_YAML} exists")
    slope = model.load(cfg.slope)
    head = toe = c = None
    if args.CONSTRAINTS is not None:
        head, toe, c = _constraints(args.CONSTRAINTS, slope)
    pairs = search.run(slope, head=head, toe=toe, c=c)
    results = trim([r[0] for r in pairs], slope, toe, c)
    if not results:
        log.fatal("no surface left after cutting thin films off")
    deepest = [d for r in pairs for d in r[1:]]
    labels, score, dist, coph = cluster(_samples(results))
    medoids = []
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        medoids.append(idx[np.argmin(D.sum(axis=1))])
    records = [
        {"tag": "ensemble", "cluster": int(l), "eta": eta, "crack": crack, "points": p}
        for (p, eta, crack), l in zip(results, labels)
    ]
    for m in medoids:
        records[m]["tag"] = "medoid"
    records[0]["tag"] = "critical"
    records += [
        {"tag": "deepest", "eta": eta, "crack": crack, "points": p}
        for p, eta, crack in deepest
    ]
    data.dump(records, data.RES_YAML)
    n = len(np.unique(labels))
    s = f"silhouette {score:.3f}" if np.isfinite(score) else "unimodal"
    log.info(f"{len(results)} surfaces, {n} clusters ({s}, cophenetic {coph:.3f}):")
    for m, j in enumerate(medoids):
        _, _, crack = results[j]
        eta = records[j]["eta"]
        s = f", crack at x = {crack:.2f}" if crack is not None else ""
        log.info(f"M{m + 1}: n={(labels == labels[j]).sum()}, eta={eta:.3f}{s}")
    if cfg.search.depth.deepest:
        log.info(f"{len(deepest)} deepest surfaces")
    return 0
