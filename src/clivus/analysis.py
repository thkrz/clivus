import numpy as np
import yaml
from scipy.cluster.hierarchy import cophenet, fcluster, linkage
from scipy.spatial.distance import squareform

from . import data, log, model, search, slip
from .config import cfg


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
    # row by row: all pairs at once need n * n * m * 2 floats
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


def coverage(slope, results, dx=0.5):
    cs = [_curve(pts, crack) for pts, _, crack in results]
    xg = np.arange(slope.x0, slope.xN + dx / 2, dx)
    zg = np.arange(min(c[:, 1].min() for c in cs), slope.zN + dx / 2, dx)
    top = slope.surface(xg)
    cnt = np.zeros((len(zg), len(xg)))
    for c in cs:
        zs = np.interp(xg, c[:, 0], c[:, 1], left=np.nan, right=np.nan)
        cnt += (zg[:, None] >= zs) & (zg[:, None] <= top)
    return xg[0], zg[0], dx, cnt / len(results)


def run(args):
    if data.RES_YAML.exists() and not args.overwrite:
        log.fatal(f"{data.RES_YAML} exists")
    slope = model.load(cfg.slope)
    head = toe = c = None
    if args.CONSTRAINTS is not None:
        head, toe, c = _constraints(args.CONSTRAINTS, slope)
    pairs = search.run(slope, head=head, toe=toe, c=c)
    results = [r[0] for r in pairs]
    deepest = [r[1] for r in pairs if len(r) > 1]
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
    data.aaigrid.write(data.COV_ASC, *coverage(slope, [r[-1] for r in pairs]))
    n = len(np.unique(labels))
    s = f"silhouette {score:.3f}" if np.isfinite(score) else "unimodal"
    log.info(f"{len(results)} surfaces, {n} clusters ({s}, cophenetic {coph:.3f}):")
    for m, j in enumerate(medoids):
        _, _, crack = results[j]
        eta = records[j]["eta"]
        s = f", crack at x = {crack:.2f}" if crack is not None else ""
        log.info(f"M{m + 1}: n={(labels == labels[j]).sum()}, eta={eta:.3f}{s}")
    if cfg.search.depth.deepest:
        log.info(f"deepest surface found for {len(deepest)} of {len(pairs)} pairs")
    return 0
