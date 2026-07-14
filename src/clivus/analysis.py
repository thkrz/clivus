import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster, cophenet
from scipy.spatial.distance import squareform
from . import data, log, model, search, slip
from .config import cfg


def _samples(results, m: int = 100) -> list[np.ndarray]:
    t = np.linspace(0, 1, 200)
    out = []
    for pts, _, crack in results:
        c = slip.surface(t, pts, crack)
        if c[0, 0] > c[-1, 0]:
            c = c[::-1]
        x = np.linspace(c[0, 0], c[-1, 0], m)
        out.append(np.column_stack((x, np.interp(x, c[:, 0], c[:, 1]))))
    return out


def _silhouette(dist: np.ndarray, labels: np.ndarray) -> float:
    s = np.empty(len(labels))
    for i, li in enumerate(labels):
        same = labels == li
        a = dist[i, same].sum() / max(same.sum() - 1, 1)
        b = min(dist[i, labels == k].mean() for k in np.unique(labels) if k != li)
        s[i] = (b - a) / max(a, b)
    return s.mean()


def cluster(
    p: list[np.ndarray],
    k_max: int = 4,
) -> tuple[np.ndarray, float, np.ndarray, float]:
    p = np.asarray(p)
    diff = p[:, None] - p[None, :]
    dist = np.linalg.norm(diff, axis=-1).mean(-1)
    n = len(p)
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
    t = np.linspace(0, 1, 200)
    cs = [slip.surface(t, pts, crack) for pts, _, crack in results]
    cs = [c if c[0, 0] <= c[-1, 0] else c[::-1] for c in cs]
    xg = np.arange(slope.x0, slope.xN + dx / 2, dx)
    zg = np.arange(min(c[:, 1].min() for c in cs), slope.zN + dx / 2, dx)
    top = slope.surface(xg)
    cnt = np.zeros((len(zg), len(xg)))
    for c in cs:
        zs = np.interp(xg, c[:, 0], c[:, 1], left=np.nan, right=np.nan)
        cnt += (zg[:, None] >= zs) & (zg[:, None] <= top)
    return xg[0], zg[0], dx, cnt / len(results)


def run(args) -> int:
    if data.RES_YAML.exists() and not args.overwrite:
        log.fatal(f"{data.RES_YAML} exists")
    slope = model.load(cfg.slope)
    results = search.run(slope)
    if not results:
        log.fatal(f"no surfaces found for FOS = {cfg.search.FOS}")
    results = sorted(results, key=lambda x: x[1])
    labels, score, dist, coph = cluster(_samples(results))
    medoids = []
    sizes = []
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        medoids.append(idx[np.argmin(D.sum(axis=1))])
        sizes.append(len(idx))
    medoids = [medoids[i] for i in np.argsort(sizes)[::-1]]
    records = [
        {"tag": "ensemble", "cluster": int(l), "eta": eta, "crack": crack, "points": p}
        for (p, eta, crack), l in zip(results, labels)
    ]
    for m in medoids:
        idx = np.flatnonzero(labels == labels[m])
        records[m]["tag"] = "medoid"
        records[m]["size"] = len(idx)
        records[m]["eta"] = np.median([results[i][1] for i in idx])
    records[0]["tag"] = "critical"
    data.dump(records, data.RES_YAML)
    data.aaigrid.write(data.COV_ASC, *coverage(slope, results))
    n = len(np.unique(labels))
    s = f"silhouette {score:.3f}" if np.isfinite(score) else "unimodal"
    log.info(f"{len(results)} surfaces, {n} clusters ({s}, cophenetic {coph:.3f}):")
    for m, j in enumerate(medoids):
        _, _, crack = results[j]
        eta = records[j]["eta"]
        s = f", crack at x = {crack:.2f}" if crack is not None else ""
        log.info(f"M{m + 1}: n={(labels == labels[j]).sum()}, eta={eta:.3f} (median){s}")
    return 0
