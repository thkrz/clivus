import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster, cophenet
from scipy.spatial.distance import squareform

from . import data, log, model, search
from .config import cfg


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


def run(args) -> int:
    if data.RES_CSV.exists() and not args.overwrite:
        log.fatal(f"{data.RES_CSV} exists")

    slope = model.load(cfg.slope, flip=cfg.flip)

    results = search.run(slope)
    if not results:
        log.fatal(f"no surfaces found for FOS = {cfg.search.FOS}")
    results = sorted(results, key=lambda x: x[1])
    data.dump(results, data.RES_CSV)

    labels, score, dist, coph = cluster([c for c, _, _ in results])
    medoids = []
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        i = idx[np.argmin(D.sum(axis=1))]
        d = dist[i, idx]
        q1, q3 = np.percentile(d, [25, 75])
        medoids.append((i, q3 - q1))
    if all(i != 0 for i, _ in medoids):
        medoids.insert(0, (0, None))
    data.dump([(*results[i], b) for i, b in medoids], data.MED_CSV)

    w = slope.xN - slope.x0
    dx = max(0.5, w / 100)
    x0, z0, nx, nz, xg, zg = slope.grid(dx)
    n = len(np.unique(labels))
    s = f"silhouette {score:.3f}" if np.isfinite(score) else "unimodal"
    log.alert(f"{len(results)} surfaces, {n} clusters ({s}, cophenetic {coph:.3f}):")
    for m, (j, b) in enumerate(medoids):
        p, eta, crack = results[j]
        s = f", crack at x = {crack:.2f}" if crack is not None else ""
        if b is None:
            log.alert(f"Crit.: n=*, eta={eta:.3f}{s}")
        else:
            log.alert(f"M{m + 1}: n={(labels == labels[j]).sum()}, eta={eta:.3f}{s}")
    return 0
