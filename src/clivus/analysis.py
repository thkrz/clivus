import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from . import bezier, data, log, model, search
from .config import cfg


def _medoids(
    results: list,
    labels: np.ndarray,
    dist: np.ndarray,
) -> list:
    out = []
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        i = idx[np.argmin(D.sum(axis=1))]
        out.append(results[i])
    return out


def cluster(
    p: list[np.ndarray],
) -> tuple[np.ndarray, float, np.ndarray]:
    """Hierarchically cluster slip surfaces by mean control-point distance.

    Uses average-linkage clustering; the threshold is chosen at the largest
    gap in the dendrogram heights.

    Args:
        p: list of (n, 2) control-point arrays.

    Returns:
        (labels, threshold, distance_matrix)
    """
    p = np.asarray(p)
    diff = p[:, None] - p[None, :]
    dist = np.linalg.norm(diff, axis=-1).mean(-1)

    Z = linkage(squareform(dist), method="average")
    heights = np.sort(Z[:, 2])
    t = heights[np.argmax(np.diff(heights))]
    return fcluster(Z, t=t, criterion="distance"), t, dist


def density(
    results: list[tuple[np.ndarray, float, float | None]],
    dx: float,
    x0: float,
    z0: float,
    nx: float,
    nz: float,
    xs: np.ndarray,
    zs: np.ndarray,
) -> np.ndarray:
    """Compute a weighted slip-surface density raster.

    Each surface contributes a weight w = 1 − η.  That weight is spread
    uniformly across the n_hit cells within dx/2 of the Bézier curve
    (each cell receives w / n_hit).  After all surfaces are accumulated
    the raster is divided by the sum of all weights, so the result is a
    normalised density: each cell value represents the fraction of total
    weight passing through it.

    Args:
        results:  list of (control_points, eta, crack_x) tuples.
        dx:       cell size [m].
        x0, z0:   raster origin.
        nx, nz:   raster dimensions.
        xs, zs:   1-D coordinate arrays.

    Returns:
        (nz, nx) density array, values in [0, 1] summing to 1.
    """
    pts = [Point(x, z) for z in zs for x in xs]
    nx, nz = int(np.ceil(nx)), int(np.ceil(nz))
    c = np.zeros((nz, nx))
    t = np.linspace(0, 1, 200)
    w_tot = 0.0
    for p, eta, x_crack in results:
        line = LineString(bezier.curve(t, p))
        tube = prep(line.buffer(dx / 2, cap_style="flat", join_style="mitre"))
        mask = np.fromiter(
            (tube.intersects(pt) for pt in pts), dtype=bool, count=len(pts)
        ).reshape(nz, nx)

        n_hit = mask.sum()
        if n_hit == 0:
            continue

        w = 1.0 - eta
        w_tot += w
        c += mask * (w / n_hit)

    return c / w_tot if w_tot > 0 else c


def run(args) -> int:
    if data.RES_CSV.exists() and not args.overwrite:
        log.fatal(f"{data.RES_CSV} exists")

    slope = model.load(cfg.slope)

    results = search.run(slope)
    if not results:
        return 0
    results = sorted(results, key=lambda x: x[1])
    data.dump(results, data.RES_CSV)

    labels, th, dist = cluster([c for c, _, _ in results])
    medoids = _medoids(results, labels, dist)
    data.dump(medoids, data.MED_CSV)

    dx = 0.5
    x0, z0, nx, nz, xg, zg = slope.grid(dx)
    dens = density(results, dx, x0, z0, nx, nz, xg, zg)
    data.aaigrid.write(data.DENS_ASC, x0, z0, dx, dens)

    _, sizes = np.unique(labels, return_counts=True)
    n = len(sizes)
    log.alert(f"{len(results)} surfaces, {n} clusters (threshold {th:.1f} m):")
    for i in range(n):
        p, eta, crack = medoids[i]
        s = f", crack at x = {crack:.2f}" if crack is not None else ""
        log.alert(f"M{i + 1}: n={sizes[i]}, eta={eta:.3f}{s}")
    return 0
