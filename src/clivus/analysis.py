import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from . import bezier, data, log, model, plot, search, slip
from .config import cfg


def _medoids(results, labels, dist):
    out = []
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        i = idx[np.argmin(D.sum(axis=1))]
        out.append(results[i])
    return out


def cluster(p):
    p = np.asarray(p)
    diff = p[:, None] - p[None, :]
    dist = np.linalg.norm(diff, axis=-1).mean(-1)

    Z = linkage(squareform(dist), method="average")
    heights = np.sort(Z[:, 2])
    t = heights[np.argmax(np.diff(heights))]
    return fcluster(Z, t=t, criterion="distance"), t, dist


def density(results, dx, x0, z0, nx, nz, xs, zs):
    pts = [Point(x, z) for z in zs for x in xs]
    nx, nz = int(np.ceil(nx)), int(np.ceil(nz))
    c = np.zeros((nz, nx))
    t = np.linspace(0, 1, 200)
    w_tot = 0.0
    for p, eta in results:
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


def run(args):
    if data.RES_CSV.exists() and not args.overwrite:
        log.fatal(f"{data.RES_CSV} exists")

    slope = model.load(cfg.slope)

    results = search.run(slope)
    if not results:
        return 0
    results = sorted(results, key=lambda x: x[1])
    data.dump(results, data.RES_CSV)

    labels, th, dist = cluster([c for c, _ in results])
    medoids = _medoids(results, labels, dist)
    data.dump(medoids, data.MED_CSV)

    dx = 0.5
    x0, z0, nx, nz, xg, zg = slope.grid(dx)
    dens = density(results, dx, x0, z0, nx, nz, xg, zg)
    data.aaigrid.write(data.DENS_ASC, x0, z0, dx, dens)

    p_crit = slip.arc(slope.surface, cfg.search.control_points, [35, 27])

    ax = plot.critical(slope, results, medoids)
    plot.curve(ax, p_crit, zorder=5, color="red")
    plot.save(data.CRIT_PDF)
    plot.density(slope, dens, x0, z0, dx)
    plot.save(data.DENS_PDF)

    _, sizes = np.unique(labels, return_counts=True)
    n = len(sizes)
    log.alert(f"{len(results)} surfaces, {n} clusters (threshold {th:.1f} m):")
    for i in range(n):
        log.alert(f"M{i + 1}: n={sizes[i]}, eta={medoids[i][1]:.3f}")
    return 0
