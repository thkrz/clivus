import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from . import bezier, data, log, model, plot, search, slip
from .config import cfg


def _medoids(curves, labels, dist):
    out = []
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        out.append(curves[idx[np.argmin(D.sum(axis=1))]])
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
    for p, mu in results:
        line = LineString(bezier.curve(t, p))
        tube = prep(line.buffer(dx / 2, cap_style="flat", join_style="mitre"))
        mask = np.fromiter(
            (tube.intersects(pt) for pt in pts), dtype=bool, count=len(pts)
        ).reshape(nz, nx)

        n_hit = mask.sum()
        if n_hit == 0:
            continue

        w = 1.0 - mu
        w_tot += w
        c += mask * (w / n_hit)

    return c / w_tot if w_tot > 0 else c


def ftest(slope, p0, fcrit, tol=1e-2):
    from . import lem

    n_min = cfg.search.slices.n_min

    head, tail = p0[0], p0[-1]
    ts = search.anchors(head, tail)
    slip = bezier.curve(ts, p0)
    slices = slope.cut(slip)
    mu = lem.razdolsky(slices, fcrit, n_min)
    print(mu)
    return np.abs(mu - 1) < tol


def run(args):
    if data.RES_CSV.exists() and not args.overwrite:
        log.fatal(f"{data.RES_CSV} exists")

    slope = model.load(cfg.slope)

    results = data.load()
    # results = search.run(slope)
    # if not results:
    #    return 0
    # results = sorted(results, key=lambda x: x[1])
    # data.dump(results)

    curves, _ = zip(*results)

    for p in curves:
        ftest(slope, p, 1.6)
    exit(0)

    labels, th, dist = cluster(curves)
    medoids = _medoids(curves, labels, dist)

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

    n = len(np.unique(labels))
    log.alert(f"{len(results)} surfaces, {n} clusters (threshold {th:.1f} m)")
    return 0
