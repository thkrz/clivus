import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from . import bezier, data, hydro, log, model, plot, search
from .config import cfg


def _medoids(curves, labels, dist):
    out = []
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        out.append(curves[idx[np.argmin(D.sum(axis=1))]])
    return out


def cluster(p):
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
    w_tot = 0
    for p, mu in results:
        line = LineString(bezier.curve(t, p))
        tube = prep(line.buffer(dx / 2, cap_style="flat", join_style="mitre"))
        mask = np.fromiter(
            (tube.intersects(p) for p in pts), dtype=bool, count=len(pts)
        )
        w = 1 - mu
        w_tot += w
        c += mask.reshape(nz, nx) * w
    return c / w_tot


def run(args):
    if data.RES_CSV.exists() and not args.overwrite:
        log.fatal(f"{data.RES_CSV} exists")

    slope = model.load(cfg.slope)
    plot.slope(slope)

    if data.U_ASC.exists():
        pp = hydro.Sampler(*data.aaigrid.read(data.U_ASC))
        plot.pore_pressure(slope)
    else:
        log.alert("no pore pressure map; assuming u=0")
        pp = hydro.ZeroSampler()

    results = search.run(slope, pp)
    if not results:
        return 0
    results = sorted(results, key=lambda x: x[1])
    data.dump(results)

    curves = np.array([p for p, _ in results])
    labels, th, dist = cluster(curves)
    medoids = _medoids(curves, labels, dist)

    dx = 0.5
    x0, z0, nx, nz, xg, zg = slope.grid(dx)
    dens = density(results, dx, x0, z0, nx, nz, xg, zg)
    data.aaigrid.write(data.DENS_ASC, x0, z0, dx, dens)

    plot.critical(slope, results, medoids)
    plot.density(slope, dens, x0, z0, dx)

    n = len(np.unique(labels))
    log.alert(f"{len(results)} surfaces, {n} clusters (threshold {th:.1f} m)")
    return 0
