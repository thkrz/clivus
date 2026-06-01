import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from .. import bezier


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
