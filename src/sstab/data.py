import numpy as np
from pathlib import Path
# from shapely.geometry import LineString, Point
# from shapely.prepared import prep

CONF_PATH = Path("sstab.toml")
CRIT_PATH = Path("ciritical.asc")
PP_PATH = Path("u.asc")
RES_PATH = Path("results.csv")


def dump(results):
    rows = []
    for r in results:
        p, mu = r
        row = [mu] + p.flatten().tolist()
        rows.append(row)
    np.savetxt(RES_PATH, np.array(rows), fmt="%.3f", delimiter=",")


def load():
    df = np.loadtxt(RES_PATH, delimiter=",")
    results = []
    for row in df:
        mu = row[0]
        p_flat = row[1:]
        p = p_flat.reshape(-1, 2)  # reconstruct (n, 2) shape
        results.append((p, mu))
    return results


# def mkrast(results, slope, ds):
#     x0, z0, nx, nz, xs, zs = rast.grid(slope, ds, bottom=1)
#     pts = [Point(x, z) for z in zs for x in xs]
#     nx, nz = int(np.ceil(nx)), int(np.ceil(nz))
#     c = np.zeros((nz, nx))
#     t = np.linspace(0, 1, 200)
#     N = 0
#     for r in results:
#         if r is None:
#             continue
#         p, mu = r
#         line = LineString(bezier.curve(t, p))
#         tube = prep(line.buffer(ds / 2, cap_style="flat", join_style="mitre"))
#         mask = np.fromiter(
#             (tube.intersects(p) for p in pts), dtype=bool, count=len(pts)
#         )
#         c += mask.reshape(nz, nx) * (1 - mu)
#         N += 1
#     rast.save("critical.asc", x0, z0, ds, c / N)
def mkrast(results, x0, z0, nx, nz, xs, zs):
    pts = [Point(x, z) for z in zs for x in xs]
    nx, nz = int(np.ceil(nx)), int(np.ceil(nz))
    c = np.zeros((nz, nx))
    t = np.linspace(0, 1, 200)
    N = 0
    for r in results:
        p, mu = r
        line = LineString(bezier.curve(t, p))
        tube = prep(line.buffer(ds / 2, cap_style="flat", join_style="mitre"))
        mask = np.fromiter(
            (tube.intersects(p) for p in pts), dtype=bool, count=len(pts)
        )
        c += mask.reshape(nz, nx) * (1 - mu)
        N += 1
    return c / N


def grid(slope, r, bottom=0):
    x0 = slope.x0
    z0 = slope.z0 - bottom
    nx = (slope.xN - x0) / r + 1
    nz = (slope.zN - z0) / r + 1
    x = x0 + r * np.arange(nx)
    z = z0 + r * np.arange(nz)
    return x0, z0, nx, nz, x, z


def write(path, x0, z0, r, a):
    nz, nx = a.shape
    with open(path, "w") as f:
        f.write(
            f"ncols {nx}\nnrows {nz}\n"
            f"xllcenter {x0:.4g}\nyllcenter {z0:.4g}\n"
            f"cellsize {r:.4g}\nNODATA_value -9999\n"
        )
        np.savetxt(f, a[::-1], fmt="%.4g")


def read(path):
    h = {}
    with open(path) as f:
        for _ in range(6):
            k, v = f.readline().split()
            h[k.lower()] = float(v)
        a = np.loadtxt(f)[::-1]
    return h["xllcenter"], h["yllcenter"], h["cellsize"], a
