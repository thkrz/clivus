import numpy as np


def pgrid(slope, r, bottom=0):
    x0 = slope.start
    z0 = min(lyr.polygon.bounds[1] for lyr in slope.layers.values()) - bottom
    nx = (slope.end - x0) / r + 1
    nz = (slope.surface[:, 1].max() - z0) / r + 1
    x = x0 + r * np.arange(nx)
    z = z0 + r * np.arange(nz)
    return x0, z0, nx, nz, x, z


def save(path, x0, z0, r, a):
    nz, nx = a.shape
    with open(path, "w") as f:
        f.write(
            f"ncols {nx}\nnrows {nz}\n"
            f"xllcenter {x0}\nyllcenter {z0}\n"
            f"cellsize {r}\nNODATA_value -9999\n"
        )
        np.savetxt(f, a[::-1], fmt="%.4g")


def load(path):
    h = {}
    with open(path) as f:
        for _ in range(6):
            k, v = f.readline().split()
            h[k.lower()] = float(v)
        a = np.loadtxt(f)[::-1]
    return h["xllcenter"], h["yllcenter"], h["cellsize"], a
