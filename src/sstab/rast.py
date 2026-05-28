import numpy as np


def grid(slope, r, bottom=0):
    x0 = slope.x0
    z0 = slope.z0
    nx = (slope.xN - x0) / r + 1
    nz = (slope.zN - z0) / r + 1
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
