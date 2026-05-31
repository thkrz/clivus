import numpy as np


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
