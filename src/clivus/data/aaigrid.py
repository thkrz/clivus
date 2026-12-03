import numpy as np


def read(path):
    h = {}
    with open(path) as f:
        for _ in range(6):
            k, v = f.readline().split()
            h[k.lower()] = float(v)
        a = np.loadtxt(f)[::-1]
    return h["xllcenter"], h["yllcenter"], h["cellsize"], a


def write(path, x0, z0, dx, a):
    nz, nx = a.shape
    with open(path, "w") as f:
        f.write(
            f"ncols {nx}\nnrows {nz}\n"
            f"xllcenter {x0:.4g}\nyllcenter {z0:.4g}\n"
            f"cellsize {dx:.4g}\nNODATA_value -9999\n"
        )
        np.savetxt(f, a[::-1], fmt="%.4g")


class Sampler:
    def __init__(self, path, default=0.0):
        self.x0, self.z0, self.dx, self.a = read(path)
        self.default = default

    def __call__(self, x, z):
        x0, z0, dx, a, default = self.x0, self.z0, self.dx, self.a, self.default
        nz, nx = a.shape
        x1 = x0 + (nx - 1) * dx
        z1 = z0 + (nz - 1) * dx

        if x < x0 or x > x1 or z < z0 or z > z1:
            return default
        j = min((x - x0) / dx, nx - 1.001)
        i = min((z - z0) / dx, nz - 1.001)
        j0, i0 = int(j), int(i)
        dj, di = j - j0, i - i0
        return float(
            (1 - di) * (1 - dj) * a[i0, j0]
            + (1 - di) * dj * a[i0, j0 + 1]
            + di * (1 - dj) * a[i0 + 1, j0]
            + di * dj * a[i0 + 1, j0 + 1]
        )
