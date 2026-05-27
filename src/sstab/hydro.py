import numpy as np

from . import grid, model

GAMMA_W = 9.81  # kN/m^3


def hydrostatic(slope, dx, h=None):
    water = slope.surface
    x0, z0, nx, nz, x, z = grid.pgrid(slope, dx)
    if h is None:
        zw = np.interp(x, water[:, 0], water[:, 1])
    else:
        zw = np.minimum(np.interp(x, water[:, 0], water[:, 1]), h)
    return x0, z0, dx, GAMMA_W * np.clip(zw[None, :] - z[:, None], 0.0, None)


def sampler(path):
    x0, z0, dx, u = grid.load(path)
    nz, nx = u.shape

    def f(x, z):
        j = min(max((x - x0) / dx, 0.0), nx - 1.001)
        i = min(max((z - z0) / dx, 0.0), nz - 1.001)
        j0, i0 = int(j), int(i)
        dj, di = j - j0, i - i0
        return float(
            (1 - di) * (1 - dj) * u[i0, j0]
            + (1 - di) * dj * u[i0, j0 + 1]
            + di * (1 - dj) * u[i0 + 1, j0]
            + di * dj * u[i0 + 1, j0 + 1]
        )

    return f


def run(args):
    slope = model.load(args.cfg.slope)
    x0, z0, dx, u = hydrostatic(slope, args.r, args.t)
    grid.save(args.o, x0, z0, dx, u)
    return 0
