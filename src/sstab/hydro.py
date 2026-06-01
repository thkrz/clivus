import numpy as np


GAMMA_W = 9.81  # kN/m^3


def static(x, z, surface, water):
    if isinstance(water, np.ndarray):
        water = np.interp(x, water[:, 0], water[:, 1])
    zw = np.minimum(np.interp(x, surface.x, surface.z), water)
    return GAMMA_W * np.clip(zw[None, :] - z[:, None], 0.0, None)


class ZeroSampler:
    def __call__(self, x, z):
        return 0


class Sampler:
    def __init__(self, x0, z0, dx, u, default=0.0):
        self.x0 = x0
        self.z0 = z0
        self.dx = dx
        self.u = u
        self.nz, self.nx = u.shape
        self.x1 = x0 + (self.nx - 1) * dx
        self.z1 = z0 + (self.nz - 1) * dx
        self.default = default

    def __call__(self, x, z):
        if x < self.x0 or x > self.x1 or z < self.z0 or z > self.z1:
            return self.default

        j = min((x - self.x0) / self.dx, self.nx - 1.001)
        i = min((z - self.z0) / self.dx, self.nz - 1.001)
        j0, i0 = int(j), int(i)
        dj, di = j - j0, i - i0
        return float(
            (1 - di) * (1 - dj) * self.u[i0, j0]
            + (1 - di) * dj * self.u[i0, j0 + 1]
            + di * (1 - dj) * self.u[i0 + 1, j0]
            + di * dj * self.u[i0 + 1, j0 + 1]
        )


# def sampler(x0, z0, dx, u, default=0.0):
#     nz, nx = u.shape
#     x1 = x0 + (nx - 1) * dx
#     z1 = z0 + (nz - 1) * dx

#     def f(x, z):
#         if x < x0 or x > x1 or z < z0 or z > z1:
#             return default

#         j = min((x - x0) / dx, nx - 1.001)
#         i = min((z - z0) / dx, nz - 1.001)
#         j0, i0 = int(j), int(i)
#         dj, di = j - j0, i - i0
#         return float(
#             (1 - di) * (1 - dj) * u[i0, j0]
#             + (1 - di) * dj * u[i0, j0 + 1]
#             + di * (1 - dj) * u[i0 + 1, j0]
#             + di * dj * u[i0 + 1, j0 + 1]
#         )

#     return f
