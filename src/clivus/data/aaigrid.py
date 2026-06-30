"""Read and write Esri ASCII grid (AAIGrid) files, with bilinear sampling."""

import numpy as np
from pathlib import Path


def read(path: Path | str) -> tuple[float, float, float, np.ndarray]:
    """Parse an Esri ASCII grid file.

    Returns:
        (xllcenter, yllcenter, cellsize, data) where data is a (nrows, ncols)
        array with row 0 at the bottom (south).
    """
    h: dict[str, float] = {}
    with open(path) as f:
        for _ in range(6):
            k, v = f.readline().split()
            h[k.lower()] = float(v)
        a = np.loadtxt(f)[::-1]
    return h["xllcenter"], h["yllcenter"], h["cellsize"], a


def write(
    path: Path | str,
    x0: float,
    z0: float,
    r: float,
    a: np.ndarray,
) -> None:
    """Write a 2-D array to an Esri ASCII grid file.

    Args:
        path: output file path.
        x0:   x-coordinate of the lower-left cell centre.
        z0:   z-coordinate of the lower-left cell centre.
        r:    cell size [m].
        a:    (nrows, ncols) data array, row 0 at the bottom (south).
    """
    nz, nx = a.shape
    with open(path, "w") as f:
        f.write(
            f"ncols {nx}\nnrows {nz}\n"
            f"xllcenter {x0:.4g}\nyllcenter {z0:.4g}\n"
            f"cellsize {r:.4g}\nNODATA_value -9999\n"
        )
        np.savetxt(f, a[::-1], fmt="%.4g")


class Sampler:
    """Bilinear interpolation sampler for an Esri ASCII grid."""

    def __init__(
        self, path: Path | str, default: float = 0.0, xsum: float | None = None
    ) -> None:
        self.x0, self.z0, self.dx, self.r = read(path)
        self.default = default
        self.xsum = xsum

    def __call__(self, x: float, z: float) -> float:
        """Return bilinearly interpolated grid value at (x, z).

        Returns self.default for points outside the grid extent.
        """
        x0, z0, dx, r, default = self.x0, self.z0, self.dx, self.r, self.default
        nz, nx = r.shape
        x1 = x0 + (nx - 1) * dx
        z1 = z0 + (nz - 1) * dx

        if self.xsum is not None:
            x = self.xsum - x

        if x < x0 or x > x1 or z < z0 or z > z1:
            return default
        j = min((x - x0) / dx, nx - 1.001)
        i = min((z - z0) / dx, nz - 1.001)
        j0, i0 = int(j), int(i)
        dj, di = j - j0, i - i0
        return float(
            (1 - di) * (1 - dj) * r[i0, j0]
            + (1 - di) * dj * r[i0, j0 + 1]
            + di * (1 - dj) * r[i0 + 1, j0]
            + di * dj * r[i0 + 1, j0 + 1]
        )
