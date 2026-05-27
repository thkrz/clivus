import matplotlib

matplotlib.use("TKAgg")

import matplotlib.pyplot as plt
import sys

from sstab import grid

x0, z0, dx, a = grid.load(sys.argv[-1])
nz, nx = a.shape
extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]
plt.imshow(
    a,
    extent=extent,
    origin="lower",
    aspect="equal",
    cmap="RdYlBu_r",
    interpolation="nearest",
)
plt.show()
