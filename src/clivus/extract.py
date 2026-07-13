import numpy as np
import sys
from . import bezier, data
from .config import cfg


def run(args) -> int:
    x0, z0, dx, r = data.aaigrid.read(data.COV_ASC)
    nz, nx = r.shape
    xc = x0 + (np.arange(nx) + 0.5) * dx
    zc = z0 + (np.arange(nz) + 0.5) * dx
    curves = []
    for th in args.THRESHOLD:
        above = r > th
        idx = np.argmax(above, axis=0)
        valid = above.any(axis=0)
        lo = np.clip(idx - 1, 0, nz - 1)
        r0 = r[lo, np.arange(nx)]
        r1 = r[idx, np.arange(nx)]
        d = r1 - r0
        t = np.zeros_like(d)
        np.divide(th - r0, d, out=t, where=d != 0)
        z = zc[lo] + t * dx
        z = np.where(idx == 0, zc[0], z)
        samples = np.column_stack((xc[valid], z[valid]))
        pts = bezier.fit(samples, samples[0], samples[-1], cfg.search.control_points)
        curves.append({"tag": "contour", "threshold": th, "points": pts})
    sys.stdout.write(data.dumps(curves))
    return 0
