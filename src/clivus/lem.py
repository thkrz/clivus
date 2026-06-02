import numpy as np

from ._lem import raz2
from .hydro import GAMMA_W

MU_ERR = np.inf


def razdolsky(slices, f, n_min, p0=0.0):
    n = len(slices)
    args = [slices.w, slices.c, slices.phi, slices.u, slices.alpha, slices.b, slices.h]
    args = [np.ascontiguousarray(a, dtype=np.float64) for a in args]
    e, t = raz2(*args, float(f), float(p0))

    for i in range(n):
        if e[i + 1] < 0:
            cut = next((j for j in range(i, n - n_min) if slices.in_crack[j]), None)
            if cut is None:
                return MU_ERR
            rest = slices[cut + 1 :]
            return razdolsky(
                rest, f, n_min, 0.5 * rest[0].u ** 2 / GAMMA_W
            )  # p0 only in hydrostatic domain
    em = e.max()
    if em <= 0:
        return MU_ERR
    d = np.diff(e)
    s = np.sign(d[d != 0])
    if np.any(np.diff(s) > 0):
        return MU_ERR
    return 1 - e[-1] / em
