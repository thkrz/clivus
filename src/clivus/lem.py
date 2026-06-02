import numpy as np

from ._lem import raz2
from .hydro import GAMMA_W


MU_ERR = np.inf


def razdolsky(slices, f, n_min, p0=0.0):
    n = len(slices)
    e, t = raz2(
        slices.w,
        slices.c,
        slices.phi,
        slices.u,
        slices.alpha,
        slices.b,
        slices.h,
        f,
        p0,
    )

    for i in range(n):
        if e[i + 1] < 0:
            cut = next((j for j in range(i, n - n_min) if slices.in_crack[j]), None)
            if cut is None:
                return MU_ERR
            rest = slices[cut + 1 :]
            return razdolsky(rest, f, n_min, 0.5 * rest[0].u ** 2 / GAMMA_W) # p0 only in hydrostatic domain
    k = int(len(e) * 0.16) + 1
    idx = np.argmax(e)
    if idx <= k or idx >= n + 1 - k:
        return MU_ERR
    em = e[idx]
    eps = 1e-8 * max(em, np.max(np.abs(slices.w)))
    if np.any(np.diff(e[: idx + 1]) < -eps) or np.any(np.diff(e[idx:]) > eps):
        return MU_ERR
    return 1 - e[-1] / em
