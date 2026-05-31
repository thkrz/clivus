import numpy as np

from ._lem import raz2
from .hydro import GAMMA_W


MU_ERR = np.inf


def razdolsky(slices, f, p0=0.0, _cracked=None):
    n = len(slices)
    w = np.fromiter((s.w for s in slices), dtype=float, count=n)
    c = np.fromiter((s.c for s in slices), dtype=float, count=n)
    phi = np.fromiter((s.phi for s in slices), dtype=float, count=n)
    u = np.fromiter((s.u for s in slices), dtype=float, count=n)
    alpha = np.fromiter((s.alpha for s in slices), dtype=float, count=n)
    b = np.fromiter((s.b for s in slices), dtype=float, count=n)
    # h is per-slice (hL, hR); adjacent slices share an interface, so stitch:
    h = np.empty(n + 1)
    h[0] = slices[0].h[0]
    h[1:] = [s.h[1] for s in slices]

    e, t = raz2(w, c, phi, u, alpha, b, h, f, p0)

    if _cracked is None:
        _cracked = n // 2
    for i in range(n):
        if e[i + 1] < 0:
            if slices[i].in_crack and i < _cracked:
                rest = slices[i + 1 :]
                return razdolsky(
                    rest, f, 0.5 * rest[0].u ** 2 / GAMMA_W, _cracked - i - 1
                )  # p0 only valid for hydrostatic domain
            return MU_ERR
    k = int(len(e) * 0.16) + 1
    idx = np.argmax(e)
    if idx <= k or idx >= n + 1 - k:
        return MU_ERR
    em = e[idx]
    eps = 1e-8 * max(em, np.max(np.abs(w)))
    if np.any(np.diff(e[: idx + 1]) < -eps) or np.any(np.diff(e[idx:]) > eps):
        return MU_ERR
    return 1 - e[-1] / em
