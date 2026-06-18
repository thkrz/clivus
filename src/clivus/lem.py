from numba import njit
import numpy as np

from .hydro import GAMMA_W

MU_ERR = (np.inf, None)


@njit(cache=True)
def _raz2(w, c, phi, u, alpha, b, h, f, p0):
    n = w.shape[0]
    e = np.empty(n + 1)
    t = np.empty(n + 1)
    e[0] = p0
    t[0] = 0.0
    for j in range(n):
        i = j + 1
        tana = np.tan(alpha[j])
        tana2 = tana * tana
        phim = np.tan(phi[j]) / f
        e[i] = (
            2.0 * t[j] * (tana - phim)
            + e[j] * (1.0 + 2.0 * tana * phim - tana2)
            + w[j] * b[j] / 3.0 * (h[i] + 2.0 * h[j]) * (tana - phim)
            - b[j] * (1.0 + tana2) * (c[j] / f - u[j] * phim)
        ) / (1.0 + tana2)
        t[i] = (e[i] + e[j]) * tana - t[j] + w[j] * b[j] / 6.0 * (h[i] - h[j])
    return e, t


def razdolsky(slices, f, n_min, p0=0.0, rtol=1e-8, _dn=0):
    e, t = _raz2(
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

    n = len(slices)  # len(e) - 1
    k = np.argmax(e)
    em = e[k]
    if em <= 0 or k == n:
        return MU_ERR

    tol = rtol * em
    if np.any(e[k + 1 :] < -tol):
        return MU_ERR

    neg = e[1 : k + 1] < -tol
    if np.any(neg):
        i = int(np.argmax(neg)) + 1
        cut = next((j for j in range(i, n - n_min) if slices.in_crack[j]), None)
        if cut is None:
            return MU_ERR
        rest = slices[cut + 1 :]
        _dn += cut
        eta, _ = razdolsky(
            rest, f, n_min, 0.5 * rest[0].u ** 2 / GAMMA_W, rtol, _dn + 1
        )
        if np.isinf(eta):
            return MU_ERR
        return eta, _dn

    return 1 - e[-1] / em, None
