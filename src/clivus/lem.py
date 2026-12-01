import numpy as np
from numba import njit
from scipy.optimize import brentq

MU_ERR = (np.inf, None)


@njit(cache=True)
def _raz2(w, c, phi, u, alpha, b, xi, f):
    n = w.shape[0]
    e = np.zeros(n + 1)
    t = np.zeros(n + 1)
    for j in range(n):
        i = j + 1
        tana = np.tan(alpha[j])
        tana2 = tana * tana
        phim = np.tan(phi[j]) / f
        e[i] = (
            2.0 * t[j] * (tana - phim)
            + e[j] * (1.0 + 2.0 * tana * phim - tana2)
            + 2.0 * w[j] * xi[j] * (tana - phim)
            - b[j] * (1.0 + tana2) * (c[j] / f - u[j] * phim)
        ) / (1.0 + tana2)
        t[i] = (e[i] + e[j]) * tana - t[j] + w[j] * (1.0 - 2.0 * xi[j])
    return e, t


def _forces(slices, f, rtol):
    vL = slices.h[:-1]
    vR = slices.h[1:]
    hsum = vL + vR
    if np.any(hsum <= rtol):
        return None
    xi = (vR + 2.0 * vL) / (3.0 * hsum)
    e, _ = _raz2(
        slices.w,
        slices.c,
        slices.phi,
        slices.u,
        slices.alpha,
        slices.b,
        xi,
        f,
    )
    return e


def _closed(e, rtol):
    k = int(np.argmax(e))
    n = e.shape[0] - 1
    em = e[k]
    if em <= 0.0 or k == 0 or k == n:
        return False
    tol = rtol * em
    i = 1
    while i <= k and e[i] < -tol:
        i += 1
    if i > k:
        return False
    return not np.any(e[i:-1] < -tol)


def razdolsky(slices, f, n_min, rtol=1e-8, _cracked=False):
    e = _forces(slices, f, rtol)
    if e is None:
        return MU_ERR

    n = len(slices)
    k = np.argmax(e)
    em = e[k]
    if em <= 0 or k == n:
        return MU_ERR

    tol = rtol * em
    neg = np.flatnonzero(e[1 : k + 1] < -tol) + 1
    if neg.size and not _cracked:
        for i in neg:
            if n - i < n_min or not slices.crack[i]:
                continue
            eta, _ = razdolsky(slices[i:], f, n_min, rtol, True)
            if not np.isinf(eta):
                return eta, i

    if np.any(e[k + 1 : -1] < -tol):
        return MU_ERR

    if neg.size == 0:
        return 1.0 - e[-1] / em, None

    return MU_ERR


def razdolsky_(slices, n_min, rtol=1e-8, _cracked=False):
    def toe(f):
        e = _forces(slices, f, rtol)
        if e is None or not np.isfinite(e[-1]):
            return np.nan
        return e[-1]

    fs = np.linspace(0.1, 5.0, 50)
    vals = [toe(f) for f in fs]
    n = len(slices)
    found = None
    for i in range(len(fs) - 1):
        a, b = vals[i], vals[i + 1]
        if not np.isfinite(a) or not np.isfinite(b) or a * b > 0.0:
            continue
        f = brentq(toe, fs[i], fs[i + 1])
        e = _forces(slices, f, rtol)
        if e is None or not _closed(e, rtol):
            continue
        f_use = f
        crack = None
        if not _cracked:
            k = int(np.argmax(e))
            tol = rtol * e[k]
            neg = np.flatnonzero(e[1 : k + 1] < -tol) + 1
            for j in neg:
                jj = int(j)
                if n - jj < n_min or not slices.crack[jj]:
                    continue
                f2, _ = razdolsky_(slices[jj:], n_min, rtol, True)
                if np.isfinite(f2):
                    f_use = f2
                    crack = jj
                    break
        found = (f_use, crack)
    if found is None:
        return MU_ERR
    return found
