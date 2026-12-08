import numpy as np
from numba import njit
from scipy.optimize import brentq

MU_ERR = (np.inf, None)
PENALTY_MAX = 10.0


def _admissible(e, rtol):
    k = int(np.argmax(e))
    em = e[k]
    if em <= 0.0 or k == e.shape[0] - 1:
        return False
    tol = rtol * em
    return not (np.any(e[1 : k + 1] < -tol) or np.any(e[k + 1 : -1] < -tol))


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


def razdolsky(slices, f, n_min, rtol=1e-8, _cracked=False):
    e = _forces(slices, f, rtol)
    if e is None:
        return MU_ERR
    k = int(np.argmax(e))
    em = e[k]
    if _admissible(e, rtol):
        return 1.0 - e[-1] / em, None
    if _cracked:
        return MU_ERR
    n = len(slices)
    if em <= 0.0 or k == n:
        return MU_ERR
    tol = rtol * em
    for i in np.flatnonzero(e[1 : k + 1] < -tol) + 1:
        if n - i < n_min or not slices.crack[i]:
            continue
        eta, _ = razdolsky(slices[i:], f, n_min, rtol, True)
        if not np.isinf(eta):
            return eta, i
    return MU_ERR


def _violation(e):
    # distance from the checks of _admissible, scaled by the largest force
    s = np.abs(e).max()
    if not np.isfinite(s) or s <= 0.0:
        return np.inf
    inner = e[1:-1]
    return (
        max(0.0, -inner.min()) + max(0.0, e[-1] - inner.max()) + max(0.0, -e.max())
    ) / s


def penalty(slices, f, n_min, rtol=1e-8):
    # objective of a trial that fails the force checks: 1 plus its smallest
    # force violation, uncracked or at a crack site, so the optimiser can
    # descend back to admissible geometry; never below 1, so never retained
    e = _forces(slices, f, rtol)
    if e is None:
        return PENALTY_MAX
    v = _violation(e)
    k = int(np.argmax(e))
    tol = rtol * max(e[k], 0.0)
    n = len(slices)
    for i in np.flatnonzero(e[1 : k + 1] < -tol) + 1:
        if n - i < n_min or not slices.crack[i]:
            continue
        ec = _forces(slices[i:], f, rtol)
        if ec is not None:
            v = min(v, _violation(ec))
    return min(1.0 + v, PENALTY_MAX)


def razdolsky_(slices, n_min, rtol=1e-8, _cracked=False):
    def toe(f):
        e = _forces(slices, f, rtol)
        return np.nan if e is None or not np.isfinite(e[-1]) else e[-1]

    fs = np.linspace(0.1, 5.0, 50)
    vals = [toe(f) for f in fs]
    n = len(slices)
    for i in range(len(fs) - 1):
        a, b = vals[i], vals[i + 1]
        if not np.isfinite(a) or not np.isfinite(b) or a * b > 0.0:
            continue
        f = brentq(toe, fs[i], fs[i + 1])
        e = _forces(slices, f, rtol)
        if e is None:
            continue
        if _admissible(e, rtol):
            return f, None
        if _cracked:
            continue
        k = int(np.argmax(e))
        tol = rtol * e[k]
        neg = np.flatnonzero(e[1 : k + 1] < -tol) + 1
        for j in map(int, neg):
            if n - j < n_min or not slices.crack[j]:
                continue
            f2, _ = razdolsky_(slices[j:], n_min, rtol, True)
            if np.isfinite(f2):
                return f2, j
    return MU_ERR
