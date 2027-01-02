import numpy as np
from numba import njit
from scipy.optimize import brentq

GAMMA_W = 9.81
PENALTY_MAX = 10.0
RTOL = 1e-8


@njit(cache=True)
def _terms(slices, f):
    """terms of the force recurrence, the same for every crack"""
    b, w, alpha, c, phi, u, h, _ = slices
    hs = h[:-1] + h[1:]
    xi = (h[1:] + 2.0 * h[:-1]) / (3.0 * hs)
    tana, phim = np.tan(alpha), np.tan(phi) / f
    tana2 = tana * tana
    d = 1.0 + tana2
    return (
        hs,
        2.0 * (tana - phim),
        1.0 + 2.0 * tana * phim - tana2,
        2.0 * w * xi * (tana - phim),
        b * d * (c / f - u * phim),
        d,
        tana,
        w * (1.0 - 2.0 * xi),
    )


@njit(cache=True)
def _forces(terms, i):
    hs, p, q, r, s, d, tana, v = terms
    n = len(hs) - i
    if hs[i:].min() <= RTOL:
        return np.full(n + 1, np.nan)
    e, t = np.zeros(n + 1), 0.0
    for j in range(n):
        k = i + j
        e[j + 1] = (t * p[k] + e[j] * q[k] + r[k] - s[k]) / d[k]
        t = (e[j + 1] + e[j]) * tana[k] - t + v[k]
    return e


@njit(cache=True)
def _load(x, loads):
    f = np.zeros(len(x) - 1)
    for a, b, qa, qb in loads:
        if a == b:
            i = np.searchsorted(x, a) - 1
            if 0 <= i < len(f):
                f[i] += qa
            continue
        for i in range(len(f)):
            lo, hi = max(x[i], a), min(x[i + 1], b)
            if hi > lo:
                f[i] += (qa + (qb - qa) * (0.5 * (lo + hi) - a) / (b - a)) * (hi - lo)
    return f


@njit(cache=True)
def _raster(x, z, x0, z0, dx, a):
    nz, nx = a.shape
    if x < x0 or x > x0 + (nx - 1) * dx or z < z0 or z > z0 + (nz - 1) * dx:
        return 0.0
    j = min((x - x0) / dx, nx - 1.001)
    i = min((z - z0) / dx, nz - 1.001)
    j0, i0 = int(j), int(i)
    dj, di = j - j0, i - i0
    return (1 - di) * ((1 - dj) * a[i0, j0] + dj * a[i0, j0 + 1]) + di * (
        (1 - dj) * a[i0 + 1, j0] + dj * a[i0 + 1, j0 + 1]
    )


@njit(cache=True)
def _share(d, dip):
    """fraction of each slice base above a boundary d over the nodes"""
    f = np.empty(len(d) - 1)
    for i in range(len(f)):
        p, q = d[i] + dip[i], d[i + 1] + dip[i]
        up, lo = max(p, q), min(p, q)
        f[i] = 1.0 if lo >= 0.0 else 0.0 if up <= 0.0 else up / (up - lo)
    return f


@njit(cache=True)
def cut(xy, slope, crack):
    """b, w, alpha, c, phi, u, h and crack of the slices above a surface"""
    (sx, sz), (lx, lz), (gamma, c, tan, zc), water, raster, aquitard, loads = slope
    x, z = xy[:, 0].copy(), xy[:, 1].copy()
    n = len(x) - 1
    b, dz = np.diff(x), np.diff(z)
    h = np.interp(x, sx, sz) - z
    w = _load(x, loads)
    coh, fric, wet, u = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n)
    bend = np.zeros(n + 1)
    bend[1:-1] = np.maximum(0.0, np.diff(dz)) / 8.0
    dip = np.maximum(bend[1:], bend[:-1])
    crk = np.full(n, crack == "free")
    inside, cohesive = np.ones(n), 0
    low = np.interp(x, lx, lz[0])
    for l in range(len(gamma)):
        top, low = low, np.interp(x, lx, lz[l + 1])
        t = np.maximum(top, z) - np.maximum(low, z)
        w += gamma[l] * 0.5 * (t[1:] + t[:-1]) * b
        under = _share(low - z, dip)
        part = inside - under
        inside = under
        coh += part * c[l]
        fric += part * tan[l]
        if l <= aquitard:
            wet += part * tan[l]
        cohesive += c[l] > 0.0
        if crack == "rankine" and c[l] > 0.0 and cohesive == 1:
            within = (top > z - 1e-6) & (low <= z - 1e-6) & (h <= zc[l])
            crk = within[:-1]
    xm, zm = 0.5 * (x[:-1] + x[1:]), 0.5 * (z[:-1] + z[1:]) - 1e-6
    head = np.maximum(0.0, np.interp(xm, *water) - zm)
    for i in np.flatnonzero(wet):
        p = GAMMA_W * head[i] + _raster(xm[i], zm[i], *raster)
        u[i] = p * wet[i] / fric[i]
    return b, w, np.arctan2(-dz, b), coh, np.arctan(fric), u, h, crk


@njit(cache=True)
def razdolsky(slices, f, n_min):
    """index, whether the surface passes the force checks, and the slice of its crack

    The index of a surface that fails is 1 plus the violation of the checks.
    """
    crack, terms = slices[-1], _terms(slices, f)
    n, best = len(crack), np.inf
    tension, peak = np.zeros(n + 1, np.bool_), True
    for i in range(n - n_min + 1):
        if i and not (tension[i] and crack[i]):
            continue
        e = _forces(terms, i)
        if not np.isfinite(e).all():
            continue
        k = int(np.argmax(e))
        tol = RTOL * max(e[k], 0.0)
        if i == 0:
            peak = e[k] > 0.0 and k < n
            tension[1 : k + 1] = e[1 : k + 1] < -tol
        if peak and 0 < k < n - i and e[1:-1].min() >= -tol:
            return 1.0 - e[-1] / e[k], True, i
        v = max(0.0, -e[1:-1].min()) + max(0.0, e[-1] - e[1:-1].max())
        best = min(best, v / np.abs(e).max())
    return min(1.0 + best, PENALTY_MAX), False, 0


def razdolsky_(slices, n_min, i=0):
    """factor of safety and the slice of its crack"""

    def toe(f):
        return _forces(_terms(slices, f), i)[-1]

    n = len(slices[0]) - i
    fs = np.linspace(0.1, 5.0, 50)
    for lo, hi in zip(fs, fs[1:]):
        if not toe(lo) * toe(hi) <= 0.0:
            continue
        f = brentq(toe, lo, hi)
        e = _forces(_terms(slices, f), i)
        k = int(np.argmax(e))
        tol = RTOL * e[k]
        if 0 < k < n and e[1:-1].min() >= -tol:
            return f, i
        if i:
            continue
        for j in np.flatnonzero(e[1 : k + 1] < -tol) + 1:
            if n - j >= n_min and slices[-1][j]:
                f, crack = razdolsky_(slices, n_min, int(j))
                if np.isfinite(f):
                    return f, crack
    return np.inf, 0
