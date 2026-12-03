import numpy as np
from numba import njit
from scipy.optimize import brentq, root

MU_ERR = (np.inf, None)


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


@njit(cache=True)
def _spencer2(w, alpha, strength, friction, pore, x, z, mw, f, theta):
    n = w.shape[0]
    e = np.zeros(n + 1)
    normal = np.zeros(n)
    moment = mw
    if f <= 0.0 or not np.isfinite(f) or abs(theta) >= np.pi / 2.0:
        return e, normal, np.nan
    ct = np.cos(theta)
    st = np.sin(theta)
    for j in range(n):
        sa = np.sin(alpha[j])
        ca = np.cos(alpha[j])
        sd = np.sin(alpha[j] - theta)
        cd = np.cos(alpha[j] - theta)
        m = friction[j] / f
        den = cd + m * sd
        if den <= 0.0:
            return e, normal, np.nan
        q = (w[j] * (sa - m * ca) - strength[j] / f) / den
        e[j + 1] = e[j] + q * ct
        normal[j] = w[j] * ca + q * sd - pore[j]
        moment += q * (x[j] * st + z[j] * ct)
    return e, normal, moment


def spencer_(slices, n_min, rtol=1e-8, _cracked=False):
    n = len(slices)
    b = slices.b
    w = slices.w
    alpha = slices.alpha
    ca = np.cos(alpha)
    if n < 2 or np.any(b <= 0.0) or np.any(ca <= 0.0):
        return MU_ERR
    weight = np.sum(np.abs(w))
    span = np.sum(b)
    if weight <= 0.0:
        return MU_ERR

    length = b / ca
    friction = np.tan(slices.phi)
    pore = slices.u * length
    strength = slices.c * length - pore * friction
    dz = b * np.tan(alpha)

    # Base midpoints relative to the toe; theta is positive downward.
    x = np.cumsum(b) - 0.5 * b - span
    z = np.sum(dz) - np.cumsum(dz) + 0.5 * dz
    mw = np.sum(slices.mw)

    def forces(f, theta):
        return _spencer2(w, alpha, strength, friction, pore, x, z, mw, f, theta)

    def balance(v):
        e, _, moment = forces(v[0], v[1])
        return e[-1] / weight, moment / (weight * span)

    driving = np.sum(w * np.sin(alpha))
    f0 = (
        max(0.1, np.sum(strength + w * ca * friction) / driving)
        if driving > 0.0
        else 1.0
    )
    theta0 = np.arctan2(np.sum(dz), span)
    for guess in (f0, 1.0, 2.0):
        for angle in (theta0, 0.0):
            sol = root(balance, (guess, angle), tol=rtol)
            if not np.all(np.isfinite(sol.x)):
                continue
            f, theta = sol.x
            e, normal, moment = forces(f, theta)
            if (
                not np.isfinite(moment)
                or not np.all(np.isfinite(e))
                or not np.all(np.isfinite(normal))
                or abs(e[-1]) > rtol * weight
                or abs(moment) > rtol * weight * span
            ):
                continue
            if _admissible(e, rtol) and np.all(normal >= -rtol * weight):
                return float(f), None
            if _cracked:
                continue
            k = int(np.argmax(e))
            if e[k] <= 0.0 or k == n:
                continue
            tol = rtol * e[k]
            neg = np.flatnonzero(e[1 : k + 1] < -tol) + 1
            for i in map(int, neg):
                if n - i < n_min or not slices.crack[i]:
                    continue
                f2, _ = spencer_(slices[i:], n_min, rtol, True)
                if np.isfinite(f2):
                    return f2, i
    return MU_ERR
