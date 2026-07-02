from scipy.optimize import brentq
from numba import njit
import numpy as np

from .model import Slices

MU_ERR: tuple[float, None] = (np.inf, None)


@njit(cache=True)
def _raz2(
    w: np.ndarray,
    c: np.ndarray,
    phi: np.ndarray,
    u: np.ndarray,
    alpha: np.ndarray,
    b: np.ndarray,
    xi: np.ndarray,
    f: float,
) -> tuple[np.ndarray, np.ndarray]:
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


def razdolsky(
    slices: Slices,
    f: float,
    n_min: int,
    rtol: float = 1e-8,
    _cracked: bool = False,
) -> tuple[float, int | None]:
    """Razdolsky η for trial FOS f. Returns (η, split) or (inf, None)."""

    vL = slices.h[:-1]
    vR = slices.h[1:]
    hsum = vL + vR
    if np.any(hsum <= rtol):
        return MU_ERR
    xi = (vR + 2.0 * vL) / (3.0 * hsum)

    e, t = _raz2(
        slices.w,
        slices.c,
        slices.phi,
        slices.u,
        slices.alpha,
        slices.b,
        xi,
        f,
    )

    n = len(slices)  # len(e) - 1
    k = np.argmax(e)
    em = e[k]
    if em <= 0 or k == n:
        return MU_ERR

    tol = rtol * em
    if np.any(e[k + 1 :] < -tol):
        return MU_ERR

    neg = np.flatnonzero(e[1 : k + 1] < -tol) + 1
    if neg.size == 0:
        return 1.0 - e[-1] / em, None

    if _cracked:
        return MU_ERR

    for i in neg:
        if n - i < n_min:  # or not slices.crack[i]:
            continue
        eta, _ = razdolsky(slices[i:], f, n_min, rtol, True)
        if not np.isinf(eta):
            return eta, i
    return MU_ERR


def razdolsky_(
    slices: Slices,
    n_min: int,
    rtol: float = 1e-8,
) -> tuple[float, int | None]:
    """Razdolsky FOS: F at η=1. Returns (F, split) or (inf, None)."""

    def func(f: float) -> float:
        eta, _ = razdolsky(slices, f, n_min, rtol)
        if np.isinf(eta):
            return 1000 if f > 1 else -1000
        return eta - 1

    lo, hi = 1.0, 2.0
    for _ in range(5):
        if np.sign(func(lo)) != np.sign(func(hi)):
            break
        lo = max(0.1, lo / 2)
        hi *= 2
    f = brentq(func, lo, hi)
    _, crack = razdolsky(slices, f, n_min, rtol)
    return f, crack


@njit(cache=True)
def _spencer_nf(
    w: np.ndarray,
    c: np.ndarray,
    phi: np.ndarray,
    u: np.ndarray,
    alpha: np.ndarray,
    b: np.ndarray,
    f: float,
    theta: float,
) -> tuple[float, float]:
    n = w.shape[0]
    sum_force = 0.0
    sum_moment = 0.0
    x_cum = 0.0
    for j in range(n):
        a = alpha[j]
        bj = b[j]
        wj = w[j]
        uj = u[j]
        cj = c[j]
        sin_a = np.sin(a)
        cos_a = np.cos(a)
        tan_phi_m = np.tan(phi[j]) / f
        m_alpha = cos_a + tan_phi_m * sin_a
        delta_e = (
            wj * sin_a
            - (cj / f) * bj / cos_a
            - (wj * cos_a - uj * bj / cos_a) * tan_phi_m
        ) / m_alpha
        xm = x_cum + 0.5 * bj
        sum_force += delta_e
        sum_moment += delta_e * (xm * np.sin(theta) - 0.5 * bj * np.cos(theta))
        x_cum += bj
    return sum_force, sum_moment


def spencer(
    slices: Slices,
    theta_bounds: tuple[float, float] = (-0.5, 0.5),
    f_bounds: tuple[float, float] = (0.1, 5.0),
    tol: float = 1e-5,
) -> tuple[float, int | None]:
    """Spencer F for general slip. Returns (F, None) or (inf, None)."""

    def diff(theta: float) -> float:
        def r0(f):
            return _spencer_nf(
                slices.w,
                slices.c,
                slices.phi,
                slices.u,
                slices.alpha,
                slices.b,
                f,
                theta,
            )[0]

        def r1(f):
            return _spencer_nf(
                slices.w,
                slices.c,
                slices.phi,
                slices.u,
                slices.alpha,
                slices.b,
                f,
                theta,
            )[1]

        try:
            ff = brentq(r0, *f_bounds, xtol=1e-6)
            fm = brentq(r1, *f_bounds, xtol=1e-6)
        except ValueError:
            return np.nan
        return ff - fm if not (np.isnan(ff) or np.isnan(fm)) else np.nan

    thetas = np.linspace(*theta_bounds, 40)
    diffs = np.array([diff(t) for t in thetas])
    for i in range(len(diffs) - 1):
        if np.isnan(diffs[i]) or np.isnan(diffs[i + 1]):
            continue
        if diffs[i] * diffs[i + 1] < 0:
            ti = brentq(diff, thetas[i], thetas[i + 1], xtol=tol)

            def r0(f):
                return _spencer_nf(
                    slices.w,
                    slices.c,
                    slices.phi,
                    slices.u,
                    slices.alpha,
                    slices.b,
                    f,
                    ti,
                )[0]

            def r1(f):
                return _spencer_nf(
                    slices.w,
                    slices.c,
                    slices.phi,
                    slices.u,
                    slices.alpha,
                    slices.b,
                    f,
                    ti,
                )[1]

            try:
                fi = 0.5 * (
                    brentq(r0, *f_bounds, xtol=1e-6) + brentq(r1, *f_bounds, xtol=1e-6)
                )
                return float(fi), None
            except ValueError:
                pass
    return np.inf, None
