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
    neg = np.flatnonzero(e[1 : k + 1] < -tol) + 1
    if neg.size and not _cracked:
        for i in neg:
            if n - i < n_min:  # or not slices.crack[i]:
                continue
            eta, _ = razdolsky(slices[i:], f, n_min, rtol, True)
            if not np.isinf(eta):
                return eta, i

    if np.any(e[k + 1 :] < -tol):
        return MU_ERR

    if neg.size == 0:
        return 1.0 - e[-1] / em, None

    return MU_ERR


def razdolsky_(
    slices: Slices,
    n_min: int,
    rtol: float = 1e-8,
) -> tuple[float, int | None]:
    """Razdolsky FOS: F at η=1. Returns (F, split) or (inf, None)."""

    def func(f: float) -> float:
        eta, _ = razdolsky(slices, f, n_min, rtol)
        return eta - 1.0

    fs = np.linspace(0.1, 5.0, 50)
    vals = [func(f) for f in fs]

    for i in range(len(fs) - 1):
        a, b = vals[i], vals[i + 1]
        if not np.isfinite(a) or not np.isfinite(b) or a * b > 0.0:
            continue
        f = brentq(func, fs[i], fs[i + 1])
        _, crack = razdolsky(slices, f, n_min, rtol)
        return f, crack

    return MU_ERR
