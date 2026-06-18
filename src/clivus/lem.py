"""Limit-equilibrium stability analysis using the Razdolsky (2009) method.

The Razdolsky method propagates interslice forces analytically along the
slip surface and returns the stability ratio η, where η = 1 indicates
equilibrium, η > 1 a stable surface, and η < 1 an unstable surface.
The factor of safety F is found by solving for the value at which η = 1.

Reference:
    Razdolsky, A. G. (2009). Slope stability analysis based on the
    direct comparison of driving forces and resisting forces.
    International Journal for Numerical and Analytical Methods in
    Geomechanics, 33(8), 1123–1145. https://doi.org/10.1002/nag.758
"""

from numba import njit
import numpy as np

from .hydro import GAMMA_W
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
    h: np.ndarray,
    f: float,
    p0: float,
) -> tuple[np.ndarray, np.ndarray]:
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


def razdolsky(
    slices: Slices,
    f: float,
    n_min: int,
    p0: float = 0.0,
    rtol: float = 1e-8,
    _dn: int = 0,
) -> tuple[float, int | None]:
    """Compute the Razdolsky stability ratio η for a given trial FOS f.

    η = 1 − E_N / E_max, where E_N is the right-boundary interslice force
    and E_max is its maximum along the slip surface.  η = 1 indicates
    equilibrium at the given F; η > 1 means the surface is stable (resisting
    forces exceed driving forces); η < 1 means the surface is unstable.

    If negative interslice forces appear before E_max, the method attempts
    to split the surface at a tension crack and recurse on the lower block.

    Args:
        slices: Slices instance from Slope.cut().
        f:      trial factor of safety.
        n_min:  minimum number of slices required per block.
        p0:     left-boundary normal interslice force [kN/m] (default 0).
        rtol:   relative tolerance for the sign check on E (default 1e-8).

    Returns:
        (eta, crack_index) where crack_index is the slice index at which the
        surface was split, or None if no split occurred.
        Returns (inf, None) if the surface is inadmissible.
    """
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
