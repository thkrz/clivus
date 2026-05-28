import numpy as np

from ._lem import raz2


MU_ERR = 1e2


def razdolsky(slices, f, p0=0.0, return_forces=False):
    """Compute interslice forces and convergence measure for a slip surface.
    slices: list of Slice; f: factor of safety trial value; p0: boundary load."""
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
    if return_forces:
        return e, t
    if np.any(e < 0):
        return MU_ERR
    n = int(len(e) * 0.16) + 1
    idx = np.argmax(e)
    if idx <= n or idx >= len(e) - n:
        return MU_ERR
    em = e[idx]
    eps = 1e-8 * max(em, np.max(np.abs(w)))
    if np.any(np.diff(e[: idx + 1]) < -eps) or np.any(np.diff(e[idx:]) > eps):
        return MU_ERR
    return 1 - e[-1] / em
