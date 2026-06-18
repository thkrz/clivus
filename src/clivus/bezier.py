"""Bézier curve utilities: evaluation, arc/line initialisation, and fitting."""

import numpy as np
from math import comb
from scipy.optimize import curve_fit


def arc(
    a: np.ndarray,
    b: np.ndarray,
    n: int,
    sag: float,
) -> np.ndarray:
    """Sample a circular arc from point a to point b with a given sag ratio.

    Args:
        a:   (2,) start point.
        b:   (2,) end point.
        n:   number of sample points.
        sag: mid-chord offset as a fraction of chord length (0 = straight line).

    Returns:
        (n, 2) array of (x, z) coordinates along the arc.
    """
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    chord = b - a
    L = np.hypot(*chord)
    h = sag * L
    r = (L * L / 4 + h * h) / (2 * h)
    m = 0.5 * (a + b)
    n_hat = np.array([chord[1], -chord[0]]) / L
    if n_hat[1] < 0:
        n_hat = -n_hat
    c = m + (r - h) * n_hat
    v0 = a - c
    v1 = b - c
    theta = np.arctan2(v0[0] * v1[1] - v0[1] * v1[0], v0[0] * v1[0] + v0[1] * v1[1])
    ts = np.linspace(0.0, 1.0, n)
    ang = ts * theta
    cs, sn = np.cos(ang), np.sin(ang)
    return c + np.column_stack([cs * v0[0] - sn * v0[1], sn * v0[0] + cs * v0[1]])


def bernstein(t: np.ndarray, n: int) -> np.ndarray:
    """Return the Bernstein basis matrix of degree n-1 evaluated at t.

    Args:
        t: 1-D array of parameter values in [0, 1].
        n: number of control points (degree = n − 1).

    Returns:
        Array of shape (len(t), n).
    """
    t = np.asarray(t, dtype=float)
    i = np.arange(n)
    coef = np.array([comb(n - 1, k) for k in range(n)], dtype=float)
    # (len(t), n): C(n-1,i) * t^i * (1-t)^(n-1-i)
    return coef * t[:, None] ** i * (1.0 - t[:, None]) ** (n - 1 - i)


def curve(t: np.ndarray, p: np.ndarray) -> np.ndarray:
    """Evaluate a Bézier curve defined by control points p at parameters t.

    Args:
        t: 1-D array of parameter values in [0, 1].
        p: (n, 2) array of control points.

    Returns:
        (len(t), 2) array of (x, z) coordinates.
    """
    p = np.asarray(p, dtype=float)
    return bernstein(t, p.shape[0]) @ p


def fit(
    x: np.ndarray,
    p0: np.ndarray,
    pN: np.ndarray,
    n: int,
) -> np.ndarray:
    """Fit a Bézier curve with n control points to a sampled polyline x.

    Endpoints p0 and pN are fixed; interior control points are optimised
    via least-squares curve fitting.

    Args:
        x:  (m, 2) array of sample points.
        p0: fixed start control point, shape (2,).
        pN: fixed end control point, shape (2,).
        n:  total number of control points including endpoints.

    Returns:
        (n, 2) array of control points.
    """
    x = np.asarray(x, float)
    p0 = np.asarray(p0, float)
    pN = np.asarray(pN, float)
    t = np.linspace(0.0, 1.0, len(x))
    y = x.ravel()

    def model(t, *params):
        p = np.vstack((p0, np.reshape(params, (-1, 2)), pN))
        return curve(t, p).ravel()

    if n == 2:
        return np.vstack((p0, pN))
    idx = np.linspace(0, len(x) - 1, n).round().astype(int)[1:-1]
    popt, _ = curve_fit(model, t, y, p0=x[idx].ravel())
    return np.vstack((p0, np.reshape(popt, (-1, 2)), pN))


def line(a: np.ndarray, b: np.ndarray, n: int) -> np.ndarray:
    """Return n evenly-spaced points along the straight line from a to b.

    Args:
        a: (2,) start point.
        b: (2,) end point.
        n: number of points.

    Returns:
        (n, 2) array of (x, z) coordinates.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    t = np.linspace(0.0, 1.0, n)[:, None]
    return a[None, :] + t * (b - a)[None, :]
