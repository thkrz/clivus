import numpy as np

K = 4.0 / 3.0 * (np.sqrt(2.0) - 1.0)


def line(a, b, n):
    """Return n evenly spaced control points from a to b. Shape: (n, d)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    t = np.linspace(0.0, 1.0, n)[:, None]
    return a[None, :] + t * (b - a)[None, :]


def arc(a, b, n):
    """Return n Bezier control points approximating an arc from a to b. Shape: (n, 2)."""
    if n & 1:
        raise ValueError("n must be even")

    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)

    m = n // 2
    dx = b - a
    beta = 0.5 * np.pi - np.arctan2(dx[1], dx[0])
    c, s = np.cos(beta), np.sin(beta)
    rot = np.array([[c, -s], [s, c]])
    br = rot @ dx + a
    d = 0.5 * K * abs(a[1] - br[1])

    p = np.empty((n, 2))
    p[: m - 1] = a
    p[m - 1] = rot.T @ np.array([d, d]) + a
    p[m] = rot.T @ (br + d - a) + a
    p[m + 1 :] = b
    return p


def curve(t, p):
    """Evaluate Bezier curve at t with p shaped (n+1, d). Returns (T, d)."""
    t = np.asarray(t, dtype=float)
    p = np.asarray(p, dtype=float)

    q = np.broadcast_to(p, t.shape + p.shape).copy()
    tt = t[:, None, None]
    n = p.shape[0]

    for k in range(1, n):
        q[..., : n - k, :] = (1 - tt) * q[..., : n - k, :] + tt * q[
            ..., 1 : n - k + 1, :
        ]
    return q[..., 0, :]
