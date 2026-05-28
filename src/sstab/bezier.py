import numpy as np


def arc(a, b, n, sag):
    """n points along a circular arc from a to b, bulging downward.
    sag: sagitta as fraction of chord length."""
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


def line(a, b, n):
    """Return n evenly spaced control points from a to b. Shape: (n, d)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    t = np.linspace(0.0, 1.0, n)[:, None]
    return a[None, :] + t * (b - a)[None, :]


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
