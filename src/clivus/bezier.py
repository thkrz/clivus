from math import comb
import numpy as np


def arc(a, b, n, sag):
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


def bernstein(t, n):
    t = np.asarray(t, dtype=float)
    i = np.arange(n)
    coef = np.array([comb(n - 1, k) for k in range(n)], dtype=float)
    # (len(t), n): C(n-1,i) * t^i * (1-t)^(n-1-i)
    return coef * t[:, None] ** i * (1.0 - t[:, None]) ** (n - 1 - i)


def curve(t, p):
    p = np.asarray(p, dtype=float)
    return bernstein(t, p.shape[0]) @ p


def line(a, b, n):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    t = np.linspace(0.0, 1.0, n)[:, None]
    return a[None, :] + t * (b - a)[None, :]
