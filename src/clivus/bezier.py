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
    t = np.asarray(t, float)
    i = np.arange(n)
    coef = np.array([comb(n - 1, k) for k in range(n)], float)
    return coef * t[:, None] ** i * (1.0 - t[:, None]) ** (n - 1 - i)


def curve(t, p):
    p = np.asarray(p, float)
    return bernstein(t, p.shape[0]) @ p


def deriv(p):
    p = np.asarray(p, float)
    n = p.shape[0]
    if n < 1:
        raise ValueError("need at least one control point")
    if n == 1:
        return np.zeros_like(p)
    return (n - 1) * (p[1:] - p[:-1])


def fit(x, p0, pN, n):
    x = np.asarray(x, float)
    p0 = np.asarray(p0, float)
    pN = np.asarray(pN, float)
    if n == 2:
        return np.vstack((p0, pN))
    t = np.linspace(0.0, 1.0, len(x))
    B = bernstein(t, n)
    Bm = B[:, 1:-1]
    rhs = x - B[:, :1] * p0 - B[:, -1:] * pN
    pmid, *_ = np.linalg.lstsq(Bm, rhs, rcond=None)
    return np.vstack((p0, pmid, pN))


def line(a, b, n):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    t = np.linspace(0.0, 1.0, n)[:, None]
    return a[None, :] + t * (b - a)[None, :]
