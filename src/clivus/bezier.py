from math import comb

import numpy as np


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
