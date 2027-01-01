import numpy as np
from numba import njit

from . import bezier, lem
from .config import cfg

FEAS = 1e-3
SLOWEST = 0.01


@njit(cache=True)
def _gap(x, z, gates):
    v = 0.0
    for xl, xh, lo, hi in gates:
        best = -np.inf
        for q in (xl, xh):
            y = np.interp(min(max(q, x[0]), x[-1]), x, z)
            best = max(best, min(y - lo, hi - y))
        for i in range(len(x)):
            if xl <= x[i] <= xh:
                best = max(best, min(z[i] - lo, hi - z[i]))
        v += max(0.0, 2.0 * FEAS - best) + max(0.0, x[0] - xh)
    return v


@njit(cache=True)
def _score(P, at, basis, slope, gates, crack, f, n_min, bounds):
    sx, sz = slope[0]
    out = np.empty((len(P), 5))
    for m in range(len(P)):
        xy = basis @ P[m]
        x, z = xy[:, 0].copy(), xy[:, 1].copy()
        dx, dz = x[-1] - x[0], z[-1] - z[0]
        L = np.hypot(dx, dz)
        sag = ((x - x[0]) * dz - (z - z[0]) * dx).max() / L
        out[m] = 0.0, lem.PENALTY_MAX, 0.0, np.nan, 0.0
        back = -np.diff(x).min()
        if back > 0.0:
            out[m, 0] = 1.0 + back
            continue
        v = max(0.0, bounds[0] * L - sag) + max(0.0, sag - bounds[1] * L)
        rise = (z - np.interp(x, sx, sz)).max()
        for j in range(len(sx)):
            if x[0] < sx[j] < x[-1]:
                rise = max(rise, np.interp(sx[j], x, z) - sz[j])
        v += max(0.0, rise) + _gap(x, z, gates)
        if v <= FEAS:
            slices = lem.cut(xy, slope, crack)
            alpha, phi = slices[2], slices[4]
            passive = np.pi / 4.0 - 0.5 * np.arctan(np.tan(phi) / f)
            v = max(0.0, -(alpha + passive).min())
            eta, ok, i = lem.razdolsky(slices, f, n_min)
            w = np.linspace(x[0], x[-1], len(x) // 2 + 1)
            even = np.column_stack((w, np.interp(w, x, z)))
            other = lem.razdolsky(lem.cut(even, slope, crack), f, n_min // 2)
            out[m, 1], out[m, 4] = max(eta, other[0]), ok and other[1]
            if ok:
                b = slices[0]
                v += max(0.0, SLOWEST + FEAS - b[i:].min() / b.mean())
            if i:
                v += _gap(x[i:], z[i:], gates)
                out[m, 3] = x[i]
            depth = np.interp(at, sx, sz) - np.interp(at, x, z)
            out[m, 2] = depth if at >= x[i] else at - x[i]
        out[m, 0] = v if v > FEAS else 0.0
    return out


def anchors(a, b):
    s = cfg.search.slices
    n = int(np.ceil(np.linalg.norm(a - b) / s.target_width))
    return np.linspace(0, 1, min(max(n, s.n_min), s.n_max) + 1)


class Trial:
    """surfaces between two anchors

    A call returns the violation of the bounds, the index, the depth below ground at
    the position `at`, the crack and whether the force checks hold, one row each.
    Upslope of the crack the depth is minus the distance to it.
    """

    def __init__(self, a, b, slope, gates=None):
        self.a, self.b = np.asarray(a, float), np.asarray(b, float)
        self.at = self.a[0]
        self.L = np.linalg.norm(self.b - self.a)
        n, depth = cfg.search.control_points, cfg.search.depth
        self.args = (
            bezier.bernstein(anchors(self.a, self.b), n),
            slope.arrays(),
            np.zeros((0, 4)) if gates is None else np.atleast_2d(gates).astype(float),
            cfg.search.crack,
            float(cfg.search.FOS),
            cfg.search.slices.n_min,
            (depth.min_ratio, depth.max_ratio),
        )
        x, z = slope.surface.x, slope.surface.z
        ends = self.a[1], self.b[1]
        top = z[(x >= self.a[0]) & (x <= self.b[0])].max(initial=max(ends))
        self.lo = np.array([self.a[0], min(ends) - 0.6 * self.L] * (n - 2))
        self.hi = np.array([self.b[0], top] * (n - 2))

    def points(self, x):
        return np.vstack((self.a, x.reshape(-1, 2), self.b))

    def __call__(self, X):
        return _score(np.array([self.points(x) for x in X]), self.at, *self.args)
