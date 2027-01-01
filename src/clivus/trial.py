import numpy as np
from numba import njit

from . import bezier, hydro
from .config import cfg
from .lem import PENALTY_MAX, _raz2

FEAS = 1e-3
RTOL = 1e-8


@njit(cache=True)
def _load(x, loads):
    f = np.zeros(len(x) - 1)
    for a, b, qa, qb in loads:
        if a == b:
            i = np.searchsorted(x, a) - 1
            if 0 <= i < len(f):
                f[i] += qa
            continue
        for i in range(len(f)):
            lo, hi = max(x[i], a), min(x[i + 1], b)
            if hi > lo:
                f[i] += (qa + (qb - qa) * (0.5 * (lo + hi) - a) / (b - a)) * (hi - lo)
    return f


@njit(cache=True)
def _sample(x, z, a, x0, z0, dx):
    nz, nx = a.shape
    if x < x0 or x > x0 + (nx - 1) * dx or z < z0 or z > z0 + (nz - 1) * dx:
        return 0.0
    j = min((x - x0) / dx, nx - 1.001)
    i = min((z - z0) / dx, nz - 1.001)
    j0, i0 = int(j), int(i)
    dj, di = j - j0, i - i0
    return (1 - di) * ((1 - dj) * a[i0, j0] + dj * a[i0, j0 + 1]) + di * (
        (1 - dj) * a[i0 + 1, j0] + dj * a[i0 + 1, j0 + 1]
    )


@njit(cache=True)
def _index(h, w, c, phi, u, alpha, b, crack, f, n_min):
    n = len(w)
    best = np.inf
    tension = np.zeros(n + 1, np.bool_)
    peak = True
    for i in range(n - n_min + 1):
        if i and not (tension[i] and crack[i]):
            continue
        hs = h[i:-1] + h[i + 1 :]
        if hs.min() <= RTOL:
            if i == 0:
                break
            continue
        xi = (h[i + 1 :] + 2.0 * h[i:-1]) / (3.0 * hs)
        e, _ = _raz2(w[i:], c[i:], phi[i:], u[i:], alpha[i:], b[i:], xi, f)
        k = int(np.argmax(e))
        tol = RTOL * max(e[k], 0.0)
        if i == 0:
            peak = e[k] > 0.0 and k < n
            tension[1 : k + 1] = e[1 : k + 1] < -tol
        if peak and 0 < k < n - i and e[1:-1].min() >= -tol:
            return 1.0 - e[-1] / e[k], True, i
        s = np.abs(e).max()
        if np.isfinite(s) and s > 0.0:
            v = max(0.0, -e[1:-1].min()) + max(0.0, e[-1] - e[1:-1].max())
            best = min(best, (v + max(0.0, -e[k])) / s)
    return min(1.0 + best, PENALTY_MAX), False, 0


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
def _slices(x, z, ground, strata, pore, loads, crack, f, n_min):
    sx, sz = ground
    lx, lz, gamma, c, phi, lim, zc = strata
    wx, wz, raster, org, aquitard = pore
    m, n = len(gamma), len(x) - 1
    h = np.interp(x, sx, sz) - z
    b, dz = np.diff(x), np.diff(z)
    xm, zm = 0.5 * (x[1:] + x[:-1]), 0.5 * (z[1:] + z[:-1])
    alpha = np.arctan2(-dz, b)
    w, u = _load(x, loads), np.zeros(n)
    k, crk = np.zeros(n, np.int64), np.full(n, crack == 1)
    top = np.maximum(np.interp(x, lx, lz[0]), z)
    for l in range(m):
        k += np.interp(xm, lx, lz[l]) > zm - 1e-6
        low = np.maximum(np.interp(x, lx, lz[l + 1]), z) if l + 1 < m else z
        t = top - low
        w += gamma[l] * 0.5 * (t[1:] + t[:-1]) * b
        top = low
    k = np.minimum(np.maximum(k - 1, 0), m - 1)
    if crack == 2:
        for i in range(n):
            j = -1
            for l in range(m):
                j += np.interp(x[i], lx, lz[l]) > z[i] - 1e-6
            j = max(j, 0)
            crk[i] = c[j] > 0 and (c[: j + 1] > 0).sum() == 1 and h[i] <= zc[j]
    for i in range(n):
        if aquitard >= 0 and k[i] > aquitard:
            continue
        if len(wx):
            u[i] = hydro.GAMMA_W * max(0.0, np.interp(xm[i], wx, wz) - zm[i] + 1e-6)
        elif raster.size:
            u[i] = _sample(xm[i], zm[i] - 1e-6, raster, *org)
    eta, ok, i = _index(h, w, c[k], phi[k], u, alpha, b, crk, f, n_min)
    return (alpha + lim[k]).min(), eta, ok, i


@njit(cache=True)
def _score(P, grids, fine, ground, strata, pore, loads, gates, crack, f, n_min, depth):
    sx, sz = ground
    out = np.empty((len(P), 5))
    for m in range(len(P)):
        a, e = P[m, 0], P[m, -1]
        L = np.hypot(e[0] - a[0], e[1] - a[1])
        xy = fine @ P[m]
        xf, zf = xy[:, 0].copy(), xy[:, 1].copy()
        sag = ((xf - a[0]) * (e[1] - a[1]) - (zf - a[1]) * (e[0] - a[0])).max() / L
        v = max(0.0, depth[0] * L - sag) + max(0.0, sag - depth[1] * L)
        out[m] = v, PENALTY_MAX, sag, np.nan, 0.0
        back = -np.diff(xf).min()
        if back > 0.0:
            out[m, 0] += 1.0 + back
            continue
        rise = (zf - np.interp(xf, sx, sz)).max()
        for j in range(len(sx)):
            if a[0] < sx[j] < e[0]:
                rise = max(rise, np.interp(sx[j], xf, zf) - sz[j])
        v += max(0.0, rise) + _gap(xf, zf, gates)
        out[m, 0] = v
        if v > FEAS:
            continue
        eta, cut = -np.inf, np.nan
        for g in range(2):
            if g:
                xy = grids[1] @ P[m]
                x, z = xy[:, 0].copy(), xy[:, 1].copy()
            else:
                x = np.linspace(a[0], e[0], len(grids[0]))
                z = np.interp(x, xf, zf)
                z[0], z[-1] = a[1], e[1]
            steep, t, ok, i = _slices(
                x, z, ground, strata, pore, loads, crack, f, n_min * (g + 1)
            )
            if steep < -FEAS:
                out[m, 0] = v - steep
                break
            if i:
                v = _gap(x[i:], z[i:], gates)
                cut = x[i]
                if v > 0.0:
                    out[m, 0] = FEAS + v
                    break
            eta = max(eta, t)
            if not ok:
                break
        else:
            out[m, 0] = 0.0
        if out[m, 0] <= FEAS:
            out[m, 0] = 0.0
            out[m, 1] = eta
            out[m, 3] = cut
            out[m, 4] = ok
    return out


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.search.slices.target_width))
    N = max(N, cfg.search.slices.n_min)
    N = min(N, cfg.search.slices.n_max)
    return np.linspace(0, 1, N + 1)


class Trial:
    """violation, index, sag, crack and force checks of surfaces between two anchors"""

    def __init__(self, a, b, slope, gates=None):
        self.a, self.b = np.asarray(a, float), np.asarray(b, float)
        self.L = np.linalg.norm(self.b - self.a)
        n = cfg.search.control_points
        st, pp, f = slope.strata, slope.pore_pressure, cfg.search.FOS
        m = [l.material for l in st.layers]
        phi = np.array([k.phi for k in m])
        ids = [l.id for l in st.layers]
        none = np.zeros(0)
        wt = pp.phreatic if isinstance(pp, hydro.Static) else None
        ras = hasattr(pp, "a")
        N = len(anchors(self.a, self.b)) - 1
        basis = lambda k: bezier.bernstein(np.linspace(0, 1, k + 1), n)
        surf = slope.surface
        self.args = (
            (basis(N), basis(2 * N)),
            basis(4 * cfg.search.slices.n_max),
            (surf.x, surf.z),
            (
                np.asarray(st.x, float),
                np.ascontiguousarray(st.z, float),
                np.array([k.gamma for k in m], float),
                np.array([k.c for k in m], float),
                phi,
                np.pi / 4 - 0.5 * np.arctan(np.tan(phi) / f),
                np.array([k.zC for k in m], float),
            ),
            (
                wt.x if wt is not None else none,
                wt.z if wt is not None else none,
                np.ascontiguousarray(pp.a) if ras else np.zeros((0, 0)),
                (pp.x0, pp.z0, pp.dx) if ras else (0.0, 0.0, 1.0),
                -1 if slope.aquitard is None else ids.index(slope.aquitard),
            ),
            np.array(
                [
                    (d["x"], d["x"], d["q"], d["q"])
                    if "x" in d
                    else (d["x0"], d["x1"], d["q0"], d["q1"])
                    for d in slope.loads
                ],
                float,
            ).reshape(-1, 4),
            np.zeros((0, 4)) if gates is None else np.atleast_2d(gates).astype(float),
            ("none", "free", "rankine").index(cfg.search.crack),
            float(f),
            cfg.search.slices.n_min,
            (cfg.search.depth.min_ratio, cfg.search.depth.max_ratio),
        )
        top = surf.z[(surf.x >= self.a[0]) & (surf.x <= self.b[0])]
        top = max(self.a[1], self.b[1], top.max(initial=-np.inf))
        low = min(self.a[1], self.b[1]) - 0.6 * self.L
        self.lo = np.array([self.a[0], low] * (n - 2))
        self.hi = np.array([self.b[0], top] * (n - 2))

    def points(self, x):
        return np.vstack((self.a, x.reshape(-1, 2), self.b))

    def __call__(self, X):
        P = np.array([self.points(x) for x in X])
        return _score(P, *self.args)
