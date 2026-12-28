import signal
from multiprocessing import Pool

import numpy as np
from scipy.interpolate import BPoly, PPoly
from scipy.optimize import brentq, minimize

from . import bezier, lem, log
from .config import cfg


def _active_gates(p, t0, gates, slack=0.0):
    p = np.asarray(p, float)
    if not np.all(np.isfinite(p)):
        return False
    d1 = bezier.deriv(p)
    d2 = bezier.deriv(d1)

    def at(q, t):
        return bezier.curve(np.atleast_1d(t), q)[:, 0]

    def interior_roots(q, lo, hi):
        if q.shape[0] < 2:
            return np.empty(0)
        r = PPoly.from_bernstein_basis(BPoly(q[:, None], [0.0, 1.0])).roots(
            extrapolate=False
        )
        return r[(r > lo) & (r < hi)]

    def param_at(v):
        return brentq(lambda t: at(p[:, :1], t)[0] - v, t0, 1.0, xtol=1e-14)

    xa, xb = at(p[:, :1], t0)[0], at(p[:, :1], 1.0)[0]
    if not xb > xa:
        return False
    eps = 64 * np.finfo(float).eps * max(1.0, np.abs(p).max())
    test = np.r_[t0, 1.0, interior_roots(d2[:, 0], t0, 1.0)]
    if np.min(at(d1[:, :1], test)) < -eps:
        return False
    reach = xa - (slack if t0 > 0.0 else 0.0)
    for xl, xh, lo, hi in _gate_table(gates):
        if xh < reach - eps or xl > xb + eps:
            return False
        ta = param_at(np.clip(xl, xa, xb))
        tb = param_at(np.clip(xh, xa, xb))
        ts = np.r_[ta, tb, interior_roots(d1[:, 1], ta, tb)]
        z = at(p[:, 1:], ts)
        if z.max() < lo - eps or z.min() > hi + eps:
            return False
    return True


def _bez(a, b, n, s):
    if s == 0.0:
        return bezier.line(a, b, n)
    return bezier.arc(a, b, n, s)


def _gate_table(gates):
    return np.atleast_2d(np.asarray(gates, float))


def _init(parent):
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    # spawn/forkserver do not inherit the parent's cfg; under fork parent is cfg.
    values = dict(parent.__dict__)
    cfg.__dict__.clear()
    cfg.__dict__.update(values)


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.search.slices.target_width))
    N = max(N, cfg.search.slices.n_min)
    N = min(N, cfg.search.slices.n_max)
    return np.linspace(0, 1, N + 1)


def candidates(slope, head=None, toe=None, gates=None):
    n = cfg.search.control_points
    m = cfg.search.depth.max_ratio
    surf = slope.surface
    min_drop = cfg.search.depth.min_drop
    step = cfg.search.length.step
    min_len = cfg.search.length.min

    if gates is not None:
        gates = _gate_table(gates)
    h_lo, h_hi = head if head is not None else (slope.x0, slope.xN)
    t_lo, t_hi = toe if toe is not None else (slope.x0, slope.xN)
    ht = head is not None and toe is not None
    gx = 0.5 * (gates[:, 0] + gates[:, 1]) if gates is not None else None
    g_lo = gx.min() if gates is not None else None
    g_hi = gx.max() if gates is not None else None

    def sags(a, b):
        if gates is None:
            return (0.0, 0.5 * m, m)
        L = np.linalg.norm(b - a)
        s_need = 0.0
        for x, (_, _, z0, z1) in zip(gx, gates):
            if a[0] <= x <= b[0]:
                u = (x - a[0]) / (b[0] - a[0])
                zc = (1.0 - u) * a[1] + u * b[1]
                s_need = max(s_need, (zc - 0.5 * (z0 + z1)) / L)
        s_need = float(np.clip(s_need, 0.0, m))
        if s_need <= 0.0:
            return (0.0, 0.5 * m, m)
        return (0.0, 0.5 * s_need, s_need)

    for x1 in np.arange(h_lo, h_hi + 1e-12, step):
        start = t_lo if ht else max(t_lo, x1 + min_len)
        for x2 in np.arange(start, t_hi + 1e-12, step):
            if x2 <= x1:
                continue
            if gates is not None and (x1 > g_lo or x2 < g_hi):
                continue
            a = np.array([x1, float(surf(x1))])
            b = np.array([x2, float(surf(x2))])
            if ht or a[1] - b[1] > min_drop:
                yield anchors(a, b), tuple(_bez(a, b, n, s) for s in sags(a, b))


def optimize(p0, slope, ts, d=None, c=None, level=None, extreme=0):
    # level: (depth, tol) holds the largest chord-normal depth at a fixed value.
    # extreme: +1/-1 ignores stability and returns the deepest/shallowest surface
    # that the geometry and the evidence allow.
    head, tail = p0[0], p0[-1]
    x0 = p0[1:-1].ravel()
    B = bezier.bernstein(ts, p0.shape[0])
    L = np.linalg.norm(head - tail)
    f = cfg.search.FOS
    n_min = cfg.search.slices.n_min

    t = (tail - head) / L
    n = np.array([t[1], -t[0]])

    cache = {"key": None, "xy": None, "eta": None, "crack": None, "ok": False}

    def curve(x):
        k = x.tobytes()
        if cache["key"] != k:
            p = np.vstack([head, x.reshape(-1, 2), tail])
            cache["xy"] = B @ p
            cache["key"] = k
            cache["eta"] = None
            cache["d"] = slope.surface(cache["xy"][:, 0]) - cache["xy"][:, 1]
        return cache["xy"]

    def eta_of(x):
        curve(x)
        if cache["eta"] is None:
            sl = slope.cut(cache["xy"], crack=cfg.search.crack)
            eta, crack = lem.razdolsky(sl, f, n_min)
            cache["ok"] = np.isfinite(eta)
            if not cache["ok"]:
                eta = lem.penalty(sl, f, n_min)
            cache["eta"], cache["crack"] = eta, crack
        return cache["eta"]

    def monotonic(x):
        return np.diff(curve(x)[:, 0]).min()

    def below_surface(x):
        curve(x)
        return cache["d"].min()

    st = slope.strata
    lim = np.array([L.material.phi for L in st.layers])
    lim = np.pi / 4 - 0.5 * np.arctan(np.tan(lim) / f)

    def passive(x):
        xy = curve(x)
        xm, zm = 0.5 * (xy[:-1] + xy[1:]).T
        k = st._band_indices(zm, st.bands_at(xm))
        return (np.arctan2(-np.diff(xy[:, 1]), np.diff(xy[:, 0])) + lim[k]).min()

    def chord_depth(x):
        return ((curve(x) - head) @ n).max()

    constraints = [
        {"type": "ineq", "fun": monotonic},
        {"type": "ineq", "fun": below_surface},
        {"type": "ineq", "fun": passive},
    ]

    if c is not None:
        c = _gate_table(c)
    if c is None:
        max_depth = L * cfg.search.depth.max_ratio
        min_depth = L * cfg.search.depth.min_ratio

        def depth(x):
            curve(x)
            dn = (cache["xy"] - head) @ n
            return np.array([dn.max() - min_depth, max_depth - dn.max()])

        constraints.append({"type": "ineq", "fun": depth})
        r0 = 0.5 * (min_depth + max_depth)
    else:

        def observed(x):
            xy = curve(x)
            out = []
            for xl, xh, lo, hi in c:
                inside = (xy[:, 0] >= xl) & (xy[:, 0] <= xh)
                xs = np.clip(np.r_[xl, xh, xy[inside, 0]], xy[0, 0], xy[-1, 0])
                z = np.interp(xs, xy[:, 0], xy[:, 1])
                out.append(np.max(np.minimum(z - lo, hi - z)))
            return np.array(out)

        constraints.append({"type": "ineq", "fun": observed})
        r0 = 0.5 * float(np.median(c[:, 3] - c[:, 2]))

    if level is not None:
        z_l, tol_l = level

        def at_level(x):
            e = chord_depth(x) - z_l
            return np.array([tol_l - e, tol_l + e])

        constraints.append({"type": "ineq", "fun": at_level})
        r0 = min(r0, 0.05 * L)

    bounds = None
    if d is not None:
        bounds = list(zip(x0 - d, x0 + d))
        r0 = d

    feas = 1e-3
    objective = (lambda x: -extreme * chord_depth(x)) if extreme else eta_of
    res = minimize(
        objective,
        x0,
        method="COBYQA",
        bounds=bounds,
        constraints=constraints,
        options={
            "initial_tr_radius": r0,
            "final_tr_radius": 1e-2,
            "feasibility_tol": feas,
        },
    )
    p = np.vstack([head, res.x.reshape(-1, 2), tail])
    maxcv = getattr(res, "maxcv", np.inf)
    if not res.success or not np.isfinite(maxcv) or maxcv > feas:
        return p, np.inf, None
    for con in constraints:
        r = np.atleast_1d(np.asarray(con["fun"](res.x), dtype=float))
        if np.any(~np.isfinite(r)) or np.any(r < -feas):
            return p, np.inf, None
    if extreme:
        return p, chord_depth(res.x), None
    eta_of(res.x)
    if not cache["ok"]:
        return p, np.inf, None
    if c is not None:
        i = cache["crack"] or 0
        slack = float(np.max(np.diff(cache["xy"][:, 0])))
        if not _active_gates(p, ts[i], c, slack):
            return p, np.inf, None
    x_crack = cache["xy"][cache["crack"], 0] if cache["crack"] is not None else None
    return p, cache["eta"], x_crack


def refine(points, slope, delta, c=None):
    L = np.linalg.norm(points[-1] - points[0])
    return optimize(points, slope, anchors(points[0], points[-1]), d=delta * L, c=c)


def solve(args):
    ts, init, slope, c = args
    p_opt, eta_opt, x_crack = None, np.inf, None
    for p0 in init:
        p, eta, x = optimize(p0, slope, ts, c=c)
        if eta_opt > eta:
            eta_opt = eta
            p_opt = p
            x_crack = x

    if eta_opt >= 1:
        return None
    return p_opt, eta_opt, x_crack


def levels(init, slope, ts, c=None):
    """depths to search for one anchor pair, with a start surface for each"""
    m = cfg.search.depth.levels
    L = np.linalg.norm(init[0][-1] - init[0][0])
    ends = []
    for sign in (-1, 1):
        for p0 in reversed(init):
            p, z, _ = optimize(p0, slope, ts, c=c, extreme=sign)
            if np.isfinite(z):
                ends.append((p, z))
                break
        else:
            return []
    (p_lo, lo), (p_hi, hi) = ends
    top = min(hi, L * cfg.search.depth.max_ratio)
    if not top > lo:
        return []
    out = []
    for f in (np.arange(m) + 0.5) / m:
        z = lo + f * (top - lo)
        w = (z - lo) / (hi - lo)
        out.append((z, (1 - w) * p_lo + w * p_hi))
    return out


def rescale(p, depth):
    """stretch a surface normal to its chord to a given largest depth"""
    t = (p[-1] - p[0]) / np.linalg.norm(p[-1] - p[0])
    n = np.array([t[1], -t[0]])
    dn = ((bezier.curve(np.linspace(0, 1, 200), p) - p[0]) @ n).max()
    if not dn > 1e-6:  # lies on or above its chord
        return None
    return p + np.outer(((p - p[0]) @ n) * (depth / dn - 1), n)


def solve_levels(args, best=None):
    """least stable surface at each depth level: [(depth, points, eta, crack)]

    best: least stable surface of the pair without a level, used as a second start"""
    ts, init, slope, c = args
    tol = cfg.search.depth.level_tol
    out = []
    for z, p0 in levels(init, slope, ts, c):
        p1 = None if best is None else rescale(best, z)
        starts = [p0] if p1 is None else [p0, p1]
        q = min(
            (optimize(p, slope, ts, c=c, level=(z, tol)) for p in starts),
            key=lambda r: r[1],
        )
        out.append((z, *q))
    return out


def solve_all(args):
    r = solve(args)
    out = [] if r is None else [r]
    if cfg.search.depth.levels:
        lev = solve_levels(args, None if r is None else r[0])
        out += [q[1:] for q in lev if q[2] < 1]
    return out


def run(slope, head=None, toe=None, c=None):
    tasks = [(ts, init, slope, c) for ts, init in candidates(slope, head, toe, c)]
    if not tasks:
        log.fatal("no candidate surfaces available")
    with Pool(initializer=_init, initargs=(cfg,)) as pool:
        out = [r for rs in pool.map(solve_all, tasks) for r in rs]
    if not out:
        log.fatal(f"no surfaces found for FOS = {cfg.search.FOS}")
    out.sort(key=lambda x: x[1])
    return out
