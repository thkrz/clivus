import signal
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

from . import bezier, lem, log
from .config import cfg


def _bez(a, b, n, s):
    if s == 0.0:
        return bezier.line(a, b, n)
    return bezier.arc(a, b, n, s)


def _init(parent):
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    # spawn/forkserver do not inherit the parent's cfg.
    cfg.__dict__.clear()
    cfg.__dict__.update(parent.__dict__)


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

    h_lo, h_hi = head if head is not None else (slope.x0, slope.xN)
    t_lo, t_hi = toe if toe is not None else (slope.x0, slope.xN)
    ht = head is not None and toe is not None
    g_lo = gates[:, 0].min() if gates is not None else None
    g_hi = gates[:, 0].max() if gates is not None else None

    def sags(a, b):
        if gates is None:
            return (0.0, 0.5 * m, m)
        L = np.linalg.norm(b - a)
        s_need = 0.0
        for x, z0, z1 in gates:
            if a[0] <= x <= b[0]:
                u = (x - a[0]) / (b[0] - a[0])
                zc = (1.0 - u) * a[1] + u * b[1]
                s_need = max(s_need, (zc - 0.5 * (z0 + z1)) / L)
        s_need = float(np.clip(s_need, 0.0, m))
        if s_need <= 0.0:
            return (0.0, 0.5 * m, m)
        return (0.0, 0.5 * s_need, s_need)

    x1 = h_lo
    while x1 <= h_hi + 1e-12:
        x2 = t_lo if toe is not None else x1 + min_len
        if not ht:
            x2 = max(x2, x1 + min_len)
        while x2 <= t_hi + 1e-12:
            if x2 > x1 and (gates is None or (x1 <= g_lo and x2 >= g_hi)):
                a = np.array([x1, float(surf(x1))])
                b = np.array([x2, float(surf(x2))])
                if ht or a[1] - b[1] > min_drop:
                    yield anchors(a, b), tuple(_bez(a, b, n, s) for s in sags(a, b))
            if toe is not None and t_lo == t_hi:
                break
            x2 += step
        if head is not None and h_lo == h_hi:
            break
        x1 += step


def optimize(p0, slope, ts, d=None, c=None):
    head, tail = p0[0], p0[-1]
    x0 = p0[1:-1].ravel()
    B = bezier.bernstein(ts, p0.shape[0])
    L = np.linalg.norm(head - tail)
    f = cfg.search.FOS
    n_min = cfg.search.slices.n_min

    t = (tail - head) / L
    n = np.array([t[1], -t[0]])

    cache = {"key": None, "xy": None, "eta": None, "crack": None}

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
            cache["eta"], cache["crack"] = lem.razdolsky(sl, f, n_min)
        return cache["eta"]

    def monotonic(x):
        return np.diff(curve(x)[:, 0]).min()

    def below_surface(x):
        curve(x)
        return cache["d"].min()

    constraints = [
        {"type": "ineq", "fun": monotonic},
        {"type": "ineq", "fun": below_surface},
    ]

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
            z = np.interp(c[:, 0], xy[:, 0], xy[:, 1])
            return np.column_stack((z - c[:, 1], c[:, 2] - z)).ravel()

        constraints.append({"type": "ineq", "fun": observed})
        r0 = 0.5 * float(np.median(c[:, 2] - c[:, 1]))

    bounds = None
    if d is not None:
        bounds = list(zip(x0 - d, x0 + d))
        r0 = d

    feas = 1e-3
    res = minimize(
        eta_of,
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
    eta_of(res.x)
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


def run(slope, head=None, toe=None, c=None):
    tasks = [(ts, init, slope, c) for ts, init in candidates(slope, head, toe, c)]
    if not tasks:
        log.fatal("no candidate surfaces available")
    with Pool(initializer=_init, initargs=(cfg,)) as pool:
        out = [r for r in pool.map(solve, tasks) if r is not None]
    if not out:
        log.fatal(f"no surfaces found for FOS = {cfg.search.FOS}")
    out.sort(key=lambda x: x[1])
    return out
