import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize

from . import bezier, lem
from .config import cfg


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.analysis.search.slices.width))
    N = max(N, cfg.analysis.search.slices.n_min)
    N = min(N, cfg.analysis.search.slices.n_max)
    return np.linspace(0, 1, N)


def candidates(slope):
    n = cfg.analysis.control_points
    sag = (
        cfg.analysis.search.depth.max_ratio,
        cfg.analysis.search.depth.min_ratio,
        (cfg.analysis.search.depth.max_ratio + cfg.analysis.search.depth.min_ratio)
        * 0.5,
    )
    x1 = slope.x0
    while x1 < slope.xN:
        x2 = x1 + cfg.analysis.search.length.min
        while x2 < slope.xN:
            a = np.stack([x1, slope.surface(x1)])
            b = np.stack([x2, slope.surface(x2)])
            if a[1] > b[1] + cfg.analysis.search.depth.min_drop:
                yield (
                    anchors(a, b),
                    tuple(
                        [bezier.line(a, b, n)] + [bezier.arc(a, b, n, s) for s in sag]
                    ),
                )
            x2 += cfg.analysis.search.length.step
        x1 += cfg.analysis.search.length.step


def optimize(p0, slope, ts, pp):
    head, tail = p0[0], p0[-1]
    x0 = p0[1:-1].ravel()
    B = bezier.bernstein(ts, p0.shape[0])
    L = np.linalg.norm(head - tail)
    f = cfg.analysis.FOS
    max_depth = L * cfg.analysis.search.depth.max_ratio
    min_depth = L * cfg.analysis.search.depth.min_ratio
    n_min = cfg.analysis.search.slices.n_min

    cache = {"key": None, "xy": None, "mu": None}

    def curve(x):
        k = x.tobytes()
        if cache["key"] != k:
            p = np.vstack([head, x.reshape(-1, 2), tail])
            cache["xy"] = B @ p
            cache["key"] = k
            cache["mu"] = None
            cache["d"] = slope.surface(cache["xy"][:, 0]) - cache["xy"][:, 1]
        return cache["xy"]

    def mu_of(x):
        curve(x)  # ensure xy cached under same key
        if cache["mu"] is None:
            cache["mu"] = lem.razdolsky(slope.cut(cache["xy"], pp), f, n_min)
        return cache["mu"]

    def monotonic(x):
        return np.diff(curve(x)[:, 0]).min()

    def depth(x):
        curve(x)
        d = cache["d"]
        return np.array(
            [
                d.min(),  # >=0: stays below surface
                d.max() - min_depth,  # >=0: reaches min depth
                max_depth - d.max(),
            ]
        )  # >=0: under max depth

    def cost(x):
        return mu_of(x)

    constraints = [
        {"type": "ineq", "fun": monotonic},
        {"type": "ineq", "fun": depth},
    ]

    res = minimize(
        cost,
        x0,
        method="COBYQA",
        constraints=constraints,
        options={
            "initial_tr_radius": 0.2 * L,
            "final_tr_radius": 1e-2,
            "feasibility_tol": 1e-3,
        },
    )
    return np.vstack([head, res.x.reshape(-1, 2), tail]), mu_of(res.x)


def solve(args):
    ts, init, slope, pp = args
    p_opt, mu_opt = None, np.inf
    for p0 in init:
        p, mu = optimize(p0, slope, ts, pp)
        if mu_opt > mu:
            mu_opt = mu
            p_opt = p
    return (p_opt, mu_opt) if mu_opt < 1 else None


def run(slope, pp):
    tasks = [(ts, init, slope, pp) for ts, init in candidates(slope)]
    with Pool() as pool:
        out = [r for r in pool.map(solve, tasks) if r is not None]
    out.sort(key=lambda x: x[1])
    return out
