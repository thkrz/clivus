import numpy as np
from multiprocessing import Pool
from pathlib import Path
from scipy.optimize import minimize

from . import bezier, lem, model, hydro

cfg = None
rname = Path("results.csv")


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.analysis.search.slices.width))
    N = max(N, cfg.analysis.search.slices.n_min)
    N = min(N, cfg.analysis.search.slices.n_max)
    return np.linspace(0, 1, N)


def candidates(slope):
    n = cfg.analysis.control_points
    sag = (
        cfg.analysis.search.depth.max_ratio + cfg.analysis.search.depth.min_ratio
    ) * 0.5
    x1 = slope.x0
    while x1 < slope.xn:
        x2 = x1 + cfg.analysis.search.length.min
        while x2 < slope.xn:
            a = np.stack([x1, slope.surface(x1)])
            b = np.stack([x2, slope.surface(x2)])
            if a[1] > b[1] + cfg.analysis.search.depth.min_drop:
                yield (
                    anchors(a, b),
                    bezier.arc(a, b, n, sag),
                    bezier.line(a, b, n),
                )
            x2 += cfg.analysis.search.length.step
        x1 += cfg.analysis.search.length.step


def optimize(p0, slope, ts, pp):
    head, tail = p0[0], p0[-1]
    x0 = p0[1:-1].ravel()
    L = np.linalg.norm(head - tail)
    max_depth = L * cfg.analysis.search.depth.max_ratio
    min_depth = L * cfg.analysis.search.depth.min_ratio
    f = cfg.analysis.FOS
    mu_min = cfg.analysis.mu_min

    cache = {"key": None, "xy": None, "mu": None}

    def curve(x):
        k = x.tobytes()
        if cache["key"] != k:
            p = np.vstack([head, x.reshape(-1, 2), tail])
            cache["xy"] = bezier.curve(ts, p)
            cache["key"] = k
            cache["mu"] = None
        return cache["xy"]

    def mu_of(x):
        curve(x)  # ensure xy cached under same key
        if cache["mu"] is None:
            cache["mu"] = lem.razdolsky(slope.cut(cache["xy"], pp), f)[2]
        return cache["mu"]

    def cost(x):
        return mu_of(x)

    def monotonic(x):
        return np.diff(curve(x)[:, 0]).min()

    def below_surface(x):
        xy = curve(x)
        return (slope.surface(xy[:, 0]) - xy[:, 1]).max() - min_depth

    def above_max_depth(x):
        xy = curve(x)
        return max_depth - (slope.surface(xy[:, 0]) - xy[:, 1]).max()

    constraints = [
        {"type": "ineq", "fun": monotonic},
        {"type": "ineq", "fun": below_surface},
        {"type": "ineq", "fun": above_max_depth},
    ]
    res = minimize(
        cost,
        x0,
        method="COBYLA",
        constraints=constraints,
        options={
            "rhobeg": 0.05 * L,
            "tol": 1e-4 * L,
            "catol": 1e-3,
            "maxiter": 2000,
            "f_target": mu_min,
        },
    )
    if not res.success:
        return None, np.inf
    p_opt = np.vstack([head, res.x.reshape(-1, 2), tail])
    return p_opt, mu_of(res.x)


def solve(args):
    ts, arc0, line0, slope, pp = args
    opt_arc = optimize(arc0, slope, ts, pp)
    opt_line = optimize(line0, slope, ts, pp)
    p, mu = min((opt_arc, opt_line), key=lambda r: r[1])
    if mu < 1:
        return (p, mu)
    return None


def run(args):
    global cfg
    cfg = args.cfg

    if rname.exists():
        print("results.csv exists")
        exit(1)

    try:
        r = args.pore_pressure.raster
        pp = hydro.sampler(r)
    except Exception:
        pp = None

    slope = model.load(cfg.slope)

    tasks = [(ts, arc0, line0, slope, pp) for ts, arc0, line0 in candidates(slope)]
    with Pool() as pool:
        results = pool.map(solve, tasks)

    rows = []
    for r in results:
        if r is None:
            continue
        p, mu = r
        row = [mu] + p.flatten().tolist()
        rows.append(row)
    np.savetxt(rname, np.array(rows), fmt="%.3f", delimiter=",")
    return 0
