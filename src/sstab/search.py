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
    x1 = slope.x0
    while x1 < slope.xn:
        x2 = x1 + cfg.analysis.search.length.min
        while x2 < slope.xn:
            a = np.stack([x1, slope.surface(x1)])
            b = np.stack([x2, slope.surface(x2)])
            if a[1] > b[1] + cfg.analysis.search.depth.min_drop:
                yield (
                    anchors(a, b),
                    bezier.arc(a, b, n),
                    bezier.line(a, b, n),
                )
            x2 += cfg.analysis.search.length.step
        x1 += cfg.analysis.search.length.step


def eval_candidate(args):
    ts, arc0, line0, slope, pp = args
    opt_arc = optimize(arc0, slope, ts, pp)
    opt_line = optimize(line0, slope, ts, pp)
    p, mu = min((opt_arc, opt_line), key=lambda r: r[1])
    if mu < 1:
        return (p, mu)
    return None


def optimize(p0, slope, ts, pp):
    head, tail = p0[:1, :], p0[-1:, :]
    x0 = p0[1:-1, :].ravel()
    L = np.linalg.norm(head - tail)
    max_depth = L * cfg.analysis.search.depth.max_ratio
    min_depth = L * cfg.analysis.search.depth.min_ratio
    f = cfg.analysis.FOS

    def assemble(x):
        return np.vstack([head, x.reshape(-1, 2), tail])

    def cost(x):
        return lem.razdolsky(slope.cut(bezier.curve(ts, assemble(x)), pp), f)[2]

    def monotonic(x):
        return np.diff(bezier.curve(ts, assemble(x))[0]).min()

    def below_surface(x):
        xy = bezier.curve(ts, assemble(x))
        return (slope.surface(xy[0]) - xy[1]).min() - min_depth

    def above_max_depth(x):
        xy = bezier.curve(ts, assemble(x))
        return max_depth - (slope.surface(xy[0]) - xy[1]).max()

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
        options={"rhobeg": 1.0, "tol": 1e-2, "maxiter": 100, "f_target": 0.0},
    )
    if not res.success:
        return None, np.inf
    p_opt = assemble(res.x)
    mu_opt = lem.razdolsky(slope.cut(bezier.curve(ts, p_opt), pp), f)[2]
    return p_opt, mu_opt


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
    results = [eval_candidate(t) for t in tasks[:50]]
    print(results)

    return 0
    with Pool() as pool:
        results = pool.map(eval_candidate, tasks)

    rows = []
    for r in results:
        if r is None:
            continue
        p, mu = r
        row = [mu] + p.flatten().tolist()
        rows.append(row)
    np.savetxt(rname, np.array(rows), fmt="%.3f", delimiter=",")
    return 0
