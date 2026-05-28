import numpy as np
from multiprocessing import Pool
from pathlib import Path
from scipy.optimize import minimize
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from . import bezier, lem, model, hydro, rast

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
    while x1 < slope.xN:
        x2 = x1 + cfg.analysis.search.length.min
        while x2 < slope.xN:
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
            cache["mu"] = lem.razdolsky(slope.cut(cache["xy"], pp), f)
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
            "maxiter": 1000,
            "f_target": 0.0,
        },
    )
    if not res.success:
        return None, np.inf
    p_opt = np.vstack([head, res.x.reshape(-1, 2), tail])
    return p_opt, mu_of(res.x)


def show(results, slope, r):
    x0, z0, nx, nz, xs, zs = rast.grid(slope, r, bottom=1)
    xx, yy = np.meshgrid(xs, zs)
    pts = [Point(x, z) for z in zs for x in xs]
    nx, nz = int(np.ceil(nx)), int(np.ceil(nz))
    c = np.zeros((nz, nx), dtype=np.uint16)
    t = np.linspace(0, 1, 200)
    for r in results:
        if r is None:
            continue
        p, mu = r
        weight = 1 - mu
        line = LineString(bezier.curve(t, p))
        tube = line.buffer(r / 2, cap_style="flat", join_style="mitre")
        tube_prep = prep(tube)
        mask = np.fromiter(
            (tube_prep.intersects(p) for p in pts), dtype=bool, count=len(pts)
        )
        c += mask.reshape(nz, nx).astype(np.uint16) * weight
    rast.save("critical.asc", x0, z0, r, c)


def solve(args):
    ts, arc0, line0, slope, pp = args
    opt_arc = optimize(arc0, slope, ts, pp)
    opt_line = optimize(line0, slope, ts, pp)
    print(f"{np.abs(opt_arc[1] - opt_line[1]):.3f}")
    p, mu = min((opt_arc, opt_line), key=lambda r: r[1])
    if mu < 1:
        return (p, mu)
    return None


def run(args):
    global cfg
    cfg = args.cfg

    # if rname.exists():
    #     print("results.csv exists")
    #     exit(1)

    try:
        pp = hydro.sampler(args.pore_pressure.raster)
    except Exception:
        pp = None

    slope = model.load(cfg.slope)

    data = np.loadtxt(rname, delimiter=",")
    results = []
    for row in data:
        mu = row[0]
        p_flat = row[1:]
        p = p_flat.reshape(-1, 2)  # reconstruct (n, 2) shape
        results.append((p, mu))
    show(results, slope, 0.5)
    exit(0)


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
    show(results, slope, 0.5)
    return 0
