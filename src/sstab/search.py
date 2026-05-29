import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from . import bezier, lem, log, data, hydro, model

cfg = None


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
                )
            x2 += cfg.analysis.search.length.step
        x1 += cfg.analysis.search.length.step


def mkmap(results, x0, z0, nx, nz, xs, zs, dx):
    pts = [Point(x, z) for z in zs for x in xs]
    nx, nz = int(np.ceil(nx)), int(np.ceil(nz))
    c = np.zeros((nz, nx))
    t = np.linspace(0, 1, 200)
    N = 0
    for r in results:
        p, mu = r
        line = LineString(bezier.curve(t, p))
        tube = prep(line.buffer(dx / 2, cap_style="flat", join_style="mitre"))
        mask = np.fromiter(
            (tube.intersects(p) for p in pts), dtype=bool, count=len(pts)
        )
        c += mask.reshape(nz, nx) * (1 - mu)
        N += 1
    return c / N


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

    def monotonic(x):
        return np.diff(curve(x)[:, 0]).min()

    def below_surface(x):
        xy = curve(x)
        return (slope.surface(xy[:, 0]) - xy[:, 1]).min()

    def reaches_min_depth(x):
        xy = curve(x)
        return (slope.surface(xy[:, 0]) - xy[:, 1]).max() - min_depth

    def above_max_depth(x):
        xy = curve(x)
        return max_depth - (slope.surface(xy[:, 0]) - xy[:, 1]).max()

    def cost(x):
        return mu_of(x)

    constraints = [
        {"type": "ineq", "fun": monotonic},
        {"type": "ineq", "fun": below_surface},
        {"type": "ineq", "fun": reaches_min_depth},
        {"type": "ineq", "fun": above_max_depth},
    ]

    res = minimize(
        cost,
        x0,
        method="COBYQA",
        constraints=constraints,
        options={
            "initial_tr_radius": 0.2 * L,
            "final_tr_radius": 1e-3,
            "feasibility_tol": 1e-3,
        },
    )
    return np.vstack([head, res.x.reshape(-1, 2), tail]), mu_of(res.x)


def solve(args):
    ts, p0, slope, pp = args
    p, mu = optimize(p0, slope, ts, pp)
    if mu < 1:
        return p, mu
    return None


def run(args):
    if data.RES_PATH.exists() and not args.overwrite:
        log.fatal(f"{data.RES_PATH} exists")

    global cfg
    cfg = args.config

    log.alert("Loading slope model...", end="")
    slope = model.load(cfg.slope)
    log.alert("OK")

    dx = cfg.raster.resolution
    x0, z0, nx, nz, x, z = data.grid(slope, dx)
    if not data.PP_PATH.exists():
        log.alert("Creating hydrostatic pressure map...", end="")
        u = hydro.static(x, z, slope.surface, slope.phreatic_surface)
        data.write(data.PP_PATH, x0, z0, dx, u)
    else:
        log.alert("Loading hydrostatic pressure map...", end="")
    pp = hydro.Sampler(*data.read(data.PP_PATH))
    log.alert("OK")

    log.alert("Begin crititcal slip surface search...")
    tasks = [(ts, p0, slope, pp) for ts, p0 in candidates(slope)]
    with Pool() as pool:
        results = []
        for i, r in enumerate(pool.imap_unordered(solve, tasks), 1):
            if r is not None:
                results.append(r)
            log.alert(f"\rNo. of slip surfaces: {i}/{len(tasks)}", end="")
        log.alert("")
    N = len(results)
    log.alert(f"Found {N} critical slips.")
    if N == 0:
        log.alert("Done")
        return 0

    data.dump(results)

    log.alert("Creating critical stability map...", end="")
    c = mkmap(results, x0, z0, nx, nz, x, z, dx)
    data.write(data.CRIT_PATH, x0, z0, dx, c)
    log.alert("OK")
    log.alert("Done")
    return 0
