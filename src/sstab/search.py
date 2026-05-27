import numpy as np
from scipy.optimize import minimize
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from . import bezier, grid, lem, model, hydro

cfg = None


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.analysis.search.slices.width))
    N = max(N, cfg.analysis.search.slices.n_min)
    N = min(N, cfg.analysis.search.slices.n_max)
    return np.linspace(0, 1, N)


def candidates(slope):
    n = cfg.analysis.control_points
    x1 = slope.start
    while x1 < slope.end:
        x2 = x1 + cfg.analysis.search.length.min
        while x2 < slope.end:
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
    res = minimize(cost, x0, method="COBYLA", constraints=constraints)
    if not res.success:
        return None, np.inf
    p_opt = assemble(res.x)
    return p_opt, lem.razdolsky(slope.cut(bezier.curve(ts, p_opt), pp), f)[2]


def run(args):
    global cfg
    cfg = args.cfg
    try:
        r = args.pore_pressure.raster
        pp = hydro.sampler(r)
    except Exception:
        pp = None

    slope = model.load(cfg.slope)
    r = cfg.grid.resolution
    x0, z0, nx, nz, xs, zs = grid.pgrid(slope, r, bottom=1)
    xx, yy = np.meshgrid(xs, zs)
    pts = [Point(x, z) for z in zs for x in xs]

    c = np.zeros((int(nz), int(nx)), dtype=np.uint16)
    t = np.linspace(0, 1, 200)
    for ts, arc0, line0 in candidates(slope):
        opt_arc = optimize(arc0, slope, ts, pp)
        opt_line = optimize(line0, slope, ts, pp)
        p, mu = min((opt_arc, opt_line), key=lambda r: r[1])
        if mu < 1:
            line = LineString(bezier.curve(t, p))
            tube = line.buffer(r / 2, cap_style="flat", join_style="mitre")
            tube_prep = prep(tube)
            mask = np.fromiter(
                (tube_prep.intersects(p) for p in pts), dtype=bool, count=len(pts)
            )
            c += mask.reshape(nz, nx).astype(np.uint16)
    grid.save("critical.asc", nx, nz, r)
    return 0
