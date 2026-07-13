import numpy as np
import signal
from multiprocessing import Pool
from scipy.optimize import minimize

from . import bezier, lem
from .config import cfg
from .model import Slope


def _bez(a: np.ndarray, b: np.ndarray, n: int, s: float) -> np.ndarray:
    if s == 0.0:
        return bezier.line(a, b, n)
    return bezier.arc(a, b, n, s)


def _init():
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def anchors(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.search.slices.target_width))
    N = max(N, cfg.search.slices.n_min)
    N = min(N, cfg.search.slices.n_max)
    return np.linspace(0, 1, N + 1)


def candidates(slope):
    n = cfg.search.control_points
    m = cfg.search.depth.max_ratio
    sags = (0.0, 0.5 * m, m)
    surf = slope.surface
    x_end = surf.x[-1]
    min_drop = cfg.search.depth.min_drop

    x1 = surf.x[0]
    while x1 < x_end:
        x2 = x1 + cfg.search.length.min
        while x2 < x_end:
            a = np.stack([x1, surf(x1)])
            b = np.stack([x2, surf(x2)])
            if a[1] - b[1] > min_drop:
                yield anchors(a, b), tuple(_bez(a, b, n, s) for s in sags)
            x2 += cfg.search.length.step
        x1 += cfg.search.length.step


def optimize(
    p0: np.ndarray,
    slope: Slope,
    ts: np.ndarray,
) -> tuple[np.ndarray, float, int | None]:
    head, tail = p0[0], p0[-1]
    x0 = p0[1:-1].ravel()
    B = bezier.bernstein(ts, p0.shape[0])
    L = np.linalg.norm(head - tail)
    f = cfg.search.FOS
    max_depth = L * cfg.search.depth.max_ratio
    min_depth = L * cfg.search.depth.min_ratio
    n_min = cfg.search.slices.n_min

    t = (tail - head) / L
    n = np.array([t[1], -t[0]])

    cache: dict = {"key": None, "xy": None, "eta": None, "crack": None}

    def curve(x: np.ndarray) -> np.ndarray:
        k = x.tobytes()
        if cache["key"] != k:
            p = np.vstack([head, x.reshape(-1, 2), tail])
            cache["xy"] = B @ p
            cache["key"] = k
            cache["eta"] = None
            cache["d"] = slope.surface(cache["xy"][:, 0]) - cache["xy"][:, 1]
        return cache["xy"]

    def eta_of(x: np.ndarray) -> float:
        curve(x)
        if cache["eta"] is None:
            sl = slope.cut(cache["xy"], crack=cfg.search.crack)
            cache["eta"], cache["crack"] = lem.razdolsky(sl, f, n_min)
        return cache["eta"]

    def monotonic(x: np.ndarray) -> float:
        return np.diff(curve(x)[:, 0]).min()

    def below_surface(x: np.ndarray) -> float:
        curve(x)
        return cache["d"].min()

    def depth(x: np.ndarray) -> np.ndarray:
        curve(x)
        p = cache["xy"]
        dn = (p - head) @ n
        return np.array(
            [
                dn.max() - min_depth,
                max_depth - dn.max(),
            ]
        )

    constraints = [
        {"type": "ineq", "fun": monotonic},
        {"type": "ineq", "fun": below_surface},
        {"type": "ineq", "fun": depth},
    ]

    res = minimize(
        eta_of,
        x0,
        method="COBYQA",
        constraints=constraints,
        options={
            "initial_tr_radius": 0.5 * (min_depth + max_depth),
            "final_tr_radius": 1e-2,
            "feasibility_tol": 1e-3,
        },
    )
    eta_of(res.x)
    return np.vstack([head, res.x.reshape(-1, 2), tail]), cache["eta"], cache["crack"]


def refine(points: np.ndarray, slope: Slope) -> tuple[np.ndarray, float, float | None]:
    ts = anchors(points[0], points[-1])
    head, tail = points[0], points[-1]
    x0 = points[1:-1].ravel()
    B = bezier.bernstein(ts, points.shape[0])
    f = cfg.search.FOS
    n_min = cfg.search.slices.n_min

    def dev(x):
        p = np.vstack([head, x.reshape(-1, 2), tail])
        sl = slope.cut(B @ p, crack=cfg.search.crack)
        eta, _ = lem.razdolsky(sl, f, n_min)
        pen = 0.0 if np.isfinite(eta) else 1e3
        return np.sum((x - x0) ** 2) + pen

    res = minimize(dev, x0, method="Nelder-Mead")
    p = np.vstack([head, res.x.reshape(-1, 2), tail])
    sl = slope.cut(B @ p, crack=cfg.search.crack)
    eta, i = lem.razdolsky(sl, f, n_min)
    x = bezier.curve(ts, p)[:, 0][i] if i is not None else None
    return p, eta, x


def solve(args: tuple) -> tuple[np.ndarray, float, int | None] | None:
    ts, init, slope = args
    p_opt, eta_opt, i_crack = None, np.inf, None
    for p0 in init:
        p, eta, i = optimize(p0, slope, ts)
        if eta_opt > eta:
            eta_opt = eta
            p_opt = p
            i_crack = i

    if eta_opt >= 1:
        return None

    x = None
    if i_crack is not None:
        xs = bezier.curve(ts, p_opt)[:, 0]
        x = xs[i_crack]
    return p_opt, eta_opt, x


def run(slope: Slope) -> list[tuple[np.ndarray, float, float | None]]:
    tasks = [(ts, init, slope) for ts, init in candidates(slope)]
    with Pool(initializer=_init) as pool:
        out = [r for r in pool.map(solve, tasks) if r is not None]
    out.sort(key=lambda x: x[1])
    return out
