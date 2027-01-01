import signal
from multiprocessing import Pool

import numpy as np

from . import log
from .config import cfg
from .trial import Trial

ETA_DEEPEST = 0.99
RUNS = 16
POSITIONS = 16
POPULATION = 24
GENERATIONS = 50


def _init(parent):
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    # spawn/forkserver do not inherit the parent's cfg.
    cfg.__dict__.clear()
    cfg.__dict__.update(parent.__dict__)


def _least(r):
    return np.where(r[:, 0] > 0.0, 100.0 + r[:, 0], r[:, 1])


def _deepest(r):
    s = _least(r)
    return np.where(s <= ETA_DEEPEST, -r[:, 2], 1e3 + s)


def _checked(r):
    return np.where(r[:, 4] > 0.0, r[:, 1], 100.0 + _least(r))


def _score(found):
    return found[0]


def _move(q, a, b):
    z = (q[:, 0] - q[0, 0]) + 1j * (q[:, 1] - q[0, 1])
    w = z * complex(*(b - a)) / z[-1]
    return np.column_stack((a[0] + w.real, a[1] + w.imag))


def candidates(slope, head=None, toe=None, gates=None):
    surf = slope.surface
    min_drop = cfg.search.depth.min_drop
    step = cfg.search.length.step
    min_len = cfg.search.length.min

    h_lo, h_hi = head if head is not None else (slope.x0, slope.xN)
    t_lo, t_hi = toe if toe is not None else (slope.x0, slope.xN)
    ht = head is not None and toe is not None
    if gates is not None:
        gx = np.atleast_2d(gates)[:, :2].mean(axis=1)

    for x1 in np.arange(h_lo, h_hi + 1e-12, step):
        start = t_lo if ht else max(t_lo, x1 + min_len)
        for x2 in np.arange(start, t_hi + 1e-12, step):
            if x2 <= x1:
                continue
            if gates is not None and (x1 > gx.min() or x2 < gx.max()):
                continue
            a = np.array([x1, float(surf(x1))])
            b = np.array([x2, float(surf(x2))])
            if ht or a[1] - b[1] > min_drop:
                yield a, b


def evolve(trial, goal, rng, near=None):
    """differential evolution from random surfaces or around a given one"""
    lo, hi = trial.lo, trial.hi
    m, n = POPULATION, len(lo)
    if near is None:
        x = rng.uniform(lo, hi, (128, n)).reshape(128, -1, 2)
        x[:, :, 0].sort(axis=1)
        x = x.reshape(128, n)
    else:
        x = near[1:-1].ravel()
        noise = rng.normal(0.0, 0.03 * trial.L, (m, n)) * rng.random((m, 1))
        x = np.clip(np.vstack((x, x + noise)), lo, hi)
    s = goal(trial(x))
    i = np.argsort(s, kind="stable")[:m]
    x, s = x[i], s[i]
    for _ in range(GENERATIONS):
        i, j = rng.permutation(m), rng.permutation(m)
        w = rng.uniform(0.4, 0.9, (m, 1))
        y = x + w * (x[np.argmin(s)] - x + x[i] - x[j])
        y = np.where(rng.random((m, n)) < 0.9, y, x)
        y = np.where((y < lo) | (y > hi), 0.5 * (x + np.clip(y, lo, hi)), y)
        t = goal(trial(y))
        k = t <= s
        x[k], s[k] = y[k], t[k]
        if np.ptp(s) < 1e-4:
            break
    x = x[np.argmin(s)]
    _, eta, _, crack, ok = trial([x])[0]
    eta = float(eta) if ok else np.inf
    return s.min(), (trial.points(x), eta, None if np.isnan(crack) else crack)


def refine(points, slope, delta):
    trial = Trial(points[0], points[-1], slope)
    x, d = points[1:-1].ravel(), delta * trial.L
    trial.lo, trial.hi = x - d, x + d
    return evolve(trial, _checked, np.random.default_rng(0), points)[1]


def solve(args):
    """improve the surfaces of one anchor pair, one per position

    Each position starts from the given surfaces, then from the result at the next
    position on either side.
    """
    task, seed, goal, best, starts = args
    trial, rng = Trial(*task), np.random.default_rng(seed)
    best, n = list(best), len(best)
    at = np.linspace(trial.a[0], trial.b[0], n + 2)[1:-1]

    def step(k, near):
        trial.at = at[k]
        best[k] = min(best[k], evolve(trial, goal, rng, near), key=_score)

    for k in range(n):
        for near in starts[k]:
            step(k, near)
    step(0, best[0][1][0])
    for k in range(1, n):
        step(k, best[k - 1][1][0])
    for k in reversed(range(n - 1)):
        step(k, best[k + 1][1][0])
    return best


def spread(tasks, pool, goal, best, starts, gain):
    """solve every pair, then again from better neighbours until no pair gains"""
    ends = np.array([t[:2] for t in tasks])
    jobs = {i: starts[i] for i in range(len(tasks))}
    while jobs:
        args = [(tasks[i], i, goal, best[i], near) for i, near in jobs.items()]
        new = set()
        for i, out in zip(jobs, pool.map(solve, args, chunksize=1)):
            for k, (r, old) in enumerate(zip(out, best[i])):
                if r[0] < min(1.0, old[0] - gain):
                    new.add((i, k))
            best[i] = out
        log.info(f"{len({i for i, _ in new})} of {len(tasks)} pairs improved")
        jobs = {}
        for i, e in enumerate(ends):
            far = np.abs(ends[:, :, 0] - e[:, 0]).max(axis=1)
            near = np.flatnonzero(far < 1.001 * cfg.search.length.step)
            starts = [
                [
                    _move(best[j][k][1][0], *e)
                    for j in near
                    if (j, k) in new and best[j][k][0] < r[0]
                ]
                for k, r in enumerate(best[i])
            ]
            if any(starts):
                jobs[i] = starts
    return best


def sweep(tasks, pool):
    """per task the least stable surface, if admissible, and the deepest unstable ones"""
    n = len(tasks)
    best = [[(np.inf, None)]] * n
    best = spread(tasks, pool, _least, best, [[[None] * RUNS]] * n, 1e-3)
    out = [[r] if np.isfinite(r[1]) else [] for ((_, r),) in best]
    low = [i for i in range(n) if best[i][0][0] < 1.0]
    log.info(f"{len(low)} unstable pairs")
    if cfg.search.depth.deepest and low:
        least = [out[i][0] for i in low]
        best = [[(0.0, r)] * POSITIONS for r in least]
        starts = [[[r[0], None]] * POSITIONS for r in least]
        deep = spread([tasks[i] for i in low], pool, _deepest, best, starts, 0.05)
        for i, found in zip(low, deep):
            out[i] += [r for s, r in found if s < 0.0]
    return out


def run(slope, head=None, toe=None, c=None):
    tasks = [(a, b, slope, c) for a, b in candidates(slope, head, toe, c)]
    if not tasks:
        log.fatal("no candidate surfaces available")
    with Pool(initializer=_init, initargs=(cfg,)) as pool:
        out = [r for r in sweep(tasks, pool) if r and r[0][1] < 1.0]
    if not out:
        log.fatal(f"no surfaces found for FOS = {cfg.search.FOS}")
    out.sort(key=lambda r: r[0][1])
    return out
