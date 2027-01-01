import signal
from multiprocessing import Pool

import numpy as np

from . import log
from .config import cfg
from .trial import Trial

ETA_DEEPEST = 0.99
ETA_GAIN = 1e-3
SAG_GAIN = 1e-2
RESTARTS = 4
POPULATION = 48
GENERATIONS = 100


def _init(parent):
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    # spawn/forkserver do not inherit the parent's cfg.
    cfg.__dict__.clear()
    cfg.__dict__.update(parent.__dict__)


def _least(r):
    return np.where(r[:, 0] > 0.0, 100.0 + r[:, 0], r[:, 1])


def _deepest(r):
    return np.where(r[:, 1] <= ETA_DEEPEST, -r[:, 2], 10.0 + _least(r))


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


def evolve(trial, goal, rng, near=None, lo=None, hi=None):
    """differential evolution, from random surfaces or around those given in near"""
    lo = trial.lo if lo is None else lo
    hi = trial.hi if hi is None else hi
    m, n = POPULATION, len(lo)
    if near is None:
        x = rng.uniform(lo, hi, (1024, n)).reshape(1024, -1, 2)
        x[:, :, 0].sort(axis=1)
        x = x.reshape(1024, n)
    else:
        x = np.array([p[1:-1].ravel() for p in near])
        noise = rng.normal(0.0, 0.03 * trial.L, (m, n)) * rng.random((m, 1))
        x = np.vstack((x, x[rng.integers(len(x), size=m)] + noise))
        x = np.clip(x, lo, hi)
    s = goal(trial(x))
    i = np.argsort(s, kind="stable")[:m]
    x, s = x[i], s[i]
    for _ in range(GENERATIONS):
        best = np.argsort(s, kind="stable")[rng.integers(m // 8, size=m)]
        i, j = rng.permutation(m), rng.permutation(m)
        w = rng.uniform(0.4, 0.9, (m, 1))
        y = x + w * (x[best] - x + x[i] - x[j])
        y = np.where(rng.random((m, n)) < 0.9, y, x)
        y = np.where((y < lo) | (y > hi), 0.5 * (x + np.clip(y, lo, hi)), y)
        t = goal(trial(y))
        k = t <= s
        x[k], s[k] = y[k], t[k]
        if np.ptp(s) < 1e-4:
            break
    x = x[np.argmin(s)]
    _, eta, _, crack, _ = trial([x])[0]
    return s.min(), (trial.points(x), float(eta), None if np.isnan(crack) else crack)


def refine(points, slope, delta):
    trial = Trial(points[0], points[-1], slope)
    x, d = points[1:-1].ravel(), delta * trial.L
    rng = np.random.default_rng(0)
    s, r = evolve(trial, _checked, rng, [points], x - d, x + d)
    return r if s < 100.0 else (points, np.inf, None)


def deepen(trial, rng, found, near=None):
    """least stable surface below the deepest one so far, then the deepest from there"""
    for _ in range(RESTARTS):
        low = SAG_GAIN - found[0]

        def below(r):
            return np.where(r[:, 2] < low, 200.0 + low - r[:, 2], _least(r))

        s, r = evolve(trial, below, rng, near)
        if s < ETA_DEEPEST:
            found = min(found, evolve(trial, _deepest, rng, [r[0]]), key=_score)
    return found


def solve(args):
    """least stable and deepest unstable surface of one anchor pair"""
    (*pair, slope, c), seed = args
    trial, rng = Trial(*pair, slope, c), np.random.default_rng(seed)
    least = min((evolve(trial, _least, rng) for _ in range(RESTARTS)), key=_score)
    if least[0] >= 1.0:
        return []
    if not cfg.search.depth.deepest:
        return [least]
    deep = [evolve(trial, _deepest, rng) for _ in range(RESTARTS)]
    deep.append(evolve(trial, _deepest, rng, [least[1][0]]))
    deep = deepen(trial, rng, min(deep, key=_score))
    return [least, deep] if deep[0] < 0.0 else [least]


def resolve(args):
    """restart one anchor pair from the surfaces of its neighbours"""
    (*pair, slope, c), seed, own, least, deep = args
    trial, rng = Trial(*pair, slope, c), np.random.default_rng(seed)
    out = list(own)
    if least:
        r = evolve(trial, _least, rng, least)
        if r[0] < (own[0][0] - ETA_GAIN if own else 1.0):
            out[:1] = [r]
            deep = deep + [r[1][0]]
    if out and deep and cfg.search.depth.deepest:
        r = min([*out[1:], evolve(trial, _deepest, rng, deep)], key=_score)
        r = deepen(trial, rng, r, deep)
        if r[0] < (out[1][0] - SAG_GAIN if len(out) > 1 else 0.0):
            out[1:] = [r]
    return out


def sweep(tasks, pool):
    """per task nothing, the least stable, or the least stable and the deepest surface"""
    Trial(*tasks[0])([np.zeros(2 * cfg.search.control_points - 4)])
    res = pool.map(solve, list(zip(tasks, range(len(tasks)))), chunksize=1)
    ends = np.array([t[:2] for t in tasks])
    span = np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1)
    far = np.abs(ends[:, None, :, 0] - ends[None, :, :, 0]).max(axis=2)
    near = [
        [j for j in np.flatnonzero(d < cfg.search.length.step + 1e-9) if j != i]
        for i, d in enumerate(far)
    ]

    def score(r, k):
        return r[k][0] if len(r) > k else 0.0 if k else 1.0

    new = [{i for i, r in enumerate(res) if len(r) > k} for k in (0, 1)]
    while new[0] or new[1]:
        log.info(
            f"{sum(map(bool, res))} unstable pairs, "
            f"{len(new[0])} less stable, {len(new[1])} deeper"
        )
        ratio = np.array([score(r, 1) for r in res]) / span
        jobs = {}
        for i in range(len(tasks)):
            least = [j for j in near[i] if j in new[0]]
            deep = [j for j in near[i] if j in new[1] and ratio[j] < ratio[i]]
            if least or deep:
                least = [_move(res[j][0][1][0], *ends[i]) for j in least]
                deep = [_move(res[j][1][1][0], *ends[i]) for j in deep]
                jobs[i] = tasks[i], i, res[i], least, deep
        out = pool.map(resolve, jobs.values(), chunksize=1)
        new = [set(), set()]
        for i, r in zip(jobs, out):
            for k in (0, 1):
                if score(r, k) != score(res[i], k):
                    new[k].add(i)
            res[i] = r
    return [[r for _, r in pair] for pair in res]


def run(slope, head=None, toe=None, c=None):
    tasks = [(a, b, slope, c) for a, b in candidates(slope, head, toe, c)]
    if not tasks:
        log.fatal("no candidate surfaces available")
    with Pool(initializer=_init, initargs=(cfg,)) as pool:
        out = [r for r in sweep(tasks, pool) if r]
    if not out:
        log.fatal(f"no surfaces found for FOS = {cfg.search.FOS}")
    out.sort(key=lambda r: r[0][1])
    return out
