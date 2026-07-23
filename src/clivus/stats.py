import numpy as np

from . import data, log, model, slip
from .config import cfg


def _pts(r):
    return np.asarray(r["points"], float).reshape(-1, 2)


def _dcp(a, b):
    return float(np.linalg.norm(a - b, axis=1).mean())


def _ms(x):
    x = np.asarray(x, float)
    return float(x.mean()), float(x.std())


def _miqr(x):
    x = np.asarray(x, float)
    q1, med, q3 = np.percentile(x, (25.0, 50.0, 75.0))
    return float(med), float(q3 - q1)


def _pm(x, fmt):
    m, s = _ms(x)
    return f"{m:{fmt}}±{s:{fmt}}"


def _mediqr(x, fmt):
    m, iqr = _miqr(x)
    return f"{m:{fmt}}[{iqr:{fmt}}]"


def _areas(slope, results):
    t = np.linspace(0.0, 1.0, 200)
    return np.array(
        [
            slip.area(slope.surface, slip.surface(t, r["points"], r.get("crack")))
            for r in results
        ]
    )


def _best(ref, results, idx):
    ds = [_dcp(ref, _pts(results[i])) for i in idx]
    j = int(np.argmin(ds))
    return int(idx[j]), float(ds[j])


def _find_member(results, med):
    mp = _pts(med)
    for i, r in enumerate(results):
        if r.get("tag") == "medoid":
            continue
        if _pts(r).shape == mp.shape and np.allclose(_pts(r), mp, atol=1e-9):
            return i
    return None


def run(args):
    if not data.RES_YAML.exists():
        log.fatal(f"{data.RES_YAML} not found")
    results = data.load(data.RES_YAML)
    n = len(results)
    if not n:
        log.fatal(f"{data.RES_YAML} is empty")

    slope = model.load(cfg.slope)
    areas = _areas(slope, results)
    etas = np.asarray([r["eta"] for r in results], float)
    cl = np.asarray([r.get("cluster", 0) for r in results], int)
    heads = np.asarray([_pts(r)[0, 0] for r in results], float)
    toes = np.asarray([_pts(r)[-1, 0] for r in results], float)
    ks = np.unique(cl)
    n_crack = sum(r.get("crack") is not None for r in results)

    try:
        icrit = next(i for i, r in enumerate(results) if r.get("tag") == "critical")
    except StopIteration:
        icrit = int(np.argmin(etas))
    meds = [i for i, r in enumerate(results) if r.get("tag") == "medoid"]
    meds.sort(key=lambda i: -int(results[i].get("size", (cl == cl[i]).sum())))

    log.alert(
        f"F={cfg.search.FOS:g}  n={cfg.search.control_points}  "
        f"crack={cfg.search.crack}  N={n}  "
        f"cracks={n_crack} ({100.0 * n_crack / n:.1f}%)  "
        f"clusters={len(ks)}"
    )
    log.alert("eta/A: mean±std and median[IQR]  |  d_cp: mean control-point misfit")

    rows = []
    for k in ks:
        m = cl == k
        rows.append(
            (
                k,
                int(m.sum()),
                _pm(etas[m], ".3f"),
                _mediqr(etas[m], ".3f"),
                _pm(areas[m], ".1f"),
                _mediqr(areas[m], ".1f"),
                _pm(heads[m], ".1f"),
                _pm(toes[m], ".1f"),
            )
        )
    rows.append(
        (
            "all",
            n,
            _pm(etas, ".3f"),
            _mediqr(etas, ".3f"),
            _pm(areas, ".1f"),
            _mediqr(areas, ".1f"),
            _pm(heads, ".1f"),
            _pm(toes, ".1f"),
        )
    )
    log.info("")
    log.table(
        rows, header=("cl", "n", "eta", "eta~", "A [m2]", "A~", "x0 [m]", "xN [m]")
    )

    def _rep(label, i, size, eta_med):
        r = results[i]
        p = _pts(r)
        ck = r.get("crack")
        if r.get("tag") == "medoid":
            j = _find_member(results, r)
            eta_mem = etas[j] if j is not None else float("nan")
        else:
            eta_mem = float(r["eta"])
            eta_med = float("nan")
        return (
            label,
            cl[i],
            size,
            f"{eta_med:.3f}" if np.isfinite(eta_med) else "—",
            f"{eta_mem:.3f}" if np.isfinite(eta_mem) else "—",
            f"{areas[i]:.1f}",
            f"{p[0, 0]:.1f}",
            f"{p[-1, 0]:.1f}",
            f"{ck:.1f}" if ck is not None else "—",
        )

    reps = [_rep("CSS", icrit, 1, float("nan"))]
    for j, i in enumerate(meds):
        size = int(results[i].get("size", (cl == cl[i]).sum()))
        reps.append(_rep(f"M{j + 1}", i, size, float(results[i]["eta"])))
    log.info("")
    log.table(
        reps, header=("rep", "cl", "n", "eta_med", "eta", "A", "x0", "xN", "crack")
    )

    if meds:
        log.info("")
        if len(meds) >= 2:
            log.info(
                f"  M1–M2  d_cp={_dcp(_pts(results[meds[0]]), _pts(results[meds[1]])):.3f} m"
            )
        for j, i in enumerate(meds):
            log.info(
                f"  M{j + 1}–CSS d_cp={_dcp(_pts(results[i]), _pts(results[icrit])):.3f} m"
            )

    refs = getattr(args, "REFERENCE", None) or []
    for ref in refs:
        tag = ref.get("tag", "reference")
        if "points" not in ref:
            log.alert(f"match {tag}: no points, skipped")
            continue
        refp = np.asarray(ref["points"], float).reshape(-1, 2)
        t = np.linspace(0.0, 1.0, 200)
        Aref = slip.area(slope.surface, slip.surface(t, refp, ref.get("crack")))
        matches = [
            ("CSS", f"{_dcp(refp, _pts(results[icrit])):.3f}", f"#{icrit + 1}"),
        ]
        for j, i in enumerate(meds):
            matches.append(
                (f"M{j + 1}", f"{_dcp(refp, _pts(results[i])):.3f}", f"#{i + 1}")
            )
        i, d = _best(refp, results, range(n))
        matches.append(("ensemble", f"{d:.3f}", f"#{i + 1}"))
        for k in ks:
            i, d = _best(refp, results, np.flatnonzero(cl == k))
            matches.append((f"cl {k}", f"{d:.3f}", f"#{i + 1}"))
        log.info("")
        log.info(f"match {tag}  A={Aref:.1f} m2  (d_cp in m)")
        log.table(matches, header=("set", "d_cp", "idx"))

    return 0
