import numpy as np

from . import data, log, model, slip
from .config import cfg


def _areas(slope, results):
    t = np.linspace(0.0, 1.0, 200)
    return np.array(
        [
            slip.area(slope.surface, slip.surface(t, r["points"], r.get("crack")))
            for r in results
        ]
    )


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


def _best(ref, results, idx):
    ds = [_dcp(ref, _pts(results[i])) for i in idx]
    j = int(np.argmin(ds))
    return int(idx[j]), float(ds[j])


def _find_member(results, med):
    """Ensemble row with the same control polygon as a medoid record."""
    mp = _pts(med)
    for i, r in enumerate(results):
        if r.get("tag") == "medoid":
            continue
        if _pts(r).shape == mp.shape and np.allclose(_pts(r), mp, atol=1e-9):
            return i
    return None


def _row(cols, widths):
    return "  ".join(f"{c:>{w}}" for c, w in zip(cols, widths))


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

    # representatives: first critical / medoids (medoids by descending size)
    try:
        icrit = next(i for i, r in enumerate(results) if r.get("tag") == "critical")
    except StopIteration:
        icrit = int(np.argmin(etas))
    meds = [i for i, r in enumerate(results) if r.get("tag") == "medoid"]
    meds.sort(key=lambda i: -int(results[i].get("size", (cl == cl[i]).sum())))

    # --- header ---------------------------------------------------------
    log.info(
        f"F={cfg.search.FOS:g}  n={cfg.search.control_points}  "
        f"crack={cfg.search.crack}  N={n}  "
        f"cracks={n_crack} ({100.0 * n_crack / n:.1f}%)  "
        f"clusters={len(ks)}"
    )
    log.info("eta/A: mean±std and median[IQR]  |  d_cp: mean control-point misfit")

    # --- clusters -------------------------------------------------------
    # cl  n   eta mean±std   eta med[IQR]   A mean±std   A med[IQR]   x0   xN
    W = (4, 5, 13, 13, 14, 14, 12, 12)
    log.info("")
    log.info(
        _row(
            ("cl", "n", "eta", "eta~", "A [m2]", "A~", "x0 [m]", "xN [m]"),
            W,
        )
    )
    for k in ks:
        m = cl == k
        log.info(
            _row(
                (
                    f"{k:d}",
                    f"{int(m.sum()):d}",
                    _pm(etas[m], ".3f"),
                    _mediqr(etas[m], ".3f"),
                    _pm(areas[m], ".1f"),
                    _mediqr(areas[m], ".1f"),
                    _pm(heads[m], ".1f"),
                    _pm(toes[m], ".1f"),
                ),
                W,
            )
        )
    log.info(
        _row(
            (
                "all",
                f"{n:d}",
                _pm(etas, ".3f"),
                _mediqr(etas, ".3f"),
                _pm(areas, ".1f"),
                _mediqr(areas, ".1f"),
                _pm(heads, ".1f"),
                _pm(toes, ".1f"),
            ),
            W,
        )
    )

    # --- representatives ------------------------------------------------
    # label  cl  n   eta_med  eta_mem   A    x0    xN   crack
    log.info("")
    Wr = (6, 4, 5, 8, 8, 8, 8, 8, 7)
    log.info(
        _row(
            ("rep", "cl", "n", "eta_med", "eta", "A", "x0", "xN", "crack"),
            Wr,
        )
    )

    def _rep_line(label, i, size, eta_med):
        r = results[i]
        p = _pts(r)
        ck = r.get("crack")
        cks = f"{ck:.1f}" if ck is not None else "—"
        # member eta: critical record stores member eta; medoid stores median
        if r.get("tag") == "medoid":
            j = _find_member(results, r)
            eta_mem = etas[j] if j is not None else float("nan")
        else:
            eta_mem = float(r["eta"])
            eta_med = float("nan")  # not a cluster median
        em = f"{eta_med:.3f}" if np.isfinite(eta_med) else "—"
        ee = f"{eta_mem:.3f}" if np.isfinite(eta_mem) else "—"
        log.info(
            _row(
                (
                    label,
                    f"{cl[i]:d}",
                    f"{size:d}",
                    em,
                    ee,
                    f"{areas[i]:.1f}",
                    f"{p[0, 0]:.1f}",
                    f"{p[-1, 0]:.1f}",
                    cks,
                ),
                Wr,
            )
        )

    _rep_line("CSS", icrit, 1, float("nan"))
    for j, i in enumerate(meds):
        size = int(results[i].get("size", (cl == cl[i]).sum()))
        # YAML medoid eta is cluster median
        _rep_line(f"M{j + 1}", i, size, float(results[i]["eta"]))

    # --- match ----------------------------------------------------------
    refs = getattr(args, "REFERENCE", None) or []
    if not refs:
        return 0

    Wm = (12, 10, 8)
    for ref in refs:
        tag = ref.get("tag", "reference")
        # accept points, or leave shape resolution to caller / test
        if "points" not in ref:
            log.alert(f"match {tag}: no points, skipped")
            continue
        refp = np.asarray(ref["points"], float).reshape(-1, 2)
        Aref = slip.area(
            slope.surface,
            slip.surface(np.linspace(0.0, 1.0, 200), refp, ref.get("crack")),
        )
        log.info("")
        log.info(f"match {tag}  A={Aref:.1f} m2  (d_cp in m)")
        log.info(_row(("set", "d_cp", "idx"), Wm))

        def _match_line(name, idx):
            i, d = _best(refp, results, list(idx))
            log.info(_row((name, f"{d:.3f}", f"#{i + 1}"), Wm))

        log.info(
            _row(
                ("CSS", f"{_dcp(refp, _pts(results[icrit])):.3f}", f"#{icrit + 1}"), Wm
            )
        )
        for j, i in enumerate(meds):
            log.info(
                _row(
                    (f"M{j + 1}", f"{_dcp(refp, _pts(results[i])):.3f}", f"#{i + 1}"),
                    Wm,
                )
            )
        _match_line("ensemble", range(n))
        for k in ks:
            _match_line(f"cl {k}", np.flatnonzero(cl == k))

        # medoid–medoid / medoid–CSS (no ref needed, but useful next to match)
        if len(meds) >= 2:
            log.info(
                    f"  M1–M2  d_cp={_dcp(_pts(results[meds]), _pts(results[icrit])):.3f} m"
            )
        for j, i in enumerate(meds):
            log.info(
                f"  M{j + 1}–CSS d_cp={_dcp(_pts(results[i]), _pts(results[icrit])):.3f} m"
            )

    return 0
