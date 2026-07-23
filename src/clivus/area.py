import numpy as np
from . import log, model, slip
from .config import cfg


def run(args):
    slope = model.load(cfg.slope)
    t = np.linspace(0.0, 1.0, 200)

    rows = []
    for i, r in enumerate(args.FILE):
        pts = np.asarray(r["points"], float).reshape(-1, 2)
        crack = r.get("crack")
        A = slip.area(slope.surface, slip.surface(t, pts, crack))
        rows.append(
            (
                f"#{i + 1}",
                r.get("tag", "—") or "—",
                f"{A:.2f}",
                f"{crack:.1f}" if crack is not None else "—",
            )
        )
    log.table(rows, header=("#", "tag", "A [m2]", "crack"))
    return 0
