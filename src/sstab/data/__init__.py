import numpy as np
from pathlib import Path

from . import aaigrid

CONF_TOML = Path("sstab.toml")
RES_CSV = Path("results.csv")

DENS_ASC = Path("dens.asc")
U_ASC = Path("u.asc")

CRIT_PDF = Path("crit.pdf")
DENS_PDF = Path("dens.pdf")
SLOPE_PDF = Path("slope.pdf")
U_PDF = Path("u.pdf")

REPORT_TEX = Path("report.tex")

OUTPUTS = [RES_CSV, DENS_ASC, DENS_PDF, U_PDF, SLOPE_PDF, CRIT_PDF]


def clean():
    for p in OUTPUTS:
        p.unlink(missing_ok=True)


def dump(results):
    rows = [[mu, *p.flatten()] for p, mu in results]
    np.savetxt(RES_CSV, rows, fmt="%.3f", delimiter=",")


def new(args):
    pass


def load():
    rows = np.atleast_2d(np.loadtxt(RES_CSV, delimiter=","))
    return [(row[1:].reshape(-1, 2), row[0]) for row in rows]
