from importlib.resources import files
import numpy as np
from pathlib import Path

from . import aaigrid

DEF_TOML = files("clivus.data").joinpath("defaults.toml")
SLOPE_YAML = files("clivus.data").joinpath("slope.yaml")

CONF_TOML = Path("clivus.toml")
MED_CSV = Path("medoids.csv")
RES_CSV = Path("results.csv")

DENS_ASC = Path("dens.asc")

CRIT_PDF = Path("crit.pdf")
DENS_PDF = Path("dens.pdf")
SLOPE_PDF = Path("slope.pdf")
U_PDF = Path("u.pdf")

OUTPUTS = [MED_CSV, RES_CSV, DENS_ASC, DENS_PDF, U_PDF, SLOPE_PDF, CRIT_PDF]


def clean():
    for p in OUTPUTS:
        p.unlink(missing_ok=True)


def dump(results, path):
    rows = [[eta, *p.flatten()] for p, eta in results]
    np.savetxt(path, rows, fmt="%.3f", delimiter=",")


def new(args):
    p = args.DIRECTORY
    p.mkdir(exist_ok=True)
    src = DEF_TOML.read_text()
    dst = p / CONF_TOML
    with open(dst, "w") as fout:
        for ln in src.splitlines():
            if ln[:1].isalpha():
                ln = "#" + ln
            fout.write(ln + "\n")


def load(path):
    rows = np.atleast_2d(np.loadtxt(path, delimiter=","))
    return [(row[1:].reshape(-1, 2), row[0]) for row in rows]
