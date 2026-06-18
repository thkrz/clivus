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

OUTPUTS = [MED_CSV, RES_CSV, DENS_ASC]


def clean():
    for p in OUTPUTS:
        p.unlink(missing_ok=True)


def dump(results, path):
    rows = [[eta, crack, *p.flatten()] for p, eta, crack in results]
    np.savetxt(path, np.asarray(rows, float), fmt="%.3f", delimiter=",")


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
    return [(row[2:].reshape(-1, 2), row[0], row[1]) for row in rows]
