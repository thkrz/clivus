from importlib.resources import files
from pathlib import Path
from typing import IO
import numpy as np

from . import aaigrid

DEF_TOML = files("clivus.data").joinpath("defaults.toml")
SLOPE_YAML = files("clivus.data").joinpath("slope.yaml")

CONF_TOML = Path("clivus.toml")
MED_CSV = Path("medoids.csv")
RES_CSV = Path("results.csv")

OUTPUTS = [MED_CSV, RES_CSV]


def dump(results: list, path: Path | IO) -> None:
    rows = [
        [eta, crack, *(rest or [None]), *p.flatten()]
        for p, eta, crack, *rest in results
    ]
    np.savetxt(path, np.asarray(rows, float), fmt="%.3f", delimiter=",")


def load(path: Path | str) -> list[tuple]:
    return [
        (
            row[3:].reshape(-1, 2),
            row[0],
            row[1] if np.isfinite(row[1]) else None,
            row[2] if np.isfinite(row[2]) else None,
        )
        for row in np.atleast_2d(np.loadtxt(path, delimiter=","))
    ]
