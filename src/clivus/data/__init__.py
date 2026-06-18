"""Data I/O: file paths, CSV serialisation, and project scaffolding."""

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
DENS_ASC = Path("dens.asc")

OUTPUTS = [MED_CSV, RES_CSV, DENS_ASC]


def clean() -> None:
    """Delete all generated output files from the working directory."""
    for p in OUTPUTS:
        p.unlink(missing_ok=True)


def dump(results: list, path: Path | IO) -> None:
    """Write a results list to a CSV file or file-like object.

    Each row contains: eta, crack_x, then the flattened control-point coordinates.
    """
    rows = [[eta, crack, *p.flatten()] for p, eta, crack in results]
    np.savetxt(path, np.asarray(rows, float), fmt="%.3f", delimiter=",")


def new(args) -> None:
    """Create a new project directory with a commented-out default config.

    All top-level key lines in defaults.toml are commented out so the file
    serves as an annotated template rather than an active config.
    """
    p = args.DIRECTORY
    p.mkdir(exist_ok=True)
    src = DEF_TOML.read_text()
    dst = p / CONF_TOML
    with open(dst, "w") as fout:
        for ln in src.splitlines():
            if ln[:1].isalpha():
                ln = "#" + ln
            fout.write(ln + "\n")


def load(path: Path | str) -> list[tuple[np.ndarray, float, float | None]]:
    """Load a results CSV and return a list of (control_points, eta, crack_x) tuples."""
    rows = np.atleast_2d(np.loadtxt(path, delimiter=","))
    return [(row[2:].reshape(-1, 2), row[0], row[1]) for row in rows]
