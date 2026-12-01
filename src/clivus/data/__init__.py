import sys
from importlib.resources import files
from pathlib import Path

import numpy as np
import yaml

from . import aaigrid

__all__ = ["aaigrid"]

DEF_TOML = files("clivus.data").joinpath("defaults.toml")
SLOPE_YAML = files("clivus.data").joinpath("slope.yaml")
CONF_TOML = Path("clivus.toml")
RES_YAML = Path("results.yaml")
COV_ASC = Path("coverage.asc")
OUTPUTS = [COV_ASC, RES_YAML]


def _v(x):
    if isinstance(x, float):
        return f"{x:.3f}" if np.isfinite(x) else ".inf"
    if isinstance(x, (list, tuple)):
        return "[" + ", ".join(_v(float(v)) for v in x) + "]"
    return str(x)


def dumps(records):
    lines = []
    for r in records:
        meta = ", ".join(
            f"{k}: {_v(v)}" for k, v in r.items() if k != "points" and v is not None
        )
        pts = ", ".join(f"{v:.3f}" for v in np.asarray(r["points"]).flatten())
        lines.append(f"- {{{meta}, points: [{pts}]}}\n")
    return "".join(lines)


def dump(records, path):
    Path(path).write_text(dumps(records))


def loads(text):
    records = yaml.safe_load(text) or []
    for r in records:
        r.setdefault("crack", None)
        if "points" in r:
            r["points"] = np.asarray(r["points"], float).reshape(-1, 2)
    return records


def load(path):
    if path == "-" and not sys.stdin.isatty():
        return loads(sys.stdin.read())
    return loads(Path(path).read_text())
