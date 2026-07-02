import tomllib
from pathlib import Path
from types import SimpleNamespace

from . import data, log


def _merge(a: dict, b: dict) -> dict:
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(a.get(k), dict):
            _merge(a[k], v)
        else:
            a[k] = v
    return a


def _ns(d: dict) -> SimpleNamespace:
    return SimpleNamespace(
        **{k: _ns(v) if isinstance(v, dict) else v for k, v in d.items()}
    )


cfg = SimpleNamespace()


def init(path: Path) -> None:
    dat = tomllib.loads(data.DEF_TOML.read_text())
    with open(path, "rb") as f:
        _merge(dat, tomllib.load(f))

    dat["slope"] = str((path.parent / dat["slope"]).resolve())
    crk = dat["search"]["crack"]
    if crk not in ["rankine", "free", "none"]:
        log.fatal(f"unknown crack mode {crk}")
    pp = dat.get("pore_pressure", {})
    if "raster" in pp:
        pp["raster"] = str((path.parent / pp["raster"]).resolve())

    cfg.__dict__.clear()
    cfg.__dict__.update(_ns(dat).__dict__)
