import ast
import tomllib
from types import SimpleNamespace

from . import data, log


def _merge(a, b):
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(a.get(k), dict):
            _merge(a[k], v)
        else:
            a[k] = v


def _override(dat, specs):
    for s in specs:
        k, sep, v = s.partition("=")
        if not sep:
            log.fatal(f"override must be key=value: {s}")
        try:
            v = ast.literal_eval(v)
        except (ValueError, SyntaxError):
            pass
        *path, leaf = k.split(".")
        d = dat
        for p in path:
            d = d.setdefault(p, {})
            if not isinstance(d, dict):
                log.fatal(f"not a table: {'.'.join(path)}")
        d[leaf] = v


def _ns(d):
    return SimpleNamespace(
        **{k: _ns(v) if isinstance(v, dict) else v for k, v in d.items()}
    )


cfg = SimpleNamespace()


def init(path, overrides=()):
    dat = tomllib.loads(data.DEF_TOML.read_text())
    with open(path, "rb") as f:
        _merge(dat, tomllib.load(f))
    _override(dat, overrides)

    dat["slope"] = str((path.parent / dat["slope"]).resolve())
    crk = dat["search"]["crack"]
    if crk not in ["rankine", "free", "none"]:
        log.fatal(f"unknown crack mode {crk}")
    pp = dat.get("pore_pressure", {})
    if "raster" in pp:
        pp["raster"] = str((path.parent / pp["raster"]).resolve())

    cfg.__dict__.update(_ns(dat).__dict__)
