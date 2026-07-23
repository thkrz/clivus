import ast
import tomllib
from types import SimpleNamespace

from . import data, log


def _merge(a, b, path=""):
    for k, v in b.items():
        p = f"{path}.{k}" if path else k
        if k not in a:
            log.fatal(f"unknown config key: {p}")
        if isinstance(v, dict) and isinstance(a[k], dict):
            _merge(a[k], v, p)
        elif isinstance(v, dict):
            log.fatal(f"not a table: {p}")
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
        for i, p in enumerate(path):
            if p not in d or not isinstance(d[p], dict):
                log.fatal(f"unknown config key: {'.'.join(path[: i + 1])}")
            d = d[p]
        if leaf not in d:
            log.fatal(f"unknown config key: {k}")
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
