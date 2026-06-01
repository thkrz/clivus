import tomllib
from importlib.resources import as_file, files
from types import SimpleNamespace


def _default_cfg():
    return as_file(files("sstab").joinpath("defaults.toml"))


def _merge(a, b):
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(a.get(k), dict):
            _merge(a[k], v)
        else:
            a[k] = v
    return a


def _ns(d):
    return SimpleNamespace(
        **{k: _ns(v) if isinstance(v, dict) else v for k, v in d.items()}
    )


cfg = SimpleNamespace()


def init(path):
    with _default_cfg() as c:
        with open(c, "rb") as f:
            data = tomllib.load(f)
    with open(path, "rb") as f:
        _merge(data, tomllib.load(f))

    data["slope"] = str((path.parent / data["slope"]).resolve())
    pp = data.get("pore_pressure", {})
    if "raster" in pp:
        pp["raster"] = str((path.parent / pp["raster"]).resolve())

    cfg.__dict__.clear()
    cfg.__dict__.update(_ns(data).__dict__)
