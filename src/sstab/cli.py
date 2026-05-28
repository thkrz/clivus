import argparse
import sys
import tomllib
from pathlib import Path
from importlib.resources import as_file, files
from types import SimpleNamespace

from . import fig, search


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


def load_cfg(path):
    with _default_cfg() as c:
        with open(c, "rb") as f:
            data = tomllib.load(f)
    path = Path(path)
    with open(path, "rb") as f:
        _merge(data, tomllib.load(f))

    data["slope"] = str((path.parent / data["slope"]).resolve())
    pp = data.get("pore_pressure", {})
    if "raster" in pp:
        pp["raster"] = str((path.parent / pp["raster"]).resolve())

    return _ns(data)


def main(argv=None):
    p = argparse.ArgumentParser(prog="sstab")
    p.add_argument("cfg", type=load_cfg)

    sub = p.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("search", help="run slip-surface search")
    a.set_defaults(func=search.run)

    # h = sub.add_parser("hydro", help="build hydrostatic pore-pressure raster")
    # h.add_argument("-o", required=True)
    # h.add_argument("-r", type=float, default=0.1)
    # h.add_argument("-t", type=float)
    # h.set_defaults(func=hydro.run)

    # s = sub.add_parser("show", help="quick slope visualization")
    # s.set_defaults(func=show.run)

    f = sub.add_parser("mkfig", help="create visualizaion")
    f.set_defaults(func=fig.make)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
