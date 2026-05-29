import argparse
import sys
import tomllib
from pathlib import Path
from importlib.resources import as_file, files
from types import SimpleNamespace

from . import data, log, plot, search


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
    p = argparse.ArgumentParser()
    p.add_argument("-c", "--config", type=load_cfg, help="config file")

    sub = p.add_subparsers(dest="COMMAND", required=True)

    n = sub.add_parser("new", help="run slip-surface search")
    n.set_defaults(func=search.run)

    sh = sub.add_parser("show", help="run slip-surface search")
    sh.set_defaults(func=plot.show)

    s = sub.add_parser("search", help="run slip-surface search")
    s.add_argument("--overwrite", action="store_true", help="overwrite files")
    s.set_defaults(func=search.run)

    args = p.parse_args(argv)

    if not args.config:
        if not data.CONF_PATH.exists():
            log.fatal("config file missing")
        args.config = load_cfg(data.CONF_PATH)

    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
