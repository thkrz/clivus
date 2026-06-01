import argparse
import sys
from pathlib import Path

from . import analysis, config, data, log


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("-c", "--config", type=Path, help="config file")

    sub = p.add_subparsers(dest="COMMAND", required=True)

    c = sub.add_parser("clean", help="remove output files")
    c.set_defaults(func=lambda args: data.clean())

    n = sub.add_parser("new", help="create new project folder with default files")
    n.add_argument("DIRECTORY")
    n.set_defaults(func=data.new)

    s = sub.add_parser("search", help="run slip-surface search")
    s.add_argument("--overwrite", action="store_true", help="overwrite files")
    s.set_defaults(func=analysis.run, need_cfg=True)

    args = p.parse_args(argv)

    if getattr(args, "need_cfg", False):
        path = args.config if args.config else data.CONF_TOML
        if not path.exists():
            log.fatal("config file missing")
        config.init(path)

    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
