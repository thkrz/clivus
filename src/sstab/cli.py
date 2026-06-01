import argparse
import sys
from pathlib import Path

from . import analysis, config, data, log, report


def main(argv=None):
    p = argparse.ArgumentParser(
        description="search for critical slip surfaces in a slope model"
    )
    p.add_argument(
        "-c",
        "--config",
        type=Path,
        default=data.CONF_TOML,
        help="path to the config file (default: %(default)s)",
    )

    sub = p.add_subparsers(dest="COMMAND", required=True)

    c = sub.add_parser("clean", help="delete generated output files")
    c.set_defaults(func=lambda args: data.clean())

    n = sub.add_parser("new", help="set up a new project directory")
    n.add_argument("DIRECTORY", help="directory to create and populate")
    n.set_defaults(func=data.new)

    r = sub.add_parser("report", help="write a latex report skeleton")
    r.set_defaults(func=report.run)

    s = sub.add_parser("search", help="search for critical slip surfaces")
    s.add_argument(
        "--overwrite",
        action="store_true",
        help="overwrite existing output files",
    )
    s.set_defaults(func=analysis.run, need_cfg=True)

    args = p.parse_args(argv)

    if getattr(args, "need_cfg", False):
        if not args.config.exists():
            log.fatal(f"config file not found: {args.config}")
        config.init(args.config)

    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
