"""Command-line entry point for clivus."""

import argparse
import sys
from pathlib import Path
from . import analysis, config, data, log, test, show


def main(argv=None) -> int:
    """Parse arguments and dispatch to the appropriate subcommand.

    Returns:
        Exit code (0 on success).
    """
    p = argparse.ArgumentParser(
        description="search for critical slip surfaces in a slope model"
    )
    p.add_argument(
        "-c",
        "--config",
        type=Path,
        default=data.CONF_TOML,
        help="path to config file (default: %(default)s)",
    )
    sub = p.add_subparsers(dest="COMMAND", required=True)

    c = sub.add_parser("clean", help="delete generated output files")
    c.set_defaults(func=lambda args: data.clean())

    i = sub.add_parser("init", help="print slope definition template to stdout")
    i.set_defaults(func=lambda args: print(data.SLOPE_YAML.read_text()))

    n = sub.add_parser("new", help="set up a new project directory")
    n.add_argument("DIRECTORY", type=Path, help="directory to create and populate")
    n.set_defaults(func=data.new)

    s = sub.add_parser("search", help="search for critical slip surfaces")
    s.add_argument(
        "--overwrite", action="store_true", help="overwrite existing output files"
    )
    s.set_defaults(func=analysis.run, need_cfg=True)

    sw = sub.add_parser("show", help="create slope geometry plots")
    sw.add_argument("--label", help="colorbar label for --raster")
    sw.add_argument("--raster", type=data.aaigrid.read, help="raster file")
    sw.add_argument("-o", "--out", type=Path, help="save to file instead of showing")
    sw.add_argument("RESULTS", type=data.load, help="file of slip surfaces", nargs="?")
    sw.set_defaults(func=show.run, need_cfg=True)

    t = sub.add_parser("test", help="test a specific slip surface for FOS or eta")
    t.add_argument(
        "--slip",
        required=True,
        help="slip surface: 'arc:cx,cy[,r]' or 'polyline:x1,y1,...' or 'bez:x1,y1,...'",
    )
    t.add_argument(
        "-f",
        "--factor",
        type=float,
        help="compute eta for this factor (instead of solving for FOS)",
    )
    t.set_defaults(func=test.run, need_cfg=True)

    args = p.parse_args(argv)
    if getattr(args, "need_cfg", False):
        if not args.config.exists():
            log.fatal(f"config file not found: {args.config}")
        config.init(args.config)
    return args.func(args)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        log.alert("Exit")
