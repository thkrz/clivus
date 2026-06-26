import argparse
import sys
from pathlib import Path
from . import analysis, config, data, log, test, show, u


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="search critical slip surfaces")
    p.add_argument(
        "-c",
        "--config",
        type=Path,
        default=data.CONF_TOML,
        help="path to config file (default: %(default)s)",
    )
    sub = p.add_subparsers(dest="COMMAND", required=True)

    c = sub.add_parser("clean", help="delete output files")
    c.set_defaults(func=u.clean)

    i = sub.add_parser("init", help="print slope definition template")
    i.set_defaults(func=lambda args: print(data.SLOPE_YAML.read_text()))

    n = sub.add_parser("new", help="set up a new project directory")
    n.add_argument("DIRECTORY", type=Path, help=" create project directory")
    n.set_defaults(func=data.new)

    s = sub.add_parser("search", help="search critical slip surfaces")
    s.add_argument(
        "--overwrite", action="store_true", help="overwrite existing output files"
    )
    s.set_defaults(func=analysis.run)

    su = sub.add_parser("surface", help="generate surface yaml from points")
    su.add_argument(
        "-r",
        "--reverse",
        action="store_true",
        help="mirror x so points run left-to-right",
    )
    su.set_defaults(func=u.surface)

    sw = sub.add_parser("show", help="show slope geometry")
    sw.add_argument("--label", help="colorbar label")
    sw.add_argument("--raster", type=data.aaigrid.read, help="raster file")
    sw.add_argument("-o", "--out", type=Path, help="save to file")
    sw.add_argument("RESULTS", type=data.load, help="slip surfaces", nargs="?")
    sw.set_defaults(func=show.run)

    t = sub.add_parser("test", help="test a specific slip surface")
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
    t.set_defaults(func=test.run)

    args = p.parse_args(argv)
    if args.COMMAND in ["search", "show", "test"]:
        if not args.config.exists():
            log.fatal(f"config file not found: {args.config}")
        config.init(args.config)
    try:
        return args.func(args)
    except KeyboardInterrupt:
        log.alert("\nAborted")
        return 1


if __name__ == "__main__":
    sys.exit(main())
