import argparse
import sys
from pathlib import Path
from . import analysis, config, data, extract, log, test, show, u


def main(argv=None):
    p = argparse.ArgumentParser(description="search critical slip surfaces")
    p.add_argument(
        "-c",
        "--config",
        type=Path,
        default=data.CONF_TOML,
        help="path to config file",
    )
    p.add_argument(
        "-o",
        "--option",
        action="append",
        default=[],
        metavar="KEY=VAL",
        help="override config value (e.g. search.crack='free')",
    )
    sub = p.add_subparsers(dest="COMMAND", required=True)

    c = sub.add_parser("clean", help="delete output files")
    c.set_defaults(func=u.clean)

    e = sub.add_parser("extract", help="extract slip surface from coverage raster")
    e.add_argument(
        "THRESHOLD",
        type=float,
        nargs="+",
        help="coverage fraction (0-1); surface follows the contour at this level",
    )
    e.set_defaults(func=extract.run)

    f = sub.add_parser(
        "flip", help="horizontally mirror slope definition around its midpoint"
    )
    f.add_argument(
        "-i",
        "--in-place",
        action="store_true",
        help="overwrite SLOPE instead of writing to stdout",
    )
    f.add_argument("SLOPE", type=Path, help="slope definition file")
    f.set_defaults(func=u.flip)

    n = sub.add_parser("new", help="set up a new project directory")
    n.add_argument("DIRECTORY", type=Path, help="create project directory")
    n.set_defaults(func=u.new)

    s = sub.add_parser("search", help="search critical slip surfaces")
    s.add_argument(
        "--overwrite", action="store_true", help="overwrite existing output files"
    )
    s.add_argument(
        "CONSTRAINTS",
        type=Path,
        nargs="?",
        help="optional constraints YAML (head, toe, gates)",
    )
    s.set_defaults(func=analysis.run)

    sw = sub.add_parser("show", help="show slope geometry")
    sw.add_argument(
        "-b", "--below", type=float, help="lower plot limit [m]", default=0.0
    )
    sw.add_argument("--label", help="colorbar label")
    sw.add_argument("--raster", type=data.aaigrid.read, help="raster file")
    sw.add_argument("--out", type=Path, help="save to file")
    sw.add_argument(
        "-t",
        "--tags",
        nargs="+",
        help="only show surfaces with these tags (e.g. critical medoid)",
    )
    sw.add_argument("RESULTS", type=data.load, help="slip surfaces", nargs="?")
    sw.set_defaults(func=show.run)

    t = sub.add_parser("test", help="test a specific slip surface")
    t.add_argument(
        "-d",
        "--delta",
        type=float,
        default=0.05,
        help="Maximum displacement of each coordinate as box half-width as fraction of chord length",
    )
    t.add_argument(
        "-m", "--match", type=data.load, help="results file to match against"
    )
    t.add_argument(
        "-t",
        "--tags",
        nargs="+",
        help="only match surfaces with these tags (e.g. critical medoid)",
    )
    t.add_argument("FILE", type=Path)
    t.set_defaults(func=test.run)

    args = p.parse_args(argv)
    if args.COMMAND in ["extract", "search", "show", "test"]:
        if not args.config.exists():
            log.fatal(f"config file not found: {args.config}")
        config.init(args.config, args.option)
    try:
        return args.func(args)
    except KeyboardInterrupt:
        return 1
    except Exception as e:
        log.fatal(str(e))


if __name__ == "__main__":
    sys.exit(main())
