import argparse
import sys
from pathlib import Path

from . import analysis, area, config, data, extract, gate, log, show, test, u


def main(argv=None):
    p = argparse.ArgumentParser(description="search critical slip surfaces")
    p.add_argument(
        "-c",
        "--config",
        type=Path,
        default=data.CONF_TOML,
        help="config file",
    )
    p.add_argument(
        "-o",
        "--option",
        action="append",
        default=[],
        metavar="KEY=VAL",
        help="override config (e.g. search.crack='free')",
    )
    sub = p.add_subparsers(dest="COMMAND", required=True)

    a = sub.add_parser("area", help="area above slip surface(s)")
    a.add_argument("FILE", type=data.load, help="surface YAML")
    a.set_defaults(func=area.run)

    c = sub.add_parser("clean", help="delete output files")
    c.set_defaults(func=u.clean)

    e = sub.add_parser("extract", help="extract surface from coverage raster")
    e.add_argument(
        "THRESHOLD",
        type=float,
        nargs="+",
        help="coverage fraction 0-1",
    )
    e.set_defaults(func=extract.run)

    f = sub.add_parser("flip", help="mirror slope about its midpoint")
    f.add_argument(
        "-i",
        "--in-place",
        action="store_true",
        help="overwrite SLOPE",
    )
    f.add_argument("SLOPE", type=Path, help="slope definition file")
    f.set_defaults(func=u.flip)

    g = sub.add_parser("gate", help="suggest where a gate narrows the ensemble")
    g.add_argument("-t", "--tol", type=float, default=0.5, help="gate half-height [m]")
    g.add_argument("--out", type=Path, help="plot file")
    g.add_argument("RESULTS", type=data.load, help="surface YAML")
    g.set_defaults(func=gate.run)

    n = sub.add_parser("new", help="create project directory")
    n.add_argument("DIRECTORY", type=Path, help="project directory")
    n.set_defaults(func=u.new)

    s = sub.add_parser("search", help="search critical slip surfaces")
    s.add_argument("--overwrite", action="store_true", help="overwrite existing output")
    s.add_argument(
        "CONSTRAINTS",
        type=Path,
        nargs="?",
        help="constraints YAML (head, toe, gates)",
    )
    s.set_defaults(func=analysis.run)

    sh = sub.add_parser("show", help="plot slope geometry")
    sh.add_argument(
        "-b", "--below", type=float, help="lower plot limit [m]", default=0.0
    )
    sh.add_argument("--label", help="colorbar label")
    sh.add_argument("--raster", type=data.aaigrid.read, help="raster file")
    sh.add_argument("--out", type=Path, help="output file")
    sh.add_argument("RESULTS", type=data.load, help="surface YAML", nargs="?")
    sh.set_defaults(func=show.run)

    t = sub.add_parser("test", help="test one slip surface")
    t.add_argument(
        "-d",
        "--delta",
        type=float,
        default=0.05,
        help="box half-width as fraction of chord",
    )
    t.add_argument("FILE", type=data.load, help="surface YAML")
    t.set_defaults(func=test.run)

    args = p.parse_args(argv)
    if args.COMMAND in ["area", "extract", "gate", "search", "show", "test"]:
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
