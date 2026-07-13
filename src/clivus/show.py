import sys
from . import data, log, model, plot
from .config import cfg


def run(args) -> int:
    if args.label and args.raster is None:
        log.fatal("--label requires --raster")
    surfaces = args.RESULTS or []
    if not sys.stdin.isatty():
        surfaces = data.loads(sys.stdin.read()) + surfaces
    if args.tags:
        surfaces = [r for r in surfaces if r["tag"] in args.tags]
    slope = model.load(cfg.slope)
    ax = plot.slope(
        slope,
        below=args.below,
        raster=args.raster,
        label=args.label,
        surfaces=surfaces,
    )
    ax.set_title(cfg.name)
    if args.out:
        plot.save(args.out)
    else:
        plot.show()
    return 0
