import sys
from . import data, log, model, plot
from .config import cfg


def run(args) -> int:
    if args.label and args.raster is None:
        log.fatal("--label requires --raster")

    if not sys.stdin.isatty():
        s = data.load(sys.stdin)
        args.RESULTS = s + (args.RESULTS or [])

    slope = model.load(cfg.slope, flip=cfg.flip)
    ax = plot.slope(
        slope,
        below=args.below,
        raster=args.raster,
        label=args.label,
        surfaces=args.RESULTS,
    )
    ax.set_title(cfg.name)
    if args.out:
        plot.save(args.out)
    else:
        plot.show()
    return 0
