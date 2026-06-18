from . import log, model, plot
from .config import cfg


def run(args):
    if args.label and args.raster is None:
        log.fatal("--label requires --raster")

    slope = model.load(cfg.slope)
    plot.slope(
        slope,
        raster=args.raster,
        label=args.label,
        surfaces=args.results,
    )
    if args.out:
        plot.save(args.out)
    else:
        plot.show()
    return 0
