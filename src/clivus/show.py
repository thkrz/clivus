from . import log, model, plot
from .config import cfg


def run(args):
    if args.label and args.raster is None:
        log.fatal("--label requires --raster")
    slope = model.load(cfg.slope)
    ax = plot.slope(
        slope,
        below=args.below,
        raster=args.raster,
        label=args.label,
        surfaces=args.RESULTS or [],
    )
    # ax.set_title(cfg.name)
    if args.out:
        plot.save(args.out)
    else:
        plot.show()
    return 0
