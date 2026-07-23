from . import log, model, plot, u
from .config import cfg


def run(args):
    if args.label and args.raster is None:
        log.fatal("--label requires --raster")
    surfaces = u._select(args.RESULTS or [], args.tags)
    slope = model.load(cfg.slope)
    ax = plot.slope(
        slope,
        below=args.below,
        raster=args.raster,
        label=args.label,
        surfaces=surfaces,
    )
    # ax.set_title(cfg.name)
    if args.out:
        plot.save(args.out)
    else:
        plot.show()
    return 0
