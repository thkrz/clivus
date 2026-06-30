import sys
from . import data, log, model, plot
from .config import cfg


def run(args) -> int:
    """Render a slope plot, optionally with a raster overlay and slip surfaces.

    Saves to args.out if given, otherwise opens an interactive window.
    """
    if args.label and args.raster is None:
        log.fatal("--label requires --raster")

    if not args.RESULTS and not sys.stdin.isatty():
        args.RESULTS = data.load(sys.stdin)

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
