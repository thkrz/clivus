from . import model, plot
from .config import cfg


def run(args):
    slope = model.load(cfg.slope)
    ax = plot.slope(
        slope,
        below=args.below,
        surfaces=args.RESULTS or [],
    )
    # ax.set_title(cfg.name)
    if args.out:
        plot.save(args.out)
    else:
        plot.show()
    return 0
