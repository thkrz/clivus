from . import data, hydro, log, model, plot, search
from .config import cfg


def run(args):
    if data.RES_PATH.exists() and not args.overwrite:
        log.fatal(f"{data.RES_PATH} exists")

    log.alert("Loading slope model...", end="")
    slope = model.load(cfg.slope)
    log.alert("OK")
    log.alert("Creating slope visualization...", end="")
    plot.slope(slope)
    log.alert("OK")

    log.alert("Loading pore pressure map...", end="")
    if not data.PP_PATH.exists():
        log.alert("FAIL")
        log.alert("Setting pore pressure to 0")
        pp = hydro.ZeroSampler()
    else:
        pp = hydro.Sampler(*data.aaigrid.read(data.PP_PATH))
        log.alert("OK")
        log.alert("Creating pore pressure visualization...", end="")
        plot.pore_pressure(slope)
        log.alert("OK")

    log.alert("Begin crititcal slip surface search...")
    results = search.run(slope, pp)
    N = len(results)
    log.alert(f"Found {N} critical slip surfaces")
    if N == 0:
        log.alert("Done")
        return 0
    results = sorted(results, key=lambda x: x[1])
    data.dump(results)

    log.alert("Creating cricital slip surface visualization...", end="")
    n, th = plot.critical(results, slope)
    log.alert("OK")
    log.alert(f"Found {n} clusters with distance threshold {th:.1f} m")

    log.alert("Creating density visualization...", end="")
    plot.density(results, slope)
    log.alert("OK")
    log.alert("Done")
    return 0
