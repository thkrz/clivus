# Python module sstab (slope stability critical slip surface search)

## cli.py
```python
import argparse
import sys
from pathlib import Path

from . import analysis, config, data, log


def _clean(args):
    data.clean()


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("-c", "--config", type=Path, help="config file")

    sub = p.add_subparsers(dest="COMMAND", required=True)

    n = sub.add_parser("clean", help="remove output files")
    n.set_defaults(func=_clean)

    # n = sub.add_parser("new", help="run slip-surface search")
    # n.set_defaults(func=search.run)

    s = sub.add_parser("search", help="run slip-surface search")
    s.add_argument("--overwrite", action="store_true", help="overwrite files")
    s.set_defaults(func=analysis.run, need_cfg=True)

    args = p.parse_args(argv)

    if getattr(args, "need_cfg", False):
        path = args.config if args.config else data.CONF_TOML
        if not path.exists():
            log.fatal("config file missing")
        config.init(path)

    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
```

## analysis.py

```python
import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from shapely.geometry import LineString, Point
from shapely.prepared import prep

from . import bezier, data, hydro, log, model, plot, search
from .config import cfg


def cluster(p):
    diff = p[:, None] - p[None, :]
    dist = np.linalg.norm(diff, axis=-1).mean(-1)

    Z = linkage(squareform(dist), method="average")
    heights = np.sort(Z[:, 2])
    t = heights[np.argmax(np.diff(heights))]
    return fcluster(Z, t=t, criterion="distance"), t, dist


def density(results, dx, x0, z0, nx, nz, xs, zs):
    pts = [Point(x, z) for z in zs for x in xs]
    nx, nz = int(np.ceil(nx)), int(np.ceil(nz))
    c = np.zeros((nz, nx))
    t = np.linspace(0, 1, 200)
    w_tot = 0
    for p, mu in results:
        line = LineString(bezier.curve(t, p))
        tube = prep(line.buffer(dx / 2, cap_style="flat", join_style="mitre"))
        mask = np.fromiter(
            (tube.intersects(p) for p in pts), dtype=bool, count=len(pts)
        )
        w = 1 - mu
        w_tot += w
        c += mask.reshape(nz, nx) * w
    return c / w_tot


def run(args):
    if data.RES_CSV.exists() and not args.overwrite:
        log.fatal(f"{data.RES_CSV} exists")

    log.alert("Loading slope model...", end="")
    slope = model.load(cfg.slope)
    log.alert("OK")
    log.alert("Creating slope visualization...", end="")
    plot.slope(slope)
    log.alert("OK")

    log.alert("Loading pore pressure map...", end="")
    if not data.U_ASC.exists():
        log.alert("FAIL")
        log.alert("Setting pore pressure to 0")
        pp = hydro.ZeroSampler()
    else:
        pp = hydro.Sampler(*data.aaigrid.read(data.U_ASC))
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
```

## plot.py

```python

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Polygon as MplPolygon
from shapely.geometry import box, Polygon
from shapely.ops import unary_union

from . import bezier, data

BOX = dict(facecolor="white", edgecolor="white", boxstyle="square,pad=0.2")
LINESTYLES = ["--", "-.", ":"]


def _bedrock(slope, below):
    union = _outline(slope)
    minx, miny, maxx, maxy = union.bounds
    bed = box(minx, miny - below, maxx, maxy)
    return bed.intersection(_under_surface(slope, miny - below)).difference(union)


def _clip_patch(geom, ax):
    paths = []
    for p in _polys(geom):
        coords = list(p.exterior.coords)
        codes = [Path.MOVETO] + [Path.LINETO] * (len(coords) - 2) + [Path.CLOSEPOLY]
        paths.append(Path(coords, codes))
    return PathPatch(
        Path.make_compound_path(*paths),
        transform=ax.transData,
        facecolor="none",
        edgecolor="none",
    )


def _draw(ax, geom, **kw):
    if geom.is_empty:
        return
    for p in _polys(geom):
        ax.add_patch(MplPolygon(list(p.exterior.coords), closed=True, zorder=3, **kw))


def _imshow(ax, s, x0, z0, dx, r, label="", cmap="RdYlBu_r", vmin=None, vmax=None):
    nz, nx = r.shape
    extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]
    im = ax.imshow(
        r,
        extent=extent,
        origin="lower",
        cmap=cmap,
        interpolation="nearest",
        zorder=2,
        vmin=vmin,
        vmax=vmax,
    )
    clip = _clip_patch(_outline(s), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)
    cbar = ax.figure.colorbar(im, ax=ax)
    if label:
        cbar.set_label(label)
    return im


def _outline(slope):
    polys = [poly for _, poly in slope.strata.polygons()]
    return unary_union(polys)


def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]


def _save(path, **kw):
    plt.savefig(path, dpi=300, **kw)
    plt.close()


def _slope(ax, slope, below=2, overlay=False, labels=True, phreatic=True):
    if overlay:
        labels = False
    y0, y1 = slope.z0 - below, slope.zN
    pad = 0.04 * max(y1 - y0, 1.0)

    kw = dict(facecolor="white", edgecolor="black", linewidth=0.9)
    _draw(ax, _bedrock(slope, below), hatch="//", **kw)
    for layer, poly in slope.strata.polygons():
        if overlay:
            kw["facecolor"] = "none"
        _draw(ax, poly, **kw)
        if labels and not poly.is_empty:
            p = poly.representative_point()
            ax.text(
                p.x, p.y, layer.name, ha="center", va="center", fontsize=8, bbox=BOX
            )

    ax.plot(
        slope.surface.x,
        slope.surface.z,
        color="black",
        linewidth=1.6,
        solid_capstyle="round",
    )

    if phreatic:
        ax.plot(
            slope.phreatic_surface.x,
            slope.phreatic_surface.z,
            linestyle="dashed",
            linewidth=1.0,
            alpha=0.9,
            color="#3a6ea5",
            label="phreatic surface",
            zorder=3.5,
        )
        # ax.text(
        #     x1 + 1,
        #     z1,
        #     "Phreatic surface",
        #     ha="left",
        #     va="center",
        #     fontsize=8,
        #     color="#3a6ea5",
        # )

    ax.set_xlim(slope.x0, slope.xN)
    ax.set_ylim(y0, y1 + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Length [m]")
    ax.set_ylabel("Height [m]")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="0.85", linewidth=0.6)
    ax.set_axisbelow(True)


def _under_surface(slope, ymin):
    xs, zs = slope.surface.x, slope.surface.z
    coords = list(zip(xs, zs)) + [(xs[-1], ymin), (xs[0], ymin)]
    return Polygon(coords)


def critical(results, s):
    t = np.linspace(0, 1, 200)
    curves = np.array([p for p, _ in results])
    labels, th, dist = data.prepare.cluster(curves)

    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s, labels=False, phreatic=False)

    n = 0
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        i = np.argmin(D.sum(axis=1))
        medoid = idx[i]
        pts = bezier.curve(t, curves[medoid])
        ax.plot(
            pts[:, 0],
            pts[:, 1],
            color="black",
            linestyle=LINESTYLES[n % len(LINESTYLES)],
            linewidth=1.4,
            label=f"M{n + 1} (n={len(idx)})",
            zorder=4,
        )
        n += 1

    pts = bezier.curve(t, results[0][0])
    ax.plot(
        pts[:, 0], pts[:, 1], color="black", linewidth=2.4, label="Critical", zorder=5
    )

    ax.legend()
    _save(data.CRIT_PDF, bbox_inches="tight")
    return n, th


def density(results, s, dx=0.5):
    x0, z0, nx, nz, x, z = s.grid(dx)
    c = data.prepare.density(results, dx, x0, z0, nx, nz, x, z)
    data.aaigrid.write(data.CRIT_PATH, x0, z0, dx, c)
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s, overlay=True, phreatic=False)
    _imshow(
        ax,
        s,
        x0,
        z0,
        dx,
        c,
        label="weighted density",
        vmin=0,
        vmax=np.quantile(c[c > 0], 0.98),
    )
    _save(data.DENS_PDF)


def pore_pressure(s):
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s, overlay=True)
    _imshow(ax, s, *data.aaigrid.read(data.U_ASC), label="u [kPa]")
    _save(data.U_PDF)


def slope(s):
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    _slope(ax, s)
    _save(data.SLOPE_PDF)
```

