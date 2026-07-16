# Task

The following files are my software project for slope stability. Can you check and update the REDME.md?
I noticed for example that the README speaks of horizontal length when chord length was used.
Do an efficient scanning of the README.md and try to find support or contradictions in the code. Then only print the new, revised, REDME.md

# Files
## README.md
```
# clivus(1)

## NAME

**clivus** — search, inspect, test, and extract 2D slope slip surfaces.

## SYNOPSIS

```text
clivus [-c CONFIG] clean
clivus [-c CONFIG] extract THRESHOLD [THRESHOLD ...]
clivus [-c CONFIG] flip [-i] SLOPE
clivus [-c CONFIG] new DIRECTORY
clivus [-c CONFIG] search [--overwrite]
clivus [-c CONFIG] show [-b BELOW] [--raster FILE [--label TEXT]] [-o FILE] [RESULTS]
clivus [-c CONFIG] test [-r] FILE
```

## DESCRIPTION

`clivus` is a command-line program for two-dimensional slope-stability and landslide-geometry analysis. It searches admissible slip surfaces in a slope model for conventional limit-equilibrium assessment or, from the ensemble of unstable surfaces, for inference of buried failure geometry and approximate sliding-mass area. The latter supports applications such as borehole targeting, landslide reconstruction, and morphological interpretation.

The stability calculation follows Razdolsky’s force-balance method. The design factor of safety is prescribed in advance, and the primary quantity returned for a tested surface is the Razdolsky stability index `eta`, not a conventional limit-equilibrium factor of safety. When needed, `clivus` can also solve for the factor of safety corresponding to `eta = 1`.

The intended workflow is:

1. Create a project with `clivus new`.
2. Edit `clivus.toml` and `slope.yaml`.
3. Run `clivus search`.
4. Inspect the model or results with `clivus show`.
5. Use `clivus test` for specific trial surfaces.
6. Use `clivus extract` to recover surfaces from `coverage.asc`.

`search`, `show`, `extract`, and `test` require a readable config file. `clean`, `flip`, `init`, and `new` do not.

## INSTALLATION

```bash
pip install clivus
```

## OPTIONS

`-c`, `--config` `PATH`
: Use `PATH` as the job-control file. The project default is `clivus.toml`; the packaged template is `defaults.toml`.

## COMMANDS

### clean

Delete generated output files in the current project.

The files removed are `clivus.log`, `coverage.asc`, `medoids.csv`, and `results.csv`.

### extract THRESHOLD [THRESHOLD ...]

Extract slip-surface candidates from `coverage.asc`.

For each threshold in `0..1`, `extract` traces the corresponding contour through the coverage field, fits a Bézier surface with the configured number of control points, and writes the extracted surfaces to standard output.

This is intended for piping into `show` or for further inspection of surface geometry and sliding-mass area.

### flip [-i] SLOPE

Horizontally mirror a slope definition around the midpoint of its surface extent.

Without `-i`, the transformed YAML is written to standard output. Use shell redirection to create a new slope definition:

```bash
clivus flip slope.yaml > slope-flipped.yaml
```

`-i`, `--in-place`
: Overwrite `SLOPE` instead of writing the transformed definition to standard output.

The command mirrors the ground surface, explicit layer-bottom polylines, numerical `anchor_x` values, sloping water-table polylines, and surcharge-load positions. It exchanges `anchor_x: begin` with `anchor_x: end`, reverses the sign of layer `dip`, and reverses distributed-load endpoint intensities.

Raster pore-pressure models are not supported by `flip`, because the associated raster must also be transformed consistently. Mirror the raster separately or use a slope definition without raster pore pressure.

### new DIRECTORY

Create a new project directory.

This is the normal starting point for a fresh analysis.

### search [--overwrite]

Search for critical slip surfaces.

`search` loads the configured slope model, runs the slip-surface search, sorts the accepted surfaces by ascending `eta`, writes the full result set to `results.csv`, clusters geometrically similar surfaces, writes representative medoids to `medoids.csv`, and writes the coverage raster `coverage.asc`.

The area of the sliding mass is shown later in `show`. `extract` recovers artificial slip surfaces from the coverage raster so their geometry and approximate sliding-mass area can be inspected.

`--overwrite`
: Overwrite existing output files.

The search log reports the number of accepted surfaces, the number of clusters, a silhouette score when clustering is nontrivial, a cophenetic coefficient for the hierarchy, and the representative critical or medoid surfaces. Log output is appended to `clivus.log`.

### show [-b BELOW] [--raster FILE [--label TEXT]] [-o FILE] [RESULTS]

Plot the slope geometry, optionally with result surfaces or a raster overlay.

If standard input is not a terminal, `show` also reads surfaces from standard input and appends them to any optional `RESULTS` file given on the command line.

`-b`, `--below` `FLOAT`
: Set the lower plot limit in metres. Default: `0.0`.

`--raster` `FILE`
: Raster file to display.

`--label` `TEXT`
: Colorbar label for a raster plot. Requires `--raster`.

`-o`, `--out` `FILE`
: Save the plot to `FILE` instead of opening an interactive window.

`RESULTS`
: Optional surface-result file to overlay; `results.csv` and `medoids.csv` are the usual inputs.

### test [-r] FILE

Evaluate one or more user-defined slip surfaces listed in `FILE`.

Each nonblank line in `FILE` defines one surface in one of three forms:

- `arc:cx,cy[,r]`
- `pwl:x0,z0,x1,z1,...`
- `bez:x0,z0,x1,z1,...`

An optional `;FOS` suffix supplies a prescribed factor of safety for Razdolsky’s method. In that case `test` computes the corresponding Razdolsky stability index `eta`. Without the suffix, `test` solves for the factor of safety at `eta = 1`.

`-r`, `--refine`
: If a prescribed-FOS test yields an inadmissible surface, attempt to nudge it to the nearest admissible one.

Results are written to standard output in the same CSV-like surface format used by the rest of the toolchain.

## METHOD

`clivus` uses Razdolsky’s force-balance formulation rather than a conventional limit-equilibrium search in which the factor of safety is always the primary unknown. Razdolsky’s method prescribes the mobilization factor of safety `F` in advance and evaluates a stability index `eta`, defined as the ratio of resisting to driving action for the right-hand segment of the sliding mass split at the peak interslice normal force.

In the notation used by the method, the index is

\[
\eta = \frac{\Omega_m - \Omega_e}{\Omega_m}
\]

where `eta > 1` indicates stability, `eta < 1` indicates instability, and `eta = 1` is the critical state.

In `clivus`, that distinction appears directly in the implementation:

- `lem.razdolsky(...)` returns `(eta, crack)` for a prescribed factor of safety.
- `lem.razdolsky_(...)` solves for the factor of safety at `eta = 1`.
- `search` ranks accepted surfaces by ascending `eta`.
- `test` uses `eta` when a `;FOS` suffix is supplied, and solves for `F` otherwise.

For practical use, this means that `results.csv` and `medoids.csv` store the first numeric column as `eta` for search results, while `test` output without a prescribed `;FOS` stores the solved factor of safety in that same slot.

## CONFIGURATION

The job-control file is TOML.

```toml
name = ""
slope = "slope.yaml"

[search]
FOS = 1.0
control_points = 4
crack = "rankine"

[search.depth]
max_ratio = 0.3
min_ratio = 0.05
min_drop = 1.0

[search.length]
min = 6.0
step = 1.0

[search.slices]
target_width = 0.15
n_max = 100
n_min = 40
```

`name`
: Free-form title used, among other places, as the plot title in `show`.

`slope`
: Path to the YAML slope definition.

### search section

`FOS`
: Prescribed factor of safety used during the search. It defines the mobilization level for Razdolsky’s method; it is not the same thing as the reported stability index `eta`.

`control_points`
: Number of control points used for the Bézier representation of candidate or extracted slip surfaces.

`crack`
: Tension-crack mode. One of `rankine`, `free`, or `none`.

### search.depth

`max_ratio`
: Maximum slip depth as a fraction of horizontal slip length.

`min_ratio`
: Minimum slip depth as a fraction of horizontal slip length.

`min_drop`
: Minimum absolute vertical drop for a valid surface.

### search.length

`min`
: Minimum horizontal extent of a candidate surface.

`step`
: Horizontal increment between successive starting points during the search.

### search.slices

`target_width`
: Target slice width for the method-of-slices discretization.

`n_max`, `n_min`
: Maximum and minimum slice counts.

## SLOPE FILE

The slope model is YAML. Coordinates are `[x, z]` pairs in metres, with `x` strictly increasing.

`clivus` searches potential slip surfaces from left to right. Define the expected head or crest on the left and the expected toe on the right. To analyse the opposite flank of a ridge or pyramid, or to reuse a profile supplied in the reverse orientation, create a mirrored slope definition with `clivus flip`.

### surface

`surface` is required and gives the ground line as a piecewise-linear polyline.

```yaml
surface:
  - [0.0, 10.0]
  - [5.0, 10.0]
  - [10.0, 5.0]
  - [20.0, 5.0]
```

### layers

`layers` are optional and are listed from top to bottom. Each layer must name what it lies above using `above`, which must be either `surface` or the id of an earlier layer.

Each layer contains:

- `id` — unique identifier
- `name` — display name
- `above` — reference surface or layer id
- `material` — `gamma`, `c`, `phi`
- `geometry` — description of the layer bottom

Material units are:

- `gamma` in `kN/m³`
- `c` in `kN/m²`
- `phi` in degrees

Supported geometry types are:

- `thickness` — bottom defined by vertical thickness below the reference above, with optional dip
- `depth` — bottom defined by an absolute elevation, with optional dip
- `bottom` — bottom defined explicitly by a `points` polyline

For `thickness` and `depth`, `value` and `anchor_x` are required. `anchor_x` may be numeric, `begin`, or `end`.

### base

`base` is required. It defines the half-space beneath the explicit layers. Slip surfaces may enter it, so its material contributes to the calculation.

### pore_pressure

`pore_pressure` is optional. It supports two models:

- `water_table`
- `raster`

For `water_table`, give either:

- `value` for a horizontal water table, or
- `points` for a sloping polyline.

`aquitard` is valid only with `water_table`. It names the lowest water-bearing layer; pore pressure is forced to zero below that layer.

For `raster`, give:

- `file` — Esri ASCII grid sampled as pore pressure; points outside the grid read as zero.

### loads

`loads` are optional and act vertically downward.

Supported forms are:

- point load: `{x: 7.0, q: 50.0}`
- distributed load: `{x0: 0.0, x1: 5.0, q0: 20.0, q1: 40.0}`

Distributed loads vary linearly between `q0` and `q1`.

## INPUT VALIDATION

The slope loader rejects malformed models. In particular:

- `surface` and `base.material` must exist.
- Layer IDs must be unique.
- `above` must refer to `surface` or an earlier layer.
- Geometry type must be one of `bottom`, `thickness`, or `depth`.
- `anchor_x` must be numeric, `begin`, or `end` where required.
- Pore-pressure type must be `water_table` or `raster`.
- `aquitard` is legal only for `water_table`, must name an existing layer, and may not be `base`.

## FILES

`clivus.toml`
: Project job-control file.

`slope.yaml`
: Slope geometry, materials, pore pressure, and loads.

`results.csv`
: Full accepted surface set written by `search`.

`medoids.csv`
: Representative clustered surfaces written by `search`.

`coverage.asc`
: Coverage raster written by `search` and consumed by `extract`.

`clivus.log`
: Search summary and other informational output. Successive runs append to this file.

## RESULT FORMAT

`results.csv` and `medoids.csv` are comma-separated numeric files. Each row is stored as:

```text
eta_or_F, crack_x, x0, z0, x1, z1, ...
```

For normal `search` output, the first field is Razdolsky’s stability index `eta`. For `test` output without a prescribed `;FOS`, the first field is the solved factor of safety at `eta = 1`.

The second field stores crack position in x; if no crack is present it is written as `NaN` and read back as `None`.

## EXAMPLES

Create a project:

```bash
clivus new demo
cd demo
```

Mirror a slope into a separate file:

```bash
clivus flip slope.yaml > slope-right.yaml
```

Replace a slope definition in place:

```bash
clivus flip --in-place slope.yaml
```

Run a search with prescribed `F = 1.0` from `clivus.toml`:

```bash
clivus search
```

Overwrite old outputs:

```bash
clivus search --overwrite
```

Show the geometry:

```bash
clivus show
clivus show -o geometry.png
```

Show representative surfaces:

```bash
clivus show medoids.csv
```

Show a pore-pressure raster:

```bash
clivus show --raster seepage.asc --label 'u [kN/m²]'
```

Plot extracted surfaces from the coverage raster:

```bash
clivus extract 0.2 0.5 0.8 | clivus show
```

Test a polyline-defined surface against a prescribed factor of safety:

```text
pwl:0,10,4,8,8,5;1.2
```

Test surfaces from a file:

```bash
clivus test surfaces.txt
clivus test --refine surfaces.txt
```

Solve for factor of safety instead of prescribing it:

```text
arc:12,3,8
```

## NOTES

`search` writes more than a single result list: it also derives clustered representative surfaces and a coverage raster from the accepted set.

`extract` reads `coverage.asc`, not an arbitrary raster. It turns raster contours into artificial slip surfaces so their geometry and sliding-mass area can be inspected in a `show` plot.

`show` computes the area enclosed between each plotted slip surface and the ground surface. The legend reports this as `M = ... m²`.

`show` can combine surfaces from a file and from standard input, which makes shell pipelines practical.

`test` accepts arc, piecewise-linear, and explicit Bézier definitions.

Because the first numeric field in serialized output can represent either `eta` or solved `F`, its meaning depends on how the file was produced.

## EXIT STATUS

`0` on success.

`1` if interrupted by `SIGINT` or `Ctrl-C`.

Fatal configuration or runtime errors terminate execution with an error message.
```

## pyproject.toml
```
[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"

[project]
name = "clivus"
version = "0.5.0"
description = "Command-line tool for slope stability analysis."
readme = "README.md"
license = { file = "LICENSE" }
requires-python = ">=3.11"
dependencies = [
  "matplotlib",
  "numba",
  "numpy",
  "scipy",
  "shapely",
  "pyyaml",
]

[project.scripts]
clivus = "clivus.cli:main"

[project.urls]
Homepage = "https://github.com/thkrz/clivus"

[tool.hatch.build.targets.wheel]
packages = ["src/clivus"]

[tool.hatch.build.targets.sdist]
include = [
  "/src",
  "/README.md",
  "/pyproject.toml",
]
```

## src/clivus/analysis.py
```
import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster, cophenet
from scipy.spatial.distance import squareform
from . import data, log, model, search, slip
from .config import cfg


def _samples(results, m=100):
    t = np.linspace(0, 1, 200)
    out = []
    for pts, _, crack in results:
        c = slip.surface(t, pts, crack)
        if c[0, 0] > c[-1, 0]:
            c = c[::-1]
        x = np.linspace(c[0, 0], c[-1, 0], m)
        out.append(np.column_stack((x, np.interp(x, c[:, 0], c[:, 1]))))
    return out


def _silhouette(dist, labels):
    s = np.empty(len(labels))
    for i, li in enumerate(labels):
        same = labels == li
        a = dist[i, same].sum() / max(same.sum() - 1, 1)
        b = min(dist[i, labels == k].mean() for k in np.unique(labels) if k != li)
        s[i] = (b - a) / max(a, b)
    return s.mean()


def cluster(p, k_max=4):
    p = np.asarray(p)
    diff = p[:, None] - p[None, :]
    dist = np.linalg.norm(diff, axis=-1).mean(-1)
    n = len(p)
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")
    coph = cophenet(Z, condensed)[0]
    best = None
    for k in range(2, min(k_max, n - 1) + 1):
        labels = fcluster(Z, t=k, criterion="maxclust")
        if np.unique(labels, return_counts=True)[1].min() < 2:
            continue
        score = _silhouette(dist, labels)
        if best is None or score > best[0]:
            best = (score, labels)
    if best is None:
        return np.ones(n, dtype=int), float("nan"), dist, coph
    return best[1], best[0], dist, coph


def coverage(slope, results, dx=0.5):
    t = np.linspace(0, 1, 200)
    cs = [slip.surface(t, pts, crack) for pts, _, crack in results]
    cs = [c if c[0, 0] <= c[-1, 0] else c[::-1] for c in cs]
    xg = np.arange(slope.x0, slope.xN + dx / 2, dx)
    zg = np.arange(min(c[:, 1].min() for c in cs), slope.zN + dx / 2, dx)
    top = slope.surface(xg)
    cnt = np.zeros((len(zg), len(xg)))
    for c in cs:
        zs = np.interp(xg, c[:, 0], c[:, 1], left=np.nan, right=np.nan)
        cnt += (zg[:, None] >= zs) & (zg[:, None] <= top)
    return xg[0], zg[0], dx, cnt / len(results)


def run(args):
    if data.RES_YAML.exists() and not args.overwrite:
        log.fatal(f"{data.RES_YAML} exists")
    slope = model.load(cfg.slope)
    results = search.run(slope)
    if not results:
        log.fatal(f"no surfaces found for FOS = {cfg.search.FOS}")
    results = sorted(results, key=lambda x: x[1])
    labels, score, dist, coph = cluster(_samples(results))
    medoids = []
    sizes = []
    for k in np.unique(labels):
        idx = np.flatnonzero(labels == k)
        D = dist[np.ix_(idx, idx)]
        medoids.append(idx[np.argmin(D.sum(axis=1))])
        sizes.append(len(idx))
    medoids = [medoids[i] for i in np.argsort(sizes)[::-1]]
    records = [
        {"tag": "ensemble", "cluster": int(l), "eta": eta, "crack": crack, "points": p}
        for (p, eta, crack), l in zip(results, labels)
    ]
    for m in medoids:
        idx = np.flatnonzero(labels == labels[m])
        records[m]["tag"] = "medoid"
        records[m]["size"] = len(idx)
        records[m]["eta"] = np.median([results[i][1] for i in idx])
    records[0]["tag"] = "critical"
    data.dump(records, data.RES_YAML)
    data.aaigrid.write(data.COV_ASC, *coverage(slope, results))
    n = len(np.unique(labels))
    s = f"silhouette {score:.3f}" if np.isfinite(score) else "unimodal"
    log.info(f"{len(results)} surfaces, {n} clusters ({s}, cophenetic {coph:.3f}):")
    for m, j in enumerate(medoids):
        _, _, crack = results[j]
        eta = records[j]["eta"]
        s = f", crack at x = {crack:.2f}" if crack is not None else ""
        log.info(
            f"M{m + 1}: n={(labels == labels[j]).sum()}, eta={eta:.3f}{s}"
        )
    return 0
```

## src/clivus/bezier.py
```
import numpy as np
from math import comb


def arc(a, b, n, sag):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    chord = b - a
    L = np.hypot(*chord)
    h = sag * L
    r = (L * L / 4 + h * h) / (2 * h)
    m = 0.5 * (a + b)
    n_hat = np.array([chord[1], -chord[0]]) / L
    if n_hat[1] < 0:
        n_hat = -n_hat
    c = m + (r - h) * n_hat
    v0 = a - c
    v1 = b - c
    theta = np.arctan2(v0[0] * v1[1] - v0[1] * v1[0], v0[0] * v1[0] + v0[1] * v1[1])
    ts = np.linspace(0.0, 1.0, n)
    ang = ts * theta
    cs, sn = np.cos(ang), np.sin(ang)
    return c + np.column_stack([cs * v0[0] - sn * v0[1], sn * v0[0] + cs * v0[1]])


def bernstein(t, n):
    t = np.asarray(t, float)
    i = np.arange(n)
    coef = np.array([comb(n - 1, k) for k in range(n)], float)
    return coef * t[:, None] ** i * (1.0 - t[:, None]) ** (n - 1 - i)


def curve(t, p):
    p = np.asarray(p, float)
    return bernstein(t, p.shape[0]) @ p


def fit(x, p0, pN, n):
    x = np.asarray(x, float)
    p0 = np.asarray(p0, float)
    pN = np.asarray(pN, float)
    if n == 2:
        return np.vstack((p0, pN))
    t = np.linspace(0.0, 1.0, len(x))
    B = bernstein(t, n)
    Bm = B[:, 1:-1]
    rhs = x - B[:, :1] * p0 - B[:, -1:] * pN
    pmid, *_ = np.linalg.lstsq(Bm, rhs, rcond=None)
    return np.vstack((p0, pmid, pN))


def line(a, b, n):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    t = np.linspace(0.0, 1.0, n)[:, None]
    return a[None, :] + t * (b - a)[None, :]
```

## src/clivus/cli.py
```
import argparse
import sys
from pathlib import Path
from . import analysis, config, data, extract, log, test, show, u


def main(argv=None):
    p = argparse.ArgumentParser(description="search critical slip surfaces")
    p.add_argument(
        "-c",
        "--config",
        type=Path,
        default=data.CONF_TOML,
        help="path to config file",
    )
    sub = p.add_subparsers(dest="COMMAND", required=True)

    c = sub.add_parser("clean", help="delete output files")
    c.set_defaults(func=u.clean)

    e = sub.add_parser("extract", help="extract slip surface from coverage raster")
    e.add_argument(
        "THRESHOLD",
        type=float,
        nargs="+",
        help="coverage fraction (0-1); surface follows the contour at this level",
    )
    e.set_defaults(func=extract.run)

    f = sub.add_parser(
        "flip", help="horizontally mirror slope definition around its midpoint"
    )
    f.add_argument(
        "-i",
        "--in-place",
        action="store_true",
        help="overwrite SLOPE instead of writing to stdout",
    )
    f.add_argument("SLOPE", type=Path, help="slope definition file")
    f.set_defaults(func=u.flip)

    n = sub.add_parser("new", help="set up a new project directory")
    n.add_argument("DIRECTORY", type=Path, help="create project directory")
    n.set_defaults(func=u.new)

    s = sub.add_parser("search", help="search critical slip surfaces")
    s.add_argument(
        "--overwrite", action="store_true", help="overwrite existing output files"
    )
    s.set_defaults(func=analysis.run)

    sw = sub.add_parser("show", help="show slope geometry")
    sw.add_argument(
        "-b", "--below", type=float, help="lower plot limit [m]", default=0.0
    )
    sw.add_argument("--label", help="colorbar label")
    sw.add_argument("--raster", type=data.aaigrid.read, help="raster file")
    sw.add_argument("-o", "--out", type=Path, help="save to file")
    sw.add_argument(
        "-t",
        "--tags",
        nargs="+",
        help="only show surfaces with these tags (e.g. critical medoid)",
    )
    sw.add_argument("RESULTS", type=data.load, help="slip surfaces", nargs="?")
    sw.set_defaults(func=show.run)

    t = sub.add_parser("test", help="test a specific slip surface")
    t.add_argument(
        "-r",
        "--refine",
        action="store_true",
        help="nudge inadmissible surfaces to the nearest admissible one",
    )
    t.add_argument(
        "-m", "--match", type=data.load, help="results file to match against"
    )
    t.add_argument(
        "-t",
        "--tags",
        nargs="+",
        help="only match surfaces with these tags (e.g. critical medoid)",
    )
    t.add_argument("FILE", type=Path)
    t.set_defaults(func=test.run)

    args = p.parse_args(argv)
    if args.COMMAND in ["extract", "search", "show", "test"]:
        if not args.config.exists():
            log.fatal(f"config file not found: {args.config}")
        config.init(args.config)
    try:
        return args.func(args)
    except KeyboardInterrupt:
        return 1
    except Exception as e:
        log.fatal(str(e))


if __name__ == "__main__":
    sys.exit(main())
```

## src/clivus/config.py
```
import tomllib
from types import SimpleNamespace

from . import data, log


def _merge(a, b):
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(a.get(k), dict):
            _merge(a[k], v)
        else:
            a[k] = v


def _ns(d):
    return SimpleNamespace(
        **{k: _ns(v) if isinstance(v, dict) else v for k, v in d.items()}
    )


cfg = SimpleNamespace()


def init(path):
    dat = tomllib.loads(data.DEF_TOML.read_text())
    with open(path, "rb") as f:
        _merge(dat, tomllib.load(f))

    dat["slope"] = str((path.parent / dat["slope"]).resolve())
    crk = dat["search"]["crack"]
    if crk not in ["rankine", "free", "none"]:
        log.fatal(f"unknown crack mode {crk}")
    pp = dat.get("pore_pressure", {})
    if "raster" in pp:
        pp["raster"] = str((path.parent / pp["raster"]).resolve())

    cfg.__dict__.update(_ns(dat).__dict__)
```

## src/clivus/extract.py
```
import numpy as np
import sys
from . import bezier, data
from .config import cfg


def run(args):
    x0, z0, dx, r = data.aaigrid.read(data.COV_ASC)
    nz, nx = r.shape
    xc = x0 + (np.arange(nx) + 0.5) * dx
    zc = z0 + (np.arange(nz) + 0.5) * dx
    curves = []
    for th in args.THRESHOLD:
        above = r > th
        idx = np.argmax(above, axis=0)
        valid = above.any(axis=0)
        lo = np.clip(idx - 1, 0, nz - 1)
        r0 = r[lo, np.arange(nx)]
        r1 = r[idx, np.arange(nx)]
        d = r1 - r0
        t = np.zeros_like(d)
        np.divide(th - r0, d, out=t, where=d != 0)
        z = zc[lo] + t * dx
        z = np.where(idx == 0, zc[0], z)
        samples = np.column_stack((xc[valid], z[valid]))
        pts = bezier.fit(samples, samples[0], samples[-1], cfg.search.control_points)
        curves.append({"tag": "contour", "threshold": th, "points": pts})
    sys.stdout.write(data.dumps(curves))
    return 0
```

## src/clivus/hydro.py
```
GAMMA_W = 9.81


class Static:
    def __init__(self, phreatic):
        self.phreatic = phreatic

    def __call__(self, x, z):
        return GAMMA_W * max(0.0, self.phreatic(x) - z)


class Zero:
    def __call__(self, x, z):
        return 0.0
```

## src/clivus/__init__.py
```
```

## src/clivus/lem.py
```
from scipy.optimize import brentq
from numba import njit
import numpy as np

from .model import Slices

MU_ERR = (np.inf, None)


@njit(cache=True)
def _raz2(w, c, phi, u, alpha, b, xi, f):
    n = w.shape[0]
    e = np.zeros(n + 1)
    t = np.zeros(n + 1)
    for j in range(n):
        i = j + 1
        tana = np.tan(alpha[j])
        tana2 = tana * tana
        phim = np.tan(phi[j]) / f
        e[i] = (
            2.0 * t[j] * (tana - phim)
            + e[j] * (1.0 + 2.0 * tana * phim - tana2)
            + 2.0 * w[j] * xi[j] * (tana - phim)
            - b[j] * (1.0 + tana2) * (c[j] / f - u[j] * phim)
        ) / (1.0 + tana2)
        t[i] = (e[i] + e[j]) * tana - t[j] + w[j] * (1.0 - 2.0 * xi[j])
    return e, t


def razdolsky(slices, f, n_min, rtol=1e-8, _cracked=False):
    vL = slices.h[:-1]
    vR = slices.h[1:]
    hsum = vL + vR
    if np.any(hsum <= rtol):
        return MU_ERR
    xi = (vR + 2.0 * vL) / (3.0 * hsum)

    e, t = _raz2(
        slices.w,
        slices.c,
        slices.phi,
        slices.u,
        slices.alpha,
        slices.b,
        xi,
        f,
    )

    n = len(slices)
    k = np.argmax(e)
    em = e[k]
    if em <= 0 or k == n:
        return MU_ERR

    tol = rtol * em
    neg = np.flatnonzero(e[1 : k + 1] < -tol) + 1
    if neg.size and not _cracked:
        for i in neg:
            if n - i < n_min or not slices.crack[i]:
                continue
            eta, _ = razdolsky(slices[i:], f, n_min, rtol, True)
            if not np.isinf(eta):
                return eta, i

    if np.any(e[k + 1 :] < -tol):
        return MU_ERR

    if neg.size == 0:
        return 1.0 - e[-1] / em, None

    return MU_ERR


def razdolsky_(slices, n_min, rtol=1e-8):
    def func(f):
        eta, _ = razdolsky(slices, f, n_min, rtol)
        return eta - 1.0

    fs = np.linspace(0.1, 5.0, 50)
    vals = [func(f) for f in fs]

    for i in range(len(fs) - 1):
        a, b = vals[i], vals[i + 1]
        if not np.isfinite(a) or not np.isfinite(b) or a * b > 0.0:
            continue
        f = brentq(func, fs[i], fs[i + 1])
        _, crack = razdolsky(slices, f, n_min, rtol)
        return f, crack

    return MU_ERR
```

## src/clivus/log.py
```
import sys
from pathlib import Path

LOG_FILE = Path("clivus.log")


def _write(s, color="0", end="\n"):
    sys.stderr.write(f"\033[{color}m{s}\033[0m{end}")
    sys.stderr.flush()


def alert(s, end="\n"):
    _write(s, color="33", end=end)


def info(s, end="\n"):
    with open(LOG_FILE, "a") as f:
        f.write(s + end)
    _write(s, color="32", end=end)


def fatal(s):
    _write(s, color="31")
    sys.exit(1)
```

## src/clivus/__main__.py
```
from .cli import main

main()
```

## src/clivus/model.py
```
import yaml
import numpy as np
from . import hydro, log


class Material:
    def __init__(self, gamma, c, phi):
        self.gamma = gamma
        self.c = c
        self.phi = phi

    @property
    def zC(self):
        return 2.0 * self.c / self.gamma * np.tan(np.pi / 4.0 + self.phi / 2.0)


class Layer:
    def __init__(self, id, name, material):
        self.id = id
        self.name = name
        self.material = material


class Slices:
    def __init__(self, b, w, alpha, c, phi, u, h, crack):
        self.b = b
        self.w = w
        self.alpha = alpha
        self.c = c
        self.phi = phi
        self.u = u
        self.h = h
        self.crack = crack

    def __len__(self):
        return len(self.b)

    def __getitem__(self, sl):
        return Slices(
            self.b[sl],
            self.w[sl],
            self.alpha[sl],
            self.c[sl],
            self.phi[sl],
            self.u[sl],
            self.h[sl],
            self.crack[sl],
        )


class Strata:
    def __init__(self, x, z, layers):
        self.x = x
        self.z = z
        self.layers = layers

    @staticmethod
    def _band_indices(z, col):
        n = col.shape[0]
        return np.clip((col > (z - 1e-6)).sum(axis=0) - 1, 0, n - 1)

    def bands_at(self, xs):
        return np.array([np.interp(xs, self.x, r) for r in self.z])

    @property
    def gamma(self):
        return np.array([L.material.gamma for L in self.layers])

    def crackable(self, xs, zs, surf):
        col = self.bands_at(xs)
        k = self._band_indices(zs, col)
        cohesive = np.array([L.material.c > 0.0 for L in self.layers])
        above = np.cumsum(np.broadcast_to(cohesive[:, None], col.shape), axis=0)
        n = col.shape[1]
        ok = cohesive[k] & (above[k, np.arange(n)] == 1)
        zc = np.array([L.material.zC for L in self.layers])
        return ok & ((surf - zs) <= zc[k])


class Surface:
    def __init__(self, a):
        arr = np.asarray(a, dtype=float)
        assert arr.ndim == 2 and arr.shape[1] == 2
        self.x = arr[:, 0].copy()
        self.z = arr[:, 1].copy()

    def __array__(self, dtype=None):
        arr = np.column_stack((self.x, self.z))
        return np.asarray(arr, dtype=dtype)

    def __call__(self, t):
        return np.interp(t, self.x, self.z)


class Slope:
    def __init__(
        self, surface, pore_pressure, strata, loads=(), aquitard=None, water_table=None
    ):
        self.surface = surface
        self.pore_pressure = pore_pressure
        self.strata = strata
        self.loads = loads
        self.aquitard = aquitard
        self.water_table = water_table

    @property
    def x0(self):
        return self.surface.x[0]

    @property
    def xN(self):
        return self.surface.x[-1]

    @property
    def z0(self):
        return round(float(self.strata.z[-1].min()), 3)

    @property
    def zN(self):
        return self.surface.z.max()

    def _load_force(self, x):
        f = np.zeros(len(x) - 1)
        for ld in self.loads:
            if "x" in ld:
                i = np.searchsorted(x, ld["x"]) - 1
                if 0 <= i < len(f):
                    f[i] += ld["q"]
            else:
                lo = np.maximum(x[:-1], ld["x0"])
                hi = np.minimum(x[1:], ld["x1"])
                w = np.clip(hi - lo, 0.0, None)
                qlo = np.interp(lo, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
                qhi = np.interp(hi, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
                f += 0.5 * (qlo + qhi) * w
        return f

    def cut(self, slip, crack="rankine"):
        slip = np.asarray(slip, dtype=float)
        s = self.strata
        x, z = slip[:, 0], slip[:, 1]
        dx = np.diff(x)
        zb = s.bands_at(x)
        zb = np.maximum(zb, z)
        zb = np.vstack([zb, z])
        thick = zb[:-1] - zb[1:]
        seg = 0.5 * (thick[:, :-1] + thick[:, 1:]) * dx
        w = s.gamma @ seg + self._load_force(x)
        surf = self.surface(x)
        h = surf - z
        xm, zm = 0.5 * (x[:-1] + x[1:]), 0.5 * (z[:-1] + z[1:])
        col = s.bands_at(xm)
        km = s._band_indices(zm, col)
        c = np.array([s.layers[j].material.c for j in km])
        phi = np.array([s.layers[j].material.phi for j in km])
        u = np.array([self.pore_pressure(a, b - 1e-6) for a, b in zip(xm, zm)])
        if self.aquitard is not None:
            lyr = [L.id for L in s.layers]
            mask = np.asarray(km) > lyr.index(self.aquitard)
            u[mask] = 0.0
        if crack == "rankine":
            crk = s.crackable(x[:-1], z[:-1], surf[:-1])
        else:
            crk = np.full(len(dx), crack == "free")
        return Slices(
            b=dx,
            w=w,
            alpha=np.arctan2(-np.diff(z), dx),
            c=c,
            phi=phi,
            u=u,
            h=h,
            crack=crk,
        )


def _bottom(geom, x, top):
    t = geom["type"]
    if t == "bottom":
        pts = np.asarray(geom["points"], dtype=float)
        return np.interp(x, pts[:, 0], pts[:, 1])
    slope = np.tan(np.radians(geom.get("dip", 0.0)))
    ax = geom["anchor_x"]
    if t == "thickness":
        z0 = float(np.interp(ax, x, top)) - geom["value"]
    elif t == "depth":
        z0 = geom["value"]
    else:
        log.fatal(f"unknown geometry type: {t}")
    return z0 - (x - ax) * slope


def _build_pore_pressure(pp, x0, xN):
    if pp is None:
        return hydro.Zero(), None, None
    if pp["type"] == "water_table":
        wt = _water_table(pp, x0, xN)
        return hydro.Static(wt), wt, pp.get("aquitard")
    from . import data

    return (
        data.aaigrid.Sampler(pp["file"]),
        None,
        None,
    )


def _material(d):
    return Material(d["gamma"], d["c"], np.radians(d["phi"]))


def _pwl_intersections(x, f, g):
    d = f - g
    out = []
    for i in range(len(x) - 1):
        if d[i] == 0:
            out.append(float(x[i]))
        elif d[i] * d[i + 1] < 0:
            t = d[i] / (d[i] - d[i + 1])
            out.append(float(x[i] + t * (x[i + 1] - x[i])))
    if d[-1] == 0:
        out.append(float(x[-1]))
    return out


def _require(d, keys, ctx):
    missing = [k for k in keys if k not in d]
    if missing:
        log.fatal(f"{ctx}: missing required key(s) {missing}")


def _resolve_anchor(ax, start, end):
    if ax == "begin":
        return start
    if ax == "end":
        return end
    return float(ax)


def _validate(data):
    _require(data, ["surface", "base"], "config")
    _require(data["base"], ["material"], "base")
    _require(data["base"]["material"], ["gamma", "c", "phi"], "base.material")
    pp = data.get("pore_pressure")
    if pp is not None:
        _require(pp, ["type"], "pore_pressure")
        if pp["type"] == "water_table":
            if "value" not in pp and "points" not in pp:
                log.fatal("pore_pressure (water_table): needs 'value' or 'points'")
        elif pp["type"] == "raster":
            _require(pp, ["file"], "pore_pressure")
            if "aquitard" in pp:
                log.fatal("pore_pressure.aquitard: only valid with type 'water_table'")
        else:
            log.fatal(f"pore_pressure: unknown type {pp['type']!r}")
    seen = {"surface"}
    for i, L in enumerate(data.get("layers", [])):
        ctx = f"layers[{i}]"
        _require(L, ["id", "name", "above", "material", "geometry"], ctx)
        _require(L["material"], ["gamma", "c", "phi"], f"{ctx}.material")
        g = L["geometry"]
        _require(g, ["type"], f"{ctx}.geometry")
        if g["type"] == "bottom":
            _require(g, ["points"], f"{ctx}.geometry")
        elif g["type"] in ("thickness", "depth"):
            _require(g, ["anchor_x", "value"], f"{ctx}.geometry")
            ax = g["anchor_x"]
            if isinstance(ax, str) and ax not in ("begin", "end"):
                log.fatal(
                    f"{ctx}.geometry: anchor_x must be a number, 'begin', or 'end', got {ax!r}"
                )
        else:
            log.fatal(f"{ctx}.geometry: unknown type {g['type']!r}")
        if L["id"] in seen:
            log.fatal(f"{ctx}: duplicate layer id {L['id']!r}")
        if L["above"] not in seen:
            log.fatal(f"{ctx}: 'above' references unknown id {L['above']!r}")
        seen.add(L["id"])
    aq = pp.get("aquitard") if pp else None
    if aq is not None:
        if aq == "base":
            log.fatal(
                "pore_pressure.aquitard: 'base' has nothing below it; "
                "name the lowest water-bearing layer instead"
            )
        if aq not in seen:
            log.fatal(f"pore_pressure.aquitard: unknown id {aq!r}")


def _water_table(pp, x0, xN):
    if "points" in pp:
        return Surface(pp["points"])
    v = float(pp["value"])
    return Surface([[x0, v], [xN, v]])


def load(path):
    with open(path) as f:
        data = yaml.safe_load(f)
    _validate(data)
    surface = Surface(data["surface"])
    start, end = surface.x[0], surface.x[-1]
    specs = list(data.get("layers", []))
    for L in specs:
        g = L["geometry"]
        if g["type"] in ("thickness", "depth"):
            g["anchor_x"] = _resolve_anchor(g["anchor_x"], start, end)
    breaks = set(surface.x.tolist())
    for L in specs:
        g = L["geometry"]
        if g["type"] == "bottom":
            breaks.update(float(p[0]) for p in g["points"])
        else:
            breaks.add(float(g["anchor_x"]))

    def x_arr():
        return np.array(sorted(b for b in breaks if start <= b <= end))

    for _ in range(8):
        x = x_arr()
        z_surf = surface(x)
        above = [z_surf]
        bottoms = {"surface": z_surf}
        new_breaks = set(breaks)
        for L in specs:
            z_bot = _bottom(L["geometry"], x, bottoms[L["above"]])
            z_top_eff = np.vstack(above).min(axis=0)
            new_breaks.update(_pwl_intersections(x, z_top_eff, z_bot))
            bottoms[L["id"]] = z_bot
            above.append(np.minimum(z_bot, z_top_eff))
        if new_breaks == breaks:
            break
        breaks = new_breaks
    x = x_arr()
    z_surf = surface(x)
    above = [z_surf]
    bottoms = {"surface": z_surf}
    boundaries = [z_surf]
    layers = []
    for L in specs:
        z_bot = _bottom(L["geometry"], x, bottoms[L["above"]])
        z_top_eff = np.vstack(above).min(axis=0)
        z_bot_eff = np.minimum(z_bot, z_top_eff)
        boundaries.append(z_bot_eff)
        layers.append(
            Layer(id=L["id"], name=L["name"], material=_material(L["material"]))
        )
        bottoms[L["id"]] = z_bot
        above.append(z_bot_eff)
    b = data["base"]
    layers.append(
        Layer(id="base", name=b.get("name", "base"), material=_material(b["material"]))
    )
    strata = Strata(x=x, z=np.array(boundaries), layers=layers)
    loads = tuple(d.copy() for d in data.get("loads") or ())
    pp, wt, aq = _build_pore_pressure(data.get("pore_pressure"), start, end)
    return Slope(
        surface=surface,
        pore_pressure=pp,
        strata=strata,
        loads=loads,
        aquitard=aq,
        water_table=wt,
    )
```

## src/clivus/plot.py
```
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Polygon as MplPolygon
from shapely.geometry import Polygon
from shapely.ops import unary_union

from . import slip

LINESTYLES = ["--", ":", "-.", (0, (9, 3)), (0, (5, 2, 1, 2)), (0, (3, 2, 1, 2, 1, 2))]
STYLES = {
    "ensemble": dict(
        color="0.55",
        linestyle="-",
        linewidth=0.5,
        alpha=0.20,
        zorder=3,
    ),
    "medoid": dict(
        color="black",
        linestyle="cycle",
        linewidth=1.4,
        zorder=4,
    ),
    "critical": dict(
        color="#009E73",
        linestyle="-",
        linewidth=2.2,
        zorder=6,
    ),
    "reference": dict(color="#CC79A7", linestyle="-", linewidth=1.8, zorder=5),
    "match": dict(color="#E69F00", linestyle="-", linewidth=2.0, zorder=5),
    "contour": dict(color="#D55E00", linestyle=":", linewidth=1.4, zorder=4),
}
plt.rcParams["font.family"] = "monospace"


def _label_layer(ax, text, poly):
    if poly.is_empty or poly.area < 10.0:
        return

    p = poly.representative_point()
    ax.text(
        p.x,
        p.y,
        text,
        ha="center",
        va="center",
        fontsize=8,
        color="0.20",
        zorder=3,
    )


def _label(r, a):
    tag = r.get("tag")
    if tag == "ensemble":
        return None
    mag = f", A = {a:.1f} m\u00b2"
    if tag == "contour":
        return f"Thresh. > {r['threshold']:g}{mag}"
    key = "eta" if "eta" in r else "fos"
    v = r.get(key)
    if v is None:
        return tag
    sym = "\u03b7" if key == "eta" else "F"
    vs = f"{v:.3g}" if np.isfinite(v) else "\u2014"
    sz = f", N = {r['size']}" if tag == "medoid" else ""
    return f"{sym} = {vs}{sz}{mag}"


def _draw_arrow(ax, x, z0, z1):
    ax.annotate(
        "",
        xy=(x, z0),
        xytext=(x, z1),
        arrowprops=dict(arrowstyle="->", color="black", linewidth=0.75),
        zorder=6,
    )


def _band_polygons(strata, floor):
    x, z, layers = strata.x, strata.z, strata.layers
    bots = list(z[1:]) + [np.full_like(x, floor)]
    out = []
    for top, bot, L in zip(z, bots, layers):
        polys = _polygon_segments(x, top, bot)
        poly = unary_union(polys) if polys else Polygon()
        out.append((L, poly if poly.is_valid else poly.buffer(0)))
    return out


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


def _draw_polygon(ax, geom, **kw):
    if geom.is_empty:
        return
    for p in _polys(geom):
        ax.add_patch(MplPolygon(list(p.exterior.coords), closed=True, zorder=2, **kw))


def _draw_loads(ax, s, h):
    qmax = max(
        (ld.get("q", max(ld.get("q0", 0), ld.get("q1", 0))) for ld in s.loads),
        default=1.0,
    )
    for ld in s.loads:
        if "x" in ld:
            x = ld["x"]
            _draw_arrow(ax, x, s.surface(x), s.surface(x) + h * ld["q"] / qmax)
        else:
            xs = np.linspace(ld["x0"], ld["x1"], max(2, int(ld["x1"] - ld["x0"]) + 1))
            qs = np.interp(xs, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
            tops = s.surface(xs) + h * qs / qmax
            ax.plot(xs, tops, color="black", linewidth=0.75, zorder=6)
            for x, top in zip(xs, tops):
                _draw_arrow(ax, x, s.surface(x), top)


def _draw_water(ax, wt):
    ax.plot(wt.x, wt.z, color="#0072B2", linewidth=1, solid_capstyle="round", zorder=4)
    px = wt.x[0] + 0.9 * (wt.x[-1] - wt.x[0])
    pz = wt(px)
    z = 5
    ax.fill(
        [px - 0.4, px + 0.4, px],
        [pz + 0.4, pz + 0.4, pz],
        facecolor="#0072B2",
        edgecolor="#0072B2",
        linewidth=1,
        zorder=z,
    )
    ax.plot(
        [px - 0.7, px + 0.7],
        [pz - 0.3, pz - 0.3],
        color="#0072B2",
        linewidth=0.8,
        zorder=z,
    )
    ax.plot(
        [px - 0.35, px + 0.35],
        [pz - 0.6, pz - 0.6],
        color="#0072B2",
        linewidth=0.8,
        zorder=z,
    )
    ax.text(
        px,
        pz + 0.9,
        "W",
        color="#0072B2",
        ha="center",
        va="bottom",
        fontsize=9,
        fontweight="bold",
        zorder=z,
    )


def _draw_raster(ax, s, raster, label=""):
    x0, z0, dx, r = raster
    nz, nx = r.shape
    extent = [x0, x0 + nx * dx, z0, z0 + nz * dx]
    vmin, vmax = np.quantile(r, [0.02, 0.98])
    cmap = plt.get_cmap("RdYlBu_r")
    im = ax.imshow(
        r,
        extent=extent,
        origin="lower",
        cmap=cmap,
        interpolation="nearest",
        zorder=3,
        vmin=vmin,
        vmax=vmax,
    )
    clip = _clip_patch(_outline(s.strata, ax.get_ylim()[0] - 1.0), ax)
    ax.add_patch(clip)
    im.set_clip_path(clip)
    cbar = ax.figure.colorbar(im, ax=ax, format="%g")
    if label:
        cbar.set_label(label)
    return cmap(0.0)


def _outline(strata, floor):
    x, top = strata.x, strata.z[0]
    return Polygon(list(zip(x, top)) + [(x[-1], floor), (x[0], floor)])


def _polygon_segments(x, top, bot):
    EPS = 1e-12
    thick = top - bot
    n = len(x)
    polys = []
    i = 0
    while i < n:
        while i < n and thick[i] <= EPS:
            i += 1
        if i >= n:
            break
        lo = i - 1 if (i > 0 and abs(thick[i - 1]) <= EPS) else i
        j = i
        while j < n and thick[j] > EPS:
            j += 1
        hi = j if (j < n and abs(thick[j]) <= EPS) else j - 1
        if hi > lo:
            xs = x[lo : hi + 1]
            ts = top[lo : hi + 1]
            bs = bot[lo : hi + 1]
            coords = list(zip(xs, ts)) + list(zip(xs[::-1], bs[::-1]))
            poly = Polygon(coords)
            if not poly.is_empty:
                polys.append(poly)
        i = j + 1 if hi == j else j
    return polys


def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]


def _draw_slope(ax, s, below=0.0, rgba=None, labels=False):
    y0, y1 = below, s.zN
    pad = 0.04 * max(y1 - y0, 1.0)
    floor = y0 - 1.0

    bands = _band_polygons(s.strata, floor)

    for layer, poly in reversed(bands):
        kw = dict(edgecolor="black", linewidth=0.9)
        kw["facecolor"] = rgba if rgba else "white"
        _draw_polygon(ax, poly, **kw)
        if labels:
            _label_layer(ax, layer.name, poly)

    ax.plot(
        s.surface.x,
        s.surface.z,
        color="black",
        linewidth=1.6,
        solid_capstyle="round",
    )

    if s.water_table:
        _draw_water(ax, s.water_table)

    if s.loads:
        _draw_loads(ax, s, 0.12 * (s.zN - s.z0))

    ax.set_xlim(s.x0, s.xN)
    ax.set_ylim(y0, y1 + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Length [m]")
    ax.set_ylabel("Height [m]")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="0.85", linewidth=0.6)
    ax.set_axisbelow(True)


def _draw_surfaces(ax, s, surfaces):
    t = np.linspace(0, 1, 200)
    order = {"ensemble": 0}
    n_dash = 0
    for r in sorted(surfaces, key=lambda r: order.get(r.get("tag"), 1)):
        x_crack = r.get("crack")
        xy = slip.surface(t, r["points"], x_crack)
        kw = dict(STYLES.get(r.get("tag"), STYLES["reference"]))
        if kw["linestyle"] == "cycle":
            kw["linestyle"] = LINESTYLES[n_dash % len(LINESTYLES)]
            n_dash += 1
        if r.get("tag") == "contour":
            kw["color"] = plt.cm.Reds(0.4 + 0.6 * r["threshold"])
        if x_crack is not None and r.get("tag") != "ensemble":
            ax.plot(
                [x_crack, x_crack],
                [xy[0, 1], float(s.surface(x_crack))],
                color=kw["color"],
                linestyle="--",
                linewidth=max(0.8, 0.75 * kw["linewidth"]),
                alpha=0.8,
                zorder=kw["zorder"],
            )
        label = _label(r, slip.area(s.surface, xy))
        ax.plot(xy[:, 0], xy[:, 1], label=label, **kw)
    handles, _ = ax.get_legend_handles_labels()
    if 0 < len(handles) < 8:
        ax.legend()


def slope(s, below=0.0, raster=None, label="", surfaces=None):
    _, ax = plt.subplots(dpi=300, figsize=(10, 5))
    bg = None if raster is None else _draw_raster(ax, s, raster, label=label)
    _draw_slope(ax, s, below=below, rgba=bg, labels=raster is None and not surfaces)
    if surfaces:
        _draw_surfaces(ax, s, surfaces)
    return ax


def save(path):
    plt.savefig(path, dpi=300)
    plt.close()


def show():
    plt.show()
    plt.close()
```

## src/clivus/search.py
```
import numpy as np
import signal
from multiprocessing import Pool
from scipy.optimize import minimize

from . import bezier, lem
from .config import cfg
from .model import Slope


def _bez(a, b, n, s):
    if s == 0.0:
        return bezier.line(a, b, n)
    return bezier.arc(a, b, n, s)


def _init():
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def anchors(a, b):
    L = np.linalg.norm(a - b)
    N = int(np.ceil(L / cfg.search.slices.target_width))
    N = max(N, cfg.search.slices.n_min)
    N = min(N, cfg.search.slices.n_max)
    return np.linspace(0, 1, N + 1)


def candidates(slope):
    n = cfg.search.control_points
    m = cfg.search.depth.max_ratio
    sags = (0.0, 0.5 * m, m)
    surf = slope.surface
    x_end = surf.x[-1]
    min_drop = cfg.search.depth.min_drop

    x1 = surf.x[0]
    while x1 < x_end:
        x2 = x1 + cfg.search.length.min
        while x2 < x_end:
            a = np.stack([x1, surf(x1)])
            b = np.stack([x2, surf(x2)])
            if a[1] - b[1] > min_drop:
                yield anchors(a, b), tuple(_bez(a, b, n, s) for s in sags)
            x2 += cfg.search.length.step
        x1 += cfg.search.length.step


def optimize(p0, slope, ts):
    head, tail = p0[0], p0[-1]
    x0 = p0[1:-1].ravel()
    B = bezier.bernstein(ts, p0.shape[0])
    L = np.linalg.norm(head - tail)
    f = cfg.search.FOS
    max_depth = L * cfg.search.depth.max_ratio
    min_depth = L * cfg.search.depth.min_ratio
    n_min = cfg.search.slices.n_min

    t = (tail - head) / L
    n = np.array([t[1], -t[0]])

    cache = {"key": None, "xy": None, "eta": None, "crack": None}

    def curve(x):
        k = x.tobytes()
        if cache["key"] != k:
            p = np.vstack([head, x.reshape(-1, 2), tail])
            cache["xy"] = B @ p
            cache["key"] = k
            cache["eta"] = None
            cache["d"] = slope.surface(cache["xy"][:, 0]) - cache["xy"][:, 1]
        return cache["xy"]

    def eta_of(x):
        curve(x)
        if cache["eta"] is None:
            sl = slope.cut(cache["xy"], crack=cfg.search.crack)
            cache["eta"], cache["crack"] = lem.razdolsky(sl, f, n_min)
        return cache["eta"]

    def monotonic(x):
        return np.diff(curve(x)[:, 0]).min()

    def below_surface(x):
        curve(x)
        return cache["d"].min()

    def depth(x):
        curve(x)
        p = cache["xy"]
        dn = (p - head) @ n
        return np.array(
            [
                dn.max() - min_depth,
                max_depth - dn.max(),
            ]
        )

    constraints = [
        {"type": "ineq", "fun": monotonic},
        {"type": "ineq", "fun": below_surface},
        {"type": "ineq", "fun": depth},
    ]

    res = minimize(
        eta_of,
        x0,
        method="COBYQA",
        constraints=constraints,
        options={
            "initial_tr_radius": 0.5 * (min_depth + max_depth),
            "final_tr_radius": 1e-2,
            "feasibility_tol": 1e-3,
        },
    )
    eta_of(res.x)
    return np.vstack([head, res.x.reshape(-1, 2), tail]), cache["eta"], cache["crack"]


def refine(points, slope):
    ts = anchors(points[0], points[-1])
    head, tail = points[0], points[-1]
    x0 = points[1:-1].ravel()
    B = bezier.bernstein(ts, points.shape[0])
    f = cfg.search.FOS
    n_min = cfg.search.slices.n_min

    def dev(x):
        p = np.vstack([head, x.reshape(-1, 2), tail])
        sl = slope.cut(B @ p, crack=cfg.search.crack)
        eta, _ = lem.razdolsky(sl, f, n_min)
        pen = 0.0 if np.isfinite(eta) else 1e3
        return np.sum((x - x0) ** 2) + pen

    res = minimize(dev, x0, method="Nelder-Mead")
    p = np.vstack([head, res.x.reshape(-1, 2), tail])
    sl = slope.cut(B @ p, crack=cfg.search.crack)
    eta, i = lem.razdolsky(sl, f, n_min)
    x = bezier.curve(ts, p)[:, 0][i] if i is not None else None
    return p, eta, x


def solve(args):
    ts, init, slope = args
    p_opt, eta_opt, i_crack = None, np.inf, None
    for p0 in init:
        p, eta, i = optimize(p0, slope, ts)
        if eta_opt > eta:
            eta_opt = eta
            p_opt = p
            i_crack = i

    if eta_opt >= 1:
        return None

    x = None
    if i_crack is not None:
        xs = bezier.curve(ts, p_opt)[:, 0]
        x = xs[i_crack]
    return p_opt, eta_opt, x


def run(slope):
    tasks = [(ts, init, slope) for ts, init in candidates(slope)]
    with Pool(initializer=_init) as pool:
        out = [r for r in pool.map(solve, tasks) if r is not None]
    out.sort(key=lambda x: x[1])
    return out
```

## src/clivus/show.py
```
import sys
from . import data, log, model, plot, u
from .config import cfg


def run(args):
    if args.label and args.raster is None:
        log.fatal("--label requires --raster")
    surfaces = args.RESULTS or []
    if not sys.stdin.isatty():
        stdin_surfaces = []
        for line in sys.stdin:
            if line.strip():
                stdin_surfaces += data.loads(line)
        surfaces = stdin_surfaces + surfaces
    surfaces = u._select(surfaces, args.tags)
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
```

## src/clivus/slip.py
```
import numpy as np

from shapely.geometry import LineString, Point, Polygon
from shapely.ops import substring

from . import bezier


def area(surf, xy):
    xs = np.linspace(xy[0, 0], xy[-1, 0], len(xy))
    top = np.column_stack((xs, surf(xs)))
    poly = Polygon(np.vstack([top, xy[::-1]]))
    if not poly.is_valid:
        poly = poly.buffer(0)
    return abs(poly.area)


def arc(
    surf,
    n,
    c,
    r=None,
    num=100,
):
    cx, cy = c
    if r is None:
        r = cy
    line = LineString(zip(surf.x, surf.z))
    circ = Point(cx, cy).buffer(r).boundary
    pts = sorted(getattr(line.intersection(circ), "geoms", []), key=lambda p: p.x)[:2]
    if len(pts) != 2:
        raise ValueError("circle does not cut the surface twice")
    x0, z0 = pts[0].x, pts[0].y
    x1, z1 = pts[1].x, pts[1].y
    a0 = np.arctan2(z0 - cy, x0 - cx)
    a1 = np.arctan2(z1 - cy, x1 - cx)
    ang = np.linspace(a0, a1, num)
    samples = np.column_stack((cx + r * np.cos(ang), cy + r * np.sin(ang)))
    return bezier.fit(samples, samples[0], samples[-1], n)


def pwl(
    surf,
    n,
    points,
    num=100,
):
    surf = LineString(zip(surf.x, surf.z))
    sline = LineString(np.asarray(points, float))
    inter = sline.intersection(surf)
    pts = sorted(getattr(inter, "geoms", [inter]), key=lambda p: p.x)[:2]
    if len(pts) != 2:
        raise ValueError("pwl does not cut the surface twice")
    d0 = sline.project(pts[0])
    d1 = sline.project(pts[1])
    sub = substring(sline, min(d0, d1), max(d0, d1))
    ds = np.linspace(0, sub.length, num)
    samples = np.array([sub.interpolate(d).coords[0] for d in ds])
    return bezier.fit(samples, samples[0], samples[-1], n)


def surface(t, pts, crack_x):
    xy = bezier.curve(t, pts)
    if crack_x is None:
        return xy
    idx = np.argmax(xy[:, 0] >= crack_x)
    top = np.array([[crack_x, float(np.interp(crack_x, xy[:, 0], xy[:, 1]))]])
    return np.vstack([top, xy[idx:]])
```

## src/clivus/test.py
```
import numpy as np
import sys
from . import bezier, data, lem, log, model, search, slip, u
from .config import cfg


def match(pts, cands):
    dists = [np.linalg.norm(pts - c["points"], axis=1) for c in cands]
    ds = [d.mean() for d in dists]
    i = np.argmin(ds)
    return i, ds[i], dists[i].max()


def stats(sl, xy):
    head = xy[0]
    tail = xy[-1]
    L = np.linalg.norm(head - tail)
    t = (tail - head) / L
    n = np.array([t[1], -t[0]])
    dn = (xy - head) @ n
    dr = dn.max() / L
    return L, sl.b.mean(), len(sl), dr


def shape(s, ref):
    N = cfg.search.control_points
    if "arc" in ref:
        cx, cy, *r = ref["arc"]
        return slip.arc(s, N, (cx, cy), r=r[0] if r else None)
    if "pwl" in ref:
        return slip.pwl(s, N, np.reshape(ref["pwl"], (-1, 2)))
    if "points" in ref:
        return np.asarray(ref["points"])
    log.fatal(f"no shape in {ref} (use 'arc', 'pwl', or 'points')")


def run(args):
    slope = model.load(cfg.slope)
    refs = data.load(args.FILE)
    refs = u._select(refs, args.tags)
    for ref in refs:
        fos = ref.get("fos")
        points = shape(slope.surface, ref)
        spec = next(k for k in ("arc", "pwl", "points") if k in ref)
        label = f"{spec}: {data._v(ref[spec])}"
        xy = bezier.curve(search.anchors(points[0], points[-1]), points)
        cut = slope.cut(xy, crack=cfg.search.crack)
        n_min = cfg.search.slices.n_min
        if fos is not None:
            eta, crack = lem.razdolsky(cut, fos, n_min)
        else:
            eta, crack = lem.razdolsky_(cut, n_min)
        if args.refine and np.isinf(eta) and fos is not None:
            rp, reta, rx = search.refine(points, slope)
            if np.isinf(reta):
                log.alert(f"{label}: inadmissible, refine failed")
            else:
                points, eta = rp, reta
                xy = bezier.curve(search.anchors(points[0], points[-1]), points)
                cut = slope.cut(xy, crack=cfg.search.crack)
                crack = None if rx is None else int(np.argmin(np.abs(xy[:, 0] - rx)))
                log.alert(f"refined (eta={eta:.3f})")
        records = [
            {
                "tag": ref.get("tag", "reference"),
                **{k: list(ref[k]) for k in ("arc", "pwl") if k in ref},
                "fos" if fos is None else "eta": eta,
                "crack": xy[crack, 0] if crack is not None else None,
                "points": points,
            }
        ]
        s = ""
        matches = args.match or []
        if args.tags:
            matches = [r for r in matches if r["tag"] in args.tags]
        if matches:
            i, d, dmax = match(points, matches)
            s = f"\tmatch #{i + 1} d={d:.3g} m (max. d={dmax:.3g} m)"
            matches[i]["tag"] = "match"
            records.append(matches[i])
        L, mw, n, dr = stats(cut, xy)
        log.info(
            f"{label}:\n"
            f"\tL={L:.3g} m, depth={dr * L:.3g} m ({dr:.3g} L,\n"
            f"\tlimits [{cfg.search.depth.min_ratio:.3g}, {cfg.search.depth.max_ratio:.3g}] L), "
            f"{n} slices, mean width={mw:.3g} m\n" + s
        )
        sys.stdout.write(data.dumps(records))
    return 0
```

## src/clivus/u.py
```
import yaml
from . import data, log


def _flip(data):
    surface = data["surface"]
    xsum = surface[0][0] + surface[-1][0]

    def xflip(x):
        return xsum - x

    def pflip(points):
        return [[xflip(x), z] for x, z in reversed(points)]

    out = data.copy()
    out["surface"] = pflip(surface)

    if "layers" in data:
        layers = []
        for spec in data["layers"]:
            layer = spec.copy()
            geom = spec["geometry"].copy()
            if geom["type"] == "bottom":
                geom["points"] = pflip(geom["points"])
            else:
                ax = geom["anchor_x"]
                if ax == "begin":
                    geom["anchor_x"] = "end"
                elif ax == "end":
                    geom["anchor_x"] = "begin"
                else:
                    geom["anchor_x"] = xflip(ax)
                geom["dip"] = -geom.get("dip", 0.0)
            layer["geometry"] = geom
            layers.append(layer)
        out["layers"] = layers

    if "pore_pressure" in data:
        pp = data["pore_pressure"].copy()
        if pp.get("type") == "raster":
            raise ValueError("cannot flip raster pore pressure")
        if "points" in pp:
            pp["points"] = pflip(pp["points"])
        out["pore_pressure"] = pp

    if "loads" in data:
        loads = []
        for old in data["loads"]:
            load = old.copy()
            if "x" in load:
                load["x"] = xflip(load["x"])
            else:
                load["x0"], load["x1"] = xflip(load["x1"]), xflip(load["x0"])
                load["q0"], load["q1"] = load["q1"], load["q0"]
            loads.append(load)
        out["loads"] = loads

    return out


def _select(recs, tags):
    if not tags:
        return recs
    all_tags = {r.get("tag", "reference") for r in recs}
    chosen = set()
    for t in tags:
        ms = [a for a in all_tags if a.startswith(t)]
        if len(ms) != 1:
            log.fatal(f"tag '{t}' ambiguous or unknown: {ms}")
        chosen.add(ms[0])
    return [r for r in recs if r.get("tag", "reference") in chosen]


def clean(args):
    for p in data.OUTPUTS:
        p.unlink(missing_ok=True)
    log.LOG_FILE.unlink(missing_ok=True)


def new(args):
    p = args.DIRECTORY
    p.mkdir(exist_ok=True)
    (p / data.CONF_TOML).write_text(
        "\n".join(
            "#" + ln if ln[:1].isalpha() else ln
            for ln in data.DEF_TOML.read_text().splitlines()
        )
        + "\n"
    )
    (p / data.SLOPE_YAML.name).write_text(data.SLOPE_YAML.read_text())


def flip(args):
    slope = yaml.safe_load(args.SLOPE.read_text())
    text = yaml.safe_dump(
        _flip(slope),
        sort_keys=False,
        allow_unicode=True,
        default_flow_style=False,
    )
    if args.in_place:
        args.SLOPE.write_text(text)
    else:
        print(text, end="")
    return 0
```

## src/clivus/data/aaigrid.py
```
import numpy as np


def read(path):
    h = {}
    with open(path) as f:
        for _ in range(6):
            k, v = f.readline().split()
            h[k.lower()] = float(v)
        a = np.loadtxt(f)[::-1]
    return h["xllcenter"], h["yllcenter"], h["cellsize"], a


def write(path, x0, z0, r, a):
    nz, nx = a.shape
    with open(path, "w") as f:
        f.write(
            f"ncols {nx}\nnrows {nz}\n"
            f"xllcenter {x0:.4g}\nyllcenter {z0:.4g}\n"
            f"cellsize {r:.4g}\nNODATA_value -9999\n"
        )
        np.savetxt(f, a[::-1], fmt="%.4g")


class Sampler:
    def __init__(self, path, default=0.0):
        self.x0, self.z0, self.dx, self.r = read(path)
        self.default = default

    def __call__(self, x, z):
        x0, z0, dx, r, default = self.x0, self.z0, self.dx, self.r, self.default
        nz, nx = r.shape
        x1 = x0 + (nx - 1) * dx
        z1 = z0 + (nz - 1) * dx

        if x < x0 or x > x1 or z < z0 or z > z1:
            return default
        j = min((x - x0) / dx, nx - 1.001)
        i = min((z - z0) / dx, nz - 1.001)
        j0, i0 = int(j), int(i)
        dj, di = j - j0, i - i0
        return float(
            (1 - di) * (1 - dj) * r[i0, j0]
            + (1 - di) * dj * r[i0, j0 + 1]
            + di * (1 - dj) * r[i0 + 1, j0]
            + di * dj * r[i0 + 1, j0 + 1]
        )
```

## src/clivus/data/defaults.toml
```
name = ""             # Human-readable identifier for this analysis job
slope = "slope.yaml"  # Path to the slope definition file (YAML format)

[search]
FOS = 1.0             # Minimum factor of safety threshold; slip surfaces with FOS below this value are considered critical
control_points = 4    # Number of control points used to define the Bézier curve of each candidate slip surface
crack = "rankine"     # "rankine" | "free" | "none"

[search.depth]
max_ratio = 0.3       # Maximum slip surface depth as a fraction of its horizontal length
min_ratio = 0.05      # Minimum slip surface depth as a fraction of its horizontal length
min_drop = 1.0        # Minimum absolute vertical drop (in meters) required for a valid slip surface

[search.length]
min = 6.0             # Minimum horizontal extent (in meters) of a candidate slip surface
step = 1.0            # Horizontal step size (in meters) between successive slip surface starting points during search

[search.slices]
target_width = 0.15   # Target width (in meters) of each slice in the method-of-slices discretization
n_max = 100           # Maximum number of slices per slip surface
n_min = 40            # Minimum number of slices per slip surface
```

## src/clivus/data/__init__.py
```
from importlib.resources import files
from pathlib import Path
import numpy as np
import yaml

from . import aaigrid

__all__ = ["aaigrid"]

DEF_TOML = files("clivus.data").joinpath("defaults.toml")
SLOPE_YAML = files("clivus.data").joinpath("slope.yaml")
CONF_TOML = Path("clivus.toml")
RES_YAML = Path("results.yaml")
COV_ASC = Path("coverage.asc")
OUTPUTS = [COV_ASC, RES_YAML]


def _v(x):
    if isinstance(x, float):
        return f"{x:.3f}" if np.isfinite(x) else ".inf"
    if isinstance(x, (list, tuple)):
        return "[" + ", ".join(_v(float(v)) for v in x) + "]"
    return str(x)


def dumps(records):
    lines = []
    for r in records:
        meta = ", ".join(
            f"{k}: {_v(v)}" for k, v in r.items() if k != "points" and v is not None
        )
        pts = ", ".join(f"{v:.3f}" for v in np.asarray(r["points"]).flatten())
        lines.append(f"- {{{meta}, points: [{pts}]}}\n")
    return "".join(lines)


def dump(records, path):
    Path(path).write_text(dumps(records))


def loads(text):
    records = yaml.safe_load(text) or []
    for r in records:
        r.setdefault("crack", None)
        if "points" in r:
            r["points"] = np.asarray(r["points"], float).reshape(-1, 2)
    return records


def load(path):
    return loads(Path(path).read_text())
```

## src/clivus/data/slope.yaml
```
# # Slope definition file.
# All geometry uses meters. The entire definition must run left-to-right
# (x increasing); this sets the analysis direction. Right-to-left slopes
# are rejected.

# Ground surface as piecewise-linear polyline [x, z].
surface:
  - [0.0, 10.0]
  - [5.0, 10.0]
  - [10.0, 5.0]
  - [20.0, 5.0]

# Soil layers, top to bottom (optional).
# Each layer sits above 'surface' or a prior layer id.
# Geometry:
#   thickness  vertical thickness from reference; 'dip' tilts bottom,
#              'anchor_x' is the x where value is measured
#   depth      flat bottom at absolute z
#   bottom     explicit polyline
#
# anchor_x: x-location for measurement or pivot. Number, or 'begin'/'end'
# (surface first/last x).
layers:
  - id: fill
    name: "Fill"
    above: surface
    material:
      gamma: 18.0  # kN/m³
      c: 0.0       # kN/m²
      phi: 30.0    # degrees
    geometry:
      type: thickness
      value: 2.0
      dip: 0.0
      anchor_x: begin

  - id: clay
    name: "Clay"
    above: fill
    material:
      gamma: 20.0
      c: 25.0
      phi: 0.0
    geometry:
      type: depth
      value: 4.0
      anchor_x: begin
      dip: 0.0

  - id: sand
    name: "Sand"
    above: clay
    material:
      gamma: 19.5
      c: 0.0
      phi: 32.0
    geometry:
      type: bottom
      points:
        - [0.0, 2.5]
        - [10.0, 1.8]
        - [20.0, 1.0]

# Half-space below all layers. Its material is used if slips enter it.
base:
  name: "Bedrock"
  material:
    gamma: 22.0  # kN/m³
    c: 100.0     # kN/m²
    phi: 35.0    # degrees

# Pore pressure (required).
# water_table: u = gamma_w * max(0, z_water(x) - z)
#   scalar 'value' or 'points' polyline
#   'aquitard' layer id: nothing below has pressure
#
# raster: read u from Esri ASCII grid; outside grid yields 0.
pore_pressure:
  type: water_table
  value: 8.0
  aquitard: clay
#
# pore_pressure:
#   type: water_table
#   points:
#     - [0.0, 9.0]
#     - [20.0, 7.0]
#
# pore_pressure:
#   type: raster
#   file: seepage.asc

# Vertical surcharge loads (optional), downward positive.
#loads:
#  - {x: 7.0, q: 50.0}                    # point [kN/m]
#  - {x0: 0.0, x1: 5.0, q0: 20.0, q1: 40} # distributed [kN/m²], q linearly
#                                         # interpolated from x0 to x1
```

