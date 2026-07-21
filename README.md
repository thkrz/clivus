# clivus(1)

## NAME

**clivus** — search, inspect, test, and extract 2D slope slip surfaces.

## SYNOPSIS

```text
clivus [-c CONFIG] clean
clivus [-c CONFIG] extract THRESHOLD [THRESHOLD ...]
clivus [-c CONFIG] flip [-i] SLOPE
clivus [-c CONFIG] new DIRECTORY
clivus [-c CONFIG] search [--overwrite] [CONSTRAINTS]
clivus [-c CONFIG] show [-b BELOW] [--raster FILE [--label TEXT]] [-t TAG ...] [-o FILE] [RESULTS]
clivus [-c CONFIG] test [-m FILE [-t TAG ...]] [--delta DELTA] FILE
```

## DESCRIPTION

`clivus` is a command-line program for two-dimensional slope-stability and
landslide-geometry analysis. It searches admissible slip surfaces in a slope model for
conventional limit-equilibrium assessment or, from the ensemble of unstable surfaces,
for inference of buried failure geometry and approximate sliding-mass area. The latter
supports applications such as borehole targeting, landslide reconstruction, and
morphological interpretation.

The stability calculation follows Razdolsky’s force-balance method. The design factor of
safety is prescribed in advance, and the primary quantity returned for a tested surface
is the Razdolsky stability index `eta`, not a conventional limit-equilibrium factor of
safety. When needed, `clivus` can also solve for the factor of safety corresponding to
`eta = 1`.

The intended workflow is:

1. Create a project with `clivus new`.
2. Edit `clivus.toml` and `slope.yaml`.
3. Run `clivus search`.
4. Inspect the model or results with `clivus show`.
5. Use `clivus test` for specific trial surfaces.
6. Use `clivus extract` to recover surfaces from `coverage.asc`.

`search`, `show`, `extract`, and `test` require a readable config file. `clean`, `flip`,
and `new` do not.

## INSTALLATION

```bash
pip install clivus
```

## OPTIONS

`-c`, `--config` `PATH` : Use `PATH` as the job-control file. The project default is
`clivus.toml`.

## COMMANDS

### clean

Delete generated output files in the current project.

The files removed are `coverage.asc`, `results.yaml`, and `clivus.log`.

### extract THRESHOLD [THRESHOLD ...]

Extract slip-surface candidates from `coverage.asc`.

For each threshold in `0..1`, `extract` traces the corresponding contour through the
coverage field, fits a Bézier surface with the configured number of control points, and
writes the extracted surfaces to standard output.

This is intended for piping into `show` or for further inspection of surface geometry
and sliding-mass area.

### flip [-i] SLOPE

Horizontally mirror a slope definition around the midpoint of its surface extent.

Without `-i`, the transformed YAML is written to standard output. Use shell redirection
to create a new slope definition:

```bash
clivus flip slope.yaml > slope-flipped.yaml
```

`-i`, `--in-place` : Overwrite `SLOPE` instead of writing the transformed definition to
standard output.

The command mirrors the ground surface, explicit layer-bottom polylines, numerical
`anchor_x` values, sloping water-table polylines, and surcharge-load positions. It
exchanges `anchor_x: begin` with `anchor_x: end`, reverses the sign of layer `dip`, and
reverses distributed-load endpoint intensities.

Raster pore-pressure models are not supported by `flip`, because the associated raster
must also be transformed consistently. `flip` raises an error on a slope definition with
raster pore pressure. Mirror the raster separately or use a slope definition without
raster pore pressure.

### new DIRECTORY

Create a new project directory.

This is the normal starting point for a fresh analysis. It writes a commented
`clivus.toml` and a template `slope.yaml` into `DIRECTORY`.

### search [--overwrite] [CONSTRAINTS]

Search for critical slip surfaces.

`search` loads the configured slope model, runs the slip-surface search, sorts the
accepted surfaces by ascending `eta`, clusters geometrically similar surfaces, selects a
representative medoid per cluster, and writes the full tagged result set to
`results.yaml`. It also writes the coverage raster `coverage.asc`.

In `results.yaml`, every accepted surface is tagged: `ensemble` for ordinary members,
`medoid` for cluster representatives, and `critical` for the single lowest-`eta`
surface. There is no separate medoids file; medoids are the `medoid`-tagged records in
`results.yaml`.

The area of the sliding mass is shown later in `show`. `extract` recovers artificial
slip surfaces from the coverage raster so their geometry and approximate sliding-mass
area can be inspected.

`--overwrite` : Overwrite existing output files.

`CONSTRAINTS` : Optional path to a YAML file of observation constraints that
restrict the search domain to surfaces consistent with field evidence of the
failure geometry (see CONSTRAINTS FILE). If omitted, `search` runs
unconstrained over the full slope extent.

The search log reports the number of accepted surfaces, the number of clusters, a
silhouette score when clustering is nontrivial, a cophenetic coefficient for the
hierarchy, and the representative medoid surfaces. Log output is appended to
`clivus.log`.

### show [-b BELOW] [--raster FILE [--label TEXT]] [-t TAG ...] [-o FILE] [RESULTS]

Plot the slope geometry, optionally with result surfaces or a raster overlay.

If standard input is not a terminal, `show` also reads surfaces from standard input and
prepends them to any optional `RESULTS` file given on the command line.

`-b`, `--below` `FLOAT` : Set the lower plot limit in metres. Default: `0.0`.

`--raster` `FILE` : Raster file to display.

`--label` `TEXT` : Colorbar label for a raster plot. Requires `--raster`.

`-t`, `--tags` `TAG [TAG ...]` : Only show surfaces whose tag matches one of the given
tags (e.g. `critical`, `medoid`). Each tag is matched by unique prefix.

`-o`, `--out` `FILE` : Save the plot to `FILE` instead of opening an interactive window.

`RESULTS` : Optional surface-result file to overlay; `results.yaml` is the usual input.

### test [-m FILE [-t TAG ...]] [--delta DELTA] FILE

Evaluate one or more user-defined slip surfaces listed in `FILE`.

`FILE` is read as the same tagged surface format used throughout the toolchain (see
RESULT FORMAT). Each record defines one surface by one of:

- `arc: [cx, cy]` or `arc: [cx, cy, r]`
- `pwl: [x0, z0, x1, z1, ...]`
- `points: [x0, z0, x1, z1, ...]`

An optional `fos` field supplies a prescribed factor of safety for Razdolsky’s method.
In that case `test` computes the corresponding Razdolsky stability index `eta`. Without
it, `test` solves for the factor of safety at `eta = 1`.

For a prescribed `fos`, `test` automatically refines an inadmissible surface. The head
and toe remain fixed, while the internal Bézier control points are varied within local
bounds. Refinement uses the same geometric constraints and prescribed FOS as `search`
and minimises `eta`. If no admissible perturbation is found, the supplied surface remains
inadmissible.

`--delta` `FLOAT` : Maximum displacement of each coordinate of an internal Bézier
control point during automatic refinement, expressed as a fraction of the tested
surface's head-to-toe chord length. Default: `0.05`. Smaller values impose stricter
geometric similarity to the supplied surface.

`-m`, `--match` `FILE` : Results file against which each tested surface is matched.
`test` reports the nearest surface and its mean and maximum control-point distances.

`-t`, `--tags` `TAG [TAG ...]` : Restrict matching to surfaces in `--match` whose tag
matches one of the given tags. Requires `--match`. Each tag is matched by unique prefix.

Results are written to standard output in the same tagged surface format used by the
rest of the toolchain.

## METHOD

`clivus` uses Razdolsky’s force-balance formulation rather than a conventional
limit-equilibrium search in which the factor of safety is always the primary unknown.
Razdolsky’s method prescribes the mobilization factor of safety `F` in advance and
evaluates a stability index `eta`, defined as the ratio of resisting to driving action
for the right-hand segment of the sliding mass split at the peak interslice normal
force.

In the notation used by the method, the index is

\[ \eta = \frac{\Omega_m - \Omega_e}{\Omega_m} \]

where `eta > 1` indicates stability, `eta < 1` indicates instability, and `eta = 1` is
the critical state.

In `clivus`, that distinction appears directly in the implementation:

- `lem.razdolsky(...)` returns `(eta, crack)` for a prescribed factor of safety.
- `lem.razdolsky_(...)` solves for the factor of safety at `eta = 1`.
- `search` ranks accepted surfaces by ascending `eta` and keeps only those with
  `eta < 1`.
- `test` uses `eta` when a prescribed `fos` is supplied, and solves for `F` otherwise.

For practical use, this means that `results.yaml` stores an `eta` field for search
results, while `test` output without a prescribed `fos` stores the solved factor of
safety in an `fos` field instead.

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

`name` : Free-form title used, among other places, as the plot title in `show`.

`slope` : Path to the YAML slope definition, resolved relative to the config file.

### search section

`FOS` : Prescribed factor of safety used during the search. It defines the mobilization
level for Razdolsky’s method; it is not the same thing as the reported stability index
`eta`.

`control_points` : Number of control points used for the Bézier representation of
candidate or extracted slip surfaces.

`crack` : Tension-crack mode. One of `rankine`, `free`, or `none`.

### search.depth

Depth is measured perpendicular to the chord that joins a surface’s head and toe, and
the ratios below are taken relative to that **chord length** `L = |head − tail|`, not
the horizontal span.

`max_ratio` : Maximum slip depth as a fraction of the chord length.

`min_ratio` : Minimum slip depth as a fraction of the chord length.

`min_drop` : Minimum absolute vertical drop between head and toe for a valid surface.

### search.length

These parameters are measured along the horizontal (`x`) axis.

`min` : Minimum horizontal extent between the head and toe of a candidate surface.

`step` : Horizontal increment between successive head/toe positions during the search.

### search.slices

`target_width` : Target slice width for the method-of-slices discretization. The slice
count is derived from the chord length divided by this width, then clamped to
`[n_min, n_max]`.

`n_max`, `n_min` : Maximum and minimum slice counts.

## SLOPE FILE

The slope model is YAML. Coordinates are `[x, z]` pairs in metres, with `x` strictly
increasing.

`clivus` searches potential slip surfaces from left to right. Define the expected head
or crest on the left and the expected toe on the right. To analyse the opposite flank of
a ridge or pyramid, or to reuse a profile supplied in the reverse orientation, create a
mirrored slope definition with `clivus flip`.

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

`layers` are optional and are listed from top to bottom. Each layer must name what it
lies above using `above`, which must be either `surface` or the id of an earlier layer.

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

- `thickness` — bottom defined by vertical thickness below the reference above, with
  optional dip
- `depth` — bottom defined by an absolute elevation, with optional dip
- `bottom` — bottom defined explicitly by a `points` polyline

For `thickness` and `depth`, `value` and `anchor_x` are required. `anchor_x` may be
numeric, `begin`, or `end`.

### base

`base` is required. It defines the half-space beneath the explicit layers. Slip surfaces
may enter it, so its material contributes to the calculation.

### pore_pressure

`pore_pressure` is optional. When omitted, pore pressure is treated as zero everywhere.
It supports two models:

- `water_table`
- `raster`

For `water_table`, give either:

- `value` for a horizontal water table, or
- `points` for a sloping polyline.

`aquitard` is valid only with `water_table`. It names the lowest water-bearing layer;
pore pressure is forced to zero below that layer.

For `raster`, give:

- `file` — Esri ASCII grid sampled as pore pressure; points outside the grid read as
  zero.

### loads

`loads` are optional and act vertically downward.

Supported forms are:

- point load: `{x: 7.0, q: 50.0}`
- distributed load: `{x0: 0.0, x1: 5.0, q0: 20.0, q1: 40.0}`

Distributed loads vary linearly between `q0` and `q1`.

## CONSTRAINTS FILE

An optional YAML file passed as the `CONSTRAINTS` argument to `search`
restricts the admissible slip surfaces to those consistent with observed
failure geometry, such as a mapped headscarp or toe, or a borehole,
inclinometer, or trench intersection with the shear zone. Any combination of
`head`, `toe`, and `gates` may be given; at least one is required.

```yaml
head: [12.0, 15.0]
toe: 48.0
mode: depth
gates:
  - [30.0, 2.0, 4.0]
  - [36.0, 3.5, 6.0]
```

`head`, `toe` : Each is either a single number, which fixes the corresponding
anchor exactly, or a two-element `[min, max]` list, which restricts that
anchor to the given horizontal interval. Omit either key to leave that
anchor unconstrained.

`gates` : A list of `[x, lo, hi]` triples restricting the admissible slip
surface elevation at horizontal position `x` to the interval `[lo, hi]`.
Only head/toe pairs that span every gate `x` are searched. Requires `mode`.

`mode` : Interpretation of `lo`/`hi` in `gates`. `z` treats them as
elevations directly. `depth` treats them as depths below the ground surface
at each gate `x` and converts them to elevations at load time.

When gates are given, they replace the usual `search.depth.max_ratio` and
`search.depth.min_ratio` bounds on slip depth (see search.depth); admissible
depth is instead governed entirely by the gate intervals. A constraints file
with none of `head`, `toe`, or `gates` present, or with a malformed `gates`
array, is rejected with a descriptive error.

## INPUT VALIDATION

The slope loader rejects malformed models. In particular:

- `surface` and `base.material` must exist.
- `base.material` must define `gamma`, `c`, and `phi`.
- Layer IDs must be unique.
- `above` must refer to `surface` or an earlier layer.
- Geometry type must be one of `bottom`, `thickness`, or `depth`.
- `anchor_x` must be numeric, `begin`, or `end` where required.
- Pore-pressure type must be `water_table` or `raster`.
- `aquitard` is legal only for `water_table`, must name an existing layer, and may not
  be `base`.

## FILES

`clivus.toml` : Project job-control file.

`slope.yaml` : Slope geometry, materials, pore pressure, and loads.

`constraints.yaml` : Optional observation-constraint file passed to `search`
to restrict the admissible search domain (see CONSTRAINTS FILE). Not created
by `new`; write it by hand when field evidence is available.

`results.yaml` : Full accepted surface set written by `search`, with each surface tagged
`ensemble`, `medoid`, or `critical`.

`coverage.asc` : Coverage raster written by `search` and consumed by `extract`.

`clivus.log` : Search summary and other informational output. Successive runs append to
this file.

## RESULT FORMAT

`results.yaml` is a YAML sequence of surface records, one mapping per line. Each record
carries a `tag` and a flattened `points` list, plus method-dependent fields, for
example:

```text
- {tag: critical, cluster: 0, eta: 0.847, crack: 6.30, points: [x0, z0, x1, z1, ...]}
```

For normal `search` output, each record has an `eta` field holding Razdolsky’s stability
index. For `test` output without a prescribed `fos`, the record instead carries an `fos`
field holding the solved factor of safety at `eta = 1`.

Other fields that may appear:

- `cluster` — cluster index for `ensemble`/`medoid`/`critical` records.
- `size` — number of members in the cluster (medoid records). A medoid’s reported `eta`
  is the median `eta` of its cluster.
- `crack` — tension-crack position in `x`; omitted (read back as `None`) when no crack
  is present.
- `threshold` — coverage level for `contour` records produced by `extract`.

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

Run a search restricted to observed failure geometry:

```bash
clivus search constraints.yaml
```

Show the geometry:

```bash
clivus show
clivus show -o geometry.png
```

Show result surfaces:

```bash
clivus show results.yaml
```

Show only the critical and medoid surfaces:

```bash
clivus show -t critical medoid results.yaml
```

Show a pore-pressure raster:

```bash
clivus show --raster seepage.asc --label 'u [kN/m²]'
```

Plot extracted surfaces from the coverage raster:

```bash
clivus extract 0.2 0.5 0.8 | clivus show
```

Test surfaces listed in a file:

```bash
clivus test surfaces.yaml
clivus test --delta 0.03 surfaces.yaml
```

Match tested surfaces against previous results:

```bash
clivus test -m results.yaml surfaces.yaml
clivus test -m results.yaml -t critical medoid surfaces.yaml
```

## NOTES

`search` writes more than a single result list: within `results.yaml` it also marks
clustered representative (medoid) surfaces and the single critical surface, and it
derives a coverage raster from the accepted set.

`search` accepts an optional constraints file that narrows the admissible
head, toe, and slip-surface elevation ranges to those consistent with field
evidence, rather than searching the full slope extent unconstrained.

`extract` reads `coverage.asc`, not an arbitrary raster. It turns raster contours into
artificial slip surfaces so their geometry and sliding-mass area can be inspected in a
`show` plot.

`show` computes the area enclosed between each plotted slip surface and the ground
surface. The legend reports this as `A = ... m²`.

`show` can combine surfaces from a file and from standard input, which makes shell
pipelines practical.

`test` accepts arc, piecewise-linear, and explicit point-based surface definitions. For
a prescribed `fos`, it automatically attempts to refine an inadmissible surface within
the local control-point bounds set by `--delta`.

## EXIT STATUS

`0` on success.

`1` if interrupted by `SIGINT` or `Ctrl-C`.

Fatal configuration or runtime errors terminate execution with an error message.
