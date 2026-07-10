# clivus(1)

## NAME

**clivus** — search, inspect, test, and extract 2D slope slip surfaces.

## SYNOPSIS

```text
clivus [-c CONFIG] clean
clivus [-c CONFIG] init
clivus [-c CONFIG] new DIRECTORY
clivus [-c CONFIG] search [--overwrite]
clivus [-c CONFIG] show [-b BELOW] [--raster FILE [--label TEXT]] [-o FILE] [RESULTS]
clivus [-c CONFIG] extract THRESHOLD [THRESHOLD ...]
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

`search`, `show`, `extract`, and `test` require a readable config file. `init`, `new`, and `clean` do not.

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

The files removed are `coverage.asc`, `medoids.csv`, and `results.csv`.

### init

Print the packaged slope template to standard output.

This is meant for inspection or redirection into a new `slope.yaml`.

### new DIRECTORY

Create a new project directory.

This is the normal starting point for a fresh analysis.

### search

Search for critical slip surfaces.

`search` loads the configured slope model, runs the slip-surface search, sorts the accepted surfaces by ascending `eta`, writes the full result set to `results.csv`, clusters geometrically similar surfaces, writes representative medoids to `medoids.csv`, and writes the coverage raster `coverage.asc`. The area of the sliding mass is shown later in `show`, and `extract` exists so those artificial slip surfaces can be recovered from the coverage raster and inspected with their area.

`--overwrite`
: Overwrite existing output files.

The search log reports the number of accepted surfaces, the number of clusters, a silhouette score when clustering is nontrivial, a cophenetic coefficient for the hierarchy, and the representative critical or medoid surfaces.

### show

Plot the slope geometry, optionally with result surfaces or a raster overlay.

If standard input is not a terminal, `show` also reads surfaces from standard input and appends them to any optional `RESULTS` file given on the command line.

`-b`, `--below` `FLOAT`
: Display raster values below zero down to `FLOAT`. Default: `0.0`.

`--label` `TEXT`
: Colorbar label for a raster plot. Requires `--raster`.

`--raster` `FILE`
: Raster file to display.

`-o`, `--out` `FILE`
: Save the plot to `FILE` instead of opening an interactive window.

`RESULTS`
: Optional surface-result file to overlay; `results.csv` and `medoids.csv` are the usual inputs.

### extract THRESHOLD [THRESHOLD ...]

Extract slip-surface candidates from `coverage.asc`.

For each threshold in `0..1`, `extract` traces the corresponding contour through the coverage field, fits a Bézier surface with the configured number of control points, and writes the extracted surfaces to standard output.

This is intended for piping into `show` or for further inspection of the surface geometry and sliding-mass area.

### test [-r] FILE

Evaluate one or more user-defined slip surfaces listed in `FILE`.

Each nonblank line in `FILE` defines one surface in one of three forms:

- `arc:cx,cy[,r]`
- `pwl:x0,z0,x1,z1,...`
- `bez:x0,z0,x1,z1,...`

An optional `;FOS` suffix supplies a prescribed factor of safety for Razdolsky’s method. In that case `test` computes the corresponding Razdolsky stability index `eta`. Without the suffix, `test` solves for the factor of safety at `eta = 1`.

`-r`, `--refine`
: If a prescribed-FOS test yields an inadmissible surface, attempt to nudge it to the nearest admissible one.

Results are written to standard output in the same CSV-like surface format used by the rest of the toolchain. With `flip = true`, geometric input is mirrored internally and written back in the user-facing orientation.

## METHOD

`clivus` uses Razdolsky’s force-balance formulation rather than a conventional limit-equilibrium search in which the factor of safety is always the primary unknown. Razdolsky’s method prescribes the mobilization factor of safety `F` in advance and evaluates a stability index `eta`, defined as the ratio of resisting to driving action for the right-hand segment of the sliding mass split at the peak interslice normal force.

In the notation used by the paper, the index is

\[
\eta = \frac{\Omega_m - \Omega_e}{\Omega_m}
\]

where `eta > 1` indicates stability, `eta < 1` indicates instability, and `eta = 1` is the critical state. The paper explicitly distinguishes this stability index from the prescribed safety factor, which controls the mobilized shear strength along the slip line rather than being the main output of the force-balance calculation.

In `clivus`, that distinction appears directly in the implementation:

- `lem.razdolsky(...)` returns `(eta, crack)` for a prescribed factor of safety.
- `lem.razdolsky_(...)` solves for the factor of safety at `eta = 1`.
- `search` ranks accepted surfaces by ascending `eta`.
- `test` uses `eta` when a `;FOS` suffix is supplied, and solves for `F` otherwise.

For practical use, this means that `results.csv` and `medoids.csv` store the first numeric column as `eta` for search results, while ad hoc `test` output without a prescribed `;FOS` stores the solved factor of safety in that same slot.

## CONFIGURATION

The job-control file is TOML.

```toml
name = ""
slope = "slope.yaml"
flip = false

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

`flip`
: Mirror the model in x. Surface geometry, strata, water table, and loads are reflected accordingly.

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

The slope model is YAML. Coordinates are `[x, z]` pairs in meters with increasing `x` from left to right.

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

`layers` are listed from top to bottom. Each layer must name what it lies above using `above`, which must be either `surface` or the id of an earlier layer.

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

`pore_pressure` supports two models:

- `water_table`
- `raster`

For `water_table`, give either:

- `value` for a horizontal water table, or
- `points` for a sloping polyline.

`aquitard` is valid only with `water_table`. It names the lowest water-bearing layer; pore pressure is forced to zero below that layer.

For `raster`, give:

- `file` — Esri ASCII grid sampled as pore pressure; points outside the grid read as zero

### loads

`loads` are optional and act vertically downward.

Supported forms are:

- point load: `{x: 7.0, q: 50.0}`
- distributed load: `{x0: 0.0, x1: 5.0, q0: 20.0, q1: 40.0}`

Distributed loads vary linearly between `q0` and `q1`.

## INPUT VALIDATION

The slope loader rejects malformed models. In particular:

- `surface` and `base.material` must exist.
- layer ids must be unique.
- `above` must refer to `surface` or an earlier layer.
- geometry type must be one of `bottom`, `thickness`, `depth`.
- `anchor_x` must be numeric, `begin`, or `end` where required.
- pore-pressure type must be `water_table` or `raster`.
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

Write the template slope file:

```bash
clivus init > slope.yaml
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

Show medoids:

```bash
clivus show medoids.csv
```

Show a raster with a colorbar label:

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

`extract` reads `coverage.asc`, not an arbitrary raster. Its purpose is practical: it turns raster contours back into artificial slip surfaces so their geometry and sliding-mass area can be inspected in the plot.

`show` can combine surfaces from a file and from standard input, which makes shell pipelines practical.

`test` accepts arc, piecewise-linear, and explicit Bézier definitions.

Because the first numeric field in serialized output can represent either `eta` or solved `F`, the meaning depends on how the file was produced.

## EXIT STATUS

`0` on success.

`1` if interrupted by `SIGINT` or `Ctrl-C`.

Fatal configuration or runtime errors terminate execution with an error message.
