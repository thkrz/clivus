# clivus

## NAME

clivus — search, inspect, test, and extract 2D slope slip surfaces.

## SYNOPSIS

```
clivus [-c CONFIG] [-o KEY=VAL]... COMMAND [ARGS]...
```

## INSTALL

```
pip install clivus
```

## DESCRIPTION

clivus searches a slope for slip surfaces whose factor of safety falls below a
threshold. Candidates are Bézier curves optimized with COBYQA and evaluated
with Razdolsky's method of slices. Accepted surfaces are clustered and written
alongside a coverage raster.

Razdolsky's method prescribes the mobilization factor of safety `F` in advance
and reports a stability index `eta`: `eta > 1` is stable, `eta < 1` unstable,
`eta = 1` critical. `search` ranks surfaces by ascending `eta`. `test` either
computes `eta` for a given `F` or solves for `F` at `eta = 1`.

A project is a directory containing `clivus.toml` (analysis settings) and
`slope.yaml` (geometry, stratigraphy, pore pressure). Typical workflow:

1. `clivus new NAME`
2. edit `clivus.toml` and `slope.yaml`
3. `clivus search`
4. `clivus show results.yaml`
5. `clivus test` or `clivus extract` for targeted inspection

## OPTIONS

`-c`, `--config PATH` — config file. Default: `clivus.toml`. Used by `area`,
`extract`, `gate`, `search`, `show`, and `test`.

`-o`, `--option KEY=VAL` — override a config value. Repeatable, e.g.
`-o search.crack='free' -o search.FOS=1.2`.

## COMMANDS

### new DIRECTORY

Create a project directory with a commented `clivus.toml` and a template
`slope.yaml`.

### search [--overwrite] [CONSTRAINTS]

Search for critical slip surfaces. Writes `results.yaml` (surfaces tagged
`ensemble`, `medoid`, or `critical`) and the coverage raster `coverage.asc`.
The optional `CONSTRAINTS` file narrows the search to surfaces consistent with
observed geometry (see CONSTRAINTS FILE).

### show [-b BELOW] [--raster FILE [--label TEXT]] [--out FILE] [RESULTS]

Plot slope geometry, optionally with result surfaces or a raster overlay.
`RESULTS` may be `-` to read surfaces from standard input.

### test [-d DELTA] FILE

Evaluate slip surfaces listed in `FILE`. Each record must define one of
`arc: [cx, cy, r]`, `pwl: [x0, z0, ...]`, or `points: [x0, z0, ...]`. An
optional `fos` field prescribes `F`; without it, `test` solves for `F` at
`eta = 1`. Inadmissible surfaces with a prescribed `fos` are refined within
`DELTA` × chord of each interior control point (default `0.05`).

### area FILE...

Compute the sliding-mass area above each slip surface.

### extract THRESHOLD...

Trace contours at each coverage fraction from `coverage.asc` and emit them as
Bézier slip surfaces on standard output.

### gate [-t TOL] [--out FILE] RESULTS

Suggest where a further gate would narrow the ensemble in `RESULTS`. Prints
one line per station `x`, spaced `search.length.step` apart, with three
columns: `x`, the 10-90% spread of the surface depths at `x`, and the spread,
averaged over the section, expected to remain after a gate at `x`. The
expectation takes each surface in turn as the true one and keeps the surfaces
within `TOL` (gate half-height, default `0.5` m) of its depth at `x`.
`--out` plots both columns under the section.

The stations where the third column is near its minimum form the reach in
which a gate is most informative; where to drill within it is the engineer's
call. Once that gate is in, search again and run `gate` on the new results to
place the next one. Filtering is not a gated search, which finds new surfaces,
so the result is a suggestion.

### flip [-i] SLOPE

Mirror a slope about the midpoint of its surface extent. `-i` overwrites
`SLOPE` in place; otherwise the result goes to standard output.

### clean

Delete `results.yaml` and `coverage.asc`.

## FILES

`clivus.toml` — analysis settings: `FOS`, `crack`, control-point count, and
depth, length, and slice bounds.

`slope.yaml` — surface polyline, layers, materials, pore pressure, loads. All
coordinates in metres; `x` must increase left-to-right.

`constraints.yaml` — optional head/toe/gate bounds for `search`.

`results.yaml` — surfaces written by `search`.

`coverage.asc` — coverage raster written by `search`.

## CONSTRAINTS FILE

Any combination of `head`, `toe`, and `gates` may be given; at least one is
required.

```
head: [12.0, 15.0]      # [min, max] or a single number
toe: 48.0
mode: depth             # or z
gates:
  - [30.0, 2.0, 4.0]    # x, lo, hi
  - [36.0, 3.5, 6.0]
```

`head` and `toe` fix or bound the anchors. `gates` restrict the surface
elevation at the given `x`. `mode: depth` interprets `lo`/`hi` as depths below
the ground surface; `mode: z` as elevations. When `gates` are present they
replace the usual `search.depth` bounds.

## EXAMPLES

```
clivus new demo
cd demo
clivus search
clivus show results.yaml
```

```
clivus search constraints.yaml
```

```
clivus extract 0.2 0.5 | clivus show -
```

```
clivus -o search.crack='free' search
```

```
clivus gate results.yaml | sort -k3n | head -3
```
