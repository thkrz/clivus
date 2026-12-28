# CLIVUS

Reconstruct slip surfaces from sparse field evidence, and see the range of
depths where failure is possible.

![Selborne cutting: an ensemble of unstable slip surfaces, its medoids and the observed slip surface](docs/selborne.png)

<sub>Selborne cutting (`examples/selborne`): the 116 surfaces unstable at
F = 1 that pass a toe interval and one inclinometer depth gate, their two
cluster medoids, and the observed slip surface. Searched for the least stable
depth only (`search.depth.levels = 0`).</sub>

CLIVUS is a command-line tool for two-dimensional limit-equilibrium slope
analysis. Instead of a single critical surface, it searches for an ensemble of
Bézier slip surfaces that are unstable at a prescribed factor of safety and
agree with what was seen in the field: a head interval (scarp), a toe interval
and depth gates from boreholes or inclinometers. The ensemble is summarised by
cluster medoids and a coverage raster, and `clivus gate` suggests where a
further depth observation would narrow it.

[Install](#install) ·
[Quick start](#quick-start) ·
[How it works](#how-it-works) ·
[Commands](#commands) ·
[Project files](#project-files) ·
[Examples](#examples) ·
[Citing](#citing)

## Install

Python 3.11 or newer.

```sh
pip install git+https://github.com/thkrz/clivus@v1.0.1
```

For development:

```sh
git clone https://github.com/thkrz/clivus
cd clivus
pip install -e .
```

Bash completion: `source bash_completion.sh`.

## Quick start

```sh
clivus new demo           # clivus.toml and a template slope.yaml
cd demo                   # edit both files
clivus search             # writes results.yaml and coverage.asc
clivus show results.yaml
```

## How it works

1. Anchor pairs (head and toe) are placed on the ground surface,
   `search.length.step` apart, or within the head and toe intervals of a
   constraints file.
2. For each pair, the interior control points of a Bézier curve are optimised
   with COBYQA to minimise Razdolsky's stability index `eta` at the prescribed
   factor of safety `F` (`search.FOS`). `eta < 1` is unstable, `eta > 1`
   stable. The surface stays below ground, keeps within the depth bounds or
   passes every depth gate, and rises no steeper than the passive plane,
   π/4 − φm/2 with tan φm = tan φ / F.
3. With `search.depth.levels = n`, the pair is searched again at `n` depths.
   The shallowest and the deepest curve that the geometry and the field
   evidence allow, whatever their stability, bound the interval (capped at
   `search.depth.max_ratio`). It is split into `n` equal bands, and `eta` is
   minimised with the largest depth below the chord held at the centre of each
   band. The retained surfaces then show the range of depths where failure is
   possible, not only the least stable depth. The default `0` skips this step;
   five levels take about four times as long.
4. A surface is retained if `eta < 1`. The retained surfaces are clustered
   (average linkage, up to four clusters chosen by silhouette), and the medoid
   of each cluster is reported. The surface with the lowest `eta` is tagged
   `critical`.
5. The coverage raster gives, for each cell, the fraction of retained surfaces
   whose sliding mass contains it.

Tension cracks follow `search.crack`: `rankine` (default) allows a crack in
the uppermost cohesive layer down to the Rankine depth, `free` at any slice
boundary, `none` nowhere.

## Commands

```
clivus [-c CONFIG] [-o KEY=VAL]... COMMAND [ARGS]...
```

`-c CONFIG` selects the config file (default `clivus.toml`). `-o KEY=VAL`
overrides a config value and can be repeated, e.g.
`-o search.crack='free' -o search.FOS=1.2`.

| Command | Purpose |
| --- | --- |
| `new DIRECTORY` | Create a project with a commented `clivus.toml` and a template `slope.yaml`. |
| `search [--overwrite] [CONSTRAINTS]` | Search the ensemble; write `results.yaml` and `coverage.asc`. |
| `show [-b BELOW] [--raster FILE [--label TEXT]] [--out FILE] [RESULTS]` | Plot the slope, optionally with surfaces or a raster. `RESULTS` may be `-` for standard input. |
| `test [-d DELTA] FILE` | Evaluate given slip surfaces. |
| `area FILE` | Area of the sliding mass above each surface in `FILE`. |
| `extract THRESHOLD...` | Trace contours of `coverage.asc` and write them as Bézier surfaces to standard output. |
| `gate [-t TOL] [--out FILE] RESULTS` | Suggest where a further depth gate would narrow the ensemble. |
| `flip [-i] SLOPE` | Mirror a slope about the midpoint of its surface; `-i` edits in place. |
| `clean` | Delete `results.yaml` and `coverage.asc`. |

### search

`results.yaml` lists every retained surface with its `eta`, cluster and crack
position, tagged `ensemble`, `medoid` or `critical`. The optional
`CONSTRAINTS` file restricts the search to surfaces consistent with the field
evidence (see [Constraints file](#constraints-file)).

### test

Each record in `FILE` defines a surface by `arc: [cx, cy, r]`,
`pwl: [x0, z0, x1, z1, ...]` or Bézier control `points: [x0, z0, ...]`. With
`fos`, `test` reports `eta` at that factor of safety; without it, it solves
for the factor at `eta = 1`. A surface that is inadmissible at the given `fos`
is refined: each interior control point may move within `DELTA` times the
chord (default 0.05), and the output says so.

### gate

Prints one line per station `x`, `search.length.step` apart: `x`, the 10–90%
spread of the surface depths at `x`, and the spread, averaged over the
section, expected to remain after a gate at `x`. The expectation takes each
surface in turn as the true one and keeps the surfaces within `TOL` (gate
half-height, default 0.5 m) of its depth at `x`. Surfaces that do not reach a
station are left out of the spread there; a gate that meets no surface keeps
the surfaces that do not reach it. `--out` plots both spreads
under the section.

Stations near the minimum of the third column form the reach where a gate is
expected to narrow this ensemble most; where to drill within it is the engineer's call. Once the
gate is in, search again and run `gate` on the new results. The suggestion
filters the existing ensemble, whereas a gated search finds new surfaces, so
it is a suggestion, not a prediction. At Selborne, a gate in the middle of the
widest gap between the observations did about as well.

```sh
clivus gate results.yaml | sort -k3n | head -3
```

## Project files

| File | Content |
| --- | --- |
| `clivus.toml` | Analysis settings: `FOS`, `crack`, control points, depth, length and slice bounds. `clivus new` writes all defaults as comments. |
| `slope.yaml` | Ground surface, layers, materials, pore pressure (water table or Esri ASCII raster) and loads. Metres; `x` increases left to right. |
| `constraints.yaml` | Optional head, toe and gate bounds for `search`. |
| `results.yaml` | Surfaces written by `search`. |
| `coverage.asc` | Coverage raster written by `search`. |

### Constraints file

Any of `head`, `toe` and `gates`, at least one:

```yaml
head: [9.6, 11.1]                  # [min, max], or a single x
toe: [26.0, 28.0]
mode: z                            # required with gates: z or depth
gates:
  - [17.26, 17.86, 1.22, 2.12]     # x_lo, x_hi, lo, hi
```

`head` and `toe` bound the anchors. A gate requires the surface to pass
between `lo` and `hi` somewhere in `[x_lo, x_hi]`: elevations with `mode: z`,
depths below ground with `mode: depth`. Gates replace the `search.depth`
bounds.

## Examples

| Directory | Case |
| --- | --- |
| `examples/chicago` | Congress Street open cut, Chicago: documented slip surface in clay; toe interval and one gate. |
| `examples/selborne` | Selborne cutting stability experiment: head, toe and five inclinometer gates; pore-pressure rasters for day 184 with and without suction. |
| `examples/acads1a` | ACADS problem 1(a): homogeneous frictional slope with a published Spencer solution. |

Each has a `reference.yaml` with the documented or published surface:

```sh
cd examples/selborne
clivus test reference.yaml          # observed surface
clivus search constraints.yaml
clivus show results.yaml
clivus extract 0.2 0.5 | clivus show -
```

`tests/tspencer.py` is an independent implementation of Spencer's method for
comparison; run without arguments, it checks ACADS 1(a) and 3(b).

## Citing

Please cite the software as given in [CITATION.cff](CITATION.cff)
(GitHub: *Cite this repository*). Version 1.0.1 is archived at
[doi:10.5281/zenodo.25255264](https://doi.org/10.5281/zenodo.25255264). A reference to the paper will follow on
publication.

## Licence

MIT, see [LICENSE](LICENSE).
