# CLIVUS

Reconstruct slip surfaces from sparse field evidence, and see how deep failure
can reach.

![Selborne cutting: an ensemble of unstable slip surfaces, its medoids and the observed slip surface](docs/selborne.png)

<sub>Selborne cutting (`examples/selborne`): the 116 surfaces unstable at
F = 1 that pass a toe interval and one inclinometer depth gate, their two
cluster medoids, and the observed slip surface.</sub>

CLIVUS is a command-line tool for two-dimensional limit-equilibrium slope
analysis. Instead of a single critical surface, it searches for an ensemble of
Bézier slip surfaces that are unstable at a prescribed factor of safety and
agree with what was seen in the field: a head interval (scarp), a toe interval
and depth gates from boreholes or inclinometers. The ensemble is summarised by
cluster medoids, and a second search shows how deep failure can reach.

[Install](#install) ·
[Quick start](#quick-start) ·
[How it works](#how-it-works) ·
[Commands](#commands) ·
[Project files](#project-files) ·
[Examples](#examples) ·
[Citing](#citing)

## Install

Python 3.14 or newer.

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
clivus search             # writes results.yaml
clivus show results.yaml
```

## How it works

1. Anchor pairs (head and toe) are placed on the ground surface,
   `search.length.step` apart, or within the head and toe intervals of a
   constraints file.
2. For each pair, the interior control points of a Bézier curve are optimised
   by differential evolution to minimise Razdolsky's stability index `eta` at
   the prescribed factor of safety `F` (`search.FOS`). `eta < 1` is unstable,
   `eta > 1` stable. The search needs no starting surface: it begins with
   random curves, 16 times per pair, and is repeated around the surfaces of the
   neighbouring pairs until no pair improves. The surface stays below
   ground, keeps within the depth bounds, passes every gate, and rises no
   steeper than the passive plane, π/4 − φm/2 with tan φm = tan φ / F. Below the
   crack, `x` never advances at less than 1 % of its mean rate along the curve:
   the curve nearly stops at a cusp, and `eta` there depends on the slices.
   A slice that crosses a layer boundary takes the strength of the layers in
   proportion to their share of its base. `eta` is the larger value of two
   slicings of the same curve, one in equal steps of the curve parameter and one
   with half as many slices of equal width.
3. For each pair with an unstable surface, the depth below ground is maximised in
   the same way at 16 positions between the anchors while `eta` stays below 1.
   Neighbouring pairs pass these surfaces on as well. Together they show how
   deep failure can reach at each position. They are the deepest surfaces found,
   not a guaranteed bound.
   `search.depth.deepest = false` skips this search.
4. A surface is retained if `eta < 1`. Some surfaces come back to within 1 cm of
   the ground an anchor step or more before their toe and run on as a thin film,
   which adds resistance but no mass. Such a surface is cut where it comes back,
   and the part before is retained if it is unstable and keeps the bounds on its
   own. Where two surfaces then share head and toe, to the nearest step, the one
   with the lower `eta` stays.
   The retained surfaces are clustered (average linkage, up to four clusters
   chosen by silhouette), and the medoid of each cluster is reported. The surface
   with the lowest `eta` is tagged `critical`. The deepest surfaces are neither
   cut nor clustered.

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
| `search [--overwrite] [CONSTRAINTS]` | Search the ensemble; write `results.yaml`. |
| `show [-b BELOW] [--out FILE] [RESULTS]` | Plot the slope, optionally with surfaces. `RESULTS` may be `-` for standard input. |
| `test [-d DELTA] FILE` | Evaluate given slip surfaces. |
| `area FILE` | Area of the sliding mass above each surface in `FILE`. |
| `limit RESULTS` | Print the depth of the lowest surface along the section. |
| `flip [-i] SLOPE` | Mirror a slope about the midpoint of its surface; `-i` edits in place. |

### search

`results.yaml` lists every retained surface with its `eta`, cluster and crack
position, tagged `ensemble`, `medoid` or `critical`; the deepest surfaces
follow, without cluster, tagged `deepest`. The optional `CONSTRAINTS` file
restricts the search to surfaces consistent with the field evidence (see
[Constraints file](#constraints-file)).

### test

Each record in `FILE` defines a surface by `arc: [cx, cy, r]`,
`pwl: [x0, z0, x1, z1, ...]` or Bézier control `points: [x0, z0, ...]`. With
`fos`, `test` reports `eta` at that factor of safety; without it, it solves
for the factor at `eta = 1`. A surface that is inadmissible at the given `fos`
is refined: each interior control point may move within `DELTA` times the
chord (default 0.05), and the output says so.

### limit

Prints one line per station `x`, `search.length.step` apart: `x` and the depth
below ground of the lowest surface in `RESULTS` at `x`, which a borehole there
should pass.

## Project files

| File | Content |
| --- | --- |
| `clivus.toml` | Analysis settings: `FOS`, `crack`, control points, depth, length and slice bounds. `clivus new` writes all defaults as comments. |
| `slope.yaml` | Ground surface, layers, materials, pore pressure (water table or Esri ASCII raster) and loads. Metres; `x` increases left to right. |
| `constraints.yaml` | Optional head, toe and gate bounds for `search`. |
| `results.yaml` | Surfaces written by `search`. |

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
depths below ground with `mode: depth`. The `search.depth`
bounds hold with gates as well.

## Examples

| Directory | Case |
| --- | --- |
| `examples/chicago` | Congress Street open cut, Chicago: documented slip surface in clay; toe interval and one gate. |
| `examples/selborne` | Selborne cutting stability experiment: head, toe and five inclinometer gates; pore-pressure rasters for day 184 with and without suction. |
| `examples/ullensaker` | Slope failure that started the Ullensaker quick-clay landslide: natural slope, drained strengths, pore-pressure raster from the published contours; head and toe intervals, slip surface not observed. |
| `examples/saint-vallier` | First-time slide in a river bank in Champlain clay; head and toe intervals, pore-pressure raster. |
| `examples/lesueur` | First-time slide in a river bank along a flat clay shale; seven layers, head, toe and three gates. |
| `examples/folkestone` | Reactivated coastal landslide in Gault clay, Folkestone Warren; head, toe and three gates. |
| `examples/hadleigh` | Slow landslides in an abandoned London Clay cliff; head, toe and two gates. |
| `examples/barnsdale` | Old landslide in Lias clay, 257 m long; head, toe and four gates. |
| `examples/acads1a` | ACADS problem 1(a): homogeneous frictional slope with a published Spencer solution. |

[examples/README.md](examples/README.md) describes each case, its sources and its limits.

Each has a `reference.yaml` with the documented or published surface:

```sh
cd examples/selborne
clivus test reference.yaml          # observed surface
clivus search constraints.yaml
clivus show results.yaml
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
