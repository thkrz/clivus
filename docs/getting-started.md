# Getting Started

## Installation

```sh
pip install clivus
```

Verify:

```sh
clivus --help
```

## Concepts

A clivus project consists of two files:

- **`slope.yaml`** — the slope geometry, stratigraphy, and pore pressure model
- **`clivus.toml`** — search parameters and a reference to the YAML file

The stability analysis uses the **Razdolsky (2009)** limit-equilibrium method. For each candidate slip surface (represented as a Bézier curve), clivus propagates interslice forces analytically and returns a stability ratio **η**. η = 1 is equilibrium; η > 1 is stable; η < 1 is unstable. The factor of safety F is the value at which η = 1.

## Project setup

Create a new project directory with template files:

```sh
clivus new my-project
cd my-project
```

This writes a commented `clivus.toml`. Print a slope YAML template to start from:

```sh
clivus init > slope.yaml
```

## The Chicago example

The `examples/chicago/` directory reproduces the **Congress Street Cut** case from Razdolsky (2009), a classic Chicago clay slope with four strata and a water table following the slope profile.

### Slope definition: `chicago.yaml`

The ground surface is defined as a polyline (x, z in metres):

```yaml
surface:
  - [0.0,  16.7]
  - [10.5, 16.7]
  - [17.85, 11.0]
  - [19.85, 11.0]
  - [31.0,   2.85]
  - [40.0,   2.85]
```

Four layers sit below the surface, each defined by `above` (the id of the boundary it lies beneath), material parameters, and a geometry type. Here `thickness` means a horizontal layer of constant depth anchored at `anchor_x`:

```yaml
layers:
  - id: fill
    name: Sand and miscellaneous fill
    above: surface
    material: {gamma: 17.28, c: 0.0,  phi: 30.0}
    geometry:  {type: thickness, value: 3.35, anchor_x: 0.0}

  - id: upper_clay
    name: Stiff gritty blue clay
    above: fill
    material: {gamma: 20.75, c: 50.77, phi: 0.0}
    geometry:  {type: thickness, value: 4.35, anchor_x: 0.0}

  - id: middle_clay
    name: Medium gritty blue clay
    above: upper_clay
    material: {gamma: 20.11, c: 29.69, phi: 0.0}
    geometry:  {type: thickness, value: 6.0,  anchor_x: 0.0}

  - id: lower_clay
    name: Medium gritty blue clay
    above: middle_clay
    material: {gamma: 20.11, c: 37.36, phi: 0.0}
    geometry:  {type: thickness, value: 3.0,  anchor_x: 0.0}

base:
  name: Stiff to very stiff gritty blue clay
  material: {gamma: 28.45, c: 500.0, phi: 0.0}
```

The pore pressure follows the slope as a water table. The `aquitard` key means pore pressure is zeroed below `lower_clay`:

```yaml
pore_pressure:
  type: water_table
  points:
    - [0.0,  14.5]
    - [13.34, 14.5]
    - [17.85, 11.0]
    - [40.0,   2.85]
  aquitard: lower_clay
```

### Config: `clivus.toml`

```toml
name  = "Chicago Congress Street Cut"
slope = "chicago.yaml"

[search]
FOS            = 1.5
control_points = 4
```

All `[search.length]`, `[search.depth]`, and `[search.slices]` keys are optional — the defaults are used when commented out.

## Running the search

From the project directory:

```sh
cd examples/chicago
clivus search
```

This writes three output files:

| File | Contents |
|---|---|
| `results.csv` | All critical slip surfaces found (η, crack_x, control points) |
| `medoids.csv` | Representative surfaces per cluster |
| `dens.asc` | ESRI ASCII raster of slip surface density |

Clean generated files with:

```sh
clivus clean
```

## Visualising results

Plot the slope geometry with the critical surfaces:

```sh
clivus show medoids.csv
```

Save to a file instead:

```sh
clivus show medoids.csv -o chicago.png
```

Overlay the density raster:

```sh
clivus show --raster dens.asc --label "Slip density" medoids.csv -o chicago_dens.png
```

## Testing a specific surface

The file `s_crit.sh` reproduces the critical circular arc from Liang (1999) at F = 1.152 to verify against the published result:

```sh
clivus test --slip arc:29.25,19.5,19.812 -f 1.152
```

The `--slip` argument accepts three formats:

| Format | Description |
|---|---|
| `arc:cx,cz[,r]` | Circular arc; r is optional (fitted to slope endpoints if omitted) |
| `polyline:x1,z1,x2,z2,...` | Piecewise-linear surface |
| `bez:x1,z1,...` | Raw Bézier control points |

Omit `-f` to solve for the FOS at which η = 1:

```sh
clivus test --slip arc:29.25,19.5,19.812
```

Output is a single CSV row: `eta, crack_x, cp1_x, cp1_z, ...`
