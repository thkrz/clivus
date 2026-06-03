# clivus

**clivus** is a command-line tool for slope stability analysis. It searches for critical slip surfaces in a 2-D slope model using the method of slices, parameterising candidate surfaces as Bézier curves and evaluating their factor of safety (FOS).

## Features

- Bézier-curve-based slip surface parameterisation
- Method-of-slices stability analysis
- Multiple pore pressure models: horizontal or sloping water table, or a seepage raster (Esri ASCII grid)
- Flexible soil layering with per-layer geometry types (`thickness`, `depth`, `bottom` polyline)
- Optional surcharge loads
- Built-in clustering to identify distinct critical surfaces

## Installation

```bash
pip install clivus
```

Requires Python ≥ 3.11.

## Quick Start

### 1. Create a project directory

```bash
clivus new my_project
cd my_project
```

This creates a directory with a default `clivus.toml` configuration file and a `slope.yaml` slope definition. Use them as starting points for your own analysis.

### 2. Define your slope

Edit `slope.yaml` to describe the cross-section geometry, soil layers, pore pressure conditions, and optional loads. Print a fresh template at any time with:

```bash
clivus init
```

A minimal slope definition looks like this:

```yaml
surface:
  - [0.0, 10.0]
  - [10.0, 5.0]
  - [20.0, 5.0]

layers:
  - id: clay
    above: surface
    material:
      gamma: 20.0   # unit weight [kN/m³]
      c: 25.0       # cohesion [kN/m²]
      phi: 0.0      # friction angle [°]
    geometry:
      type: depth
      value: 4.0

base:
  name: Bedrock
  material: {gamma: 22.0, c: 100.0, phi: 35.0}

pore_pressure:
  type: water_table
  value: 8.0        # elevation [m]
```

### 3. Configure the search

Edit `clivus.toml` (or point to a custom config with `-c`) to control search parameters:

```toml
name = "my analysis"
slope = "slope.yaml"

[search]
FOS = 1.3             # surfaces below this threshold are considered critical
control_points = 6    # Bézier control points per candidate surface

[search.length]
min = 6.0
step = 1.0

[search.depth]
max_ratio = 0.33
min_ratio = 0.1
min_drop = 2.0

[search.slices]
target_width = 0.5
n_max = 100
n_min = 10
```

### 4. Run the search

```bash
clivus search
```

Use `--overwrite` to replace existing output files:

```bash
clivus search --overwrite
```

### 5. Clean up

```bash
clivus clean
```

Removes generated output files from the project directory.

## CLI Reference

```
clivus [-c CONFIG] COMMAND

Commands:
  new <dir>   Create a new project directory with default files
  init        Print a slope definition template to stdout
  search      Search for critical slip surfaces
  clean       Delete generated output files

Options:
  -c, --config PATH   Path to config file (default: clivus.toml)
```

## License

MIT — see [LICENSE](LICENSE).
