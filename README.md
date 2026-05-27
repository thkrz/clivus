# Slope Cross-Section YAML Format (v2.1)

A YAML spec for defining 2D slope cross-sections (surface + stratigraphic
layers + bedrock) for slope-stability calculations. Parsed by
`slopecs.load()` into a `Slope` object — a direct in-memory mirror of the
YAML, with each layer represented as a `shapely` polygon.

The slope YAML describes the **physical slope only**: geometry and material
properties. Pore pressure, analysis method, slip-surface search, surface
loads — all of these are *run-time* concerns and live in a separate run
configuration file (not specified here).

## Coordinate system

- **`x`** — horizontal coordinate (m), increasing to the right.
- **`z`** — vertical coordinate (m, **elevation**), increasing upward.
- All coordinates are absolute. No implicit datum.

## Units

| Quantity                     | Unit  |
|------------------------------|-------|
| length `x`, `z`, thicknesses | m     |
| unit weight `gamma`          | kN/m³ |
| cohesion `c`                 | kPa   |
| friction angle `phi`         | °     |
| dip angle                    | °     |
| saturated conductivity `K_s` | m/s   |
| van Genuchten `alpha`        | 1/m   |
| water contents `theta_*`     | —     |

## Top-level structure

```yaml
surface: [...]            # required
layers:  [...]            # required, ordered top-down
bedrock: {...}            # optional
```

That's the entire top level. No `pore_pressure`, no `rainfall`, no `output`.

## `surface`

Polyline of `[x, z]` points, ordered by increasing `x`. The horizontal extent
(`x_min`..`x_max`) is inferred from the surface and defines the model's
horizontal range — all layer polygons are clipped to it.

```yaml
surface:
  - [0.0, 12.4]
  - [8.0, 12.1]
  - [15.0, 10.0]
  - [22.0, 8.2]
```

Outside `[x_min, x_max]`, surface elevation is extrapolated as constant; only
the range is rendered.

## `layers`

Top-down list. Each entry defines its **bottom boundary** only; the top is
implicitly the bottom of the layer above (or the surface itself).

```yaml
- id: <string>
  above: <layer-id|surface>
  material:
    gamma: <float>
    c:     <float>
    phi:   <float>
    hydraulic:                 # optional
      theta_s: <float>
      theta_r: <float>
      theta_i: <float>
      K_s:     <float>
      alpha:   <float>
      n:       <float>
  geometry:
    type: <thickness|depth|bottom>
    ...
```

### `material.hydraulic` (optional)

Van Genuchten / Mualem parameters plus an initial water content. These are
**intrinsic soil properties** and live with the slope; whether they are
ever used depends on the analysis run.

| Field     | Meaning                                    |
|-----------|--------------------------------------------|
| `theta_s` | Saturated volumetric water content         |
| `theta_r` | Residual volumetric water content          |
| `theta_i` | Initial volumetric water content at t = 0  |
| `K_s`     | Saturated hydraulic conductivity [m/s]     |
| `alpha`   | Van Genuchten α [1/m]                      |
| `n`       | Van Genuchten n [—]                        |

Validated at load time: `theta_r ≤ theta_i ≤ theta_s` and `n > 1`.

### Geometry types

#### 1. `thickness` — straight line, thickness below the layer above

```yaml
geometry:
  type: thickness
  value: 2.0           # thickness [m] at anchor_x
  dip: 0.0             # ° (positive = down to the right)
  anchor_x: 0.0
```

#### 2. `depth` — straight line at an absolute elevation

```yaml
geometry:
  type: depth
  value: 6.0           # absolute z-elevation [m] at anchor_x
  dip: 8.0
  anchor_x: 10.0
```

> Despite the name, `value` is an **absolute elevation**, not a depth below
> surface. Naming is historical.

#### 3. `bottom` — explicit `[x, z]` points

```yaml
geometry:
  type: bottom
  points:
    - [0.0, 6.0]
    - [8.0, 5.4]
    - [14.0, 4.8]
    - [22.0, 4.5]
```

Constant extrapolation outside the bottoms's x-range.

### Pinch-outs

If a layer's bottom rises above its top, the layer's polygon has zero area
there (and may split into a `MultiPolygon`). The layer below transparently
takes over: its effective top is the lowest of all boundaries above it.

### Dip sign convention

Positive dip = boundary slopes **downward to the right** (z decreases as x
increases). `dip: 0` = horizontal.

## `bedrock` (optional)

Implicit half-space below the deepest layer. Material only — no polygon.

```yaml
bedrock:
  material:
    gamma: 22.0
    c: 50.0
    phi: 35.0
    hydraulic:           # optional; same fields as for layers
      theta_s: 0.05
      theta_r: 0.01
      theta_i: 0.03
      K_s: 1.0e-10
      alpha: 0.5
      n: 1.2
```

## Complete example

```yaml
surface:
  - [0.0, 12.4]
  - [8.0, 12.1]
  - [15.0, 10.0]
  - [22.0, 8.2]

layers:
  - id: fill
    above: surface
    material:
      gamma: 18.5
      c: 5.0
      phi: 28.0
      hydraulic:
        theta_s: 0.40
        theta_r: 0.05
        theta_i: 0.12
        K_s: 1.0e-5
        alpha: 3.0
        n: 1.6
    geometry: {type: thickness, value: 2.0, dip: 0.0, anchor_x: 0.0}

  - id: clay
    above: fill
    material:
      gamma: 19.2
      c: 22.0
      phi: 17.0
      hydraulic:
        theta_s: 0.42
        theta_r: 0.08
        theta_i: 0.18
        K_s: 1.0e-7
        alpha: 1.5
        n: 1.4
    geometry: {type: depth, value: 6.0, dip: 8.0, anchor_x: 10.0}

  - id: sand
    above: clay
    material:
      gamma: 20.0
      c: 2.0
      phi: 31.0
    geometry:
      type: bottom
      points: [[0.0, 6.0], [8.0, 5.4], [14.0, 4.8], [22.0, 4.5]]

bedrock:
  material:
    gamma: 22.0
    c: 50.0
    phi: 35.0
```

## Object model

The `Slope` object is a one-to-one descriptive image of the YAML.

```python
slope.surface             # np.ndarray of shape (N, 2)
slope.layers              # dict[str, Layer], ordered top-down
slope.bedrock             # Bedrock | None
slope.x_min, slope.x_max  # properties, inferred from surface

Layer.material            # Material(gamma, c, phi, hydraulic | None)
Layer.polygon             # shapely Polygon | MultiPolygon

Material.hydraulic        # Hydraulic(theta_s, theta_r, theta_i, K_s, alpha, n)
                          # or None
```

## Method-of-slices integration

A slip-surface polyline defines slice edges; per slice, weight is computed
exactly via per-layer polygon intersections `Σ γ_i · A_i` (with
bedrock = `slice − ⋃ layers`); `c`, `φ` are sampled at the midpoint of the
slice base, with z nudged just below the slip surface. Pore-pressure
sampling, if needed, is supplied by the caller as a `(x, z) -> kPa`
callable — see `slopeslice`.

## Conceptual summary

A `Slope` is a **surface polyline** (top) and a stack of **layers** defined
top-down. Each layer specifies only its **bottom boundary**. Tilted
boundaries use `dip` (degrees, positive = down to the right) about an
`anchor_x`. Layers can pinch out. Below the deepest layer lies an implicit
**bedrock** half-space with material properties only. Each material may
carry **hydraulic** parameters as intrinsic soil properties. The YAML
describes the slope and nothing else; run-time concerns (pore pressure,
analysis method, slip-surface search, loads) live in a separate run
configuration file.

---

## Roadmap note (for future sessions)

This README intentionally **does not specify** the run-config file or any
analysis/infiltration tooling. Those will be added later as separate
packages reading separate YAMLs. Open items at the time of writing:

- **Run-config YAML** — file that ties together a slope, a pore-pressure
  source (raster or none, with simulation deferred), a method-of-slices
  configuration (Fellenius / Bishop / Janbu / …), a slip-surface search
  policy (single / grid / Monte Carlo), and optional surface loads
  (point / line).
- **Surface loads** — to be specified in the run-config, not the slope
  YAML. Two kinds anticipated: vertical point loads `(x, P)` in kN/m, and
  distributed line loads `(x_from, x_to, q)` in kPa.
- **Pore-pressure simulation (Talbot–Ogden / LGAR)** — deferred. When
  picked up, it will be a standalone package that consumes the slope's
  `hydraulic` blocks plus a rainfall spec from the run-config and writes
  a raster. The slope YAML does not need to change to accommodate it.
- **Monte Carlo slip-surface search** — `slopeslice` currently uses
  `shapely` per-slice intersections. For MC the plan is to add a
  PWL-vectorized fast path (no Fortran needed initially); Fortran/Cython
  only if benchmarks demand it.

A new chat can resume work by loading this README plus the existing
`slopecs` and `slopeslice` packages; nothing else is required.
