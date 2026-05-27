# Mental Note: Talbot–Ogden Infiltration Tool for Slope-Stability PP Rasters

## Context

This is a project idea spun out of a slope-stability cross-section pipeline (see the **Slope Cross-Section YAML Format** README). That pipeline:

- Defines a 2D slope cross-section in YAML (surface + layers + bedrock + optional pore-pressure raster).
- Builds `shapely` polygons per layer with material properties (`gamma`, `c`, `phi`).
- Accepts pore pressure as a **raster file in any rasterio/GDAL-readable format**, georeferenced in the same `(x, z)` coordinate system as the cross-section, units kPa, sampled at slice midpoints via bilinear interpolation.
- Has a method-of-slices analysis where per-slice weight is computed exactly via per-layer polygon intersections (`Σ γ_i · A_i`), while `c`, `φ`, `u` are sampled at the base midpoint.

The pore-pressure raster is the **contract** between the geometry/stability side and whatever produces the PP field. Currently we have:

- A "template" raster creator (NaN above surface, fill below).
- A hydrostatic ("fully saturated") raster creator.

The natural next step is a **physically based infiltration tool** that produces this raster from rainfall input + soil hydraulic parameters.

## The idea

Build a Python tool — pip-installable, NumPy-based, no GUI — that:

1. Takes a slope cross-section YAML (extended with hydraulic parameters per layer).
2. Takes a rainfall time series.
3. Solves **1D vertical infiltration per raster column** using the **Talbot–Ogden finite water-content method** (Talbot & Ogden 2008, and successors).
4. Writes the resulting pressure-head field directly into a GeoTIFF (or multi-band GeoTIFF for transient output), matching the cross-section's raster grid.
5. The output drops straight into the `pore_pressure.raster` slot of the existing YAML — no other changes needed.

## Why Talbot–Ogden (not Richards)

- **Unconditionally mass-conservative** (by construction — water is moved between discrete moisture-content bins).
- **Non-iterative**, no Newton-Raphson convergence issues.
- **Much faster** than Richards FV/FE solvers for 1D infiltration/redistribution.
- **1D-only** — but that's *exactly* the right abstraction for a column-wise PP raster.
- **Embarrassingly parallel**: one solver instance per raster column, trivially vectorizable in NumPy.

## Why this fills a gap

- **HYDRUS-2D**: commercial, GUI, output on FE mesh (needs resampling).
- **TRIGRS**: free, FORTRAN, but uses Iverson's analytical model — simpler physics, less flexible.
- **SUTRA / pyGIMLI / MOOSE-PorousFlow**: rigorous but heavyweight, learning curve, mesh-based.
- **LGAR-C / LGAR-Py** (NOAA OWP, Ogden's group's successor to finite water-content): closest existing thing, but oriented toward hydrologic modeling with groundwater coupling — not slope cross-sections with raster output.

There is no good Python-native, pip-installable, raster-in / raster-out tool for "rainfall → PP raster for slope stability". This would be it.

## Design sketch

```
slope-infiltration/
├── hydraulics/        # van Genuchten / Brooks-Corey water-retention + K(θ)
├── solver/            # core 1D Talbot–Ogden solver (single column)
├── columns/           # extract per-column layer stack from a CrossSection
├── driver/            # rainfall time series → time-stepped per-column runs
├── io/                # write GeoTIFF (single-band steady, multi-band transient)
└── cli/               # `slope-infiltrate cross_section.yaml --out pp.tif`
```

### YAML extensions

Per-layer hydraulic block:

```yaml
layers:
  - id: clay
    material:
      gamma: 19.2
      c: 22.0
      phi: 17.0
      hydraulic:                # new
        theta_s: 0.42
        theta_r: 0.08
        K_s: 1.0e-7             # m/s
        alpha: 1.5              # van Genuchten, 1/m
        n: 1.4
```

Rainfall + output spec (separate YAML or top-level block):

```yaml
rainfall:
  series: rain.csv              # columns: time [h], intensity [mm/h]
  duration_h: 72

infiltration_output:
  raster: pp_field.tif
  timesteps: [6, 12, 24, 48, 72]   # hours; multi-band raster
  dx: 0.25
  dz: 0.25
```

### Key design choices to revisit

- **Column extraction**: given a cross-section and an x, return an ordered 1D list of `(z_top, z_bottom, hydraulic_params)` segments. Handles pinch-outs (skip zero-thickness segments) and bedrock (treat as low-K basement or no-flow boundary).
- **Boundary conditions**: top = rainfall flux (with ponding switch when intensity > K_s_surface), bottom = free drainage or fixed head (water table). Make it configurable.
- **Output convention**: pressure head [m] or pore pressure [kPa]? — settle on kPa to match the rest of the pipeline. Above-surface cells = NaN.
- **Transient vs steady-state**: support both; multi-band GeoTIFF for transient (one band per timestep), with band metadata carrying the timestamp.
- **Parallelism**: NumPy vectorization across columns where possible; fall back to `multiprocessing.Pool` for fully independent column runs.

## Reference reading

- **Talbot & Ogden (2008)** — *Water Resources Research*, the original finite water-content method paper. ~15 pages, surprisingly simple algorithm.
- **Ogden et al. (subsequent papers)** — extensions for groundwater coupling, redistribution, lateral flow.
- **LGAR-C** — [github.com/NOAA-OWP/LGAR-C](https://github.com/NOAA-OWP/LGAR-C). Look at this first before reimplementing — might be usable directly or as reference.
- **LGAR-Py** — Python sibling.

## Starting checklist (when we pick this up)

1. Read Talbot & Ogden 2008, sketch the bin-update algorithm in pseudocode.
2. Skim LGAR-C — decide: wrap it, port it, or write fresh?
3. Implement a single-column solver with synthetic rainfall, verify mass balance.
4. Add van Genuchten / Brooks-Corey hydraulics module.
5. Wire it to the cross-section column extractor.
6. Driver loop: columns × timesteps → raster.
7. CLI + YAML extensions.
8. Validate against an analytical case (e.g. Philip's infiltration equation for a homogeneous column).

## How to resume

Feed me this note plus the cross-section README, say "let's start the Talbot–Ogden tool," and we pick up from the starting checklist.
