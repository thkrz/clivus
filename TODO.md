Classic aliasing problem. Your constraints are evaluated only at the sampled `ts` points; between samples the curve is free to misbehave.

## Why it happens

`below_surface` returns:

```python
(slope.surface(xy[:, 0]) - xy[:, 1]).max() - min_depth
```

This is `≥ 0` only at the sampled points. The Bézier curve between two adjacent sample points can bulge *above* the ground surface while both samples sit below it — especially now that control points are allowed outside the chord box and can pull the curve into sharper shapes.

The optimizer is doing its job: it found a curve that satisfies the *sampled* constraints while gaming the un-sampled gaps to lower µ.

## Fixes, in order of preference

**1. Denser sampling for constraints (simplest).** Use a finer `ts` *inside the constraint functions* than you use elsewhere:

```python
ts_fine = np.linspace(0, 1, 4 * len(ts))   # or denser

def below_surface(x):
    p  = np.vstack([head, x.reshape(-1, 2), tail])
    xy = bezier.curve(ts_fine, p)
    return (slope.surface(xy[:, 0]) - xy[:, 1]).max() - min_depth
```

This usually solves it outright. Cost: a few extra curve evaluations per constraint call, but no LEM cost.

**2. Same for `above_max_depth` and `monotonic`.** All three constraints have the same aliasing risk. Use `ts_fine` for all of them.

**3. Sufficient (not just sampled) monotonicity.** Replace the sampled `np.diff(curve(x)[:, 0]).min()` with a check on *control-point* x-differences:

```python
def monotonic(x):
    px = np.concatenate([[head[0]], x.reshape(-1, 2)[:, 0], [tail[0]]])
    return np.diff(px).min()
```

This is a *sufficient* condition for Bézier x-monotonicity (since dBₓ/dt is a Bernstein combination of consecutive Δxᵢ — non-negative if all Δxᵢ are). It's a bit stricter than necessary, but cheap, exact, and robust.

## Recommendation

Start with fix #1 alone (denser `ts` for the constraints). It addresses the actual problem — sampling — and likely makes the issue disappear without any structural change. Only add #3 if you still see folding after.

Don't try to fix this with bounds. Bounds are not the right tool, as we established.
