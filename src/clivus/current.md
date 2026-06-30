Yes: I would base the color on a **derived strength index**, not on the raw material identity and not on Rocscience-like categorical geology colors. For scientific plotting, a perceptually uniform sequential colormap is the safer default, and Matplotlib explicitly recommends perceptually uniform maps such as `viridis` or `cividis` for ordered data. [matplotlib](https://matplotlib.org/stable/gallery/color/colormap_reference.html)

## Scheme

For a slope section, I would avoid rainbow-like geology palettes and instead use a single monotonic scale from **weak = warm/light** to **strong = cool/dark**, or the reverse if you prefer. `cividis` is a good conservative choice because it is perceptually uniform and color-vision-friendly; `viridis` is also a strong default. [matplotlib](https://matplotlib.org/stable/users/explain/colors/colormaps.html)

A practical geotechnical mapping is to compute a scalar “strength score” from cohesion and friction, with unit weight acting as a penalty because heavier material increases driving stress. That is not a formal strength law, but it gives a consistent ranking if your goal is visualization rather than constitutive modeling.

## Strength index

A simple index that works well in practice is:

\[
S = w_c \,\tilde c + w_\phi \,\widetilde{\tan \phi} - w_\gamma \,\tilde \gamma
\]

where each term is normalized to \([0,1]\) across the layers in the current slope. This makes the score dimensionless, prevents one parameter from dominating only because of units, and reflects the intuition that higher \(c\) and \(\phi\) strengthen a layer while higher \(\gamma\) tends to weaken stability. The Matplotlib side then just maps \(S\) through a sequential colormap. [matplotlib](https://matplotlib.org/stable/gallery/color/colormap_reference.html)

I would start with weights like:
- `wc = 0.45`
- `wphi = 0.45`
- `wgamma = 0.10`

That keeps the emphasis on shear strength and only lightly penalizes unit weight.

## Python

Minimal implementation:

```python
import numpy as np
import matplotlib as mpl

def _norm(a):
    a = np.asarray(a, dtype=float)
    lo = a.min()
    hi = a.max()
    if hi <= lo:
        return np.full_like(a, 0.5)
    return (a - lo) / (hi - lo)

def layer_strength_scores(layers, wc=0.45, wphi=0.45, wgamma=0.10):
    gamma = np.array([L.material.gamma for L in layers], dtype=float)
    c = np.array([L.material.c for L in layers], dtype=float)
    phi = np.array([L.material.phi for L in layers], dtype=float)   # radians in your model

    c_n = _norm(c)
    phi_n = _norm(np.tan(phi))
    gamma_n = _norm(gamma)

    s = wc * c_n + wphi * phi_n - wgamma * gamma_n
    return _norm(s)

def layer_colors(layers, cmap="cividis"):
    scores = layer_strength_scores(layers)
    cm = mpl.colormaps[cmap]
    return [cm(v) for v in scores], scores
```

Then if you fill polygons per layer:

```python
colors, scores = layer_colors(slope.strata.layers[:-1])  # usually skip base if desired

for layer, color in zip(slope.strata.layers[:-1], colors):
    ax.fill(xs, zs, facecolor=color, edgecolor="black", linewidth=0.8)
```

## Better labeling

I would also show a legend or colorbar labeled **relative layer strength**, not just “material.” That keeps the semantics honest, because this is a ranking metric you defined from \(c\), \(\phi\), and \(\gamma\), not a universal soil strength quantity.

If you want something less abstract, you can expose the score function explicitly in code and tune it for your use case, for example by increasing the cohesion weight for cohesive slopes or friction weight for granular slopes. Would you like a version that plugs directly into your `Slope/Strata` objects and returns a dict `{layer_id: color}`?
