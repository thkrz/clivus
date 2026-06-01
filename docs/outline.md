Yes — I’d frame it as a **small but clear extension of the “erweiterter Ansatz”**, not as a completely new theory. That keeps continuity with the thesis logic: from single minimum-$$\mu$$ interpretation to interpretation of the full unstable set $$\{\Gamma_i:\mu_i<1\}$$. [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_e2d0a738-0809-4ea2-a41a-e64c489b135f/c617da1c-38b4-47eb-bd4b-9a4dbc7badb2/Masterarbeit_Kreuzer.pdf)

## Possible paper logic

### 1. Motivation
Start from the limitation that the minimum-$$\mu$$ slip surface alone may be misleading, especially when several unstable slip surfaces exist and the global minimum is affected by numerical artefacts or local irregularities. [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_e2d0a738-0809-4ea2-a41a-e64c489b135f/c617da1c-38b4-47eb-bd4b-9a4dbc7badb2/Masterarbeit_Kreuzer.pdf) Then argue that the unstable set itself contains additional information on plausible failure mechanisms, because similar unstable Bézier curves indicate recurring geometries of instability. [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_e2d0a738-0809-4ea2-a41a-e64c489b135f/c617da1c-38b4-47eb-bd4b-9a4dbc7badb2/Masterarbeit_Kreuzer.pdf)

### 2. Representation of unstable slip surfaces
State that each unstable slip surface $$\Gamma_i$$ is represented by its cubic Bézier control-point vector
$$
\mathbf{p}_i=(P_{i,0},P_{i,1},P_{i,2},P_{i,3}),
$$
with the same notation and admissibility criteria as in the thesis. [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_e2d0a738-0809-4ea2-a41a-e64c489b135f/c617da1c-38b4-47eb-bd4b-9a4dbc7badb2/Masterarbeit_Kreuzer.pdf) Then define the distance between two unstable slip surfaces by the mean Euclidean distance of corresponding control points, exactly as in the former similarity measure. [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_e2d0a738-0809-4ea2-a41a-e64c489b135f/c617da1c-38b4-47eb-bd4b-9a4dbc7badb2/Masterarbeit_Kreuzer.pdf)

### 3. Hierarchical grouping
Introduce hierarchical clustering on the set of unstable slip surfaces $$\{\Gamma_i:\mu_i<1\}$$, based on the control-point distance matrix. The goal is not to replace the critical slip surface, but to identify groups of geometrically similar unstable mechanisms. [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_e2d0a738-0809-4ea2-a41a-e64c489b135f/c617da1c-38b4-47eb-bd4b-9a4dbc7badb2/Masterarbeit_Kreuzer.pdf)

For the threshold, describe it as an automatically determined cut level of the dendrogram, with optional user override in the software. Keep this part pragmatic and implementation-oriented.

### 4. Representative cluster surfaces
This is where your update differs from the thesis. Instead of constructing representative surfaces from cluster centroids, define for each cluster $$C_k$$ a **medoid slip surface**
$$
\Gamma_k^\ast = \arg\min_{\Gamma_j\in C_k}\sum_{\Gamma_i\in C_k} d(\Gamma_j,\Gamma_i),
$$
i.e. the actually computed unstable slip surface with minimum total distance to all other members of the cluster.

Then justify briefly:

- the medoid is always a physically realized slip surface from the computed unstable set;
- no reconstruction from averaged control points is needed;
- admissibility is preserved automatically because the representative is one of the original valid Bézier slip surfaces.

That is a strong and clean methodological improvement over the centroid construction.

### 5. Weighted instability-density field
After the discrete representatives, introduce the continuous spatial summary. Define a Cartesian raster over the 2D section and assign each pixel crossed by $$\Gamma_i$$ a weight
$$
w_i = \max(0,1-\mu_i).
$$

Then define the normalized instability density
$$
H(\mathbf{x})=\frac{1}{\sum_i w_i}\sum_i w_i\,\chi_i(\mathbf{x}),
$$
where $$\chi_i(\mathbf{x})=1$$ if slip surface $$\Gamma_i$$ crosses the pixel containing $$\mathbf{x}$$, and $$0$$ otherwise.

This gives you a field $$H\in[0,1]$$ that can be interpreted as a normalized intensity of unstable slip-surface passage, not as a formal probability of failure. That distinction is important.

### 6. Output concept
Then frame the output as a three-level interpretation:

1. **Critical slip surface**: the conventional minimum-$$\mu$$ result.
2. **Cluster representatives**: medoid slip surfaces of the unstable clusters, representing distinct unstable mechanisms.
3. **Instability-density field**: a normalized raster showing where unstable slip surfaces concentrate spatially.

That structure is elegant because it moves from singular result, to discrete alternatives, to continuous spatial aggregation.

## Good wording for contribution

A concise contribution statement could be:

> The proposed post-processing does not replace the conventional critical slip surface, but supplements it by two additional descriptors derived from the set of unstable slip surfaces: (i) medoid representatives of geometrically similar unstable mechanisms and (ii) a normalized instability-density field based on the weighted spatial passage frequency of unstable slip surfaces. [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_e2d0a738-0809-4ea2-a41a-e64c489b135f/c617da1c-38b4-47eb-bd4b-9a4dbc7badb2/Masterarbeit_Kreuzer.pdf)

## Suggested section placement

For a paper, I would probably structure it like this:

- **2. Methodology**
  - 2.1 Cubic Bézier parameterization of slip surfaces
  - 2.2 FBM-based stability evaluation
  - 2.3 Search of unstable slip surfaces
  - 2.4 Similarity measure in control-point space
  - 2.5 Hierarchical clustering and medoid representatives
  - 2.6 Weighted instability-density field

- **3. Software implementation**
  - Automatic threshold selection, optional user override
  - Computation of medoids
  - Rasterization of weighted instability density

- **4. Case study: Congress Street excavation**
  - CSS result
  - Cluster medoids
  - Instability-density map
  - Comparison with observed failure surface

## One thing I would emphasize

I would explicitly say that this is an **interpretation layer on top of the search results**, not a replacement of FBM or of the Bézier search itself. That makes the contribution modest, robust, and easy to defend: you are not changing the equilibrium model, only extracting more information from the unstable ensemble already computed by the method. [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_e2d0a738-0809-4ea2-a41a-e64c489b135f/c617da1c-38b4-47eb-bd4b-9a4dbc7badb2/Masterarbeit_Kreuzer.pdf)

If useful, I can next turn this outline into a compact LaTeX-ready subsection draft for *Computers and Geotechnics*.
