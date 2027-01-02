# Examples

Every folder holds a complete project: `clivus.toml`, `slope.yaml`,
`reference.yaml` and, where there is field evidence, `constraints.yaml`.

```sh
cd examples/lesueur
clivus test reference.yaml          # documented surface
clivus search constraints.yaml
clivus show results.yaml
```

| Directory | Slope | Type | Slip surface | Chord length |
| --- | --- | --- | --- | --- |
| [`saint-vallier`](#saint-vallier) | river bank, Quebec, 1968 | first-time slide | vane soundings | 36 m |
| [`lesueur`](#lesueur) | river bank, Edmonton, 1963 | first-time slide | scarp, three wells, toe | 78 m |
| [`ullensaker`](#ullensaker) | stream bank, Norway, 1953 | first-time slide | not observed | 20 m |
| [`folkestone`](#folkestone) | coast, Kent, 1940 | reactivated | scarp, headings and borings | 117 m |
| [`hadleigh`](#hadleigh) | abandoned cliff, Essex, 1975 | reactivated | boreholes and trenches | 56 m |
| [`barnsdale`](#barnsdale) | valley side, Rutland, 1973 | old, marginally stable | four borings | 257 m |
| [`chicago`](#chicago) | open cut, Chicago | excavation | documented | 30 m |
| [`selborne`](#selborne) | test cutting, Hampshire | experiment | inclinometers, trenches | 18 m |
| [`acads1a`](#acads1a) | benchmark | | | |

## Natural slopes

Sections, slip surfaces and pore pressures are digitised from the figures of the
sources. Units are converted to metres and kPa, and sections are mirrored where
needed so that the slope descends to the right. Anything that is not in a source
is marked as assumed, here and in the files.

Factor of safety of the documented surface, published and with
`clivus test`:

| Surface | Published | CLIVUS |
| --- | --- | --- |
| Saint-Vallier, two circles of the authors | 1.18, 1.12 | 1.18, 1.13 |
| Saint-Vallier, observed surface | not analysed | 1.53 |
| Lesueur, partly residual strength | 1.03 | 1.06 |
| Folkestone Warren | 0.96 | index 0.96 at F = 1 |
| Hadleigh, slides 12, 8 and 5 | 1, 1, 1.00 to 1.09 | 0.89, 0.80, 1.10 |
| Barnsdale | 1 | 1.03 |

The search settings follow the size of the slope: the anchor step is 1/25 to 1/50
of the chord length, and a slide with a long flat base gets more control points.

### saint-vallier

First slide in a 14 m high river bank in sensitive Champlain clay, May 1968.

- Source: Lefebvre, G., La Rochelle, P., 1974. The analysis of two slope failures
  in cemented Champlain clays. Canadian Geotechnical Journal 11, 89–108.
  [doi:10.1139/t74-007](https://doi.org/10.1139/t74-007), Figs 14 and 15.
- Measured: slip surface (16 hand vane soundings), unit weight, strength (block
  samples), pore pressure (piezometers over one year, most critical state).
- Estimated by the authors: ground before the slide, from the adjacent ground and
  aerial photographs.
- Strength: after the peak, c = 6.9 kPa and φ = 31°. With the peak strength the
  authors get a factor of safety of 2.40.
- Search: at F = 1.2, because the published factors are 1.07 to 1.18.
- Limits: the observed surface is long and flat. With these strengths it is much
  more stable than the circles of the authors, and no surface that passes within
  0.5 m of three of the soundings is unstable at F = 1.2. `constraints.yaml`
  therefore has only the back scarp and the toe. The observed surface needs a
  deep crack: `clivus -o search.crack='free' test reference.yaml`.

### lesueur

Landslide of 3 September 1963 in a 34 m high bank of the North Saskatchewan River,
along a flat layer of bentonitic clay shale.

- Sources: Thomson, S., 1971. Analysis of a failed slope. Canadian Geotechnical
  Journal 8, 596.
  [doi:10.1139/t71-062](https://doi.org/10.1139/t71-062), Fig. 1 and Table 1. Unit
  weights from two theses of the University of Alberta:
  [Painter (1965)](https://archive.org/details/Painter1965), App. C, and
  [Pennell (1969)](https://archive.org/details/Pennell1969), Table III-1.
- Measured: scarp, three probe wells closed off by the slide, toe, strength of the
  layers, unit weight of the clay shales. The author drew the rest of the slip
  surface with the help of first analyses.
- Strength: peak, except for the outer two thirds of the flat layer, which has the
  residual strength. This is the author's own combination (F = 1.03).
  The published factor is 1.37 with the peak and 0.54 with the residual strength
  everywhere.
- Assumed: unit weights of sand and gravel (as the till) and of the coal (as the
  bedrock); pore pressure between the bench and the river; a high cohesion for the
  sandstone at the base, for which no strength is published. A thin bentonite
  band on top of the coal is left out.
- Search: at F = 1.1, because the documented surface has 1.06.

### ullensaker

Failure of a 10 m high stream bank that started the Ullensaker quick-clay
landslide, 23 December 1953.

- Source: Kenney, T.C., Drury, P., 1973. Case record of the slope failure that
  initiated the retrogressive quick-clay landslide at Ullensaker, Norway.
  Géotechnique 23, 33–47.
  [doi:10.1680/geot.1973.23.1.33](https://doi.org/10.1680/geot.1973.23.1.33),
  Figs 8 and 9.
- Measured: ground, unit weight, strength (drained triaxial tests, lower limit
  used).
- Estimated by the authors: pore pressure, from piezometers in the opposite slope.
- Limits: the slip surface was not observed. The reference holds the two circles
  between which the authors place it, F = 1 ± 0.05.

### folkestone

Section W5 of the landslide of 1940 to 1947 in Folkestone Warren: chalk and Gault
clay that moved again on an older slip surface, with a sea wall near the toe.

- Source: Hutchinson, J.N., 1969. A reconsideration of the coastal landslides at
  Folkestone Warren, Kent. Géotechnique 19, 6–38.
  [doi:10.1680/geot.1969.19.1.6](https://doi.org/10.1680/geot.1969.19.1.6),
  Fig. 21.
- Measured: slip surface at the scarp and in headings and borings, unit weight,
  residual strength of the Gault (φ = 12° to 19°), water levels in the slipped
  masses.
- Assumed by the author: toe of the slip surface, residual strength of the Lower
  Chalk (φ = 20°).
- Strength: φ = 12° for the Gault. The author needs 11.6° to 12.5° for F = 1.
- Pore pressure: the upper of the author's two estimates.
- Assumed here: a high cohesion for the Folkestone Beds at the base, for which no
  strength is published.
- Limits: the slip surface rises very steeply at the toe, where the result depends
  on the forces between the slices. `reference.yaml` therefore gives `fos: 1.0`,
  and `clivus test` reports the index.

### hadleigh

Three slow landslides on one section of an abandoned cliff in London Clay below
Hadleigh Castle, state of 1975.

- Source: Hutchinson, J.N., Gostelow, T.P., 1976. The development of an abandoned
  cliff in London Clay at Hadleigh, Essex. Philosophical Transactions of the Royal
  Society of London A 283, 557–604.
  [doi:10.1098/rsta.1976.0096](https://doi.org/10.1098/rsta.1976.0096), Fig. 24.
- Measured: ground, unit weight, highest piezometric levels of winter 1974/75, slip
  surfaces ("actual or probable") from boreholes and trenches.
- Strength: φ = 13.3° and c = 0, back-analysed by the authors on slides 8 and 12.
  Ring shear tests gave about 20 % less.
- Assumed here: the same strength everywhere, because many slip surfaces cut the
  slope. The clay below is stronger, so the depth limit is on the deep side.
- `constraints.yaml` is for slide 12.
- Limits: slides 12 and 8 come out less stable than published. The effective
  stresses in the authors' Table 5 suggest that they used lower pore pressures
  there than the line in their figure.

### barnsdale

Old landslide in Upper Lias clay in the Gwash valley, 13 m deep and 257 m long,
marginally stable, state of 1973.

- Source: Chandler, R.J., 1976. The history and stability of two Lias clay slopes in
  the upper Gwash valley, Rutland. Philosophical Transactions of the Royal Society
  of London A 283, 463–491.
  [doi:10.1098/rsta.1976.0093](https://doi.org/10.1098/rsta.1976.0093), Fig. 7.
- Measured: ground, slip surface in four borings, unit weight (17 samples), highest
  piezometric levels from March 1972 to October 1973.
- Strength: φ = 10.7° and c = 0, back-analysed by the author for F = 1. A ring
  shear test on the slip surface gave about 11 % less.
- Assumed here: the same strength below the slide, where none is published. The
  search for the deepest surfaces is off for this reason.

## Cuttings and benchmark

### chicago

Congress Street open cut, a failed excavation in clay.

- Source: Ireland, H.O., 1954. Stability analysis of the Congress Street open cut in
  Chicago. Géotechnique 4, 163–168.
  [doi:10.1680/geot.1954.4.4.163](https://doi.org/10.1680/geot.1954.4.4.163).
- Documented slip surface (circle), toe interval and one gate.

### selborne

Cutting in Gault clay, brought to failure by raising the pore pressure.

- Source: Cooper, M.R., Bromhead, E.N., Petley, D.J., Grant, D.I., 1998. The
  Selborne cutting stability experiment. Géotechnique 48, 83–101.
  [doi:10.1680/geot.1998.48.1.83](https://doi.org/10.1680/geot.1998.48.1.83).
- Head, toe and five inclinometer gates. Pore pressure of day 184 with
  (`pp_day184.asc`) and without (`pp_day184_nosuction.asc`) suction.

### acads1a

ACADS problem 1(a), a homogeneous slope without pore pressure. Source and published
factors of safety are in `slope.yaml`.
