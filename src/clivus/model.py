from dataclasses import dataclass
import yaml
import numpy as np
from . import hydro


@dataclass(frozen=True)
class Material:
    """Mohr-Coulomb soil material parameters.

    Attributes:
        gamma: unit weight [kN/m³].
        c:     cohesion [kN/m²].
        phi:   friction angle [rad].
    """

    gamma: float
    c: float
    phi: float

    @property
    def zC(self) -> float:
        """Theoretical tension crack depth [m] after Rankine.

        z_c = 2c / (γ · tan(45° + φ/2))
        """
        return 2.0 * self.c / (self.gamma * np.tan(np.pi / 4.0 + self.phi / 2.0))


@dataclass(frozen=True)
class Layer:
    """A named soil layer with associated material properties.

    Attributes:
        id:       unique identifier string used to reference this layer.
        name:     human-readable label used in plots and output.
        material: Mohr-Coulomb parameters for this layer.
    """

    id: str
    name: str
    material: Material


@dataclass(frozen=True)
class Slices:
    """Per-slice arrays for a method-of-slices stability analysis.

    All arrays have length n (number of slices).

    Attributes:
        b:        slice width [m].
        w:        slice weight per unit width [kN/m].
        alpha:    base inclination angle [rad], positive uphill.
        c:        cohesion at slice base [kN/m²].
        phi:      friction angle at slice base [rad].
        u:        pore water pressure at slice base [kN/m²].
        h:        height from slice base to ground surface [m].
        in_crack: True where the slice base lies within the tension crack zone.
    """

    b: np.ndarray
    w: np.ndarray
    alpha: np.ndarray
    c: np.ndarray
    phi: np.ndarray
    u: np.ndarray
    h: np.ndarray
    in_crack: np.ndarray

    def __len__(self):
        return len(self.b)

    def __getitem__(self, sl):
        return Slices(
            self.b[sl],
            self.w[sl],
            self.alpha[sl],
            self.c[sl],
            self.phi[sl],
            self.u[sl],
            self.h[sl],
            self.in_crack[sl],
        )


@dataclass(frozen=True)
class Strata:
    """Discretised layer stack along a common x-axis.

    Attributes:
        x:      x-coordinates of the column grid [m].
        z:      (n_layers, len(x)) array of layer boundary elevations [m],
                ordered top to bottom; z[0] is the ground surface.
        layers: list of Layer objects, same order as rows of z.
    """

    x: np.ndarray
    z: np.ndarray
    layers: list[Layer]

    @staticmethod
    def _band_indices(z: np.ndarray, col: np.ndarray) -> np.ndarray:
        """Return the layer index for each column at elevation z."""
        n = col.shape[0]
        return np.clip((col > (z - 1e-6)).sum(axis=0) - 1, 0, n - 1)

    def bands_at(self, xs: np.ndarray) -> np.ndarray:
        """Interpolate all layer boundaries at x-coordinates xs.

        Returns:
            (n_layers, len(xs)) array of z-elevations for each boundary.
        """
        return np.array([np.interp(xs, self.x, r) for r in self.z])

    def band_index(self, x: float, z: float) -> int:
        """Return the layer index at a single (x, z) point."""
        return self._band_indices(np.atleast_1d(z), self.bands_at(np.atleast_1d(x)))[0]

    @property
    def gamma(self) -> np.ndarray:
        """Unit weights of all layers as a 1-D array [kN/m³]."""
        if not hasattr(self, "_gamma"):
            object.__setattr__(
                self, "_gamma", np.array([L.material.gamma for L in self.layers])
            )
        return self._gamma


@dataclass
class Surface:
    """A piecewise-linear 2-D polyline representing a slope or layer boundary.

    Callable: Surface(x) returns the interpolated z-elevation at x.
    """

    x: np.ndarray
    z: np.ndarray

    def __init__(self, a) -> None:
        arr = np.asarray(a, dtype=float)
        assert arr.ndim == 2 and arr.shape[1] == 2
        self.x = arr[:, 0].copy()
        self.z = arr[:, 1].copy()

    def __array__(self, dtype=None) -> np.ndarray:
        return np.column_stack((self.x, self.z))

    def __call__(self, t: np.ndarray | float) -> np.ndarray | float:
        """Return interpolated z-elevation(s) at x-coordinate(s) t."""
        return np.interp(t, self.x, self.z)


@dataclass(frozen=True)
class Slope:
    """Complete 2-D slope model ready for stability analysis.

    Attributes:
        surface:       ground surface polyline.
        pore_pressure: callable(x, z) returning pore pressure [kN/m²].
        strata:        discretised layer stack.
        loads:         tuple of surcharge load dicts (optional).
        aquitard:      id of the lowest water-bearing layer; pore pressure
                       is zeroed below it (optional).
        water_table:   phreatic surface polyline, if applicable (optional).
    """

    surface: Surface
    pore_pressure: object
    strata: Strata
    loads: tuple = ()
    aquitard: str | None = None
    water_table: Surface | None = None

    @property
    def x0(self) -> float:
        """x-coordinate of the left edge of the slope."""
        return self.surface.x[0]

    @property
    def xN(self) -> float:
        """x-coordinate of the right edge of the slope."""
        return self.surface.x[-1]

    @property
    def z0(self) -> float:
        """Elevation of the base layer bottom (rounded to mm)."""
        return round(float(self.strata.z[-1].min()), 3)

    @property
    def zN(self) -> float:
        """Maximum surface elevation."""
        return self.surface.z.max()

    def _crack_depth(self, xl: np.ndarray) -> np.ndarray:
        """Compute the tension crack depth [m] at each x-coordinate in xl.

        Iterates layers from top to bottom and uses the Rankine z_c of the
        first cohesive layer encountered.
        """
        s = self.strata
        out = np.zeros_like(xl)
        for j in range(len(xl)):
            for i in range(len(s.layers)):
                L = s.layers[i]
                if L.material.c == 0:
                    continue
                z_top = float(np.interp(xl[j], s.x, s.z[i]))
                out[j] = self.surface(xl[j]) - z_top + L.material.zC
                break
        return out

    def _load_force(self, x: np.ndarray) -> np.ndarray:
        """Return the resultant vertical load per slice [kN/m].

        Distributes point loads to the slice in which they fall and
        integrates linearly-varying distributed loads over each slice width.
        """
        f = np.zeros(len(x) - 1)
        for ld in self.loads:
            if "x" in ld:
                i = np.searchsorted(x, ld["x"]) - 1
                if 0 <= i < len(f):
                    f[i] += ld["q"]
            else:
                lo = np.maximum(x[:-1], ld["x0"])
                hi = np.minimum(x[1:], ld["x1"])
                w = np.clip(hi - lo, 0.0, None)
                qlo = np.interp(lo, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
                qhi = np.interp(hi, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
                f += 0.5 * (qlo + qhi) * w
        return f

    def cut(self, slip: np.ndarray) -> Slices:
        """Discretise a slip surface into slices and compute per-slice properties.

        Args:
            slip: (m, 2) array of (x, z) coordinates along the slip surface,
                  ordered left to right. Must lie below the ground surface.

        Returns:
            Slices dataclass with arrays of length m − 1.
        """
        slip = np.asarray(slip, dtype=float)
        s = self.strata
        x, z = slip[:, 0], slip[:, 1]
        dx = np.diff(x)
        zb = s.bands_at(x)
        zb = np.maximum(zb, z)
        zb = np.vstack([zb, z])
        thick = zb[:-1] - zb[1:]
        seg = 0.5 * (thick[:, :-1] + thick[:, 1:]) * dx
        w = s.gamma @ seg + self._load_force(x)
        surf = self.surface(x)
        h = surf - z
        xm, zm = 0.5 * (x[:-1] + x[1:]), 0.5 * (z[:-1] + z[1:])
        col = s.bands_at(xm)
        km = s._band_indices(zm, col)
        c = np.array([s.layers[j].material.c for j in km])
        phi = np.array([s.layers[j].material.phi for j in km])
        u = np.array([self.pore_pressure(a, b - 1e-6) for a, b in zip(xm, zm)])
        if self.aquitard is not None:
            lyr = [L.id for L in s.layers]
            mask = np.asarray(km) > lyr.index(self.aquitard)
            u[mask] = 0.0
        in_crack = h[:-1] < self._crack_depth(x[:-1])
        return Slices(
            b=dx,
            w=w,
            alpha=np.arctan2(-np.diff(z), dx),
            c=c,
            phi=phi,
            u=u,
            h=h,
            in_crack=in_crack,
        )

    def grid(self, dx: float = 0.5, bottom: float = 0) -> tuple:
        """Return a regular grid covering the slope cross-section.

        Args:
            dx:     cell size [m] (default 0.5).
            bottom: additional depth below z0 [m] (default 0).

        Returns:
            (x0, z0, nx, nz, x, z): origin, grid dimensions, and coordinate arrays.
        """
        x0 = self.x0
        z0 = self.z0 - bottom
        nx = (self.xN - x0) / dx + 1
        nz = (self.zN - z0) / dx + 1
        x = x0 + dx * np.arange(nx)
        z = z0 + dx * np.arange(nz)
        return x0, z0, nx, nz, x, z


def _bottom(geom: dict, x: np.ndarray, top: np.ndarray) -> np.ndarray:
    """Compute the bottom boundary elevation of a layer at x-coordinates.

    Supports geometry types 'bottom' (explicit polyline), 'thickness', and 'depth'.
    An optional 'dip' field tilts the plane away from anchor_x.
    """
    t = geom["type"]
    if t == "bottom":
        pts = np.asarray(geom["points"], dtype=float)
        return np.interp(x, pts[:, 0], pts[:, 1])
    slope = np.tan(np.radians(geom.get("dip", 0.0)))
    ax = geom["anchor_x"]
    if t == "thickness":
        z0 = float(np.interp(ax, x, top)) - geom["value"]
    elif t == "depth":
        z0 = geom["value"]
    else:
        raise ValueError(f"unknown geometry type: {t}")
    return z0 - (x - ax) * slope


def _build_pore_pressure(
    pp: dict, x0: float, xN: float
) -> tuple[object, Surface | None]:
    """Instantiate a pore pressure callable from a YAML pore_pressure dict.

    Returns:
        (pore_pressure_callable, water_table_surface_or_None)
    """
    if pp["type"] == "water_table":
        wt = _water_table(pp, x0, xN)
        return hydro.Static(wt), wt
    from . import data

    return data.aaigrid.Sampler(pp["file"]), None


def _material(d: dict) -> Material:
    """Construct a Material from a YAML material dict (phi converted to radians)."""
    return Material(d["gamma"], d["c"], np.radians(d["phi"]))


def _pwl_intersections(x: np.ndarray, f: np.ndarray, g: np.ndarray) -> list[float]:
    """Return x-coordinates where piecewise-linear functions f and g intersect."""
    d = f - g
    out: list[float] = []
    for i in range(len(x) - 1):
        if d[i] == 0:
            out.append(float(x[i]))
        elif d[i] * d[i + 1] < 0:
            t = d[i] / (d[i] - d[i + 1])
            out.append(float(x[i] + t * (x[i + 1] - x[i])))
    if d[-1] == 0:
        out.append(float(x[-1]))
    return out


def _require(d: dict, keys: list[str], ctx: str) -> None:
    """Raise ValueError if any of keys are missing from dict d."""
    missing = [k for k in keys if k not in d]
    if missing:
        raise ValueError(f"{ctx}: missing required key(s) {missing}")


def _resolve_anchor(ax: str | float, start: float, end: float) -> float:
    """Resolve anchor_x: map 'begin'/'end' aliases to numeric x-coordinates."""
    if ax == "begin":
        return start
    if ax == "end":
        return end
    return float(ax)


def _validate(data: dict) -> None:
    """Validate the top-level structure of a slope definition dict.

    Raises:
        ValueError: on any missing or inconsistent field.
    """
    _require(data, ["surface", "base", "pore_pressure"], "config")
    _require(data["base"], ["material"], "base")
    _require(data["base"]["material"], ["gamma", "c", "phi"], "base.material")
    pp = data["pore_pressure"]
    _require(pp, ["type"], "pore_pressure")
    if pp["type"] == "water_table":
        if "value" not in pp and "points" not in pp:
            raise ValueError("pore_pressure (water_table): needs 'value' or 'points'")
    elif pp["type"] == "raster":
        _require(pp, ["file"], "pore_pressure")
    else:
        raise ValueError(f"pore_pressure: unknown type {pp['type']!r}")
    seen = {"surface"}
    for i, L in enumerate(data.get("layers", [])):
        ctx = f"layers[{i}]"
        _require(L, ["id", "name", "above", "material", "geometry"], ctx)
        _require(L["material"], ["gamma", "c", "phi"], f"{ctx}.material")
        g = L["geometry"]
        _require(g, ["type"], f"{ctx}.geometry")
        if g["type"] == "bottom":
            _require(g, ["points"], f"{ctx}.geometry")
        elif g["type"] in ("thickness", "depth"):
            _require(g, ["anchor_x", "value"], f"{ctx}.geometry")
            ax = g["anchor_x"]
            if isinstance(ax, str) and ax not in ("begin", "end"):
                raise ValueError(
                    f"{ctx}.geometry: anchor_x must be a number, 'begin', or 'end', got {ax!r}"
                )
        else:
            raise ValueError(f"{ctx}.geometry: unknown type {g['type']!r}")
        if L["id"] in seen:
            raise ValueError(f"{ctx}: duplicate layer id {L['id']!r}")
        if L["above"] not in seen:
            raise ValueError(f"{ctx}: 'above' references unknown id {L['above']!r}")
        seen.add(L["id"])
    aq = pp.get("aquitard")
    if aq is not None:
        if aq == "base":
            raise ValueError(
                "pore_pressure.aquitard: 'base' has nothing below it; "
                "name the lowest water-bearing layer instead"
            )
        if aq not in seen:
            raise ValueError(f"pore_pressure.aquitard: unknown id {aq!r}")


def _water_table(pp: dict, x0: float, xN: float) -> Surface:
    """Construct a phreatic Surface from a water_table pore_pressure dict."""
    if "points" in pp:
        return Surface(pp["points"])
    v = float(pp["value"])
    return Surface([[x0, v], [xN, v]])


def load(path: str) -> Slope:
    """Parse a slope YAML file and return a Slope instance.

    Validates required fields, resolves anchor_x aliases ('begin'/'end'),
    and iteratively refines x-breakpoints to honour layer geometry intersections.

    Args:
        path: path to the slope definition YAML file.

    Returns:
        Slope instance ready for analysis.

    Raises:
        ValueError: if required fields are missing or geometry types are unknown.
    """
    with open(path) as f:
        data = yaml.safe_load(f)
    _validate(data)
    surface = Surface(data["surface"])
    start, end = surface.x[0], surface.x[-1]
    specs = list(data["layers"])
    for L in specs:
        g = L["geometry"]
        if g["type"] in ("thickness", "depth"):
            g["anchor_x"] = _resolve_anchor(g["anchor_x"], start, end)
    breaks: set[float] = set(surface.x.tolist())
    for L in specs:
        g = L["geometry"]
        if g["type"] == "bottom":
            breaks.update(float(p[0]) for p in g["points"])
        else:
            breaks.add(float(g["anchor_x"]))

    def x_arr() -> np.ndarray:
        return np.array(sorted(b for b in breaks if start <= b <= end))

    for _ in range(8):
        x = x_arr()
        z_surf = surface(x)
        above = [z_surf]
        bottoms = {"surface": z_surf}
        new_breaks = set(breaks)
        for L in specs:
            z_bot = _bottom(L["geometry"], x, bottoms[L["above"]])
            z_top_eff = np.vstack(above).min(axis=0)
            new_breaks.update(_pwl_intersections(x, z_top_eff, z_bot))
            bottoms[L["id"]] = z_bot
            above.append(np.minimum(z_bot, z_top_eff))
        if new_breaks == breaks:
            break
        breaks = new_breaks
    x = x_arr()
    z_surf = surface(x)
    above = [z_surf]
    bottoms = {"surface": z_surf}
    boundaries = [z_surf]
    layers: list[Layer] = []
    for L in specs:
        z_bot = _bottom(L["geometry"], x, bottoms[L["above"]])
        z_top_eff = np.vstack(above).min(axis=0)
        z_bot_eff = np.minimum(z_bot, z_top_eff)
        boundaries.append(z_bot_eff)
        layers.append(
            Layer(id=L["id"], name=L["name"], material=_material(L["material"]))
        )
        bottoms[L["id"]] = z_bot
        above.append(z_bot_eff)
    b = data["base"]
    layers.append(
        Layer(id="base", name=b.get("name", "base"), material=_material(b["material"]))
    )
    aq = data["pore_pressure"].get("aquitard")
    pp, wt = _build_pore_pressure(data["pore_pressure"], start, end)
    strata = Strata(x=x, z=np.array(boundaries), layers=layers)
    loads = tuple(data.get("loads", ()))
    return Slope(
        surface=surface,
        pore_pressure=pp,
        strata=strata,
        loads=loads,
        aquitard=aq,
        water_table=wt,
    )
