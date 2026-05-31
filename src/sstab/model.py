from dataclasses import dataclass
from math import tan, radians
import yaml
import numpy as np
import functools
from shapely.geometry import Point, Polygon, MultiPolygon, LineString
from shapely.ops import unary_union


@dataclass
class Surface:
    x: np.ndarray
    z: np.ndarray

    def __init__(self, a):
        arr = np.asarray(a, dtype=float)
        assert arr.ndim == 2 and arr.shape[1] == 2
        self.x = arr[:, 0].copy()
        self.z = arr[:, 1].copy()

    def __array__(self, dtype=None):
        return np.column_stack((self.x, self.z))

    def __call__(self, t):
        return np.interp(t, self.x, self.z)


@dataclass(frozen=True)
class Slice:
    b: float  # horizontal width of slice [m]
    w: float  # kN/m (per running meter out-of-plane)
    alpha: float  # base inclination [rad]; +α = base dips down to the right
    c: float  # cohesion at base midpoint [kPa]
    phi: float  # friction angle at base midpoint [RAD]
    u: float  # pore pressure at base midpoint [kPa]
    h: np.array  # height of slice (hL, hR)
    in_crack: bool  # hight is less than maximum crack depth


@dataclass(frozen=True)
class Hydraulic:
    theta_s: float
    theta_r: float
    theta_i: float
    K_s: float
    alpha: float
    n: float


@dataclass(frozen=True)
class Material:
    gamma: float
    c: float
    phi: float
    hydraulic: Hydraulic | None = None


@dataclass(frozen=True)
class Layer:
    name: str
    material: Material
    polygon: Polygon | MultiPolygon

    @property
    def zC(self) -> float:
        m = self.material
        return 2.0 * m.c / m.gamma * np.tan(np.pi / 4.0 + m.phi / 2.0)


@dataclass(frozen=True)
class Bedrock:
    material: Material


@dataclass
class Slope:
    surface: Surface
    layers: dict[str, Layer]
    bedrock: Bedrock | None
    phreatic_surface: float

    @property
    def x0(self) -> float:
        return self.surface.x[0]

    @property
    def xN(self) -> float:
        return self.surface.x[-1]

    @property
    def z0(self) -> float:
        return round(
            min(
                [
                    layer.polygon.bounds[1]
                    for layer in self.layers.values()
                    if not layer.polygon.is_empty
                ]
            ),
            3,
        )

    @property
    def zN(self) -> float:
        return self.surface.z.max()

    @functools.cached_property
    def _layer_union(self) -> Polygon | MultiPolygon:
        return unary_union(
            [L.polygon for L in self.layers.values() if not L.polygon.is_empty]
        )

    def _base_material(self, x, z):
        p = Point(x, z)
        for lid, L in self.layers.items():
            if L.polygon.covers(p):
                return L.material, lid
        if self.bedrock is not None:
            return self.bedrock.material, "bedrock"
        raise ValueError(f"point ({x}, {z}) lies outside the slope")

    def _slice_polygon(self, xL, xR, zL, zR) -> Polygon:
        sx = self.surface.x
        sz = self.surface.z
        mid = sx[(sx > xL) & (sx < xR)]
        xs = np.concatenate(([xL], mid, [xR]))
        zs = np.interp(xs, sx, sz)
        coords = np.empty((len(xs) + 2, 2))
        coords[: len(xs), 0] = xs
        coords[: len(xs), 1] = zs
        coords[-2] = (xR, zR)
        coords[-1] = (xL, zL)
        poly = Polygon(coords)
        return poly if poly.is_valid else poly.buffer(0)

    def _weight(self, poly: Polygon) -> float:
        W = 0.0
        pb = poly.bounds
        for L in self.layers.values():
            if L.polygon.is_empty:
                continue
            gb = L.polygon.bounds
            if gb[2] < pb[0] or gb[0] > pb[2] or gb[3] < pb[1] or gb[1] > pb[3]:
                continue
            inter = poly.intersection(L.polygon)
            if not inter.is_empty:
                W += L.material.gamma * inter.area
        if self.bedrock is not None:
            leftover = poly.difference(self._layer_union)
            if not leftover.is_empty:
                W += self.bedrock.material.gamma * leftover.area
        return W

    def crack(self, x):
        zN = self.surface(x)
        ray = LineString([(x, zN), (x, self.zN)])
        zC = 0
        z = zN
        for L in self.layers.values():
            if L.material.c == 0 or L.polygon.area == 0:
                continue
            hit = L.polygon.intersection(ray)
            if hit.is_empty:
                continue
            z = hit.bounds[3]
            zC = L.zC
            break
        return zN - z + zC

    def cut(self, slip, pore_pressure=None) -> list[Slice]:
        slip = np.asarray(slip, dtype=float)
        u_of = pore_pressure or (lambda x, z: 0.0)
        out: list[Slice] = []

        for (xL, zL), (xR, zR) in zip(slip[:-1], slip[1:]):
            poly = self._slice_polygon(xL, xR, zL, zR)
            xm, zm = 0.5 * (xL + xR), 0.5 * (zL + zR)
            mat, lid = self._base_material(xm, zm - 1e-6)
            dx, dz = xR - xL, zR - zL
            h = self.surface([xL, xR]) - [zL, zR]
            out.append(
                Slice(
                    b=dx,
                    w=self._weight(poly),
                    alpha=float(
                        np.arctan2(-dz, dx)
                    ),  # +α = base dips down to the right
                    c=mat.c,
                    phi=np.radians(mat.phi),
                    u=float(u_of(xm, zm - 1e-6)),
                    h=h,
                    in_crack=h[0] < self.crack(xL),
                )
            )
        return out

    def grid(self, dx, bottom=0):
        x0 = self.x0
        z0 = self.z0 - bottom
        nx = (self.xN - x0) / dx + 1
        nz = (self.zN - z0) / dx + 1
        x = x0 + dx * np.arange(nx)
        z = z0 + dx * np.arange(nz)
        return x0, z0, nx, nz, x, z


def _material(d: dict) -> Material:
    h = d.get("hydraulic")
    if h is not None:
        if not (h["theta_r"] <= h["theta_i"] <= h["theta_s"]):
            raise ValueError(
                f"hydraulic: must satisfy theta_r <= theta_i <= theta_s, got {h}"
            )
        if h["n"] <= 1:
            raise ValueError(f"hydraulic.n must be > 1, got {h['n']}")
    return Material(d["gamma"], d["c"], d["phi"], Hydraulic(**h) if h else None)


def _bottom(geom: dict, x: np.ndarray, top: np.ndarray) -> np.ndarray:
    t = geom["type"]
    if t == "bottom":
        pts = np.asarray(geom["points"], dtype=float)
        return np.interp(x, pts[:, 0], pts[:, 1])
    slope = tan(radians(geom.get("dip", 0.0)))
    ax = geom["anchor_x"]
    if t == "thickness":
        z0 = float(np.interp(ax, x, top)) - geom["value"]
    elif t == "depth":
        z0 = geom["value"]
    else:
        raise ValueError(f"unknown geometry type: {t}")
    return z0 - (x - ax) * slope


def _pwl_intersections(x: np.ndarray, f: np.ndarray, g: np.ndarray) -> list[float]:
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


def _polygon(x: np.ndarray, top: np.ndarray, bot: np.ndarray) -> Polygon | MultiPolygon:
    # Numerical tolerance for "touches zero"
    EPS = 1e-12

    thick = top - bot
    n = len(x)

    polys = []
    i = 0
    while i < n:
        while i < n and thick[i] <= EPS:
            i += 1
        if i >= n:
            break

        lo = i - 1 if (i > 0 and thick[i - 1] >= -EPS and thick[i - 1] <= EPS) else i

        j = i
        while j < n and thick[j] > EPS:
            j += 1
        hi = j if (j < n and thick[j] >= -EPS and thick[j] <= EPS) else j - 1

        if hi > lo:
            xs_seg = x[lo : hi + 1]
            ts_seg = top[lo : hi + 1]
            bs_seg = bot[lo : hi + 1]
            coords = list(zip(xs_seg, ts_seg)) + list(zip(xs_seg[::-1], bs_seg[::-1]))
            poly = Polygon(coords)
            if not poly.is_empty:
                polys.append(poly)

        i = j + 1 if hi == j else j

    if not polys:
        return Polygon()
    poly = unary_union(polys)
    return poly if poly.is_valid else poly.buffer(0)


def load(path: str) -> Slope:
    with open(path) as f:
        data = yaml.safe_load(f)

    surface = Surface(data["surface"])
    start, end = surface.x[0], surface.x[-1]

    # 1. collect geometric breakpoints
    breaks: set[float] = set(surface.x.tolist())
    specs = list(data["layers"])
    for L in specs:
        g = L["geometry"]
        if g["type"] == "bottom":
            breaks.update(float(p[0]) for p in g["points"])
        else:
            breaks.add(float(g["anchor_x"]))

    def x_arr() -> np.ndarray:
        return np.array(sorted(b for b in breaks if start <= b <= end))

    # 2. augment with PWL crossings until stable
    for _ in range(8):
        x = x_arr()
        z_surf = surface(x)
        above = [z_surf]
        bottoms = {"surface": z_surf}
        new_breaks = set(breaks)
        for L in specs:
            z_top_raw = bottoms[L["above"]]
            z_bot = _bottom(L["geometry"], x, z_top_raw)
            z_top_eff = np.vstack(above).min(axis=0)
            new_breaks.update(_pwl_intersections(x, z_top_eff, z_bot))
            bottoms[L["id"]] = z_bot
            above.append(np.minimum(z_bot, z_top_eff))
        if new_breaks == breaks:
            break
        breaks = new_breaks

    # 3. final pass: build layer polygons on exact breakpoint set
    x = x_arr()
    z_surf = surface(x)
    above = [z_surf]
    bottoms = {"surface": z_surf}
    layers: dict[str, Layer] = {}
    for L in specs:
        z_top_raw = bottoms[L["above"]]
        z_bot = _bottom(L["geometry"], x, z_top_raw)
        z_top_eff = np.vstack(above).min(axis=0)
        z_bot_eff = np.minimum(z_bot, z_top_eff)
        layers[L["id"]] = Layer(
            name=L["name"],
            material=_material(L["material"]),
            polygon=_polygon(x, z_top_eff, z_bot_eff),
        )
        bottoms[L["id"]] = z_bot
        above.append(z_bot_eff)

    # 4. bedrock
    br = data.get("bedrock")
    bedrock = Bedrock(_material(br["material"])) if br else None

    return Slope(
        surface=surface,
        layers=layers,
        bedrock=bedrock,
        phreatic_surface=data["phreatic_surface"],
    )
