from dataclasses import dataclass
from math import tan, radians
import yaml
import numpy as np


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
class Slices:
    b: np.ndarray  # (n,) widths
    w: np.ndarray  # (n,) weights
    alpha: np.ndarray  # (n,) base inclinations [rad]
    c: np.ndarray  # (n,) base cohesion
    phi: np.ndarray  # (n,) base friction [rad]
    u: np.ndarray  # (n,) base pore pressure
    h: np.ndarray  # (n+1,) interface heights, stitched
    in_crack: np.ndarray  # (n,) bool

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
    phi: float  # degrees, as loaded
    hydraulic: Hydraulic | None = None

    @property
    def zC(self) -> float:
        return 2.0 * self.c / self.gamma * tan(radians(45.0) + radians(self.phi) / 2.0)


@dataclass(frozen=True)
class Layer:
    name: str
    material: Material


@dataclass(frozen=True)
class Strata:
    x: np.ndarray  # (nx,)
    z: np.ndarray  # (nband+1, nx), decreasing in z
    layers: list[Layer]  # one per band, top->down

    def bands_at(self, xs):
        return np.array([np.interp(xs, self.x, r) for r in self.z])

    def band_index(self, x, z):
        col = self.bands_at([x])[:, 0]
        k = int(np.searchsorted(-col, -z)) - 1
        return min(max(k, 0), len(self.layers) - 1)

    @property
    def gamma(self):
        if not hasattr(self, "_gamma"):
            object.__setattr__(
                self, "_gamma", np.array([L.material.gamma for L in self.layers])
            )
        return self._gamma

    def polygons(self):
        from shapely.geometry import Polygon
        from shapely.ops import unary_union

        out = []
        for top, bot, L in zip(self.z[:-1], self.z[1:], self.layers):
            polys = _polygon_segments(self.x, top, bot)
            poly = unary_union(polys) if polys else Polygon()
            out.append((L, poly if poly.is_valid else poly.buffer(0)))
        return out


@dataclass
class Slope:
    surface: Surface
    phreatic_surface: Surface
    strata: Strata

    @property
    def x0(self) -> float:
        return self.surface.x[0]

    @property
    def xN(self) -> float:
        return self.surface.x[-1]

    @property
    def z0(self) -> float:
        return round(float(self.strata.z[-1].min()), 3)

    @property
    def zN(self) -> float:
        return self.surface.z.max()

    def _crack_depth(self, xl, zl):
        s = self.strata
        col = s.bands_at(xl)
        kb = np.clip((col > (zl - 1e-6)).sum(axis=0) - 1, 0, len(s.layers) - 1)
        out = np.zeros_like(xl)
        for j in range(len(xl)):
            for i in range(kb[j], -1, -1):
                L = s.layers[i]
                if L.material.c == 0:
                    continue
                z_top = float(np.interp(xl[j], s.x, s.z[i]))
                out[j] = self.surface(xl[j]) - z_top + L.material.zC
                break
        return out

    def cut(self, slip, pore_pressure=None) -> "Slices":
        slip = np.asarray(slip, dtype=float)
        s = self.strata
        x, z = slip[:, 0], slip[:, 1]
        dx = np.diff(x)

        zb = s.bands_at(x)  # (nband+1, npt)
        zb = np.maximum(zb, z)
        thick = zb[:-1] - zb[1:]
        seg = 0.5 * (thick[:, :-1] + thick[:, 1:]) * dx
        w = s.gamma @ seg

        surf = self.surface(x)
        h = surf - z  # (n+1,) node heights, raz2-aligned

        xm, zm = 0.5 * (x[:-1] + x[1:]), 0.5 * (z[:-1] + z[1:])
        col = s.bands_at(xm)
        km = np.clip((col > (zm - 1e-6)).sum(axis=0) - 1, 0, len(s.layers) - 1)
        c = np.array([s.layers[j].material.c for j in km])
        phi = np.radians([s.layers[j].material.phi for j in km])
        u = (
            np.array([pore_pressure(a, b - 1e-6) for a, b in zip(xm, zm)])
            if pore_pressure
            else np.zeros_like(xm)
        )

        in_crack = h[:-1] < self._crack_depth(x[:-1], z[:-1])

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

    def grid(self, dx, bottom=0):
        x0 = self.x0
        z0 = self.z0 - bottom
        nx = (self.xN - x0) / dx + 1
        nz = (self.zN - z0) / dx + 1
        x = x0 + dx * np.arange(nx)
        z = z0 + dx * np.arange(nz)
        return x0, z0, nx, nz, x, z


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


def _material(d: dict) -> Material:
    h = d.get("hydraulic")
    if h is not None:
        if not (h["theta_r"] <= h["theta_i"] <= h["theta_s"]):
            raise ValueError(f"hydraulic: need theta_r <= theta_i <= theta_s, got {h}")
        if h["n"] <= 1:
            raise ValueError(f"hydraulic.n must be > 1, got {h['n']}")
    return Material(d["gamma"], d["c"], d["phi"], Hydraulic(**h) if h else None)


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


def _polygon_segments(x: np.ndarray, top: np.ndarray, bot: np.ndarray):
    from shapely.geometry import Polygon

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
        lo = i - 1 if (i > 0 and abs(thick[i - 1]) <= EPS) else i
        j = i
        while j < n and thick[j] > EPS:
            j += 1
        hi = j if (j < n and abs(thick[j]) <= EPS) else j - 1
        if hi > lo:
            xs = x[lo : hi + 1]
            ts = top[lo : hi + 1]
            bs = bot[lo : hi + 1]
            coords = list(zip(xs, ts)) + list(zip(xs[::-1], bs[::-1]))
            poly = Polygon(coords)
            if not poly.is_empty:
                polys.append(poly)
        i = j + 1 if hi == j else j
    return polys


def load(path: str) -> Slope:
    with open(path) as f:
        data = yaml.safe_load(f)

    surface = Surface(data["surface"])
    start, end = surface.x[0], surface.x[-1]
    specs = list(data["layers"])

    # 1. collect geometric breakpoints
    breaks: set[float] = set(surface.x.tolist())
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
            z_bot = _bottom(L["geometry"], x, bottoms[L["above"]])
            z_top_eff = np.vstack(above).min(axis=0)
            new_breaks.update(_pwl_intersections(x, z_top_eff, z_bot))
            bottoms[L["id"]] = z_bot
            above.append(np.minimum(z_bot, z_top_eff))
        if new_breaks == breaks:
            break
        breaks = new_breaks

    # 3. final pass: build boundaries + per-band layers on exact breakpoint set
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
        layers.append(Layer(name=L["name"], material=_material(L["material"])))
        bottoms[L["id"]] = z_bot
        above.append(z_bot_eff)

    # 4. bedrock as bottommost band
    br = data.get("bedrock")
    if br is not None:
        floor = float(min(b.min() for b in boundaries)) - 1.0
        boundaries.append(np.full_like(x, floor))
        layers.append(Layer(name="bedrock", material=_material(br["material"])))

    ps = data["phreatic_surface"]
    if not isinstance(ps, list):
        ps = [[surface.x[0], float(ps)], [surface.x[-1], float(ps)]]
    phreatic = Surface(ps)

    strata = Strata(x=x, z=np.array(boundaries), layers=layers)
    return Slope(surface=surface, phreatic_surface=phreatic, strata=strata)
