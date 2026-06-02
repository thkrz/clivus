I have a software for the search of the critical slip surface within a slope stability analysis. I am using the Razdolsky method as a method of slices.
As I understand this, a straight line can not be calculate with this method without a crack (because of zero tensile stress at the crest, and uniform alpha in the formulation)
However, my critical slip surface looks pretty straight and is in a choesionless soil, i.e. where no cracks can form.
I construct the slip surface via bezier control points, this is the ciritical slip surface:
`0.004,9.000,16.700,10.785,15.858,12.695,14.756,13.375,14.700,14.565,13.997,16.000,13.452`
THe first number is the mu (like FOS but from Razdolsky), then come six control points for the bezier curve `x1,y1,x2,y2,...`

Long story short, I am wondering if my crack logic is wrong. For this I have two main modules, model.py (Slope class) and lem.py (the method of slices, for completeness I also give you _lem.f90 that contains raz2)

## model.py
```

from dataclasses import dataclass
import yaml
import numpy as np

from . import hydro


@dataclass(frozen=True)
class Material:
    gamma: float
    c: float
    phi: float

    @property
    def zC(self) -> float:
        return 2.0 * self.c / self.gamma * np.tan(np.pi / 4.0 + self.phi / 2.0)


@dataclass(frozen=True)
class Layer:
    name: str
    material: Material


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
class Strata:
    x: np.ndarray  # (nx,)
    z: np.ndarray  # (nband, nx), decreasing in z
    layers: list[Layer]  # one per band, top->down

    @staticmethod
    def _band_indices(z, col):
        # count band-tops at or above z, minus 1 → band index; clip into range
        n = col.shape[0]
        return np.clip((col > (z - 1e-6)).sum(axis=0) - 1, 0, n - 1)

    def bands_at(self, xs):
        return np.array([np.interp(xs, self.x, r) for r in self.z])

    def band_index(self, x, z):
        return self._band_indices(np.atleast_1d(z), self.bands_at(np.atleast_1d(x)))[0]

    @property
    def gamma(self):
        if not hasattr(self, "_gamma"):
            object.__setattr__(
                self, "_gamma", np.array([L.material.gamma for L in self.layers])
            )
        return self._gamma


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
class Slope:
    surface: Surface
    pore_pressure: object  # callable (x, z) -> u
    strata: Strata
    loads: tuple = ()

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
        kb = s._band_indices(zl, col)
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

    def _load_force(self, x):
        f = np.zeros(len(x) - 1)
        for ld in self.loads:
            if "x" in ld:  # point load
                i = np.searchsorted(x, ld["x"]) - 1
                if 0 <= i < len(f):
                    f[i] += ld["q"]
            else:  # distributed load
                lo = np.maximum(x[:-1], ld["x0"])
                hi = np.minimum(x[1:], ld["x1"])
                f += ld["q"] * np.clip(hi - lo, 0.0, None)
        return f

    def cut(self, slip) -> Slices:
        slip = np.asarray(slip, dtype=float)
        s = self.strata
        x, z = slip[:, 0], slip[:, 1]
        dx = np.diff(x)

        zb = s.bands_at(x)  # (nband, npt)
        zb = np.maximum(zb, z)
        # append the slip surface itself as the universal bottom:
        zb = np.vstack([zb, z])  # (nband+1, npt)
        thick = zb[:-1] - zb[1:]
        seg = 0.5 * (thick[:, :-1] + thick[:, 1:]) * dx
        w = s.gamma @ seg + self._load_force(x)

        surf = self.surface(x)
        h = surf - z  # (n+1,) node heights, raz2-aligned

        xm, zm = 0.5 * (x[:-1] + x[1:]), 0.5 * (z[:-1] + z[1:])
        col = s.bands_at(xm)
        km = s._band_indices(zm, col)
        c = np.array([s.layers[j].material.c for j in km])
        phi = np.array([s.layers[j].material.phi for j in km])
        u = np.array([self.pore_pressure(a, b - 1e-6) for a, b in zip(xm, zm)])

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

    def grid(self, dx=0.5, bottom=0):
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
    slope = np.tan(np.radians(geom.get("dip", 0.0)))
    ax = geom["anchor_x"]
    if t == "thickness":
        z0 = float(np.interp(ax, x, top)) - geom["value"]
    elif t == "depth":
        z0 = geom["value"]
    else:
        raise ValueError(f"unknown geometry type: {t}")
    return z0 - (x - ax) * slope


def _build_pore_pressure(pp, x0, xN):
    if pp["type"] == "water_table":
        return hydro.Static(_water_table(pp, x0, xN))
    from . import data

    return data.aaigrid.Sampler(pp["file"])


def _material(d: dict) -> Material:
    return Material(d["gamma"], d["c"], np.radians(d["phi"]))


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


def _require(d: dict, keys, ctx: str):
    missing = [k for k in keys if k not in d]
    if missing:
        raise ValueError(f"{ctx}: missing required key(s) {missing}")


def _resolve_anchor(ax, start, end):
    if ax == "begin":
        return start
    if ax == "end":
        return end
    return float(ax)


def _validate(data: dict) -> None:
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
                    f"{ctx}.geometry: anchor_x must be a number, 'begin', or 'end', "
                    f"got {ax!r}"
                )
        else:
            raise ValueError(f"{ctx}.geometry: unknown type {g['type']!r}")
        if L["id"] in seen:
            raise ValueError(f"{ctx}: duplicate layer id {L['id']!r}")
        if L["above"] not in seen:
            raise ValueError(f"{ctx}: 'above' references unknown id {L['above']!r}")
        seen.add(L["id"])


def _water_table(pp: dict, x0: float, xN: float) -> Surface:
    if "points" in pp:
        return Surface(pp["points"])
    v = float(pp["value"])
    return Surface([[x0, v], [xN, v]])


def load(path: str) -> Slope:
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

    b = data["base"]
    layers.append(Layer(name=b.get("name", "base"), material=_material(b["material"])))

    pp = _build_pore_pressure(data["pore_pressure"], start, end)
    strata = Strata(x=x, z=np.array(boundaries), layers=layers)
    loads = tuple(data.get("loads", ()))
    return Slope(surface=surface, pore_pressure=pp, strata=strata, loads=loads)
```

## lem.py
```

import numpy as np

from ._lem import raz2
from .hydro import GAMMA_W


MU_ERR = np.inf


def razdolsky(slices, f, n_min, p0=0.0):
    n = len(slices)
    e, t = raz2(
        slices.w,
        slices.c,
        slices.phi,
        slices.u,
        slices.alpha,
        slices.b,
        slices.h,
        f,
        p0,
    )

    for i in range(n):
        if e[i + 1] < 0:
            cut = next((j for j in range(i, n - n_min) if slices.in_crack[j]), None)
            if cut is None:
                return MU_ERR
            rest = slices[cut + 1 :]
            return razdolsky(rest, f, n_min, 0.5 * rest[0].u ** 2 / GAMMA_W) # p0 only in hydrostatic domain
    k = int(len(e) * 0.16) + 1
    idx = np.argmax(e)
    if idx <= k or idx >= n + 1 - k:
        return MU_ERR
    em = e[idx]
    eps = 1e-8 * max(em, np.max(np.abs(slices.w)))
    if np.any(np.diff(e[: idx + 1]) < -eps) or np.any(np.diff(e[idx:]) > eps):
        return MU_ERR
    return 1 - e[-1] / em
```

## _lem.f90

```
pure subroutine raz2(n, w, c, phi, u, alpha, b, h, f, p0, e, t)
  integer, intent(in) :: n
  real, dimension(n), intent(in) :: w, c, phi, u, alpha, b
  real, intent(in) :: h(n+1), f, p0
  real, dimension(n+1), intent(out) :: e, t
  integer :: i, j
  real :: phim, tana, tana2

  e = 0
  t = 0
  e(1) = p0
  t(1) = p0

  do i = 2, n + 1
    j = i - 1
    tana = tan(alpha(j))
    tana2 = tana**2
    phim = tan(phi(j)) / f
    e(i) = 2. * t(j) * (tana - phim) + e(j) * (1. + 2. * tana * phim - tana2)&
         + w(j) * b(j) / 3. * (h(i) + 2. * h(j)) * (tana - phim)&
         - b(j) * (1. + tana2) * (c(j) / f - u(j) * phim)
    e(i) = e(i) / (1. + tana2)
    t(i) = (e(i) + e(j)) * tana - t(j) + w(j) * b(j) / 6. * (h(i) - h(j))
  end do
end subroutine
```

can you see anything wrong with the crack logic? The idea is that I check if I have tensile stress (`e<0`) somehwere and then check if I can remove slices and insert a theoretical crack to release the stress and give it a initial value of p0 as the hydrostatic pressure in the crack.

do you know what I mean, just ask away if something is unclear.
