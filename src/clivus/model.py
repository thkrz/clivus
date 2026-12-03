import numpy as np
import yaml

from . import hydro, log


class Material:
    def __init__(self, gamma, c, phi):
        self.gamma = gamma
        self.c = c
        self.phi = phi

    @property
    def zC(self):
        return 2.0 * self.c / self.gamma * np.tan(np.pi / 4.0 + self.phi / 2.0)


class Layer:
    def __init__(self, id, name, material):
        self.id = id
        self.name = name
        self.material = material


class Slices:
    def __init__(self, b, w, alpha, c, phi, u, h, crack, mw=None):
        self.b = b
        self.w = w
        self.alpha = alpha
        self.c = c
        self.phi = phi
        self.u = u
        self.h = h
        self.crack = crack
        self.mw = np.zeros_like(w) if mw is None else mw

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
            self.crack[sl],
            self.mw[sl],
        )


class Strata:
    def __init__(self, x, z, layers):
        self.x = x
        self.z = z
        self.layers = layers

    @staticmethod
    def _band_indices(z, col):
        n = col.shape[0]
        return np.clip((col > (z - 1e-6)).sum(axis=0) - 1, 0, n - 1)

    def bands_at(self, xs):
        return np.array([np.interp(xs, self.x, r) for r in self.z])

    @property
    def gamma(self):
        return np.array([L.material.gamma for L in self.layers])

    def crackable(self, xs, zs, surf):
        col = self.bands_at(xs)
        k = self._band_indices(zs, col)
        cohesive = np.array([L.material.c > 0.0 for L in self.layers])
        above = np.cumsum(np.broadcast_to(cohesive[:, None], col.shape), axis=0)
        n = col.shape[1]
        ok = cohesive[k] & (above[k, np.arange(n)] == 1)
        zc = np.array([L.material.zC for L in self.layers])
        return ok & ((surf - zs) <= zc[k])


class Surface:
    def __init__(self, a):
        arr = np.asarray(a, dtype=float)
        assert arr.ndim == 2 and arr.shape[1] == 2
        self.x = arr[:, 0].copy()
        self.z = arr[:, 1].copy()

    def __array__(self, dtype=None):
        arr = np.column_stack((self.x, self.z))
        return np.asarray(arr, dtype=dtype)

    def __call__(self, t):
        return np.interp(t, self.x, self.z)


class Slope:
    def __init__(
        self, surface, pore_pressure, strata, loads=(), aquitard=None, water_table=None
    ):
        self.surface = surface
        self.pore_pressure = pore_pressure
        self.strata = strata
        self.loads = loads
        self.aquitard = aquitard
        self.water_table = water_table

    @property
    def x0(self):
        return self.surface.x[0]

    @property
    def xN(self):
        return self.surface.x[-1]

    @property
    def z0(self):
        return round(float(self.strata.z[-1].min()), 3)

    @property
    def zN(self):
        return self.surface.z.max()

    def _load_force(self, x):
        f = np.zeros(len(x) - 1)
        mw = np.zeros(len(x) - 1)
        xm = 0.5 * (x[:-1] + x[1:])
        for ld in self.loads:
            if "x" in ld:
                i = np.searchsorted(x, ld["x"]) - 1
                if 0 <= i < len(f):
                    f[i] += ld["q"]
                    mw[i] += ld["q"] * (ld["x"] - xm[i])
            else:
                lo = np.maximum(x[:-1], ld["x0"])
                hi = np.minimum(x[1:], ld["x1"])
                w = np.clip(hi - lo, 0.0, None)
                qlo = np.interp(lo, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
                qhi = np.interp(hi, [ld["x0"], ld["x1"]], [ld["q0"], ld["q1"]])
                q = 0.5 * (qlo + qhi) * w
                f += q
                mw += q * (0.5 * (lo + hi) - xm) + (qhi - qlo) * w * w / 12.0
        return f, mw

    def cut(self, slip, crack="rankine"):
        slip = np.asarray(slip, dtype=float)
        s = self.strata
        x, z = slip[:, 0], slip[:, 1]
        dx = np.diff(x)
        zb = s.bands_at(x)
        zb = np.maximum(zb, z)
        zb = np.vstack([zb, z])
        thick = zb[:-1] - zb[1:]
        seg = 0.5 * (thick[:, :-1] + thick[:, 1:]) * dx
        load, load_mw = self._load_force(x)
        w = s.gamma @ seg + load
        mw = s.gamma @ (np.diff(thick, axis=1) * dx * dx / 12.0) + load_mw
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
        if crack == "rankine":
            crk = s.crackable(x[:-1], z[:-1], surf[:-1])
        else:
            crk = np.full(len(dx), crack == "free")
        return Slices(
            b=dx,
            w=w,
            alpha=np.arctan2(-np.diff(z), dx),
            c=c,
            phi=phi,
            u=u,
            h=h,
            crack=crk,
            mw=mw,
        )


def _bottom(geom, x, top):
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
        log.fatal(f"unknown geometry type: {t}")
    return z0 - (x - ax) * slope


def _build_pore_pressure(pp, x0, xN):
    if pp is None:
        return hydro.Zero(), None, None
    if pp["type"] == "water_table":
        wt = _water_table(pp, x0, xN)
        return hydro.Static(wt), wt, pp.get("aquitard")
    from . import data

    return (
        data.aaigrid.Sampler(pp["file"]),
        None,
        None,
    )


def _material(d):
    return Material(d["gamma"], d["c"], np.radians(d["phi"]))


def _pwl_intersections(x, f, g):
    d = f - g
    out = []
    for i in range(len(x) - 1):
        if d[i] == 0:
            out.append(float(x[i]))
        elif d[i] * d[i + 1] < 0:
            t = d[i] / (d[i] - d[i + 1])
            out.append(float(x[i] + t * (x[i + 1] - x[i])))
    if d[-1] == 0:
        out.append(float(x[-1]))
    return out


def _require(d, keys, ctx):
    missing = [k for k in keys if k not in d]
    if missing:
        log.fatal(f"{ctx}: missing required key(s) {missing}")


def _resolve_anchor(ax, start, end):
    if ax == "begin":
        return start
    if ax == "end":
        return end
    return float(ax)


def _validate(data):
    _require(data, ["surface", "base"], "config")
    _require(data["base"], ["material"], "base")
    _require(data["base"]["material"], ["gamma", "c", "phi"], "base.material")
    pp = data.get("pore_pressure")
    if pp is not None:
        _require(pp, ["type"], "pore_pressure")
        if pp["type"] == "water_table":
            if "value" not in pp and "points" not in pp:
                log.fatal("pore_pressure (water_table): needs 'value' or 'points'")
        elif pp["type"] == "raster":
            _require(pp, ["file"], "pore_pressure")
            if "aquitard" in pp:
                log.fatal("pore_pressure.aquitard: only valid with type 'water_table'")
        else:
            log.fatal(f"pore_pressure: unknown type {pp['type']!r}")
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
                log.fatal(
                    f"{ctx}.geometry: anchor_x must be a number, 'begin', or 'end', got {ax!r}"
                )
        else:
            log.fatal(f"{ctx}.geometry: unknown type {g['type']!r}")
        if L["id"] in seen:
            log.fatal(f"{ctx}: duplicate layer id {L['id']!r}")
        if L["above"] not in seen:
            log.fatal(f"{ctx}: 'above' references unknown id {L['above']!r}")
        seen.add(L["id"])
    aq = pp.get("aquitard") if pp else None
    if aq is not None:
        if aq == "base":
            log.fatal(
                "pore_pressure.aquitard: 'base' has nothing below it; "
                "name the lowest water-bearing layer instead"
            )
        if aq not in seen:
            log.fatal(f"pore_pressure.aquitard: unknown id {aq!r}")


def _water_table(pp, x0, xN):
    if "points" in pp:
        return Surface(pp["points"])
    v = float(pp["value"])
    return Surface([[x0, v], [xN, v]])


def load(path):
    with open(path) as f:
        data = yaml.safe_load(f)
    _validate(data)
    surface = Surface(data["surface"])
    start, end = surface.x[0], surface.x[-1]
    specs = list(data.get("layers", []))
    for L in specs:
        g = L["geometry"]
        if g["type"] in ("thickness", "depth"):
            g["anchor_x"] = _resolve_anchor(g["anchor_x"], start, end)
    breaks = set(surface.x.tolist())
    for L in specs:
        g = L["geometry"]
        if g["type"] == "bottom":
            breaks.update(float(p[0]) for p in g["points"])
        else:
            breaks.add(float(g["anchor_x"]))

    def x_arr():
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
    layers = []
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
    strata = Strata(x=x, z=np.array(boundaries), layers=layers)
    loads = tuple(d.copy() for d in data.get("loads") or ())
    pp, wt, aq = _build_pore_pressure(data.get("pore_pressure"), start, end)
    return Slope(
        surface=surface,
        pore_pressure=pp,
        strata=strata,
        loads=loads,
        aquitard=aq,
        water_table=wt,
    )
