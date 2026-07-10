import sys
import yaml
from . import data, log


def _flip(data: dict) -> dict:
    surface = data["surface"]
    xsum = surface[0][0] + surface[-1][0]

    def xflip(x):
        return xsum - x

    def pflip(points):
        return [[xflip(x), z] for x, z in reversed(points)]

    out = data.copy()
    out["surface"] = pflip(surface)

    if "layers" in data:
        layers = []
        for spec in data["layers"]:
            layer = spec.copy()
            geom = spec["geometry"].copy()
            if geom["type"] == "bottom":
                geom["points"] = pflip(geom["points"])
            else:
                ax = geom["anchor_x"]
                if ax == "begin":
                    geom["anchor_x"] = "end"
                elif ax == "end":
                    geom["anchor_x"] = "begin"
                else:
                    geom["anchor_x"] = xflip(ax)
                geom["dip"] = -geom.get("dip", 0.0)
            layer["geometry"] = geom
            layers.append(layer)
        out["layers"] = layers

    if "pore_pressure" in data:
        pp = data["pore_pressure"].copy()
        if pp.get("type") == "raster":
            raise ValueError("cannot flip raster pore pressure")
        if "points" in pp:
            pp["points"] = pflip(pp["points"])
        out["pore_pressure"] = pp

    if "loads" in data:
        loads = []
        for old in data["loads"]:
            load = old.copy()
            if "x" in load:
                load["x"] = xflip(load["x"])
            else:
                load["x0"], load["x1"] = xflip(load["x1"]), xflip(load["x0"])
                load["q0"], load["q1"] = load["q1"], load["q0"]
            loads.append(load)
        out["loads"] = loads

    return out


def clean(args):
    for p in data.OUTPUTS:
        p.unlink(missing_ok=True)
    log.LOG_FILE.unlink(missing_ok=True)


def new(args) -> None:
    p = args.DIRECTORY
    p.mkdir(exist_ok=True)

    src = data.DEF_TOML.read_text()
    dst = p / data.CONF_TOML
    with open(dst, "w") as fout:
        for ln in src.splitlines():
            if ln[:1].isalpha():
                ln = "#" + ln
            fout.write(ln + "\n")
    (p / data.SLOPE_YAML.name).write_text(data.SLOPE_YAML.read_text())


def flip(args) -> int:
    with open(args.SLOPE) as f:
        data = yaml.safe_load(f)
    text = yaml.safe_dump(
        _flip(data),
        sort_keys=False,
        allow_unicode=True,
        default_flow_style=False,
    )
    if args.in_place:
        args.SLOPE.write_text(text)
    else:
        sys.stdout.write(text)
    return 0
