import numpy as np
from pathlib import Path

from . import aaigrid, prepare

CONF_PATH = Path("sstab.toml")
CRIT_PATH = Path("dens.asc")
PP_PATH = Path("u.asc")
RES_PATH = Path("results.csv")


def dump(results):
    rows = []
    for r in results:
        p, mu = r
        row = [mu] + p.flatten().tolist()
        rows.append(row)
    np.savetxt(RES_PATH, np.array(rows), fmt="%.3f", delimiter=",")


def load():
    df = np.loadtxt(RES_PATH, delimiter=",")
    results = []
    for row in df:
        mu = row[0]
        p_flat = row[1:]
        p = p_flat.reshape(-1, 2)
        results.append((p, mu))
    return results


# def prep():
#     results = load()
#     curves = [p for p, _ in results]
#     return cluster(curves)

# dx = cfg.analysis.raster.resolution
# x0, z0, nx, nz, x, z = data.grid(slope, dx)
# c = mkmap(results, x0, z0, nx, nz, x, z, dx)
# aaigrid.write(data.CRIT_PATH, x0, z0, dx, c)
# log.alert("OK")
# log.alert("Done")
