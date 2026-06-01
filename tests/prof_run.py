import cProfile
from sstab import config, model, hydro
import sstab.search as s
from pathlib import Path
import pstats

config.init(Path("sstab.toml"))

try:
    pp = hydro.Sampler("u.asc")
except Exception:
    pp = None

slope = model.load(config.cfg.slope)

# grab just the first candidate and profile it
ts, init = next(s.candidates(slope))
task = (ts, init, slope, pp)

cProfile.run("s.solve(task)", "prof.out")
pstats.Stats("prof.out").strip_dirs().sort_stats("cumulative").print_stats(20)
