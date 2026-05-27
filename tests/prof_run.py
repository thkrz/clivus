import cProfile
import sys
from sstab.cli import load_cfg
from sstab import model, hydro
import sstab.search as s

cfg = load_cfg(sys.argv[-1])
s.cfg = cfg

try:
    r = cfg.pore_pressure.raster
    pp = hydro.sampler(r)
except Exception:
    pp = None

slope = model.load(cfg.slope)

# grab just the first candidate and profile it
ts, arc0, line0 = next(s.candidates(slope))
task = (ts, arc0, line0, slope, pp)

cProfile.run("s.eval_candidate(task)", "prof.out")
