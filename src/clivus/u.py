import sys
from . import data, log


def clean(args):
    for p in data.OUTPUTS:
        p.unlink(missing_ok=True)
    log.LOG_FILE.unlink(missing_ok=True)


def surface(args):
    pts = []
    for line in sys.stdin:
        fs = line.split("#")[0].replace(",", " ").split()
        if len(fs) > 1:
            pts.append((float(fs[0]), float(fs[1])))
    if len(pts) < 2:
        return
    if args.reverse:
        xs = [p[0] for p in pts]
        lo, hi = min(xs), max(xs)
        pts = [(lo + hi - x, z) for x, z in pts]
    pts.sort()
    print("surface:")
    for x, z in pts:
        print(f"  - [{x:.2f}, {z:.2f}]")
