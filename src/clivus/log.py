import sys


def _write(s, end, color="0"):
    sys.stderr.write(f"\033[{color}m{s}\033[0m{end}")
    sys.stderr.flush()


def alert(s, end="\n"):
    _write(s, end, color="33")


def info(s, end="\n"):
    _write(s, end)


def fatal(s):
    _write(s, "\n", color="31")
    sys.exit(1)


def table(rows, header=None):
    rows = [[str(c) for c in r] for r in rows]
    if header:
        header = [str(c) for c in header]
    cols = len(header) if header else (len(rows[0]) if rows else 0)
    if not cols:
        return
    w = [0] * cols
    for r in ([header] if header else []) + rows:
        for i, c in enumerate(r):
            w[i] = max(w[i], len(c))
    if header:
        alert("  ".join(f"{c:>{w[i]}}" for i, c in enumerate(header)))
    for r in rows:
        info("  ".join(f"{c:>{w[i]}}" for i, c in enumerate(r)))
