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
