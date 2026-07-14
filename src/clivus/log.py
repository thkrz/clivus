import sys
from pathlib import Path

LOG_FILE = Path("clivus.log")


def _write(s, color="0", end="\n"):
    sys.stderr.write(f"\033[{color}m{s}\033[0m{end}")
    sys.stderr.flush()


def alert(s, end="\n"):
    _write(s, color="33", end=end)


def info(s, end="\n"):
    with open(LOG_FILE, "a") as f:
        f.write(s + end)
    _write(s, color="32", end=end)


def fatal(s):
    _write(s, color="31")
    sys.exit(1)
