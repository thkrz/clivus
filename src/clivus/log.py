import sys
from pathlib import Path

LOG_FILE = Path("clivus.log")


def alert(s, end="\n"):
    with open(LOG_FILE, "a") as f:
        f.write(s + end)
    sys.stderr.write(s + end)
    sys.stderr.flush()


def fatal(s):
    alert(s)
    sys.exit(1)
