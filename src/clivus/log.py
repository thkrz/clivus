import sys
from pathlib import Path

LOG_FILE = Path("clivus.log")


def alert(s: str, end: str = "\n") -> None:
    with open(LOG_FILE, "a") as f:
        f.write(s + end)
    sys.stderr.write(s + end)
    sys.stderr.flush()


def fatal(s: str) -> None:
    alert(s)
    sys.exit(1)
