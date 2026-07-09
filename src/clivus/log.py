import sys
from pathlib import Path

LOG_FILE = Path("clivus.log")


def alert(s: str, end: str = "\n") -> None:
    sys.stderr.write("\033[33m" + s + "\033[0m" + end)
    sys.stderr.flush()


def info(s: str, end: str = "\n") -> None:
    with open(LOG_FILE, "a") as f:
        f.write(s + end)
    sys.stderr.write("\033[32m" + s + "\033[0m" + end)
    sys.stderr.flush()


def fatal(s: str) -> None:
    alert(s)
    sys.exit(1)
