import sys


def alert(s, end="\n"):
    sys.stderr.write(s + end)
    sys.stderr.flush()


def fatal(s):
    alert(s)
    sys.exit(1)
