from . import data, log


def clean(args):
    for p in data.OUTPUTS:
        p.unlink(missing_ok=True)
    log.LOG_FILE.unlink(missing_ok=True)
