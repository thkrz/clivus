from . import data, log


def clean(args):
    for p in data.OUTPUTS:
        p.unlink(missing_ok=True)
    log.LOG_FILE.unlink(missing_ok=True)


def new(args) -> None:
    p = args.DIRECTORY
    p.mkdir(exist_ok=True)
    src = data.DEF_TOML.read_text()
    dst = p / data.CONF_TOML
    with open(dst, "w") as fout:
        for ln in src.splitlines():
            if ln[:1].isalpha():
                ln = "#" + ln
            fout.write(ln + "\n")
