import csv
from . import data, log


def run(args):
    if not data.RES_CSV.exists():
        log.fatal(f"no results to report: {data.RES_CSV} (run search first)")

    with open(data.RES_CSV) as f:
        rows = list(csv.reader(f))
    header, body = rows[0], rows[1:]

    figs = [
        (data.SLOPE_PDF, "Slope model"),
        (data.U_PDF, "Pore pressure"),
        (data.CRIT_PDF, "Critical slip surfaces and cluster medoids"),
        (data.DENS_PDF, "Weighted slip-surface density"),
    ]

    with open(data.REPORT_TEX, "w") as f:
        f.write(_PREAMBLE)
        for path, caption in figs:
            if path.exists():
                f.write(_figure(path.name, caption))
        f.write(_table(header, body[:20]))  # top 20 by safety factor
        f.write(_END)

    log.alert(f"wrote {data.REPORT_TEX}; build with: pdflatex {data.REPORT_TEX.name}")
    return 0


_PREAMBLE = r"""\documentclass{article}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage[margin=2.5cm]{geometry}
\begin{document}
\title{Slope Stability Analysis}
\maketitle
"""

_END = r"""\end{document}
"""


def _figure(filename, caption):
    return (
        "\\begin{figure}[h]\\centering\n"
        f"\\includegraphics[width=\\linewidth]{{{filename}}}\n"
        f"\\caption{{{caption}}}\n"
        "\\end{figure}\n\n"
    )


def _table(header, rows):
    cols = "l" * len(header)
    head = " & ".join(header) + r" \\"
    body = "\n".join(" & ".join(r) + r" \\" for r in rows)
    return (
        "\\begin{table}[h]\\centering\n"
        f"\\begin{{tabular}}{{{cols}}}\\toprule\n"
        f"{head}\\midrule\n{body}\n"
        "\\bottomrule\\end{tabular}\n"
        "\\caption{Critical slip surfaces (lowest safety factors)}\n"
        "\\end{table}\n\n"
    )
