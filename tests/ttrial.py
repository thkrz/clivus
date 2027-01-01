#!/usr/bin/env python3
"""The compiled index of clivus.trial against Slope.cut and lem.razdolsky.

usage: ttrial.py EXAMPLE_DIR ...   (each with a clivus.toml)
Random surfaces between random anchors, all three crack modes, with and without
loads. Both slicings are checked: the larger of the two indices must agree.
"""

import os
import sys
from pathlib import Path

import numpy as np
from clivus import bezier, config, lem, model, search
from clivus.config import cfg
from clivus.trial import Trial, anchors


def index(slope, trial, x):
    p = trial.points(x)
    N = len(anchors(p[0], p[-1])) - 1
    fine = bezier.curve(np.linspace(0, 1, 4 * cfg.search.slices.n_max + 1), p)
    even = np.linspace(p[0, 0], p[-1, 0], N + 1)
    even = np.column_stack((even, np.interp(even, *fine.T)))
    even[[0, -1]] = p[[0, -1]]
    steps = bezier.curve(np.linspace(0, 1, 2 * N + 1), p)
    return [
        lem.razdolsky(
            slope.cut(xy, cfg.search.crack), cfg.search.FOS, k * cfg.search.slices.n_min
        )[0]
        for k, xy in ((1, even), (2, steps))
    ]


def main():
    rng, worst, n = np.random.default_rng(0), 0.0, 0
    loads = ({"x": 12.0, "q": 30.0}, {"x0": 8.0, "x1": 14.0, "q0": 10.0, "q1": 20.0})
    for ex in [Path(a).resolve() for a in sys.argv[1:]]:
        os.chdir(ex)
        for crack in ("rankine", "free", "none"):
            for load in ((), loads):
                config.init(ex / "clivus.toml", [f"search.crack={crack}"])
                slope = model.load(cfg.slope)
                slope.loads = load
                pairs = list(search.candidates(slope))
                done = 0
                for i in rng.permutation(len(pairs))[:60]:
                    trial = Trial(*pairs[i], slope)
                    X = rng.uniform(trial.lo, trial.hi, (300, len(trial.lo)))
                    X = X.reshape(300, -1, 2)
                    X[:, :, 0].sort(axis=1)
                    X = X.reshape(300, -1)
                    r = trial(X)
                    for x, (v, eta, _, _, ok) in zip(X, r):
                        if v == 0.0 and done < 300:
                            ref = index(slope, trial, x)
                            assert np.isfinite(ref).all() == bool(ok), (
                                ex,
                                crack,
                                ref,
                                eta,
                            )
                            if ok:
                                worst = max(worst, abs(eta - max(ref)))
                                n += 1
                            done += 1
    print(f"{n} admissible surfaces, largest difference of the index {worst:.1e}")
    assert n and worst < 1e-10


if __name__ == "__main__":
    main()
