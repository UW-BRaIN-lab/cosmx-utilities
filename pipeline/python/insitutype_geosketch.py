#!/usr/bin/env python3
"""InSituType's geometric-sketch draw, at anchor-cohort scale.

InSituType subsamples in two steps (R/geoSketch.R): geoSketch_get_plaid() bins cells into
"plaids" on a feature matrix, then geoSketch_sample_from_plaids() draws N cells without
replacement with probability 1 / (size of the cell's plaid), so every plaid gets about the same
share and a small plaid is drawn whole. The binning runs in R with InSituType itself
(pipeline/R/geosketch_plaids.R). This module does only the draw, because R's
sample(prob=, replace=FALSE) scales with cells x draws (~2.5 h for 7.5M -> 2.5M).

The draw uses Efraimidis-Spirakis keys: each cell gets u^(1/w) with u ~ Uniform(0, 1) and w its
weight, and the N largest keys are taken. That is exactly the distribution of R's sequential
weighted sampling without replacement (draw one cell with probability proportional to weight,
remove it, repeat), so the subsample is InSituType's, drawn faster.

Pure functions, no I/O.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def plaid_weights(plaid_ids: np.ndarray) -> np.ndarray:
    """1 / (size of each cell's plaid), as geoSketch_sample_from_plaids sets them."""
    _, inverse, counts = np.unique(plaid_ids, return_inverse=True, return_counts=True)
    return 1.0 / counts[inverse]


def sample_from_plaids(plaid_ids: np.ndarray, n_cells: int, seed: int = 0) -> np.ndarray:
    """Sorted row positions of `n_cells` cells drawn without replacement, weight 1/plaid size."""
    plaid_ids = np.asarray(plaid_ids)
    if not 0 < n_cells <= plaid_ids.size:
        raise ValueError(f"n_cells must be in 1..{plaid_ids.size}, got {n_cells}")
    rng = np.random.default_rng(seed)
    # log(u) / w orders the cells exactly as u ** (1 / w) does, without underflow at small w.
    keys = np.log(rng.random(plaid_ids.size)) * (1.0 / plaid_weights(plaid_ids))
    chosen = np.argpartition(-keys, n_cells - 1)[:n_cells]
    return np.sort(chosen)


def plaid_summary(plaid_ids: np.ndarray) -> dict[str, float]:
    """How coarse the plaids are: 1 cell per plaid means the sketch is a random draw."""
    sizes = pd.Series(plaid_ids).value_counts().to_numpy()
    return {"n_plaids": int(sizes.size), "median_cells": float(np.median(sizes)),
            "mean_cells": float(sizes.mean()), "max_cells": int(sizes.max()),
            "share_cells_alone": float((sizes == 1).sum() / sizes.sum())}
