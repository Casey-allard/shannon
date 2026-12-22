"""Pinned inputs for Phase 71 w3: n18 D2069 baseline rows and brief floats."""
import numpy as np

# Canonical RREF rows from PHASE71_BRIEF.md (also independently parsed from the brief).
K18_D2069 = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
], dtype=np.int64)

# Floats printed in PHASE71_BRIEF.md (roundings of the Decimal80 values).
RECORDED_N18_D2069 = {
    "rank": 6,
    "pivots": [0, 1, 2, 3, 5, 9],
    "bad": 0,
    "nonzero": 117648,
    "D": 2069,
    "R_phi": 0.8201487036600299,
    "R2": 0.5210083565049737,
    "R_J": 0.3715502260715797,
    "R_full": -0.3661345472349429,
    "HminusL": 1.764207812222712,
    "Ea": 6.359843424194515,
    "target": 3.7450739710074648,
    "C_full": 0.03408358381113028,
    "Z": 5.836946568352741,
    "R_phi_decimal70": "0.820148703660028165857767889573380878146407734779547047446448609530270",
}

# Prior n18 D1689 baseline (old record), used only for the brief's tradeoff note
# "R2 regressed vs D1689 (Rphi/Rfull record, not Pareto all)".
K18_D1689 = np.array([
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3],
], dtype=np.int64)
