"""Pinned Phase 73 w3 input: current n21 D7317 non-product witness.

The rows below are the PHASE73_BRIEF.md line-8 canonical RREF rows.  They are
re-parsed from the brief text in 01_verify_baseline.py, which is the authority.
This hard-coded copy is only a convenience for 02_guidance.py.
"""
import numpy as np

K21_D7317 = np.array([
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
], dtype=np.int64)

RANK = 7
PIVOTS = [0, 1, 2, 3, 4, 8, 12]
D_SIZE = 7317
HITTING_BAD = 0
HITTING_NONZERO = 823542

# Floats printed in PHASE73_BRIEF.md line 9.
RECORDED = {
    "R_phi_range": [0.9694505041325705, 0.9694505041328538],
    "R_phi": 0.9694505041328538,  # upper end used for float comparison only
    "R2": 0.610968499084,
    "R_J": 0.448792456566,
    "R_full": -0.419082599290,
    "Ea": 7.405797397545,
    "target": 4.360997153262,
    "C_full": 0.019411015709757,
    "Z": 7.832192218161074,
    "HminusL": None,
}

N9_BEST_RPHI = 0.429682791149  # brief: n21 record is positive above this
CORRIDOR = "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954"
