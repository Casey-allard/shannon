#!/usr/bin/env python3
"""Phase 82 c7-e-w3: hard-coded CURRENT n24 D23163 baseline and brief pins.

Source: runs/phase82/pod_e_entropy/PHASE82_BRIEF.md lines 7-9.  Scripts parse
the brief at runtime and assert equality with this transcript, so any silent
brief transcription drift is caught.
"""
import numpy as np

K_D23163 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2, 0, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3],
]

EXPECTED = {
    "rank": 8,
    "pivots": [0, 1, 2, 3, 4, 7, 11, 21],
    "bad": 0,
    "nonzero": 5764800,
    "D_size": 23163,
    "rank_str": "rank8",
    "pivots_str": "piv[0,1,2,3,4,7,11,21]",
    "bad_str": "bad0/5764800",
    "D_str": "D23163",
    "D_factor_str": "D23163=7721x3",
    "n21_D_size": 7721,
    "D6_size": 3,
    "brief_decimal100_Rphi_token":
        "1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983465607",
    "brief_float": {
        "R_phi": 1.0993884731217695,
        "R_phi_range": (1.0993884731214152, 1.099388473121775),
        "R2": 0.6848302182853445,
        "R_J": 0.4974200783805323,
        "R_full": -0.3869241080500150,
        "HminusL": 2.3522770829636175,
        "Ea": 8.2594984699623137,
        "target": 4.8637097913066149,
        "C_full": 0.011369900944571849,
        "Z": 10.509473441956600,
    },
    "n9_best_rphi_float": 0.429682791149,
    "corridor": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954",
}

# n21 prefix of the current n24 record (first 7 rows, first 21 columns).
PIVOTS = np.array(EXPECTED["pivots"], dtype=np.int64)
FREE_COLS = np.array([c for c in range(24) if c not in EXPECTED["pivots"]], dtype=np.int64)


def k21():
    return np.array(K_D23163, dtype=np.int64)[:7, :21]
