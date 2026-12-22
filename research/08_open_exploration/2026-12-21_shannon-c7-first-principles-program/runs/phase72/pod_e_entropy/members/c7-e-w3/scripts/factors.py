"""Pinned inputs for Phase 72 w3: n21 D6207 and n24 D22759 baselines.

Rows are the PHASE72_BRIEF.md pinned n18 D2069 canonical RREF rows and the two
stated blocks: line(1,2,3) and K6min [[1,0,3,4,6,2],[0,1,0,3,2,0]].
The block-diagonal products are built explicitly here and re-derived from the
brief text in 01_verify_baselines.py.
"""
import numpy as np

# Brief-pinned n18 D2069 canonical RREF rows.
K18_D2069 = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
], dtype=np.int64)

LINE = np.array([[1, 2, 3]], dtype=np.int64)
K6MIN = np.array([
    [1, 0, 3, 4, 6, 2],
    [0, 1, 0, 3, 2, 0],
], dtype=np.int64)


def block_diag(K1, K2):
    r1, n1 = K1.shape
    r2, n2 = K2.shape
    out = np.zeros((r1 + r2, n1 + n2), dtype=np.int64)
    out[:r1, :n1] = K1 % 7
    out[r1:, n1:] = K2 % 7
    return out


K21 = block_diag(K18_D2069, LINE)
K24 = block_diag(K18_D2069, K6MIN)

# Floats printed in PHASE72_BRIEF.md lines 8-9 (roundings of exact values).
RECORDED = {
    21: {
        "rank": 7, "D": 6207, "bad": 0, "nonzero": 823542,
        "R_phi": 0.9726393666136968,
        "R2": 0.6022595675936300,
        "R_J": 0.4528014371602049,
        "R_full": -0.2848833361462852,
        "HminusL": 2.0582424475931655,
        "Ea": 7.1240913873057004,
        "target": 4.1951110180131739,
        "C_full": 0.0200359387223896,
        "Z": 7.8321922181610724,
        "pivots": [0, 1, 2, 3, 5, 9, 18],
    },
    24: {
        "rank": 8, "D": 22759, "bad": 0, "nonzero": 5764800,
        "R_phi": 1.1169961080014525,
        "R2": 0.6929631464546269,
        "R_J": 0.5174412455217761,
        "R_full": -0.3179634361563171,
        "HminusL": 2.3522770829636181,
        "Ea": 8.1302349818002639,
        "target": 4.7875913568376651,
        "C_full": 0.0114515759524865,
        "Z": 10.5094734419566045,
        "pivots": [0, 1, 2, 3, 5, 9, 18, 19],
    },
}

# Decimal-80 values independently obtained by this member in Phase 70
# (own_lib from-scratch additive-product computation; used only as a
# cross-check, NOT as input/authority for the Phase 72 direct trie).
PHASE70_PREDICTED_DEC80 = {
    21: {
        "R_phi": "0.9726393666136784898918880705661040400466542285738605333803192201450858704785166",
        "R2": "0.6022595675936248730562075824781154110713849648874741654780928178389348966917242",
    },
    24: {
        "R_phi": "1.1169961080013861899170922154404405107209542572632947368397267950267785419291671",
        "R2": "0.6929631464545349539920427599102141268044209390158825411221866828205356483976909",
    },
}

N9_BEST_RPHI = 0.429682791149  # brief: both n21/n24 are positive above this
CORRIDOR = "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954"
