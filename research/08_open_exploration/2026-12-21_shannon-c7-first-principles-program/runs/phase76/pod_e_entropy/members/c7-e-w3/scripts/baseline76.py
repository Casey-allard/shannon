"""Pinned Phase 76 w3 input: current ordered n21 D7633 record.

K_BRIEF is copied from PHASE76_BRIEF.md lines 5-8 ("CURRENT n21 record D7633",
"canonical RREF identity rows, rank7,pivots[0,1,2,3,4,5,13],hitting
bad0/823542,D7633").  01_verify_baseline.py re-parses the brief text and checks
equality; the brief is the authority.  This file is only a convenience for the
other scripts.
"""
import numpy as np

K_BRIEF = np.array([
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 4, 0, 2, 0, 1, 5, 0, 0, 0, 3, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 3, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 5, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 4, 3, 0, 4, 0, 0, 6, 0, 2, 0, 6, 0, 1],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 3, 0, 0],
], dtype=np.int64)

RANK = 7
PIVOTS = [0, 1, 2, 3, 4, 5, 13]
D_SIZE = 7633
HITTING_BAD = 0
HITTING_NONZERO = 823542
ORDER = list(range(21))

# PHASE76_BRIEF.md line 8 values (Decimal70 string for R_phi; floats otherwise).
R_phi_DEC70_BRIEF = "0.960679731741804039641112140823818700841429684718438040180020447470052"
R_phi_DEC80_BRIEF_FRAGMENT = "0.9606797317418040396411121408238187008414296847184380401800204474696411"
R_phi_FLOAT_BRIEF = 0.9606797317418057
R2_FLOAT_BRIEF = 0.6198393001165323
RJ_FLOAT_BRIEF = 0.43623425454101294
RFULL_FLOAT_BRIEF = -0.4941434901343822
HMINUSL_FLOAT_BRIEF = 2.058242447593175
EA_FLOAT_BRIEF = 7.539485984017253
TARGET_FLOAT_BRIEF = 4.43972136265206
CFULL_FLOAT_BRIEF = 0.01934003706397179
Z_FLOAT_BRIEF = 7.832192218161073

# Task phrase: "seek below .9606797317418048 (Decimal70 .96067973174180403964...)"
R_PHI_BRIEF_THRESHOLD = 0.9606797317418048
R_PHI_BRIEF_THRESHOLD_EXACT = (
    "0.9606797317418048"  # only a float threshold string, not a 70-digit witness
)

# Phase-74 w5 Decimal70 audit strings (cross-check only; see PHASE74_RESULTS.json
# final_best_w2.w5_final_audit).
W5_DEC70 = {
    "R_phi": "0.960679731741804039641112140823818700841429684718438040180020447470052",
    "R2": "0.619839300116530914625225895026310399491834704606592080650891575723037",
    "R_J": "0.436234254541010287314636003548777005794297743677654063981290767097744",
    "R_full": "-0.494143490134384035591327990878578611209298636785359522033832416097700",
}
W2_DEC80_RPHI = (
    "0.9606797317418040396411121408238187008414296847184380401800204474696411"
)

N9_BEST_RPHI = 0.429682791149
CORRIDOR = "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954"


def decimal_places_agreeing(a, b):
    """Number of decimal digits after the point that agree between two
    signed decimal strings (leading sign must agree; compare digitwise)."""
    sa = a.strip()
    sb = b.strip()
    if (sa.startswith("-")) != (sb.startswith("-")):
        return -1
    da = sa.lstrip("-").replace(".", "")
    db = sb.lstrip("-").replace(".", "")
    n = 0
    for x, y in zip(da, db):
        if x != y:
            break
        n += 1
    return n
