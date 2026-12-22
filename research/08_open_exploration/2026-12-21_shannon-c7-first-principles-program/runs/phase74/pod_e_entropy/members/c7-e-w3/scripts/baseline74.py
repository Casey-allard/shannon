"""Pinned Phase 74 w3 input: current ordered n21 D7317 witness.

K_brief is copied from PHASE74_BRIEF.md line 8 ("Canonical RREF identity rows").
01_verify_baseline.py re-parses the brief text and checks equality; the brief
is the authority.  This file is only a convenience for the other scripts.
"""
import numpy as np

K_BRIEF = np.array([
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 6, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
], dtype=np.int64)

# Phase-73 w3 canonical RREF of the SAME ordered code in its Phase-73 sign gauge
# (only entry (row 5, col 11) differs: 1 here vs 6 in the Phase-74 brief).
K_P73_GAUGE = K_BRIEF.copy()
K_P73_GAUGE[5, 11] = 1

# s in {+-1}^21 with K_BRIEF = RREF(K_P73_GAUGE * diag(s)).
SIGNS_FROM_P73_GAUGE = np.array([
    1, 1, 1, -1, -1, 1, 1, 1, -1, 1, -1, 1, 1, 1, 1, 1, -1, 1, 1, 1, -1
], dtype=np.int64)

RANK = 7
PIVOTS = [0, 1, 2, 3, 5, 8, 12]
D_SIZE = 7317
HITTING_BAD = 0
HITTING_NONZERO = 823542

# PHASE74_BRIEF.md line 9 tick values.
ORDER = [0, 2, 3, 1, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
R_PHI_RANGE = [0.9677050396321487, 0.9677050396324391]
R_phi_BRIEF = "0.967705039632149813510109386390231523125301096277345190896381269081021"
R2_BRIEF = "0.611049131682853015043795257962750200898850731194912689903766371445300"
RJ_BRIEF = "0.448789893720646983246346178048316280979755686768929408052016937124842"
RFULL_BRIEF = "-0.419082599290450171642647637737714910408120834064333623340635187083381"
# Exact printed float checklist from the brief line 9 (only the values printed).
FLOAT_CHECK = {
    "Ea": 7.405797397545264,
    "target": 4.36099715326157,
    "C_full": 0.01941101570975693,
    "Z": 7.832192218161072,
    "Rfull": -0.41908259929045,
    "n9_Rphi": 0.429682791149,
    "baseline_natural_Rphi": 0.9694505041325705,
    "swap45_Rphi": 0.9689125033620027,
}
N9_BEST_RPHI = 0.429682791149
CORRIDOR = "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954"
