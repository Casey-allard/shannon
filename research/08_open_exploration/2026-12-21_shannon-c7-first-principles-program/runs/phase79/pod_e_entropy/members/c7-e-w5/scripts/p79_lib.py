#!/usr/bin/env python3
"""Phase 79 p79-w5 independent PTC audit inputs.

Factor matrices are pinned verbatim from PHASE79_BRIEF.md; their provenance is
checked read-only against the Phase-77 w1 `search_util.py` factor definitions
(ast-parsed, never imported/executed).  All product claims are additive
predictions from the factor claims in the brief; old lattice records are the
Phase-75 minima quoted in the Phase-79 lead claim ledger.
"""
from __future__ import annotations

P = 7
N21 = 21

# ---------------------------------------------------------------- factors ---
K21_D7721 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
]
K6 = [
    [1, 0, 3, 4, 6, 2],
    [0, 1, 0, 3, 2, 0],
]
K_LINE = [[1, 2, 3]]
K12_D153 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
K15_D563 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
K18_D2069 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]

FACTORS = {
    "n21_D7721": {
        "K": K21_D7721, "n": 21, "rank": 7,
        "pivots": [0, 1, 2, 3, 4, 7, 11], "D": 7721,
        "nonzero_words": 823542,
        "float": {
            "R_phi": 0.9468978101681209,
            "R2": 0.6035790071966915,
            "R_J": 0.41616886729187928,
            "R_full": -0.46817531913866795,
            "Ea": 7.4952505068511135,
            "target": 4.4136727443008965,
            "C_full": 0.019341592981391726,
            "Z": 7.832192218161073,
            "HminusL": 2.0582424475931655,
        },
        "brief_R_phi_decimal80": (
            "0.9468978101681192084840799038566473868923996867782800273216202237524624"
        ),
        "brief_other_decimals": {
            "R2": "0.603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819870",
            "R_J": "0.4161688672918792786209726800968356986267467011147059835250123607050599740894038",
            "R_full": "-0.4681753191386679509832385859483783818750661664517902055553542441043779807158119",
        },
    },
    "n18_D2069": {
        "K": K18_D2069, "n": 18, "rank": 6,
        "pivots": [0, 1, 2, 3, 5, 9], "D": 2069,
        "nonzero_words": 117648,
        "float": {
            "R_phi": 0.8201487036600299,
            "R2": 0.5210083565049737,
            "R_J": 0.3715502260715797,
            "R_full": -0.3661345472349429,
            "HminusL": 1.764207812222712,
            "Ea": 6.359843424194515,
            "target": 3.7450739710074648,
            "Z": 5.836946568352741,
            "C_full": 0.03408358381113028,
        },
    },
    "n15_D563": {
        "K": K15_D563, "n": 15, "rank": 5,
        "pivots": [0, 1, 2, 5, 9], "D": 563,
        "nonzero_words": 16806,
        "float": {
            "R_phi": 0.6874849560509868,
            "R2": 0.42503544806341464,
            "R_J": 0.30796384157479,
            "R_full": -0.2749749750577495,
            "HminusL": 1.4701731768522612,
            "Ea": 5.228641366336081,
            "target": 3.0789513795739736,
            "C_full": 0.0605687373390242,
            "Z": 4.349988393135243,
        },
    },
    "n12_D153": {
        "K": K12_D153, "n": 12, "rank": 4,
        "pivots": [0, 1, 2, 3], "D": 153,
        "nonzero_words": 2400,
        "float": {
            "R_phi": 0.5590882802896195,
            "R2": 0.3340663669789712,
            "R_J": 0.25179456745263584,
            "R_full": -0.14440468029020392,
            "HminusL": 1.1761385414818089,
            "Ea": 4.029036883450887,
            "target": 2.372549157898806,
            "C_full": 0.10772813676838937,
            "Z": 3.241831803464918,
        },
    },
    "n6_K6": {
        "K": K6, "n": 6, "rank": 2,
        "pivots": [0, 1], "D": 11,
        "nonzero_words": 48,
        "float": {
            "R_phi": 0.29684740434135826,
            "R2": 0.17195478994956326,
            "R_J": 0.14589101945006488,
            "R_full": 0.04817111107854677,
            "HminusL": 0.5880692707409045,
            "Z": 1.8005087623960396,
        },
    },
    "line_123": {
        "K": K_LINE, "n": 3, "rank": 1,
        "pivots": [0], "D": 3,
        "nonzero_words": 6,
        "float": {
            "R_phi": 0.1524906629536503,
            "R2": 0.08125121108865302,
            "R_J": 0.08125121108865302,
            "R_full": 0.08125121108865302,
            "HminusL": 0.2940346353704522,
            "Z": 1.341830377654359,
        },
    },
}

# Phase-77 w1 search_util.py provenance variable names -> own audit names.
PROVENANCE_VARS = {
    "n21_D7721": None,           # n21 is the Phase-77/78 new best, not in search_util baseline
    "n18_D2069": "BASELINE_ROWS",
    "n15_D563": "K15",
    "n12_D153": "K12",
    "n6_K6": "K6MIN",
    "line_123": "K_LINE",
}
PHASE77_SEARCH_UTIL_REL = (
    "../../../../../phase77/pod_e_entropy/members/c7-e-w1/scripts/search_util.py"
)

# ------------------------------------------------------------ products ---
# (name, factor key, n, rank, pivots, D, nonzero_words, expected R_phi additivity)
PRODUCTS = [
    {
        "name": "n24", "factor": "line_123", "n": 24, "rank": 8,
        "pivots": [0, 1, 2, 3, 4, 7, 11, 21],
        "D": 7721 * 3, "nonzero_words": 7 ** 8 - 1,
        "expected_R_phi": 0.9468978101681209 + 0.1524906629536503,
        "expected_range": [1.0993884731214152, 1.099388473121775],
        "full_hitting_brute": True,
        "old_record_R_phi": 1.0993884731214152,   # current Phase-77 n24 record (range low)
        "old_record_R_phi_high": 1.099388473121775,
        "old_record_status": "CURRENT record (no change)",
        "old_record_combo": "n21 D7721 (+) line (this product)",
    },
    {
        "name": "n27", "factor": "n6_K6", "n": 27, "rank": 9,
        "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 22],
        "D": 7721 * 11, "nonzero_words": 7 ** 9 - 1,
        "expected_R_phi": 0.9468978101681209 + 0.29684740434135826,
        "brief_expected_R_phi": 1.2437452145094792,
        "full_hitting_brute": True,
        "old_record_R_phi": 1.2465732363406032,
        "old_record_combo": "n15final D563 (+) n12new D153",
    },
    {
        "name": "n33", "factor": "n12_D153", "n": 33, "rank": 11,
        "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24],
        "D": 7721 * 153, "nonzero_words": 7 ** 11 - 1,
        "expected_R_phi": 0.9468978101681209 + 0.5590882802896195,
        "brief_expected_R_phi": 1.5059860904577404,
        "full_hitting_brute": False,
        "old_record_R_phi": 1.5076336597110167,
        "old_record_combo": "n18new D2069 (+) n15final D563",
    },
    {
        "name": "n36", "factor": "n15_D563", "n": 36, "rank": 12,
        "pivots": [0, 1, 2, 3, 4, 7, 11] + [21, 22, 23, 26, 30],
        "D": 7721 * 563, "nonzero_words": 7 ** 12 - 1,
        "expected_R_phi": 0.9468978101681209 + 0.6874849560509868,
        "brief_expected_R_phi": 1.6343827662191077,
        "full_hitting_brute": False,
        "old_record_R_phi": 1.6402974073200598,
        "old_record_combo": "n18new D2069 squared",
    },
    {
        "name": "n39", "factor": "n18_D2069", "n": 39, "rank": 13,
        "pivots": [0, 1, 2, 3, 4, 7, 11] + [21, 22, 23, 24, 26, 30],
        "D": 7721 * 2069, "nonzero_words": 7 ** 13 - 1,
        "expected_R_phi": 0.9468978101681209 + 0.8201487036600299,
        "brief_expected_R_phi": 1.7670465138281508,
        "full_hitting_brute": False,
        "old_record_R_phi": 1.7808284354017636,
        "old_record_combo": "old n21 D7633 (+) n18new D2069",
    },
    {
        "name": "n42", "factor": "n21_D7721", "n": 42, "rank": 14,
        "pivots": [0, 1, 2, 3, 4, 7, 11] + [21, 22, 23, 24, 25, 28, 32],
        "D": 7721 * 7721, "nonzero_words": 7 ** 14 - 1,
        "expected_R_phi": 0.9468978101681209 * 2,
        "brief_expected_R_phi": 1.8937956203362418,
        "full_hitting_brute": False,
        "old_record_R_phi": 1.9213594634834674,
        "old_record_combo": "old n21 D7633 squared",
    },
]

# Old/intermediate n21 R_phi values used for "is any prior n21 state better?" check
PRIOR_N21_RPHI = {
    "D7633": 0.9606797317418057,
    "D7317_natural": 0.9694505041325705,
    "D7317_ordered": 0.9677050396321487,
    "D7015": 0.9515559318615896,
    "D7721": 0.9468978101681209,
}

# exact metric keys
NUM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
