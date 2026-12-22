"""Phase 78 c7-e-w3: current n21 D7721 baseline rows and pinned expectations.

Source: runs/phase78/pod_e_entropy/PHASE78_BRIEF.md (D7721 record from phase77
w1 wave1+w2 FINAL; independently converged same K and w2 validation PASS31/31).
Each script re-parses the brief and checks the hard-coded copy equals it.
"""
K_D7721 = [[1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2], [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0], [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5], [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0], [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0]]

EXPECTED = {
    "rank": 7,
    "pivots": [0, 1, 2, 3, 4, 7, 11],
    "bad": 0,
    "nonzero": 823542,
    "D_size": 7721,
    "pivots_str": "pivots[0,1,2,3,4,7,11]",
    "bad_str": "bad0/823542",
    "D_str": "D7721",
    "R_phi_range_float": (0.9468978101681209, 0.9468978101683643),
    "brief_float": {
        "R_phi": 0.9468978101681209,
        "R2": 0.6035790071966929,
        "R_J": 0.4161688672918826,
        "R_full": -0.46817531913866617,
        "Ea": 7.4952505068511135,
        "target": 4.4136727443008965,
        "C_full": 0.019341592981391726,
        "Z": 7.832192218161073,
    },
    "brief_decimal80_token": ".9468978101681192084840799038566473868923996867782800273216202237524624",
}

BASELINE_R_PHI_DEC80 = None  # filled from computed output; brief only pins 70 digits
N9_BEST_RPHI = 0.429682791149
CORRIDOR = "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954"
PRIOR = {
    "D7317_original_Rphi_float": 0.9694505041325705,
    "D7633_preferred_Rphi_float": 0.9594114929005713,
    "D7015_Rphi_float": 0.9515559318615896,
    "D7633_R2_float": 0.6098371161027787,
    "D7015_R2_float": 0.5607088239707654,
}
