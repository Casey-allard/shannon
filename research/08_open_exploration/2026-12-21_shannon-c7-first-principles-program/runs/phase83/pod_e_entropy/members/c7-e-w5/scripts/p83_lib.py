#!/usr/bin/env python3
"""Phase 83 p83-w5 pinned n27 baseline data, parsed verbatim from PHASE83_BRIEF.

CURRENT n27 = n21 D7721 (+) n6best (block-diagonal K27, rank 9, D = 84931).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
BRIEF = HERE.parents[2] / "PHASE83_BRIEF.md"


def parse_brief():
    txt = BRIEF.read_text()
    m = re.search(r"`(\[\[.*?\]\])`", txt)
    assert m, "no matrix in brief"
    K = json.loads(m.group(1))
    # Brief transcription note (2026-12-22): rows 0..6 are printed with 24
    # entries (their trailing 3 block-padding zeros omitted); rows 7..8 have
    # all 27 entries.  Right-padding rows 0..6 to 27 recovers the intended
    # blockdiag(K21 D7721, K6best) canonical RREF pinned in Phase 81 (rank 9,
    # pivots [0,1,2,3,4,7,11,21,22]) and reproduces every Decimal/float claim.
    K = [list(row) + [0] * (27 - len(row)) if len(row) < 27 else list(row)
         for row in K]
    assert all(len(row) == 27 for row in K), [len(r) for r in K]
    dm = re.search(r"Exact Decimal160 Rphi\s*([0-9.]+)", txt)
    assert dm, "no Decimal160 string in brief"
    dec = dm.group(1)
    return K, dec, txt


K27_BASELINE, R_PHI_DEC160_BRIEF, BRIEF_TXT = parse_brief()

# Phase-81 w5 independent audit reference (own earlier phase, computed at
# Decimal120; the Phase-83 brief's Decimal160 string agrees with it to the
# full 98 decimals printed in the brief).
PHASE81_DEC120 = {
    "R_phi": "1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728050875831087117973651",
    "R2": "0.77553379714625456578090179933624891469935015911130149631586361782870429016069777133111392046005282675746507887089838804",
    "R_J": "0.56205988674194342122072595913425458964390886681006464110570784460061874510555638496226658169015517762802235834695099691",
    "R_full": "-0.42000420806012129664337700111390727669827006552288830123049916207327385002811983927727589134775602426869920526624234587",
    "HminusL": "2.64631171833406971959682797434251889050124322589738696644200062401175755826095375112766666679296544750936578748001383613",
    "Ea": "9.26564206445699152909664450639058683543676899417434344709109241797540857127235945437901361843490982221538143543938951572",
    "target": "5.45619013013117370521075330568026032250805733309594359724984196490217074970456834292909826670921337544512588344860597897",
    "Z": "14.1019307175690799678611825283172568966755090783888997721502758402324149149061947324511406023203199120327447637854813567",
    "C_full": "0.00649848684621476592667472914060775119299524909924951413130990264026597730749886009096529483104385446669446924751218890388",
    "H": "8.10250184846524342480758128002277921300930055899333056369184258891392830796552209405676493350217882295449167092861981510",
}

PHASE83_FLOAT_CLAIMS = {
    "R_phi": 1.2437452145094772,
    "R2": 0.7755337971462546,
    "R_J": 0.5620598867419434,
    "R_full": -0.4200042080601213,
    "HminusL": 2.64631171833407,
    "Ea": 9.265642064456992,
    "target": 5.456190130131174,
    "C_full": 0.006498486846214766,
    "Z": 14.10193071756908,
}

STRUCT_CLAIMS = {
    "n": 27, "rank": 9,
    "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 22],
    "bad": 0, "nonzero_words": 7 ** 9 - 1, "total_words": 7 ** 9,
    "D": 84931, "D21": 7721, "D6": 11,
}

# Factor matrices (read off the brief's canonical RREF blockdiag structure;
# used only for the independent block-product cross-check of D).
K21_D7721 = [row[:21] for row in K27_BASELINE[:7]]
K6_BEST = [row[21:] for row in K27_BASELINE[7:]]
