#!/usr/bin/env python3
"""Species-2 evaluator for the P2-W15 numeric-gate hybrid-envelope candidates.

Self-contained: standard library only.  The exact graph values below are the
alpha, omega, theta, fractional-chromatic and fractional-clique-cover values
derived and independently checked in ../../script.py on the nine gate graphs.
"""
from __future__ import annotations

import json
import math

CANDIDATE_ID = "P2-W15-CHIF-CHIBARF-GEO-T025"
FORMULA = "chif_chibarf_geom"
T = 0.25

KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Pet",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)
ALPHA = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "P3": 2.0,
    "C4": 2.0,
    "P6": 3.0,
    "C9": 4.0,
    "Pet": 4.0,
    "C5": 2.0,
    "C7": 3.0,
    "Cbar7": 2.0,
    "C5_sq": 5.0,
    "C7_sq": 10.0,
    "C7_x_Cbar7": 7.0,
}
OMEGA = {
    "Kbar_2": 1.0,
    "Kbar_3": 1.0,
    "Kbar_4": 1.0,
    "P3": 2.0,
    "C4": 2.0,
    "P6": 2.0,
    "C9": 2.0,
    "Pet": 2.0,
    "C5": 2.0,
    "C7": 2.0,
    "Cbar7": 3.0,
    "C5_sq": 4.0,
    "C7_sq": 4.0,
    "C7_x_Cbar7": 6.0,
}
_THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
_THETA7BAR = 7.0 / _THETA7
_THETA9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
THETA = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "P3": 2.0,
    "C4": 2.0,
    "P6": 3.0,
    "C9": _THETA9,
    "Pet": 4.0,
    "C5": math.sqrt(5.0),
    "C7": _THETA7,
    "Cbar7": _THETA7BAR,
    "C5_sq": 5.0,
    "C7_sq": _THETA7 * _THETA7,
    "C7_x_Cbar7": 7.0,
}
THETA_COMP = {
    "Kbar_2": 1.0,
    "Kbar_3": 1.0,
    "Kbar_4": 1.0,
    "P3": 2.0,
    "C4": 2.0,
    "P6": 2.0,
    "C9": 9.0 / _THETA9,
    "Pet": 2.5,
    "C5": math.sqrt(5.0),
    "C7": _THETA7BAR,
    "Cbar7": _THETA7,
    "C5_sq": 5.0,
    "C7_sq": 49.0 / (_THETA7 * _THETA7),
    "C7_x_Cbar7": 7.0,
}
CHI_F = {
    "Kbar_2": 1.0,
    "Kbar_3": 1.0,
    "Kbar_4": 1.0,
    "P3": 2.0,
    "C4": 2.0,
    "P6": 2.0,
    "C9": 2.25,
    "Pet": 2.5,
    "C5": 2.5,
    "C7": 7.0 / 3.0,
    "Cbar7": 3.5,
    "C5_sq": 5.0,
    "C7_sq": 4.9,
    "C7_x_Cbar7": 7.0,
}
CHI_BAR_F = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "P3": 2.0,
    "C4": 2.0,
    "P6": 3.0,
    "C9": 4.5,
    "Pet": 5.0,
    "C5": 2.5,
    "C7": 3.5,
    "Cbar7": 7.0 / 3.0,
    "C5_sq": 6.25,
    "C7_sq": 12.25,
    "C7_x_Cbar7": 49.0 / 6.0,
}


def compute_values() -> dict[str, float]:
    vals: dict[str, float] = {}
    for k in KEYS:
        a, w, th = ALPHA[k], OMEGA[k], THETA[k]
        if FORMULA == "theta_ratio":
            vals[k] = max(a, th * (w / a) ** T)
        elif FORMULA == "chibarf_ratio":
            vals[k] = max(a, CHI_BAR_F[k] * (w / a) ** T)
        elif FORMULA == "theta_reflect":
            vals[k] = max(a, (th ** T) * (THETA_COMP[k] ** (1.0 - T)))
        elif FORMULA == "chif_chibarf_geom":
            vals[k] = max(a, (CHI_F[k] ** T) * (CHI_BAR_F[k] ** (1.0 - T)))
        else:
            raise ValueError(FORMULA)
    return vals


def main() -> int:
    vals = compute_values()
    print(
        json.dumps(
            {"species": "species2", "candidate_id": CANDIDATE_ID, "values": vals},
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
