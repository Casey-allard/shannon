#!/usr/bin/env python3
"""Evaluator for T3-P1D-W2-ANNEALED-ENTROPY-500 (Gate v6 species2)."""
import json
import math

VALUES = {
    "Kbar_2": 2.0006430019821138,
    "Kbar_3": 3.000964502973171,
    "Kbar_4": 4.0012860039642275,
    "P3": 2.0009632220918814,
    "C4": 2.112177820840604,
    "P6": 3.2238737910288555,
    "C9": 4.3546291276230065,
    "Pet": 4.260899832872471,
    "C5": 2.2592982031978446,
    "C7": 3.313761724735951,
    "Cbar7": 2.313440315327425,
    "C5_sq": 5.388062260192351,
    "C7_sq": 11.133123599810158,
    "C7_x_Cbar7": 7.58161641406723,
}


def main():
    print(json.dumps({
        "species": "species2",
        "candidate_id": "T3-P1D-W2-ANNEALED-ENTROPY-500",
        "formula": "phi_lambda(G)=ln Z_G(lambda)/ln lambda at lambda=500",
        "values": VALUES,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
