#!/usr/bin/env python3
"""Evaluator for T3-P1D-W2-TSALLIS-QLOG-Q2-L100 (Gate v6 species2)."""
import json

VALUES = {
    "Kbar_2": 1.0100019902980397,
    "Kbar_3": 1.0101000297069214,
    "Kbar_4": 1.010101000394138,
    "P3": 1.0100029515620235,
    "C4": 1.010051497772688,
    "P6": 1.0101007637710184,
    "C9": 1.0101010090151963,
    "Pet": 1.010101008196241,
    "C5": 1.0100810084968814,
    "C7": 1.0101008686441686,
    "Cbar7": 1.0100867231600885,
    "C5_sq": 1.0101010100946213,
    "C7_sq": 1.0101010101010102,
    "C7_x_Cbar7": 1.01010101010101,
}


def main():
    print(json.dumps({
        "species": "species2",
        "candidate_id": "T3-P1D-W2-TSALLIS-QLOG-Q2-L100",
        "formula": "phi_{q,lambda}(G)=log_q(Z_G(lambda))/log_q(lambda) at q=2, lambda=100",
        "values": VALUES,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
