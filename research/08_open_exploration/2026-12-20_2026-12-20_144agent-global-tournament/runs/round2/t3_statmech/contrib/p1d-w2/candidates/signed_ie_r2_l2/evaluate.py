#!/usr/bin/env python3
"""Evaluator for T3-P1D-W2-SIGNED-IE-R2-L2 (Gate v6 species2)."""
import json

VALUES = {
    "Kbar_2": 3.1699250014423126,
    "Kbar_3": 4.754887502163469,
    "Kbar_4": 6.339850002884625,
    "P3": 3.4594316186372978,
    "C4": 6.022367813028454,
    "P6": 9.709083812550345,
    "C9": 16.586590601377768,
    "Pet": 20.022515467130436,
    "C5": 8.24317398347295,
    "C7": 12.542790061554902,
    "Cbar7": 15.17379423342137,
    "C5_sq": 49.594843046387545,
    "C7_sq": 89.56410852206722,
    "C7_x_Cbar7": 91.19876943063885,
}

Z_EXACT = {
    "Kbar_2": "9", "Kbar_3": "27", "Kbar_4": "81", "P3": "11", "C4": "65",
    "P6": "837", "C9": "98415", "Pet": "1065069", "C5": "303", "C7": "5967",
    "Cbar7": "36963", "C5_sq": "850227968693043",
    "C7_sq": "915130858293892797325354323",
    "C7_x_Cbar7": "2841614539734039045540865479",
}


def main():
    print(json.dumps({
        "species": "species2",
        "candidate_id": "T3-P1D-W2-SIGNED-IE-R2-L2",
        "formula": "phi^(r)_lambda(G)=ln Z_G^(r)(lambda)/ln lambda, r=2, lambda=2",
        "values": VALUES,
        "Z_truncated_exact": Z_EXACT,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
