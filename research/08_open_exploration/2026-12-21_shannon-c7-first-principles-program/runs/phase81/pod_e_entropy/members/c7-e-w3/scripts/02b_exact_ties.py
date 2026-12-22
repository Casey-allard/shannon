#!/usr/bin/env python3
"""c7-e-w3 Phase81: exact Decimal tie checks for factor order alternatives.

Saves outputs/02b_exact_ties.json:
  * exact identity R_phi (and R2, R_J, R_full) for n6, n12, n15, n21;
  * exact R_phi of DP-optimal alternative orders for n12/n15 and of the n21
    positions 9<->11 swap and n21 SA-best order, with exact secondary diffs.
"""
from __future__ import annotations
import importlib
import json
import os
import sys
import time
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
sys.path.insert(0, HERE)
L = importlib.import_module("00_lib")


def main():
    t0 = time.time()
    out = {"precision": 80}
    # n6, n12, n15
    for name, K in [("n6", L.K6), ("n12", L.K12), ("n15", L.K15)]:
        D = L.D_brute(K)
        wt = L.signed_weight(D)
        n = D.shape[1]
        a = L.trie_decimal(D, wt, order=list(range(n)), prec=80)
        out[name] = {
            "identity": {k: str(a[k]) for k in ("R_phi", "R2", "R_J", "R_full")},
        }
        if name in ("n12", "n15"):
            alt = [0, 1, 8, 3, 4, 11, 10, 9, 7, 6, 5, 2] if name == "n12" else \
                  [0, 1, 2, 3, 4, 5, 6, 14, 13, 12, 11, 10, 9, 8, 7]
            b = L.trie_decimal(D, wt, order=alt, prec=80)
            out[name]["dp_alt_order"] = {
                "order": alt,
                "R_phi": str(b["R_phi"]),
                "R2": str(b["R2"]), "R_J": str(b["R_J"]),
                "dR_phi": str(b["R_phi"] - a["R_phi"]),
                "dR2": str(b["R2"] - a["R2"]),
                "dR_J": str(b["R_J"] - a["R_J"]),
            }
        print(name, "exact identity Rphi", L.dec_str(a["R_phi"], 55), flush=True)
    # n21
    D21, _ = L.D_mitm(L.K21, split=10)
    wt21 = L.signed_weight(D21)
    a = L.trie_decimal(D21, wt21, order=list(range(21)), prec=80)
    out["n21"] = {"identity": {k: str(a[k]) for k in ("R_phi", "R2", "R_J", "R_full")}}
    o = list(range(21))
    o[9], o[11] = o[11], o[9]
    for label, order in [("swap_9_11", o)]:
        b = L.trie_decimal(D21, wt21, order=order, prec=80)
        out["n21"][label] = {"order": order, "R_phi": str(b["R_phi"]),
                             "dR_phi": str(b["R_phi"] - a["R_phi"]),
                             "dR2": str(b["R2"] - a["R2"]),
                             "dR_J": str(b["R_J"] - a["R_J"])}
        print("n21", label, "dRphi", L.dec_str(b["R_phi"] - a["R_phi"], 45), flush=True)
    # n21 SA-best order (from outputs/03_search_n21.json after JSON key repair)
    p = os.path.join(OUT, "03_search_n21.json")
    if os.path.exists(p):
        txt = open(p).read().replace('better_than_identity("1e-12)', 'better_than_identity_1e-12')
        rep = json.loads(txt)
        order = rep["best"]["order"]
        b = L.trie_decimal(D21, wt21, order=order, prec=80)
        out["n21"]["search_best_order"] = {"order": order, "R_phi": str(b["R_phi"]),
                                           "dR_phi": str(b["R_phi"] - a["R_phi"]),
                                           "dR2": str(b["R2"] - a["R2"]),
                                           "dR_J": str(b["R_J"] - a["R_J"])}
        print("n21 search_best dRphi", L.dec_str(b["R_phi"] - a["R_phi"], 45), flush=True)
    out["seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "02b_exact_ties.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("WROTE 02b_exact_ties.json", flush=True)


if __name__ == "__main__":
    main()
