#!/usr/bin/env python3
"""Compile exact rational D4-restriction certificates for phase-1 candidates.
Two exact methods:
 (a) coordinate projection onto a 4-subset W with T|_{W^3} diagonal (0/1 maps + scaling);
 (b) exact block-map ansatz A=B=block indicators, C solved over Q (p1_block_ansatz).
Anything else is recorded as numeric-only / open. Writes outputs/p1_d4_certificates.json."""
import sys, os, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import w3p1_lib as L
from p1_candidates import get_candidates

OUT = Path(__file__).resolve().parent.parent / "outputs"
scan = json.loads((OUT / "p1_scan.json").read_text())["candidates"]
blk = json.loads((OUT / "p1_block_ansatz.json").read_text())["candidates"]
cands = get_candidates()

out = {"meta": {"agent": "c7-t-w3", "phase": 1,
                "meaning": "Explicit rational maps A,B,C in Q^{4x7} with (A(x)B(x)C)T = D4 exactly. This is an exact certificate of Q(T) >= 4 over Q and C, hence Q~(T) >= Q(T) >= 4 >= vartheta(C7), and H(T) >= 4 for every admissible monotone submultiplicative normalized H (since H(T) >= Q~(T)).",
                "methods": {"coord": "A rows = (1/d_w) e_w^T, B=C rows = e_w^T for W=(w0,..,w3), d_w=T[w,w,w] nonzero; exact if T restricted to W^3 is diagonal.",
                            "block": "A=B=0/1 block-indicator matrix of a partition of [7] into four nonempty blocks; C solved exactly over Q from the linear equation (A(x)B(x)C)T=D4."}},
       "candidates": {}}

def coord_maps(T, W):
    As = []; Bs = []; Cs = []
    for idx, w in enumerate(W):
        d = T[w][w][w]
        As.append([Fraction(1, 1) / d if u == w else Fraction(0) for u in range(7)])
        Bs.append([Fraction(1) if u == w else Fraction(0) for u in range(7)])
        Cs.append([Fraction(1) if u == w else Fraction(0) for u in range(7)])
    return As, Bs, Cs

def maps_to_json(maps):
    return [[[str(x) for x in row] for row in M] for M in maps]

n_exact = 0
for name, (T, desc) in cands.items():
    rec = {"description": desc, "flattening_ranks_Q": L.flattening_ranks(T),
           "support_size": sum(1 for u in range(7) for a in range(7) for b in range(7) if T[u][a][b] != 0)}
    cert = None
    # (a) coordinate
    W = scan.get(name, {}).get("coord_D4_certificate_W")
    if W is not None:
        maps = coord_maps(T, W)
        ok, Phi = L.verify_D4_exact(T, *maps)
        if ok:
            cert = ("coordinate_projection", {"W": W}, maps)
    # (b) block ansatz (only if coord absent; still record)
    if cert is None and blk.get(name, {}).get("found_exact"):
        blocks = blk[name]["blocks"]
        maps = [[[Fraction(x) for x in row] for row in M] for M in blk[name]["maps_exact"]]
        ok, Phi = L.verify_D4_exact(T, *maps)
        if ok:
            cert = ("block_ansatz_A_eq_B", {"blocks": blocks}, maps)
    if cert is not None:
        n_exact += 1
        method, meta, maps = cert
        rec["exact_D4_certificate"] = {"method": method, "meta": meta, "verified": True,
                                       "maps_rational": maps_to_json(maps)}
        rec["plain_Q_ge_4_exact"] = True
    else:
        rec["exact_D4_certificate"] = None
        rec["plain_Q_ge_4_exact"] = False
        rec["numeric_D4_residual"] = scan.get(name, {}).get("D4_numeric_best_residual")
        rec["status"] = "numeric-only (D4 restriction numerically found, not exact-certified); plain Q(T) not decided by this run"
    out["candidates"][name] = rec
    print(name, "exact_Q_ge_4:", rec["plain_Q_ge_4_exact"],
          rec["exact_D4_certificate"]["method"] if cert else "NUMERIC_ONLY",
          rec.get("numeric_D4_residual", ""), flush=True)

out["summary"] = {"total_candidates": len(cands), "exact_Q_ge_4_certified": n_exact,
                  "not_exactly_decided": len(cands) - n_exact}
with open(OUT / "p1_d4_certificates.json", "w") as f:
    json.dump(out, f, indent=1)
print("WROTE", OUT / "p1_d4_certificates.json", out["summary"])
