#!/usr/bin/env python3
r"""c7-e-w5 Phase-68 audit #1: independent re-verification of the three
factor records (n15 D563 rank5, K6_Rphimin rank2 D11, n9 C1 rank3 D41).

Checks: RREF/rank/pivots, exhaustive hitting over all 7^r-1 nonzero words,
D by exact meet-in-the-middle (+ brute 3^n for n<=15, with set equality),
float64 and 70-digit Decimal Rphi/R2/RJ/Rfull/H-L/Ea/target/Cfull/Z,
agreement with PHASE68_BRIEF claims, and H-L = ln Z at Decimal precision.
"""
from __future__ import annotations

import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []


def check(cid, ok, detail=""):
    ok = bool(ok)
    CHECKS.append({"id": cid, "pass": ok, "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + (" :: " + str(detail)[:400] if detail else ""), flush=True)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


def dclose(a, b, tol):
    return abs(Decimal(str(a)) - Decimal(str(b))) <= Decimal(str(tol))


FACTORS = [
    ("n15", A.K15_D563),
    ("k6", A.K6MIN),
    ("n9", A.K9C1),
]

print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)
report = {"phase": 68, "member": "c7-e-w5", "script": "01_factor_audit.py",
          "python": sys.version.split()[0], "numpy": np.__version__, "factors": {}}

for name, K in FACTORS:
    print(f"=== factor {name} audit ===", flush=True)
    n = len(K[0])
    R, piv = A.rref_mod7(K)
    claim = A.CLAIMS[name]
    rec = {
        "n": n, "K_input": [[int(v) % 7 for v in row] for row in K],
        "K_rref": R, "rank": len(R), "pivots": piv,
    }
    check(f"{name}.rows_are_RREF", R == rec["K_input"],
          {"rank": len(R), "pivots": piv})
    check(f"{name}.rank_claim", len(R) == claim["rank"], {"rank": len(R), "claimed": claim["rank"]})
    if "pivots" in claim:
        check(f"{name}.pivots_claim", piv == claim["pivots"], {"pivots": piv, "claimed": claim["pivots"]})
    h = A.hitting_brute(K)
    rec["hitting"] = h
    check(f"{name}.hitting_bad0",
          h["bad_nonzero"] == 0 and h["nonzero_words"] == claim["nonzero_words"],
          {"bad_nonzero": h["bad_nonzero"], "nonzero_words": h["nonzero_words"],
           "total_words": h["total_words"]})
    t = time.time()
    Dm = A.build_D_mitm(K)
    print(f"  {name} MITM D size {len(Dm)} in {time.time()-t:.2f}s", flush=True)
    rec["D_mitm_size"] = int(len(Dm))
    check(f"{name}.D_claim", len(Dm) == claim["D"], {"D_mitm": len(Dm), "claimed": claim["D"]})
    if n <= 15:
        t = time.time()
        Dd = A.build_D_direct(K)
        print(f"  {name} direct 3^{n} D size {len(Dd)} in {time.time()-t:.2f}s", flush=True)
        eq = A.D_sets_equal(Dd, Dm)
        rec["D_direct_size"] = int(len(Dd))
        check(f"{name}.D_direct_agrees", len(Dd) == len(Dm) and eq,
              {"D_direct": len(Dd), "agree": eq, "digest_mitm": A.D_digest(Dm),
               "digest_direct": A.D_digest(Dd)})
    else:
        Dd = None
    rec["D_digest"] = A.D_digest(Dm)

    sf = A.trie_float(Dm)
    sd = A.trie_decimal(Dm, prec=70)
    rec["stats_float"] = sf
    rec["stats_decimal_70"] = {k: (str(v) if isinstance(v, Decimal) else v) for k, v in sd.items()
                               if not isinstance(v, dict)}
    for key, dec_key in [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"),
                         ("R_full", "R_full"), ("HminusL", "HminusL"),
                         ("Ea", "Ea"), ("target", "target"), ("C_full", "C_full"), ("Z", "Z")]:
        if key in claim:
            check(f"{name}.{key}_float_claim", close(sf[dec_key], claim[key], 1e-11),
                  {"computed": sf[dec_key], "claimed": claim[key], "delta": float(sf[dec_key] - claim[key])})
            check(f"{name}.{key}_decimal_claim", dclose(sd[dec_key], claim[key], Decimal("1e-10")),
                  {"computed": A.dec_to_str(sd[dec_key])[:50], "claimed": claim[key]})
    # Decimal float agreement
    for key in ["R_phi", "R2", "R_J", "R_full", "HminusL"]:
        check(f"{name}.{key}_float_eq_decimal", abs(float(sd[key]) - sf[key]) <= 1e-11,
              {"float": sf[key], "decimal_float": float(sd[key]), "delta": float(sd[key]) - sf[key]})
    check(f"{name}.HminusL_eq_lnZ_dec", abs(sd["HminusL"] - sd["lnZ"]) < Decimal("1e-60"),
          {"HminusL": A.dec_to_str(sd["HminusL"])[:40], "lnZ": A.dec_to_str(sd["lnZ"])[:40]})
    if name == "n15":
        check("n15.Rphi_decimal_prefix_claim",
              A.dec_to_str(sd["R_phi"]).startswith(A.CLAIMS["n15"]["R_phi_dec"]),
              {"computed": A.dec_to_str(sd["R_phi"])[:60], "claimed_prefix": A.CLAIMS["n15"]["R_phi_dec"]})
    rec["checks"] = [c for c in CHECKS if c["id"].startswith(name + ".")]
    report["factors"][name] = rec

report["checks"] = CHECKS
report["n_checks"] = len(CHECKS)
report["n_failed"] = sum(1 for c in CHECKS if not c["pass"])
report["status"] = "PASS" if report["n_failed"] == 0 else "FAIL"
report["elapsed_s"] = round(time.time() - T0, 2)

with open(OUT / "01_factor_audit.json", "w") as f:
    json.dump(report, f, indent=1, default=str)
print(f"\nFACTOR AUDIT: {report['status']} ({report['n_checks']} checks, {report['n_failed']} failed, {report['elapsed_s']}s)", flush=True)
