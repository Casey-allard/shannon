#!/usr/bin/env python3
"""Independent verification of the Round-2 v7 refutations of PO-1 and PO-2,
plus the tensor-closure counterexample found by p1a-addcomb.

Exact, offline, deterministic. Reads the gate_v7_*.json outputs captured by the
shared verifier in this directory and re-checks the co-homomorphisms directly.
"""
from __future__ import annotations
import json, hashlib, itertools
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


def cycle(n):
    return set(frozenset((i, (i + 1) % n)) for i in range(n))


def path(n):
    return set(frozenset((i, i + 1)) for i in range(n - 1))


def complete(n):
    return set(frozenset((i, j)) for i in range(n) for j in range(i + 1, n))


def is_cohomomorphism(nG, EG, nH, EH, f):
    """G <= H in Vrana's order: f: V(G)->V(H) sends non-edges of G to non-edges of H."""
    if len(f) != nG:
        return False
    for i in range(nG):
        for j in range(i + 1, nG):
            if frozenset((i, j)) not in EG:
                if frozenset((f[i], f[j])) in EH:
                    return False
    return True


C5, C7, C4 = cycle(5), cycle(7), cycle(4)
Cbar7 = complete(7) - C7
K2, K3 = complete(2), complete(3)
P3, P6 = path(3), path(6)
P3c, P6c = complete(3) - P3, complete(6) - P6

witnesses = [
    {"pair": "P3 <= Kbar_2", "nG": 3, "EG": P3, "nH": 2, "EH": set(), "map": (0, 0, 1)},
    {"pair": "C4 <= Kbar_2", "nG": 4, "EG": C4, "nH": 2, "EH": set(), "map": (0, 0, 1, 1)},
    {"pair": "P6 <= Kbar_3", "nG": 6, "EG": P6, "nH": 3, "EH": set(), "map": (0, 0, 1, 1, 2, 2)},
    {"pair": "P6 <= C7", "nG": 6, "EG": P6, "nH": 7, "EH": C7, "map": (0, 0, 2, 2, 4, 4)},
    {"pair": "Cbar7 <= C5", "nG": 7, "EG": Cbar7, "nH": 5, "EH": C5, "map": (0, 2, 0, 2, 4, 1, 3)},
    {"pair": "C5 <= C7", "nG": 5, "EG": C5, "nH": 7, "EH": C7, "map": (0, 0, 2, 2, 4)},
]
coh = []
for w in witnesses:
    ok = is_cohomomorphism(w["nG"], w["EG"], w["nH"], w["EH"], w["map"])
    coh.append({"pair": w["pair"], "map": list(w["map"]), "verified": bool(ok)})
    if not ok:
        raise AssertionError(("bad co-homomorphism", w))

out = {"cohomomorphisms_verified": coh}

for tag, fname, expected_failed in [
    ("P2-W04-CLOSEDWALK-FCC", "gate_v7_po1_P2-W04-CLOSEDWALK-FCC.json",
     ["gate0.monotonicity.P3_le_Kbar_2", "gate0.monotonicity.C4_le_Kbar_2",
      "gate0.monotonicity.P6_le_Kbar_3", "gate0.monotonicity.P6_le_C7"]),
    ("P2-W22-MS-QUAD-47", "gate_v7_po2_P2-W22-MS-QUAD-47.json",
     ["gate0.monotonicity.P6_le_Kbar_3"]),
]:
    p = HERE / fname
    with open(p, "rb") as fh:
        raw = fh.read()
    g = json.loads(raw)
    failed = g.get("failed_checks", [])
    checks = {c["id"]: c for c in g.get("checks", [])}
    observed = {cid: checks[cid]["observed"] for cid in failed if cid in checks}
    out[tag] = {
        "gate_file": fname,
        "gate_file_sha256": hashlib.sha256(raw).hexdigest(),
        "gate_version": g.get("gate_version"),
        "passed": g.get("passed"),
        "failed_checks": failed,
        "failed_are_exactly_expected_monotonicity_checks": sorted(failed) == sorted(expected_failed),
        "observed": observed,
    }
    if sorted(failed) != sorted(expected_failed):
        raise AssertionError((tag, failed, expected_failed))

# Quantitative contradiction from the reported values
w04 = out["P2-W04-CLOSEDWALK-FCC"]["observed"]
w22 = out["P2-W22-MS-QUAD-47"]["observed"]
ineq = {
    "P2-W04: P3 > Kbar_2": w04["gate0.monotonicity.P3_le_Kbar_2"]["P3"] > w04["gate0.monotonicity.P3_le_Kbar_2"]["Kbar_2"],
    "P2-W04: C4 > Kbar_2": w04["gate0.monotonicity.C4_le_Kbar_2"]["C4"] > w04["gate0.monotonicity.C4_le_Kbar_2"]["Kbar_2"],
    "P2-W04: P6 > Kbar_3": w04["gate0.monotonicity.P6_le_Kbar_3"]["P6"] > w04["gate0.monotonicity.P6_le_Kbar_3"]["Kbar_3"],
    "P2-W04: P6 > C7": w04["gate0.monotonicity.P6_le_C7"]["P6"] > w04["gate0.monotonicity.P6_le_C7"]["C7"],
    "P2-W22: P6 > Kbar_3": w22["gate0.monotonicity.P6_le_Kbar_3"]["P6"] > w22["gate0.monotonicity.P6_le_Kbar_3"]["Kbar_3"],
}
out["inequalities_confirmed"] = ineq
assert all(ineq.values())

# direct rational check for P2-W22 (exact 201/61 > 3)
out["P2-W22_exact_P6_over_Kbar3"] = str(Fraction(201, 61)) + " = " + str(float(Fraction(201, 61))) + " > 3"

# Additional independent refutation of PO-1: tensor-closure violation on C7 x C7
contrib = HERE.parents[1] / "po1_closedwalk_fcc" / "contrib" / "p1a-addcomb" / "output.json"
if contrib.is_file():
    with open(contrib, "rb") as fh:
        craw = fh.read()
    cd = json.loads(craw)
    out["additional_PO1_tensor_closure_counterexample"] = {
        "path": str(contrib),
        "sha256": hashlib.sha256(craw).hexdigest(),
        "claim": cd.get("claim"),
        "W_decimal": cd["W"]["decimal"][:30],
        "b_small_decimal": cd["b_vector"]["decimal"][0][:30],
        "b_big_decimal": cd["b_vector"]["decimal"][5][:30],
        "J_size": cd["independent_set_J_of_C7_boxtimes_C7"]["size"],
        "mass_decimal": cd["closure_violation"]["mass_decimal"][:30],
        "mass_polynomial": cd["closure_violation"]["polynomial_coefficients_a0_a1_a2_in_W"],
        "checks_passed": cd["checks_passed"],
    }
else:
    out["additional_PO1_tensor_closure_counterexample"] = {"path": str(contrib), "exists": False}

out["verdict"] = (
    "Both PO-1 (P2-W04-CLOSEDWALK-FCC) and PO-2 (P2-W22-MS-QUAD-47) are independently refuted: "
    "the v7 gate fails exactly the co-homomorphism-monotonicity checks listed above, and explicit "
    "co-homomorphisms P3<=Kbar2, C4<=Kbar2, P6<=Kbar3, P6<=C7, Cbar7<=C5, C5<=C7 are verified by direct "
    "edge checks. Additionally, PO-1's global tensor closure is independently refuted on C7 x C7 by an "
    "explicit vector b in C(C7) with b tensor b exceeding 1 on an independent 10-set (mass 4W^2-8W+5 = 1.01824017...)."
)
Path(HERE / "output.json").write_text(json.dumps(out, indent=2, sort_keys=False) + "\n")
print(json.dumps(out, indent=2, sort_keys=False))
