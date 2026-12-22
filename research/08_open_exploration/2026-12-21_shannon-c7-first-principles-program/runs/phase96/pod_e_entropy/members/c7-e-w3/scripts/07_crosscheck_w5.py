#!/usr/bin/env python3
"""Phase 96 c7-e-w3 step 07: cross-check own nested verification against
w5's independent Phase96 nested audit (read-only)."""
import json
from decimal import Decimal, getcontext
from pathlib import Path
OUT = Path(__file__).resolve().parent.parent / "outputs"
W5 = Path(__file__).resolve().parents[2] / "c7-e-w5" / "outputs"
getcontext().prec = 260
j05 = json.loads((OUT / "05_nested_verify.json").read_text())
own_pairs = j05["pairs"]
checks = []
def ck(name, ok, detail=""):
    checks.append(dict(check=name, ok=bool(ok), detail=str(detail)))
    if not ok:
        print("FAIL", name, detail, flush=True)
wp = W5 / "ptc_phase96_nested_audit.json"
if wp.exists():
    w5 = json.loads(wp.read_text())
    ncmp = 0
    for c in w5["candidates"]:
        key_match = [p for p in own_pairs if p["n_out"] == c["n"] and p["A"] == int(c["A"][1:])
                     and p["B_n"] == c["B_n"] and p["best_j"] == c["B_j"]]
        ck(f"w5_match_{c['id']}_found", len(key_match) == 1, f"{len(key_match)}")
        if not key_match:
            continue
        p = key_match[0]
        d = abs(Decimal(p["R_phi"]) - Decimal(c["R_phi_decimal"]))
        ck(f"w5_{c['id']}_Rphi", d < Decimal("1e-210"), f"{d:.3e}")
        ck(f"w5_{c['id']}_D", int(p["D"]) == int(c["D"]), f"{p['D']} vs {c['D']}")
        dp = abs(Decimal(p["pnz"]) - Decimal(c["pnz_decimal"]))
        ck(f"w5_{c['id']}_pnz", dp < Decimal("1e-210"), f"{dp:.3e}")
        for ok_, wk in (("R2", "R2_decimal"),
                        ("R_full", "R_full_decimal"), ("Ea", "Ea_decimal"),
                        ("target", "target_decimal"), ("Z", "Z_decimal"),
                        ("C_full", "C_full_decimal")):
            dd = abs(Decimal(p[ok_]) - Decimal(c[wk]))
            ck(f"w5_{c['id']}_{ok_}", dd < Decimal("1e-210"), f"{dd:.3e}")
        # w5 nested audit R_J uses a LINEAR mixture RJ_B+sum q RJ_A(t), which
        # is not the exact trie R_J (x-level EC must be averaged before log).
        # Record the discrepancy; do not adopt w5's R_J.
        rj_diff = abs(Decimal(p["R_J"]) - Decimal(c["R_J_decimal"]))
        out_rj = globals().setdefault("RJ_DISCREPANCIES", {})
        out_rj[c["id"]] = f"{rj_diff:.3E}"
        ncmp += 1
    # phase95 record rebuild compare
    for c in w5["phase95_record_rebuild"].values():
        n = c["n"]
        rec = [r for r in json.loads((OUT / "01_factors_records.json").read_text())["records"] if r["n"] == n][0]
        d = abs(Decimal(rec["R_phi"]) - Decimal(c["R_phi_decimal"]))
        ck(f"w5_p95_record_n{n}_Rphi", d < Decimal("1e-215"), f"{d:.3e}")
    out = dict(phase=96, member="c7-e-w3", step="07_crosscheck_w5",
               R_J_w5_discrepancies=globals().get("RJ_DISCREPANCIES", {}),
               w5_candidates_compared=ncmp,
               checks=checks, checks_total=len(checks),
               checks_passed=sum(1 for x in checks if x["ok"]),
               checks_failed=sum(1 for x in checks if not x["ok"]))
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    (OUT / "07_crosscheck_w5.json").write_text(json.dumps(out, indent=1))
    print("CROSSCHECK", out["verdict"], out["checks_passed"], "/", out["checks_total"])
else:
    print("w5 nested audit not present yet")
