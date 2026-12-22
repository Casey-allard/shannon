#!/usr/bin/env python3
"""Phase 98 resume (c7-e-w5): independent PTC re-audit of Phase97 rate/records.

Reuses ONLY the member's own independent audit code from Phase97 w5
(c7-e-w5/scripts), executed fresh with outputs redirected into
resume_outputs/.  No w1/w2/w3 implementation code is imported.

Steps:
  1. rec01: exact Decimal atom metrics, Z_A constancy, q vectors, fixed point,
     independent Pareto DP through N=10000, asymptotics/invariants.
  2. rec04: parse/evaluate all 3233 w1 recipes (exact Decimal state, rank,D).
  3. rec06: exact Q(u) proof p*(n21)=p*(n12), lambda, rate source triples.
Writes aggregated summary resume_outputs/ptc_phase97_audit_summary.json.
"""
from __future__ import annotations
import importlib.util, json, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "resume_outputs"
OUT.mkdir(parents=True, exist_ok=True)
P97W5 = MEMBER.parents[3] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w5" / "scripts"

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod

def main():
    t0 = time.time()
    res = {"member": "c7-e-w5", "phase": 98, "audit": "phase97 rate/records",
           "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    # ---- extension/asymptotics/DP (includes exact replay of best DP trees)
    sys.argv = ["02_extension_audit.py", "10000"]
    m02 = load("p97_w5_02", P97W5 / "02_extension_audit.py")
    m02.OUT = OUT
    m02.rec.OUT = OUT
    rc02 = m02.main()
    ext = json.loads((OUT / "ptc_phase97_extension_audit.json").read_text())
    res["extension_audit"] = {"returncode": rc02, "verdict": ext["verdict"],
        "checks": ext["checks"], "fixed_point_and_rates": ext["fixed_point_and_rates"],
        "min_R_over_n": ext["min_R_over_n"],
        "invariants": ext["invariants"],
        "baselineA_strict_lower": ext["baseline_additive_closure_le300"]["n_strict_lower"],
        "baselineB_strict_lower": ext["baseline_additive_w2_blocks"]["n_strict_lower"],
        "tail_recurrence": ext["tail_recurrence"],
        "elapsed_sec": ext["elapsed_sec"]}
    # ---- w1 recipe exact audit (120-digit tokens)
    m04 = load("p97_w5_04", P97W5 / "04_w1_recipe_audit.py")
    m04.OUT = OUT
    m04.rec.OUT = OUT
    rc04 = m04.main()
    rec = json.loads((OUT / "ptc_phase97_w1_recipe_audit.json").read_text())
    res["w1_recipe_audit"] = {"returncode": rc04, "verdict": rec.get("verdict"),
        "checks": rec.get("checks"), "max_rel_diff_R_vs_w1": rec.get("max_rel_diff_R_vs_w1"),
        "n_records": rec.get("n_records")}
    # ---- exact Q(u) proof
    m06 = load("p97_w5_06", P97W5 / "06_exact_Qu_proof.py")
    m06.OUT = OUT
    rc06 = m06.main()
    qu = json.loads((OUT / "ptc_phase97_exact_Qu_proof.json").read_text())
    res["exact_Qu_proof"] = {"returncode": rc06, "verdict": qu["verdict"],
        "checks": qu["checks"],
        "pstar_n21_decimal_prefix": qu["pstar_n21_decimal"][:120],
        "pstar_n12_decimal_prefix": qu["pstar_n12_decimal"][:120],
        "lambda21_prefix": qu["lambda_n21"]["decimal"][:80],
        "lambda12_prefix": qu["lambda_n12"]["decimal"][:80]}
    # aggregate PASS/FAIL
    ok = True
    for k in ("extension_audit", "w1_recipe_audit", "exact_Qu_proof"):
        if res[k]["verdict"] != "PASS" or res[k]["returncode"] != 0:
            ok = False
    res["verdict"] = "PASS" if ok else "FAIL"
    # rate = (R21(0)-delta21*p*)/21 recomputed from exact Decimal strings
    from decimal import Decimal
    fpr = ext["fixed_point_and_rates"]
    res["rates"] = {"pstar": fpr["pstar_n21"], "pstar_equal": fpr["pstar_equal"],
        "rstar_n21": fpr["rstar_n21"], "r12_at_pstar": fpr["r12_at_pstar"],
        "c21_per_step": fpr["c21_per_f2_step"], "rstar_float": fpr["rstar_float"]}
    res["elapsed_sec_total"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase97_audit_summary.json").write_text(json.dumps(res, indent=1))
    print("\n== PHASE97 RESUME AUDIT:", res["verdict"], "elapsed", res["elapsed_sec_total"], flush=True)
    print("p* =", res["rates"]["pstar"][:90], flush=True)
    print("r* =", res["rates"]["rstar_n21"][:90], flush=True)
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
