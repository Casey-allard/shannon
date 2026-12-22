#!/usr/bin/env python3
"""c7-e-w5 Phase 73: independent audit of order-permutation candidates.

w3 guidance (02_guidance.json) reports that the natural coordinate order of
D7317 is NOT a local optimum of R_phi: adjacent swaps [1,2] and [4,5] improve
(decimal values), with [4,5] giving 0.9689125033620236 (claimed).  We
independently re-evaluate D[:,order] and construct the permuted generator
K' = K[:,order] (then canonical RREF), auditing the resulting n21 subspace
from scratch: rank/pivots, exhaustive hitting, D by MITM at four splits +
nullspace enumeration + full-syndrome DP histogram, float/Decimal70 trie,
pure-Python recursive evaluator, exact comparison to baseline and to w3's
float claim.

Reads only w3 guidance + our own code.  Writes only under members/c7-e-w5/.
"""
from __future__ import annotations

import importlib.util
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
MEMBERS = ROOT.parent
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import crosscheck as xcheck  # noqa: E402

# load our candidate-audit module (filename starts with digits)
spec = importlib.util.spec_from_file_location(
    "p73_cand_audit", str(HERE / "05_audit_candidates.py"))
pa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pa)


def main():
    t0 = time.time()
    g = json.loads((MEMBERS / "c7-e-w3" / "outputs" / "02_guidance.json").read_text())
    bl = g["baselines"]["n21_D7317"]
    adj = bl["order_landscape"]["adjacent_swaps"]
    improving = [(a["swap"], a["R_phi"], a["delta_vs_natural"]) for a in adj
                 if a.get("delta_vs_natural", 0.0) < 0.0]
    print("w3 reported improving adjacent swaps:", improving, flush=True)
    BASE = al.PHASE73_BASELINE_INFO["n21"]
    K = np.array(al.K21_D7317, dtype=np.int64)
    R0, piv0 = al.rref_mod7(K.tolist())
    D0 = al.build_D_mitm(R0, split_left=10)
    print(f"baseline D={len(D0)} pivots={piv0}", flush=True)

    results = []
    for swap, w3_rphi, w3_delta in improving:
        order = list(range(21))
        i, j = swap
        order[i], order[j] = order[j], order[i]
        # independent re-evaluation on permuted D
        st_perm = al.trie_float(D0[:, order])
        in_agreement = abs(st_perm["R_phi"] - w3_rphi) <= 1e-11
        Kp = K[:, order].tolist()
        label = f"order_swap_{i}_{j}"
        print(f"\n== {label}: order={order} Dperm_trie R_phi={st_perm['R_phi']:.16f} "
              f"w3={w3_rphi:.16f} agree={in_agreement} ==", flush=True)
        rec, td = pa.audit_candidate(Kp, label, do_dp=True)
        print(f"  RREF pivots={rec['pivots']} rank={rec['rank']} D={rec['D']} "
              f"splits={rec['D_splits']} equal={rec['D_splits_all_equal_lex']} "
              f"enum_eq={rec['D_nullspace_enum_equals_mitm_lex']} "
              f"dp_match={rec['D_weight_histogram_dp_matches_mitm']}", flush=True)
        print(f"  hit_bad={rec['hitting']['bad_nonzero']}/{rec['hitting']['nonzero_words']} "
              f"valid={rec['D_validity']['all_valid']} "
              f"recursive_agree={rec['crosscheck_recursive']['all_agree_1e-11']}", flush=True)
        print(f"  dec70 R_phi={al.dec_to_str(td['R_phi'])}", flush=True)
        print(f"  dec70 R2={al.dec_to_str(td['R2'])}", flush=True)
        delta = Decimal(BASE["R_phi_decimal70"]) - td["R_phi"]
        delta_f = BASE["R_phi"] - st_perm["R_phi"]
        structural_ok = bool(
            rec["rank"] == 7 and rec["hitting"]["bad_nonzero"] == 0 and
            rec["hitting"]["nonzero_words"] == 823542 and rec["D"] == 7317 and
            rec["D_splits_all_equal_lex"] and rec["D_nullspace_enum_equals_mitm_lex"] and
            rec["D_weight_histogram_dp_matches_mitm"] and rec["D_validity"]["all_valid"] and
            rec["crosscheck_recursive"]["all_agree_1e-11"])
        results.append({
            "label": label, "swap": swap, "order": order,
            "w3_reported_R_phi": w3_rphi, "w3_reported_delta": w3_delta,
            "D_permuted_float_R_phi": st_perm["R_phi"],
            "D_permuted_float_agrees_w3_1e-11": bool(in_agreement),
            "K_input": Kp, "K_rref": rec["K_rref"],
            "rank": rec["rank"], "pivots": rec["pivots"], "K_is_RREF": rec["K_is_RREF"],
            "hitting": rec["hitting"], "D": rec["D"], "D_splits": rec["D_splits"],
            "D_splits_all_equal_lex": rec["D_splits_all_equal_lex"],
            "D_nullspace_enum_equals_mitm_lex": rec["D_nullspace_enum_equals_mitm_lex"],
            "D_weight_histogram_dp_matches_mitm": rec["D_weight_histogram_dp_matches_mitm"],
            "D_weight_histogram": rec["D_weight_histogram"],
            "D_validity": rec["D_validity"],
            "stats_float": rec["stats_float"],
            "stats_decimal70": rec["stats_decimal70"],
            "recursive_crosscheck_all_agree": rec["crosscheck_recursive"]["all_agree_1e-11"],
            "vs_baseline": {
                "baseline_R_phi_decimal70": BASE["R_phi_decimal70"],
                "candidate_R_phi_decimal70": al.dec_to_str(td["R_phi"]),
                "improvement_baseline_minus_candidate": al.dec_to_str(delta),
                "float_delta": delta_f,
                "strictly_better": bool(delta > Decimal("1e-50")),
                "candidate_R_phi_le_0": bool(td["R_phi"] <= 0),
                "w3_reported_delta_float": w3_delta,
                "delta_agrees_w3_1e-11": bool(abs(delta_f - w3_delta) <= 1e-11),
            },
            "verdict_structural": "PASS" if structural_ok else "FAIL",
        })
        print(f"  vs baseline: delta(old-new)={al.dec_to_str(delta)} better={delta > 0} "
              f"structural={results[-1]['verdict_structural']}", flush=True)
    out = {
        "auditor": "c7-e-w5 (p73-w5)", "phase": 73,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "source": str((MEMBERS / "c7-e-w3" / "outputs" / "02_guidance.json").relative_to(MEMBERS)),
        "baseline_R_phi_decimal70": BASE["R_phi_decimal70"],
        "w3_natural_order_landscape": {
            "natural_order": bl["order_landscape"]["natural_order"],
            "natural_R_phi": bl["order_landscape"]["natural_R_phi"],
            "orders_better_than_natural_count": bl["order_landscape"]["orders_better_than_natural_count"],
            "orders_better_than_natural": bl["order_landscape"]["orders_better_than_natural"],
            "n_orders_evaluated": bl["order_landscape"]["n_orders_evaluated"],
        },
        "results": results,
        "n_audited": len(results),
        "any_new_best": any(r["vs_baseline"]["strictly_better"] for r in results),
        "any_R_phi_le_0": any(r["vs_baseline"]["candidate_R_phi_le_0"] for r in results),
        "wall_seconds": round(time.time() - t0, 3),
    }
    outp = OUT / "ptc_phase73_order_probe_audit.json"
    outp.write_text(json.dumps(out, indent=1,
                               default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print("\nwrote", outp, "wall", out["wall_seconds"], "s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
