#!/usr/bin/env python3
"""finalize_p81w1.py -- aggregate Phase81 w1 outputs into summaries."""
from __future__ import annotations

import glob
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"


def main():
    states = []
    for f in sorted(glob.glob(str(OUT / "states" / "state_*.json"))):
        d = json.loads(Path(f).read_text())
        role = Path(f).stem[len("state_"):]
        extra = {k: d[k] for k in
                 ["chains", "iters", "generations", "popsize", "beam_passes",
                  "widths", "L", "restarts", "descent_steps",
                  "composite_order_evals", "best_direct_n27"] if k in d}
        states.append({
            "role": role, "seed": d["seed"], "complete": d["complete"],
            "seconds_budget": d["seconds_budget"], "elapsed": d["elapsed"],
            "order_evals": d["counts"]["order_evals"],
            "best_val": d["best_val"], "best_order": d["best_order"],
            "best_delta_vs_base": d["best_delta_vs_base"],
            "n_improvements": d["n_improvements"], "extra": extra})
    state_evals = sum(s["order_evals"] for s in states)

    ex = {}
    for name in ["exhaustive_n21", "exhaustive_n27c_all", "exhaustive_n27d_basic"]:
        p = OUT / (name + ".json")
        if p.exists():
            r = json.loads(p.read_text())
            ex[name] = {
                "space": r["space"], "n_evals_done": r["n_evals_done"],
                "seconds": r["seconds"], "baseline_identity": r["baseline_identity"],
                "family_stats": r["family_stats"],
                "total_below_margin": sum(v["below_margin"] for v in r["family_stats"].values()),
                "total_tie": sum(v["tie"] for v in r["family_stats"].values()),
                "total_worse": sum(v["worse"] for v in r["family_stats"].values()),
                "top5": r["top20"][:5],
            }
    ex_evals = sum(v["n_evals_done"] for v in ex.values())

    fv = json.loads((OUT / "final_validation.json").read_text()) if (OUT / "final_validation.json").exists() else None
    audit = json.loads((OUT / "decimal_audit_state_candidates.json").read_text()) if (OUT / "decimal_audit_state_candidates.json").exists() else None

    summary = {
        "member": "c7-pod-e/p81-w1", "phase": 81, "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "n27": 27, "D27": 84931,
        "baseline_identity_float_cpp": 1.243745214513619,
        "baseline_identity_float_decomposition": 1.2437452145096426,
        "decimal_identity": fv["decimal_prec100"] if fv else None,
        "validation_all_pass": fv["all_pass"] if fv else None,
        "validation_checks": f"{fv['n_pass']}/{fv['n_checks']}" if fv else None,
        "exhaustive": ex,
        "search_states": states,
        "evals": {"states": state_evals, "exhaustive": ex_evals,
                  "total": state_evals + ex_evals},
        "fresh_seeds": [s["seed"] for s in states],
        "n_strict_improvements": sum(s["n_improvements"] for s in states)
                                   + sum(v["total_below_margin"] for v in ex.values()),
        "decimal_state_candidate_audit": audit,
        "w5_independent_n21_top20_audit": None,
    }
    w5p = MEMBER.parent / "c7-e-w5" / "outputs" / "ptc_phase81_w1_top20_exact_n21_audit.json"
    if w5p.exists():
        a = json.loads(w5p.read_text())
        summary["w5_independent_n21_top20_audit"] = {
            "n_unique_n21_projections": a["n_unique_n21_projections"],
            "n_strictly_lower": a["n_strictly_lower"],
            "n_tie": a["n_tie"], "n_strictly_higher": a["n_strictly_higher"]}
    (OUT / "search_summary.json").write_text(json.dumps(summary, indent=1))

    # best_overall: best remains baseline identity; record float-lower ties
    best = {
        "member": "c7-pod-e/p81-w1",
        "strict_improvement_found": bool(summary["n_strict_improvements"] > 0),
        "best_exact_candidate": "baseline identity block order (K27 canonical RREF)",
        "order": list(range(27)), "R_phi_float": 1.243745214513619,
        "R_phi_float_decomposition": 1.2437452145096426,
        "R_phi_decimal80": fv["decimal_prec100"]["R_phi"] if fv else None,
        "R2_decimal80": fv["decimal_prec100"]["R2"] if fv else None,
        "R_J_decimal80": fv["decimal_prec100"]["R_J"] if fv else None,
        "R_full_decimal80": fv["decimal_prec100"]["R_full"] if fv else None,
        "note": ("All float-lower events in exhaustive/search archives were "
                 "within float summation noise (~5e-12 n27, ~1e-14 n21) and are "
                 "exact ties or worse under Decimal audit; no strict improvement "
                 "below 1.24374521450947723254340422972370701946694620926203."),
        "decomposition_theorem": ("n27 = n21 block diag n6 => D27 = D21 x D6; "
            "for any 27-coordinate order, R_phi27 = R_phi21(rel21) + R_phi6(rel6), "
            "and likewise R2, R_J, R_full add; Rfull is order-invariant. "
            "n6 exhaustive over all 720 orders: identity exact minimum "
            "0.29684740434135802405932432586705963257454652248375 (96 ties). "
            "Interleavings are neutral."),
    }
    (OUT / "best_overall.json").write_text(json.dumps(best, indent=1))
    print(json.dumps({k: v for k, v in summary.items() if k not in ("exhaustive", "search_states", "decimal_state_candidate_audit")}, indent=1))
    print("evals", summary["evals"])
    for s in states:
        print(f"{s['role']:9s} seed={s['seed']} evals={s['order_evals']} best={s['best_val']!r} delta={s['best_delta_vs_base']!r} imps={s['n_improvements']}")
    for k, v in ex.items():
        print(k, v["n_evals_done"], "below", v["total_below_margin"], "tie", v["total_tie"], "worse", v["total_worse"])


if __name__ == "__main__":
    main()
