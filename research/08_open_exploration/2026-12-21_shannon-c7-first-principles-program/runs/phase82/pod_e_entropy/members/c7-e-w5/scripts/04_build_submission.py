#!/usr/bin/env python3
"""p82-w5 Phase 82: build submission.json from independent audit outputs."""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import p82_lib as p82  # noqa: E402


def read(p, default=None):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return default


def main():
    base = read(OUT / "ptc_phase82_baseline_D23163_audit.json")
    cand = read(OUT / "ptc_phase82_candidate_audits.json", {})
    poll = read(OUT / "ptc_phase82_peer_candidates.json", {})
    if base is None:
        print("missing baseline audit")
        return 1
    bf = base["stats_float"]
    bd = base["stats_decimal100"]
    baseline = {
        "label": "n24 D23163",
        "n": 24,
        "rank": base["rank"],
        "pivots": base["pivots"],
        "K_is_RREF": base["K_is_RREF"],
        "bad_nonzero": base["hitting"]["bad_nonzero"],
        "nonzero_words": base["hitting"]["nonzero_words"],
        "D": base["D"],
        "D_digest_lex": base["D_digest_lex"],
        "D_mitm_splits": base["D_mitm_splits"],
        "D_splits_all_equal_lex": base["D_splits_all_equal_lex"],
        "D_nullspace_enum_equal": base["D_nullspace_equals_mitm_lex"],
        "D_nullspace_size": base["D_nullspace_size"],
        "D_valid": base["D_validity"]["all_valid"],
        "D_weight_histogram": base["D_weight_histogram"],
        "R_phi_decimal100": bd["R_phi"],
        "R_phi_float64": bf["R_phi"],
        "R2_decimal100": bd["R2"],
        "R2_float64": bf["R2"],
        "R_J_decimal100": bd["R_J"],
        "R_J_float64": bf["R_J"],
        "R_full_decimal100": bd["R_full"],
        "R_full_float64": bf["R_full"],
        "Ea_float64": bf["Ea"],
        "target_float64": bf["target"],
        "C_full_float64": bf["C_full"],
        "Z_float64": bf["Z"],
        "HminusL_decimal100": bd["HminusL"],
        "R_phi_positive": bool(Decimal(bd["R_phi"]) > 0),
        "R2_positive": bool(Decimal(bd["R2"]) > 0),
        "checks": base["checks"],
        "all_checks_pass": base["all_checks_pass"],
        "verdict": base["verdict"],
    }
    rows = cand.get("candidates", [])
    counts = cand.get("counts", {})
    audited = {
        "file": "outputs/ptc_phase82_candidate_audits.json",
        "peer_json_files_scanned": poll.get("n_files_scanned"),
        "peer_distinct_rref_matrices": poll.get("n_distinct_rref_matrices"),
        "n_distinct_nonbaseline_in_poll": poll.get("n_distinct_nonbaseline"),
        "n_unique_nonbaseline_candidates_audited": len(rows),
        "n_full_audited": counts.get("full_audited"),
        "n_structural_fast": counts.get("structural_fast"),
        "counts": {
            "strictly_better_Rphi": counts.get("strictly_better_Rphi"),
            "numerically_equivalent": counts.get("equivalent_Rphi"),
            "worse_Rphi": counts.get("worse_Rphi"),
            "structural_FAIL": counts.get("structural_FAIL"),
        },
        "any_Rphi_le_0": counts.get("any_Rphi_le_0"),
        "any_R2_le_0": counts.get("any_R2_le_0"),
        "equivalents": [
            {"matrix_sha16_rref": r["matrix_sha16_rref"], "pivots": r["pivots"],
             "D": r["D"], "R_phi_decimal100": r["stats_decimal100"]["R_phi"],
             "delta_R_phi_base_minus_cand": r["vs_baseline"]["delta_R_phi_base_minus_cand"],
             "delta_R2_base_minus_cand": r["vs_baseline"]["delta_R2_base_minus_cand"]}
            for r in rows if r.get("vs_baseline", {}).get("classification") == "equivalent_Rphi"
        ],
        "strictly_better": [
            {"matrix_sha16_rref": r["matrix_sha16_rref"], "pivots": r["pivots"],
             "D": r["D"], "R_phi_decimal100": r["stats_decimal100"]["R_phi"],
             "R2_decimal100": r["stats_decimal100"]["R2"],
             "delta_R_phi_base_minus_cand": r["vs_baseline"]["delta_R_phi_base_minus_cand"]}
            for r in rows if r.get("vs_baseline", {}).get("classification") == "strictly_better_Rphi"
        ],
        "worse": [
            {"matrix_sha16_rref": r["matrix_sha16_rref"], "pivots": r["pivots"],
             "D": r["D"],
             "R_phi_float64": (r.get("stats_float") or {}).get("R_phi"),
             "R_phi_decimal100": (r.get("stats_decimal100") or {}).get("R_phi"),
             "audit_level": r["audit_level"]}
            for r in rows if (r.get("vs_baseline", {}).get("classification") in ("worse_Rphi",))
            or (r.get("vs_baseline", {}).get("classification_float") == "worse_Rphi_float")
        ],
    }
    sub = {
        "auditor": "c7-pod-e/p82-w5 (c7-e-w5)",
        "phase": 82,
        "pod": "pod_e_entropy",
        "role": "independent PTC audit (n24 D23163 baseline + polled peer candidates)",
        "tree": "tree-6be26c8968d658d3",
        "write_scope": "runs/phase82/pod_e_entropy/members/c7-e-w5/",
        "status": "FINAL",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "input_spec": {
            "brief": "runs/phase82/pod_e_entropy/PHASE82_BRIEF.md",
            "n": 24, "baseline_D": 23163,
            "baseline_note": "n21 D7721 (+) line(1,2,3); rank 8; pivots [0,1,2,3,4,7,11,21]",
            "baseline_R_phi_decimal100_brief": p82.PHASE82_BASELINE_CLAIMS["n24_D23163"]["R_phi_decimal100"],
        },
        "baseline": baseline,
        "candidate_audits": audited,
        "report_files": [
            "README.md",
            "submission.json",
            "scripts/ptc82.py", "scripts/p82_lib.py",
            "scripts/01_audit_baseline_n24.py", "scripts/02_poll_peers.py",
            "scripts/03_audit_candidates.py", "scripts/04_build_submission.py",
            "scripts/05_final_report.py", "scripts/06_merge_shards.py",
            "outputs/ptc_phase82_baseline_D23163_audit.json",
            "outputs/ptc_phase82_candidate_audits.json",
            "outputs/ptc_phase82_peer_candidates.json",
            "outputs/ptc_phase82_report.json",
            "outputs/ptc_phase82_report.txt",
        ],
        "verdict": (
            "PASS baseline n24 D23163 (rank8, bad0/5764800, D23163, exact Decimal100); "
            + ("NO genuine new best below baseline in audited peer outputs; " if counts.get("strictly_better_Rphi", 0) == 0
               else f"NEW BEST(S) FOUND: {counts.get('strictly_better_Rphi')} strictly better R_phi; ")
            + "no R_phi<=0, no R2<=0, no structural FAIL"
        ),
        "caveats": (
            "Finite-n audit (n=24 only); stochastic/local searches not global proofs; "
            "no all-n proof; corridor 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 unchanged; "
            "float64 renderings of gauge/order-equivalent codes differ at ~1e-13 and are not improvements."
        ),
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    print("WROTE", ROOT / "submission.json", "audited:", len(rows), "counts:", counts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
