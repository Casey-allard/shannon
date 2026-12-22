#!/usr/bin/env python3
"""p82-w5 Phase 82: compile final report JSON/TXT from audit outputs."""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"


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
        print("missing baseline")
        return 1
    bd = base["stats_decimal100"]
    bf = base["stats_float"]
    rows = cand.get("candidates", [])
    counts = cand.get("counts", {})
    eq = [r for r in rows if (r.get("vs_baseline") or {}).get("classification") == "equivalent_Rphi"]
    better = [r for r in rows if (r.get("vs_baseline") or {}).get("classification") == "strictly_better_Rphi"]
    worse = [r for r in rows if (r.get("vs_baseline") or {}).get("classification") == "worse_Rphi"
             or (r.get("vs_baseline") or {}).get("classification_float") == "worse_Rphi_float"]
    fast = [r for r in rows if r.get("audit_level") != "full"]

    lines = []
    lines.append("PHASE 82 c7-e-w5 (p82-w5) INDEPENDENT PTC AUDIT REPORT")
    lines.append("=" * 66)
    lines.append(f"generated_at: {time.strftime('%Y-%m-%dT%H:%M:%S%z')}")
    lines.append("")
    lines.append("[BASELINE] n24 D23163 pinned in PHASE82_BRIEF")
    lines.append(f"  K is canonical RREF: {base['K_is_RREF']}; rank={base['rank']}; pivots={base['pivots']}")
    lines.append(f"  hitting: bad_nonzero={base['hitting']['bad_nonzero']} / {base['hitting']['nonzero_words']} nonzero words "
                 f"(total {base['hitting']['total_words']}) -> "
                 f"{'PASS' if base['hitting']['bad_nonzero']==0 and base['hitting']['nonzero_words']==5764800 else 'FAIL'}")
    lines.append(f"  D: {base['D']} (MITM splits {base['D_mitm_splits']}, all lex-equal={base['D_splits_all_equal_lex']}); "
                 f"nullspace-enum={base['D_nullspace_size']}, equal={base['D_nullspace_equals_mitm_lex']}; "
                 f"valid={base['D_validity']['all_valid']}")
    lines.append(f"  D_digest_lex: {base['D_digest_lex']}")
    lines.append("  Decimal100 metrics:")
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        lines.append(f"    {k} = {bd[k]}")
    lines.append(f"  float64: R_phi={bf['R_phi']!r} R2={bf['R2']!r} RJ={bf['R_J']!r} "
                 f"Rfull={bf['R_full']!r} Ea={bf['Ea']!r} target={bf['target']!r} "
                 f"Z={bf['Z']!r} C_full={bf['C_full']!r} HminusL={bf['HminusL']!r}")
    lines.append(f"  exact-Decimal100 vs phase79 additive ref: "
                 f"R_phi diff={base['decimal100_vs_phase79_ref']['R_phi']['abs_diff']}, "
                 f"R2 diff={base['decimal100_vs_phase79_ref']['R2']['abs_diff']}")
    lines.append(f"  brief R_phi Decimal100 common prefix chars: "
                 f"{base['brief_R_phi_decimal100_check']['common_prefix_chars']}/"
                 f"{len(base['brief_R_phi_decimal100_check']['brief'])} "
                 f"(abs_diff {base['brief_R_phi_decimal100_check']['abs_diff']})")
    lines.append(f"  additive cross-check n21 D7721 + line123: {base['additive_crosscheck']}")
    lines.append(f"  checks all pass: {base['all_checks_pass']}; VERDICT: {base['verdict']}")
    lines.append("")
    lines.append("[PEER POLL]")
    lines.append(f"  files scanned: {poll.get('n_files_scanned')}; distinct RREF matrices: {poll.get('n_distinct_rref_matrices')}; "
                 f"distinct non-baseline: {poll.get('n_distinct_nonbaseline')}")
    lines.append("")
    lines.append("[CANDIDATE AUDITS]")
    lines.append(f"  audited: {len(rows)} (full exact: {counts.get('full_audited')}, structural fast: {counts.get('structural_fast')})")
    lines.append(f"  strictly better R_phi: {len(better)}; numerically equivalent R_phi: {len(eq)}; worse R_phi: {len(worse)}")
    lines.append(f"  structural FAIL: {counts.get('structural_FAIL')}; any R_phi<=0: {counts.get('any_Rphi_le_0')}; "
                 f"any R2<=0: {counts.get('any_R2_le_0')}")
    for r in eq:
        vb = r["vs_baseline"]
        lines.append(f"  TIE  {r['matrix_sha16_rref']} piv={r['pivots']} D={r['D']} "
                     f"Rphi_dec={r['stats_decimal100']['R_phi']} dRphi={vb['delta_R_phi_base_minus_cand']} "
                     f"dR2={vb['delta_R2_base_minus_cand']}")
    for r in better:
        vb = r["vs_baseline"]
        lines.append(f"  BETTER {r['matrix_sha16_rref']} piv={r['pivots']} D={r['D']} "
                     f"Rphi_dec={r['stats_decimal100']['R_phi']} dRphi={vb['delta_R_phi_base_minus_cand']} "
                     f"R2_dec={r['stats_decimal100']['R2']}")
    for r in fast:
        st = r.get("stats_float") or {}
        lines.append(f"  FAST {r['matrix_sha16_rref']} rank={r['rank']} piv={r['pivots']} D={r['D']} "
                     f"Rphi_float={st.get('R_phi')} bad={r.get('hitting',{}).get('bad_nonzero')} "
                     f"valid={r.get('D_validity',{}).get('all_valid')} reported_D={r['reported_D_values']}")
    lines.append("")
    lines.append("[VERDICT]")
    verdict = base["verdict"]
    if not better:
        verdict += "; NO genuinely better R_phi candidate found in audited outputs"
    else:
        verdict += f"; {len(better)} candidate(s) strictly better in exact Decimal100"
    lines.append("  " + verdict)
    lines.append("  Corridor unchanged: 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954. No all-n proof.")
    txt = "\n".join(lines) + "\n"
    (OUT / "ptc_phase82_report.txt").write_text(txt)
    rep = {
        "auditor": "c7-pod-e/p82-w5 (c7-e-w5)", "phase": 82,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline": {
            "rank": base["rank"], "pivots": base["pivots"],
            "bad_nonzero": base["hitting"]["bad_nonzero"],
            "nonzero_words": base["hitting"]["nonzero_words"],
            "D": base["D"], "D_digest_lex": base["D_digest_lex"],
            "R_phi_decimal100": bd["R_phi"], "R2_decimal100": bd["R2"],
            "R_J_decimal100": bd["R_J"], "R_full_decimal100": bd["R_full"],
            "verdict": base["verdict"], "all_checks_pass": base["all_checks_pass"],
        },
        "poll": {"n_files_scanned": poll.get("n_files_scanned"),
                 "n_distinct_rref_matrices": poll.get("n_distinct_rref_matrices"),
                 "n_distinct_nonbaseline": poll.get("n_distinct_nonbaseline")},
        "candidates": {"n_audited": len(rows), "counts": counts,
                       "equivalent": [r["matrix_sha16_rref"] for r in eq],
                       "strictly_better": [{"matrix_sha16_rref": r["matrix_sha16_rref"],
                                            "R_phi_decimal100": r["stats_decimal100"]["R_phi"],
                                            "R2_decimal100": r["stats_decimal100"]["R2"],
                                            "pivots": r["pivots"], "D": r["D"]} for r in better],
                       "worse_fast": [r["matrix_sha16_rref"] for r in fast]},
        "verdict": verdict,
        "caveats": "Finite-n audit n=24 only; local/stochastic searches not global proofs; no all-n proof; corridor unchanged.",
    }
    (OUT / "ptc_phase82_report.json").write_text(json.dumps(rep, indent=1))
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
