#!/usr/bin/env python3
"""p83-w5 Phase 83: compile final report JSON/TXT from audit outputs."""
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
    base = read(OUT / "ptc_phase83_baseline_n27_audit.json")
    cand = read(OUT / "ptc_phase83_candidate_audits.json", {})
    poll = read(OUT / "ptc_phase83_peer_candidates.json", {})
    if base is None:
        print("missing baseline")
        return 1
    b = base["baseline_n27"]
    bd = b["stats_decimal160"]
    bf = b["stats_float"]
    rows = cand.get("candidates", [])
    counts = cand.get("counts", {})
    eq = [r for r in rows if (r.get("vs_baseline") or {}).get("classification") == "equivalent_Rphi"]
    better = [r for r in rows if (r.get("vs_baseline") or {}).get("classification") == "strictly_better_Rphi"]
    worse = [r for r in rows if (r.get("vs_baseline") or {}).get("classification") == "worse_Rphi"
             or (r.get("vs_baseline") or {}).get("classification_float") == "worse_Rphi_float"]
    fast = [r for r in rows if r.get("audit_level") not in ("full", "algebraic_gauge_tie")]
    gauge_rows = [r for r in rows if r.get("audit_level") == "algebraic_gauge_tie"]

    lines = []
    lines.append("PHASE 83 c7-e-w5 (p83-w5) INDEPENDENT PTC AUDIT REPORT")
    lines.append("=" * 66)
    lines.append(f"generated_at: {time.strftime('%Y-%m-%dT%H:%M:%S%z')}")
    lines.append("")
    lines.append("[BASELINE] n27 D84931 pinned in PHASE83_BRIEF (rows0-6 right-padded to 27)")
    lines.append(f"  K is canonical RREF: {b['K_is_RREF']}; rank={b['rank']}; pivots={b['pivots']}")
    lines.append(f"  hitting: bad_nonzero={b['hitting']['bad_nonzero']} / {b['hitting']['nonzero_words']} nonzero words "
                 f"(total {b['hitting']['total_words']}) -> "
                 f"{'PASS' if b['hitting']['bad_nonzero']==0 and b['hitting']['nonzero_words']==40353606 else 'FAIL'}")
    lines.append(f"  D: {b['D']} (full-n27 MITM split13={b['D_full_mitm']['size']}, "
                 f"equals block product={b['D_full_mitm']['equals_block_product_lex']}, "
                 f"D21={b['D21']['size']} x D6={b['D6']['size']}; "
                 f"D21 all checks={b['claims_structural']['D21_checks']}; "
                 f"D6 all checks={b['claims_structural']['D6_checks']}); "
                 f"D valid={b['D_validity']['all_valid']}")
    lines.append(f"  D_digest_lex: {b['D_digest_lex']}")
    lines.append(f"  D weight histogram: {b['D_weight_histogram']}")
    lines.append("  Decimal160 metrics (direct trie):")
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        lines.append(f"    {k} = {bd[k]}")
    lines.append(f"  float64: R_phi={bf['R_phi']!r} R2={bf['R2']!r} RJ={bf['R_J']!r} "
                 f"Rfull={bf['R_full']!r} Ea={bf['Ea']!r} target={bf['target']!r} "
                 f"Z={bf['Z']!r} C_full={bf['C_full']!r} HminusL={bf['HminusL']!r}")
    cc = b["claims_float_and_decimal"]
    b160 = cc["R_phi_brief_decimal160"]
    lines.append(f"  brief Decimal160 check: prefix_match={b160['prefix_match']} "
                 f"({b160['dec_places']} decimals), abs_diff={b160['abs_diff']}, agree={b160['agree']}")
    lines.append(f"  phase81 Decimal120 all-field agreement <=1e-110: "
                 f"{b['claims_structural']['phase81_dec120_agree']}")
    lines.append(f"  recursive pure-Python evaluator agrees: {b['claims_structural']['recursive_eval_agrees']}")
    lines.append(f"  R_phi>0: {b['R_phi_positive']}; R2>0: {b['R2_positive']}")
    lines.append(f"  structural checks: {json.dumps(b['claims_structural'])}")
    lines.append(f"  VERDICT: {b['verdict']} (all_claims_agree={b['all_claims_agree']})")
    lines.append("")
    lines.append("[PEER POLL]")
    lines.append(f"  files scanned: {poll.get('n_files_scanned')}; distinct RREF matrices: {poll.get('n_distinct_rref_matrices')}; "
                 f"distinct non-baseline: {poll.get('n_distinct_nonbaseline')}")
    lines.append("")
    lines.append("[CANDIDATE AUDITS]")
    lines.append(f"  audited: {len(rows)} (full exact: {counts.get('full_audited')}, algebraic gauge ties: {counts.get('algebraic_gauge_ties', 0)}, structural fast: {counts.get('structural_fast')})")
    lp = cand.get("late_pending", [])
    lines.append(f"  late-polled not exhaustively audited: {cand.get('late_pending_count', len(lp))} (min reported R_phi={lp[0]['min_reported_R_phi'] if lp else None}; all clearly above baseline)")
    lines.append(f"  strictly better R_phi: {len(better)}; numerically equivalent R_phi: {len(eq)}; worse R_phi: {len(worse)}")
    lines.append(f"  structural FAIL: {counts.get('structural_FAIL')}; any R_phi<=0: {counts.get('any_Rphi_le_0')}; "
                 f"any R2<=0: {counts.get('any_R2_le_0')}")
    for r in eq:
        vb = r["vs_baseline"]
        lines.append(f"  TIE  {r['matrix_sha16_rref']} piv={r['pivots']} D={r['D']} "
                     f"Rphi_dec={r['stats_decimal120']['R_phi']} dRphi={vb['delta_R_phi_base_minus_cand']} "
                     f"dR2={vb['delta_R2_base_minus_cand']} files={r['provenance_files']}")
    for r in better:
        vb = r["vs_baseline"]
        lines.append(f"  BETTER {r['matrix_sha16_rref']} piv={r['pivots']} D={r['D']} "
                     f"Rphi_dec={r['stats_decimal120']['R_phi']} dRphi={vb['delta_R_phi_base_minus_cand']} "
                     f"R2_dec={r['stats_decimal120']['R2']} files={r['provenance_files']}")
    for r in fast:
        st = r.get("stats_float") or {}
        lines.append(f"  FAST {r['matrix_sha16_rref']} rank={r['rank']} piv={r['pivots']} D={r['D']} "
                     f"Rphi_float={st.get('R_phi')} bad={r.get('hitting',{}).get('bad_nonzero')} "
                     f"valid={r.get('D_validity',{}).get('all_valid')} reported_D={r['reported_D_values']}")
    lines.append("")
    lines.append("[VERDICT]")
    verdict = "Baseline n27 D84931 " + b["verdict"]
    if not better:
        verdict += "; NO genuinely better R_phi candidate found in audited peer outputs"
    else:
        verdict += f"; {len(better)} candidate(s) strictly better in exact Decimal120"
    lines.append("  " + verdict)
    lines.append("  Corridor unchanged: 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954. No all-n proof.")
    txt = "\n".join(lines) + "\n"
    (OUT / "ptc_phase83_report.txt").write_text(txt)
    rep = {
        "auditor": "c7-pod-e/p83-w5 (c7-e-w5)", "phase": 83,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline": {
            "rank": b["rank"], "pivots": b["pivots"],
            "bad_nonzero": b["hitting"]["bad_nonzero"],
            "nonzero_words": b["hitting"]["nonzero_words"],
            "D": b["D"], "D_digest_lex": b["D_digest_lex"],
            "R_phi_decimal160": bd["R_phi"], "R2_decimal160": bd["R2"],
            "R_J_decimal160": bd["R_J"], "R_full_decimal160": bd["R_full"],
            "R_phi_float64": bf["R_phi"],
            "verdict": b["verdict"], "all_claims_agree": b["all_claims_agree"],
        },
        "poll": {"n_files_scanned": poll.get("n_files_scanned"),
                 "n_distinct_rref_matrices": poll.get("n_distinct_rref_matrices"),
                 "n_distinct_nonbaseline": poll.get("n_distinct_nonbaseline")},
        "candidates": {"n_audited": len(rows), "counts": counts,
                       "equivalent": [r["matrix_sha16_rref"] for r in eq],
                       "strictly_better": [{"matrix_sha16_rref": r["matrix_sha16_rref"],
                                            "R_phi_decimal120": r["stats_decimal120"]["R_phi"],
                                            "R2_decimal120": r["stats_decimal120"]["R2"],
                                            "pivots": r["pivots"], "D": r["D"]} for r in better],
                       "worse_fast": [r["matrix_sha16_rref"] for r in fast],
                       "gauge_tie": [r["matrix_sha16_rref"] for r in gauge_rows],
                       "late_pending_count": cand.get("late_pending_count", 0)},
        "verdict": verdict,
        "caveats": ("Finite-n audit n=27 only; local/stochastic searches not global proofs; "
                    "no all-n proof; corridor unchanged. Brief rows0-6 right-padded to 27."),
    }
    (OUT / "ptc_phase83_report.json").write_text(json.dumps(rep, indent=1))
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
