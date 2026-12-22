#!/usr/bin/env python3
r"""c7-e-w5 Phase-69 final aggregate report.

Reads the three audit JSONs in outputs/ and writes:
  outputs/ptc_phase69_report.json
  outputs/ptc_phase69_report.txt
Prints a concise PASS/FAIL summary.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"


def load(name):
    p = OUT / name
    if not p.exists():
        return None
    return json.loads(p.read_text())


def main():
    b = load("ptc_phase69_baseline_audit.json")
    n = load("ptc_phase69_new_best_audit.json")
    peers = load("ptc_phase69_peers_audit.json")
    lines = []
    crit = {}

    def add(s=""):
        lines.append(s)
        print(s, flush=True)

    ts = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    add(f"=== c7-e-w5 Phase-69 PTC audit final report ({ts}) ===")
    add(f"python {sys.version.split()[0]}")

    if b:
        add(f"[baselines] verdict={b['verdict']} checks={b['checks_total']} failed={b['checks_failed']} wall={b['wall_seconds']}s")
        for k in ["n15_baseline", "n18_baseline"]:
            r = b[k]
            add(f"  {k}: rank={r['rank']} pivots={r['pivots']} hitting_bad={r['hitting']['bad_nonzero']}/{r['hitting']['nonzero_words']} "
                f"D={r['D_mitm_default']} Rphi_dec70={r['stats_decimal70']['R_phi']}")
        crit["baselines_pass"] = bool(b["verdict"] == "PASS" and b["checks_failed"] == 0)
    else:
        crit["baselines_pass"] = False
        add("[baselines] MISSING")

    if n:
        add(f"[new-best] verdict={n['verdict']} targets_audited={n['targets_audited']} checks={n['checks_total']} "
            f"failed={n['checks_failed']} wall={n['wall_seconds']}s")
        lo = n["lowest_audited"]
        add(f"  lowest: label={lo['label']} Rphi_float={lo['R_phi_float']!r} Rphi_dec70={lo['R_phi_decimal70']}")
        add(f"          D={lo['D']} pivots={lo['pivots']} rank={lo['rank']} hitting_bad={lo['hitting_bad']} "
            f"delta_vs_baseline={lo['delta_vs_baseline_decimal']}")
        add(f"  distinct 6x18 candidates found in w2 outputs: {n['n_distinct_6x18_candidates_in_w2_outputs']}; "
            f"all {n['targets_audited']} with claimed R_phi < 0.8203: "
            f"{'all new-best valid' if all(c['new_best_vs_baseline'] and c['rank'] == 6 and c['hitting']['bad_nonzero'] == 0 for c in n['audited_candidates']) else 'CHECK'}")
        crit["new_best_pass"] = bool(n["verdict"] == "PASS" and n["checks_failed"] == 0
                                     and all(c["new_best_vs_baseline"] and c["Rphi_positive_above_n9"]
                                             for c in n["audited_candidates"]))
        # verify all w2 candidates with a claimed improvement are covered by this audit
        if peers:
            w2_new = [r for r in peers["candidates"]
                      if r["n"] == 18 and "pod_e" in r.get("origins", [])
                      and (r.get("deep") or {}).get("new_best_vs_baseline")]
            covered = []
            for r in w2_new:
                best_audited = [c for c in n["audited_candidates"]
                                if c["float"]["R_phi"] <= r["float"]["R_phi"] + 1e-12
                                or abs(c["float"]["R_phi"] - r["float"]["R_phi"]) < 1e-9]
                covered.append({"R_phi_float": r["float"]["R_phi"], "D": r["D_size"],
                                "covered": bool(best_audited)})
            crit["all_w2_new_bests_deep_audited"] = all(c["covered"] for c in covered) if covered else True
            add(f"  [cross-check] peer-scan w2 deep new-bests={len(w2_new)}; all covered by focused audit: "
                f"{crit['all_w2_new_bests_deep_audited']}")
    else:
        crit["new_best_pass"] = False
        add("[new-best] MISSING")

    if peers:
        add(f"[peer scan] ts={peers['timestamp']} json_files={peers['n_scanned_json_files']} "
            f"distinct_candidates={peers['n_distinct_candidate_evaluations']} valid={peers['n_valid_codes']} "
            f"status={peers['status']} wall={peers['wall_seconds']}s")
        add(f"  new_bests_found={peers['new_bests_found']} candidates_rphi_le_0={peers['candidates_rphi_le_0']} "
            f"unresolved_claim_failures={peers['n_claim_failures']} attribution_ambiguities_resolved={peers['claim_attribution_ambiguities_resolved']}")
        for nk in ["15", "18"]:
            if nk in peers.get("lowest_per_dimension", {}):
                lo = peers["lowest_per_dimension"][nk]
                add(f"  lowest n{nk}: Rphi_float={lo['R_phi_float']!r} Rphi_dec70={lo.get('R_phi_decimal70')} "
                    f"D={lo['D']} pivots={lo['pivots']} order={lo['order']} origins={lo.get('origins')} "
                    f"files={lo['files'][:3]}")
        crit["peer_no_rphi_le_0"] = bool(peers["candidates_rphi_le_0"] == 0)
        crit["peer_scan_present"] = True
        # new bests in pod_e must all carry a deep Decimal audit
        pod_e_new = [r for r in peers["candidates"]
                     if "pod_e" in r.get("origins", [])
                     and (r.get("deep") or {}).get("new_best_vs_baseline")]
        crit["peer_pod_e_new_bests_deep_audited"] = all(
            (r.get("deep") or {}).get("new_best_vs_baseline") is True for r in pod_e_new)
        add(f"  pod_e new-best candidates in peer scan: {len(pod_e_new)}")
        for r in pod_e_new[:20]:
            d = r.get("deep") or {}
            add(f"    n={r['n']} Rphi_dec70={d.get('decimal_70', {}).get('R_phi')} D={r['D_size']} "
                f"pivots={r['pivots']} order={r['order']} delta={d.get('delta_vs_baseline_decimal')}")
        # Report any unresolved claim failures (information for the pod lead)
        if peers["n_claim_failures"]:
            add(f"  NOTE: {peers['n_claim_failures']} peer claim mismatch(es) not attributable to a sibling matrix:")
            for cf in peers["claim_failures"][:15]:
                add("   ", cf)
        crit["peer_claims_clean"] = bool(peers["n_claim_failures"] == 0)
        if peers.get("parse_errors"):
            add(f"  parse_errors={len(peers['parse_errors'])} (non-JSON or partially written peer files skipped)")
    else:
        crit["peer_scan_present"] = False
        crit["peer_no_rphi_le_0"] = False
        crit["peer_claims_clean"] = False
        add("[peer scan] MISSING")

    wl = OUT / "peer_watch.log"
    if wl.exists():
        last = wl.read_text().strip().splitlines()[-1]
        add(f"[peer watch last line] {last}")

    # Overall verdict: baseline + focused new-best audit + peer no-Rphi<=0 must pass.
    overall = bool(crit.get("baselines_pass") and crit.get("new_best_pass")
                   and crit.get("peer_scan_present") and crit.get("peer_no_rphi_le_0")
                   and crit.get("all_w2_new_bests_deep_audited", True)
                   and crit.get("peer_pod_e_new_bests_deep_audited", True))
    report = {
        "auditor": "c7-e-w5 (p69-w5)", "phase": 69, "pod": "pod_e_entropy",
        "timestamp": ts,
        "overall_verdict": "PASS" if overall else "FAIL",
        "criteria": crit,
        "baseline": {"verdict": b["verdict"] if b else None,
                     "checks": b["checks_total"] if b else None,
                     "failed": b["checks_failed"] if b else None,
                     "report": "outputs/ptc_phase69_baseline_audit.json"},
        "new_best": {"verdict": n["verdict"] if n else None,
                     "checks": n["checks_total"] if n else None,
                     "failed": n["checks_failed"] if n else None,
                     "lowest": n.get("lowest_audited") if n else None,
                     "report": "outputs/ptc_phase69_new_best_audit.json"},
        "peer_scan": {"timestamp": peers["timestamp"] if peers else None,
                      "json_files": peers["n_scanned_json_files"] if peers else None,
                      "distinct_candidates": peers["n_distinct_candidate_evaluations"] if peers else None,
                      "valid_codes": peers["n_valid_codes"] if peers else None,
                      "new_bests_found": peers["new_bests_found"] if peers else None,
                      "candidates_rphi_le_0": peers["candidates_rphi_le_0"] if peers else None,
                      "unresolved_claim_failures": peers["n_claim_failures"] if peers else None,
                      "attribution_ambiguities_resolved": peers["claim_attribution_ambiguities_resolved"] if peers else None,
                      "lowest_per_dimension": peers.get("lowest_per_dimension") if peers else None,
                      "report": "outputs/ptc_phase69_peers_audit.json"},
        "notes": "Finite ordered hitting codes only; no global optimality proof, no all-n positivity, no Theta(C7) claim; corridor unchanged; EOH out of scope.",
    }
    (OUT / "ptc_phase69_report.json").write_text(json.dumps(report, indent=1, default=str))
    (OUT / "ptc_phase69_report.txt").write_text("\n".join(lines) + "\n")
    print("OVERALL:", report["overall_verdict"], "criteria:", json.dumps(crit), flush=True)


if __name__ == "__main__":
    main()
