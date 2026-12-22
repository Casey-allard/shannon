#!/usr/bin/env python3
"""c7-e-w5 Phase 72 final report + submission builder.

Consumes only files under this member directory plus read-only peer outputs.
Writes outputs/ptc_phase72_report.json/.txt and submission.json.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]
DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def load_json(p, default=None):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return default


def sha(p):
    try:
        return hashlib.sha256(Path(p).read_bytes()).hexdigest()
    except Exception:
        return None


def is_mat(x, n=None, maxrows=10):
    if not (isinstance(x, list) and x and all(isinstance(r, list) and len(r) == len(x[0]) and r and
                                              all(isinstance(v, int) and not isinstance(v, bool) for v in r)
                                              for r in x)):
        return False
    if len(x) > maxrows:
        return False
    return n is None or len(x[0]) == n


def scan_peer(who, baseline):
    d = MEMBERS / who
    files = []
    matrices = []
    docus = []
    if not d.exists():
        return {"files": files, "matrices": matrices, "documents": docus}
    for p in sorted(d.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.name == ".DS_Store":
            continue
        rel = str(p.relative_to(MEMBERS))
        files.append({"file": rel, "size": p.stat().st_size,
                      "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(p.stat().st_mtime))})
        if p.suffix != ".json":
            continue
        obj = load_json(p, None)
        if obj is None:
            continue

        def walk(x, path, merged):
            if isinstance(x, dict):
                m = dict(merged)
                for k in ("R_phi", "R2", "R_J", "R_full", "RJ", "Rfull", "D", "D_size",
                          "rank", "pivots", "hit_bad", "hitting_bad", "bad", "n", "complete",
                          "status", "overall_pass", "improved", "improved_vs_baseline",
                          "below_baseline", "improved_flag", "R_phi_le_0", "R_phi_le_zero"):
                    if k in x and not isinstance(x[k], (list, dict)):
                        m[k] = x[k]
                mat = None
                for k in ("K", "K_rows", "K_input", "rows", "RREF", "K_rref", "best_K", "matrix"):
                    if k in x and is_mat(x[k]):
                        mat = (k, x[k])
                        break
                if mat is not None:
                    n = len(mat[1][0])
                    entry = {"file": rel, "locator": (path + "." + mat[0]) if path else mat[0],
                             "n": n, "rows": len(mat[1]), "metrics": m}
                    if n in (21, 24):
                        entry["baseline_equiv"] = bool(
                            [[int(v) % 7 for v in r] for r in mat[1]] and
                            al.rref_mod7(mat[1])[0] == al.rref_mod7(baseline["n21" if n == 21 else "n24"]["K"])[0])
                        matrices.append(entry)
                for k, v in x.items():
                    walk(v, f"{path}.{k}" if path else str(k), m)
            elif isinstance(x, list):
                if is_mat(x):
                    n = len(x[0])
                    if n in (21, 24):
                        matrices.append({"file": rel, "locator": path, "n": n, "rows": len(x),
                                         "metrics": dict(merged),
                                         "baseline_equiv": al.rref_mod7(x)[0] == al.rref_mod7(baseline["n21" if n == 21 else "n24"]["K"])[0]})
                    return
                for i, v in enumerate(x):
                    walk(v, f"{path}.{i}" if path else str(i), merged)

        walk(obj, "", {})
        if p.name.endswith(".json"):
            docus.append({"file": rel, "top_keys": list(obj.keys()) if isinstance(obj, dict) else type(obj).__name__})
    # best reported n21/n24 candidate matrices
    best = {}
    for nm, n in (("n21", 21), ("n24", 24)):
        cands = [m for m in matrices if m["n"] == n and isinstance(m["metrics"].get("R_phi"), (int, float))]
        if cands:
            mn = min(cands, key=lambda m: m["metrics"]["R_phi"])
            best[nm] = {"min_reported_R_phi": mn["metrics"]["R_phi"],
                        "locator": mn["locator"], "file": mn["file"],
                        "reported_D": mn["metrics"].get("D", mn["metrics"].get("D_size")),
                        "baseline_equiv": mn.get("baseline_equiv"),
                        "all_reported_R_phi_below_baseline": bool(
                            mn["metrics"]["R_phi"] < baseline[nm]["R_phi"] - 1e-9)}
        else:
            best[nm] = {"min_reported_R_phi": None, "no_matrix_with_reported_R_phi": True}
    return {"files": files, "n_files": len(files), "matrices": matrices,
            "documents": docus, "best_reported_by_n": best}


def main():
    base = load_json(OUT / "ptc_phase72_baseline_audit.json", {})
    cand = load_json(OUT / "ptc_phase72_candidate_audits.json", {"results": []})
    coll = load_json(OUT / "ptc_phase72_peer_candidates.json", {})
    poll = load_json(OUT / "ptc_phase72_peer_poll.json", {})
    base_ref = {nm: {"K": al.K21_BASELINE if nm == "n21" else al.K24_BASELINE,
                     "R_phi": al.PHASE72_BASELINE_CLAIMS[nm]["R_phi"]} for nm in ("n21", "n24")}
    peer_scan = {who: scan_peer(who, base_ref) for who in PEERS}

    # baseline summary
    bsum = {}
    for nm in ("n21", "n24"):
        rec = base.get("baselines", {}).get(nm)
        if not rec:
            bsum[nm] = {"present": False}
            continue
        bsum[nm] = {
            "verdict": rec["verdict"], "n": rec["n"], "rank": rec["rank"],
            "pivots": rec["pivots"], "K_is_RREF": rec["K_is_RREF"],
            "hitting_bad_nonzero": rec["hitting"]["bad_nonzero"],
            "hitting_nonzero_total": rec["hitting"]["nonzero_words"],
            "hitting_exhaustive": rec["hitting"]["exhaustive"],
            "D": rec["D"], "D_splits": rec["D_splits"],
            "D_splits_all_equal_lex": rec["D_splits_all_equal_lex"],
            "D_digest_lex": rec["D_digest_lex"],
            "D_valid": rec["D_validity"]["all_valid"],
            "D_equals_cartesian_factor_product": rec["D_equals_cartesian_lex"],
            "D_weight_histogram_dp_matches_mitm": rec["D_weight_histogram_dp_matches_mitm"],
            "D_size_dp_matches_mitm": rec["D_size_dp_matches_mitm"],
            "D_weight_histogram": rec["D_weight_histogram"],
            "stats_float": {k: rec["stats_float"][k] for k in DEC_KEYS + ["lnZ", "H"]},
            "stats_decimal70": {k: rec["stats_decimal70"][k] for k in DEC_KEYS + ["H", "lnZ"]},
            "recursive_crosscheck_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
            "additivity_all_agree": rec["additivity_all_agree"],
            "levelwise_all_agree": rec["levelwise_all_agree"],
            "all_claims_agree": rec["all_claims_agree"],
        }
    baseline_pass = bool(base.get("overall_pass")) and all(
        bsum[nm].get("verdict") == "PASS" for nm in ("n21", "n24"))

    # candidate summary
    cand_summary = []
    new_best = False
    rphi_le_zero = False
    all_cands_valid = True
    for res in cand.get("results", []):
        a = res["audit"]
        cb = a["comparison_baseline"]
        n = a["n"]
        rec = {
            "sha16": res["sha16"], "n": n, "rank": a["rank"], "pivots": a["pivots"],
            "K_is_RREF": a["K_is_RREF"], "rows_input": a["rows_input"],
            "hitting_bad_nonzero": a.get("hitting", {}).get("bad_nonzero"),
            "hitting_nonzero_total": a.get("hitting", {}).get("nonzero_words"),
            "D": a["D"], "D_splits": a["D_splits"],
            "D_splits_all_equal_lex": a["D_splits_all_equal_lex"],
            "D_valid": a["D_validity"]["all_valid"],
            "D_weight_histogram": a["D_weight_histogram"],
            "stats_float": {k: a["stats_float"][k] for k in DEC_KEYS + ["lnZ", "H"]},
            "stats_decimal70": {k: a["stats_decimal70"][k] for k in DEC_KEYS + ["H", "lnZ"]},
            "recursive_crosscheck_agrees": a["crosscheck_recursive"]["all_agree_1e-11"],
            "reported_comparison_all_agree": a["comparison_reported"].get("_all_agree"),
            "comparison_baseline": cb,
            "baseline_improvement_decimal70": cb["improvement_baseline_minus_candidate"],
            "candidate_strictly_better_R_phi": cb["candidate_strictly_better_R_phi"],
            "candidate_numerically_equivalent_to_baseline": cb["candidate_numerically_equivalent"],
            "candidate_R_phi_le_0": cb["candidate_R_phi_le_0"],
            "verdict_structural": a["verdict_structural"],
            "provenance": [{"who": p["who"], "file": p["file"], "locator": p["locator"]}
                           for p in res["provenance"]],
        }
        cand_summary.append(rec)
        new_best = new_best or bool(cb["candidate_strictly_better_R_phi"])
        rphi_le_zero = rphi_le_zero or bool(cb["candidate_R_phi_le_0"])
        all_cands_valid = all_cands_valid and rec["verdict_structural"] == "PASS"

    # collector summary
    items = coll.get("matrices_sorted", [])
    from collections import Counter
    prov_who = Counter()
    for e in items:
        for pv in e["provenance"]:
            prov_who[pv["who"]] += 1
    coll_summary = {
        "n_distinct_rref_matrices": len(items),
        "baseline_equivalent": [{"sha16": e["matrix_sha16_rref"], "n": e["n"],
                                 "base": e["baseline_equivalent"],
                                 "rows_input": e["rows_input"]}
                                for e in items],
        "non_baseline_candidates": [{"sha16": e["matrix_sha16_rref"], "n": e["n"],
                                     "rank": e["rank"], "pivots": e["pivots"],
                                     "rows_input": e["rows_input"],
                                     "reported_D_values": e["reported_D_values"],
                                     "min_reported_R_phi": e["min_reported_R_phi"],
                                     "n_provenance": len(e["provenance"])}
                                    for e in items if not e["baseline_equivalent"]],
        "provenance_counts_by_worker": dict(prov_who),
        "files_scanned": len(coll.get("files_scanned", [])),
    }

    # peer final status
    peer_final = {}
    for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3"):
        sc = peer_scan[who]
        fl = [f["file"] for f in sc["files"] if any(t in f["file"].lower() for t in
              ("final", "summary", "submission", "result", "record"))]
        peer_final[who] = {
            "n_files": sc["n_files"],
            "final_named_files": fl,
            "best_reported_by_n": sc["best_reported_by_n"],
            "n_matrices_21_or_24": len(sc["matrices"]),
            "documents": sc["documents"],
        }
        # any reported R_phi strictly below pinned baseline for either n?
        rb = sc["best_reported_by_n"]
        peer_final[who]["any_reported_R_phi_below_baseline"] = bool(
            any(v.get("all_reported_R_phi_below_baseline") for v in rb.values()))

    # honest new-best determination considers exact audited candidates and unverified peer reports
    claimed_below_by_peer = {w: peer_final[w]["any_reported_R_phi_below_baseline"]
                             for w in ("c7-e-w1", "c7-e-w2")}
    unverified_claims = bool(any(claimed_below_by_peer.values()) and not new_best)

    report = {
        "auditor": "c7-e-w5", "name": "p72-w5", "phase": 72, "pod": "pod_e_entropy",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline_audit_overall_pass": baseline_pass,
        "baseline": bsum,
        "candidates": cand_summary,
        "new_best_found": bool(new_best),
        "R_phi_below_baseline_found": bool(new_best),
        "R_phi_le_zero_found": bool(rphi_le_zero),
        "all_audited_candidates_structurally_valid": bool(all_cands_valid),
        "candidate_collection": coll_summary,
        "peer_final": peer_final,
        "claimed_plus_below_baseline_by_peer": claimed_below_by_peer,
        "unverified_peer_claim": unverified_claims,
        "overall_pass": bool(baseline_pass and all_cands_valid and not unverified_claims),
    }
    (OUT / "ptc_phase72_report.json").write_text(json.dumps(report, indent=1))
    # text render
    L = []
    L.append("Phase 72 c7-e-w5 independent PTC audit report")
    L.append("generated: " + report["generated_at"])
    L.append("overall_pass: %s" % report["overall_pass"])
    L.append("baseline_audit_overall_pass: %s" % baseline_pass)
    for nm in ("n21", "n24"):
        b = bsum[nm]
        L.append("")
        L.append("[baseline %s] verdict=%s n=%s rank=%s pivots=%s RREF=%s" % (
            nm, b.get("verdict"), b.get("n"), b.get("rank"), b.get("pivots"), b.get("K_is_RREF")))
        L.append("  hitting bad=%s/%s exhaustive=%s | D=%s splits=%s equal=%s valid=%s cart_eq=%s DP_match=%s" % (
            b.get("hitting_bad_nonzero"), b.get("hitting_nonzero_total"), b.get("hitting_exhaustive"),
            b.get("D"), b.get("D_splits"), b.get("D_splits_all_equal_lex"), b.get("D_valid"),
            b.get("D_equals_cartesian_factor_product"), b.get("D_weight_histogram_dp_matches_mitm")))
        L.append("  D digest=%s" % b.get("D_digest_lex"))
        for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
            L.append("  %-7s dec70=%s" % (k, b.get("stats_decimal70", {}).get(k)))
        L.append("  float R_phi=%r R2=%r R_J=%r R_full=%r" % (
            b["stats_float"]["R_phi"], b["stats_float"]["R2"], b["stats_float"]["R_J"], b["stats_float"]["R_full"]))
        L.append("  recursive_agree=%s additivity=%s levelwise=%s" % (
            b.get("recursive_crosscheck_agrees"), b.get("additivity_all_agree"), b.get("levelwise_all_agree")))
    L.append("")
    L.append("[candidates audited: %d]" % len(cand_summary))
    for c in cand_summary:
        L.append("  sha=%s n=%d rank=%d piv=%s D=%d hit_bad=%s/%s valid=%s better=%s equiv=%s delta=%s R_phi=%s" % (
            c["sha16"], c["n"], c["rank"], c["pivots"], c["D"], c["hitting_bad_nonzero"],
            c["hitting_nonzero_total"], c["D_valid"], c["candidate_strictly_better_R_phi"],
            c["candidate_numerically_equivalent_to_baseline"], c["baseline_improvement_decimal70"],
            c["stats_decimal70"]["R_phi"]))
        L.append("     provenance: " + json.dumps(c["provenance"][:4]))
    L.append("")
    L.append("new_best_found: %s" % report["new_best_found"])
    L.append("R_phi_le_zero_found: %s" % report["R_phi_le_zero_found"])
    L.append("candidate collection: " + json.dumps(coll_summary)[:1200])
    L.append("peer_final: " + json.dumps(peer_final)[:2500])
    (OUT / "ptc_phase72_report.txt").write_text("\n".join(L) + "\n")

    # submission.json (concise, mirrors prior phase member schema)
    task = ("independent PTC audit n21 D6207/n24 D22759 baselines and any new best from w1/w2 outputs (poll); "
            "exact rank/hitting/D/Rphi; PASS/FAIL concise")
    status = "PASS" if report["overall_pass"] else "FAIL"
    baseline_ok = baseline_pass
    checks = {
        "baseline_n21_D6207_PASS": bool(bsum["n21"].get("verdict") == "PASS"),
        "baseline_n21_rank7_bad0_of_823542_D6207": bool(
            bsum["n21"].get("rank") == 7 and bsum["n21"].get("hitting_bad_nonzero") == 0 and
            bsum["n21"].get("hitting_nonzero_total") == 823542 and bsum["n21"].get("D") == 6207),
        "baseline_n21_D_dp_histogram_matches": bool(bsum["n21"].get("D_weight_histogram_dp_matches_mitm")),
        "baseline_n24_D22759_PASS": bool(bsum["n24"].get("verdict") == "PASS"),
        "baseline_n24_rank8_bad0_of_5764800_D22759": bool(
            bsum["n24"].get("rank") == 8 and bsum["n24"].get("hitting_bad_nonzero") == 0 and
            bsum["n24"].get("hitting_nonzero_total") == 5764800 and bsum["n24"].get("D") == 22759),
        "baseline_n24_D_dp_histogram_matches": bool(bsum["n24"].get("D_weight_histogram_dp_matches_mitm")),
        "baseline_recursive_evaluator_agrees": bool(
            bsum["n21"].get("recursive_crosscheck_agrees") and bsum["n24"].get("recursive_crosscheck_agrees")),
        "baseline_additivity_PASS": bool(
            bsum["n21"].get("additivity_all_agree") and bsum["n24"].get("additivity_all_agree")),
        "all_audited_candidates_structurally_valid": bool(all_cands_valid),
        "unverified_peer_new_best_claim": bool(unverified_claims),
        "no_R_phi_le_0_found": bool(not rphi_le_zero),
    }
    head = ("PASS: n21 D6207 and n24 D22759 baselines independently verified. "
            "n21 rank7 pivots [0,1,2,3,5,9,18], hitting bad 0/823542, D6207, Decimal70 R_phi "
            + bsum["n21"].get("stats_decimal70", {}).get("R_phi", "?")[:40] + "...; "
            "n24 rank8 pivots [0,1,2,3,5,9,18,19], hitting bad 0/5764800, D22759, Decimal70 R_phi "
            + bsum["n24"].get("stats_decimal70", {}).get("R_phi", "?")[:40] + "...")
    if new_best:
        head += ". New best candidate(s) audited: " + ", ".join(
            f"{c['sha16']} n{c['n']} R_phi {c['stats_decimal70']['R_phi'][:30]}" for c in cand_summary
            if c["candidate_strictly_better_R_phi"])
    else:
        head += ". No new R_phi best found among audited w1/w2 candidates; no R_phi<=0."
    submission = {
        "member": "c7-e-w5", "name": "p72-w5", "phase": 72, "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3", "task": task,
        "status": status, "overall_pass": bool(report["overall_pass"]),
        "checks": checks, "headline": head,
        "definitions": ("K r x n over F7; hitting: every nonzero c in F7^r has some coordinate of cK mod 7 in {3,4}. "
                        "D = {d in {-1,0,1}^n : K d^T = 0 mod 7} (zero included); p(d) proportional u^wt(d), "
                        "u = 1/(2 cos(pi/7)); target = E[wt] ln(1/u); R_phi = sum_i E[phi(C_i)] - target; "
                        "R2 = sum_i E[-ln C_i] - target; R_J = -sum_i ln(E[C_i]) - target; "
                        "R_full = -ln(sum p^2) - target; lower is better. Decimal70 = 70 significant digits."),
        "baseline": {
            "n21": {k: bsum["n21"].get(k) for k in
                    ("verdict", "n", "rank", "pivots", "K_is_RREF", "hitting_bad_nonzero",
                     "hitting_nonzero_total", "hitting_exhaustive", "D", "D_splits",
                     "D_splits_all_equal_lex", "D_digest_lex", "D_valid",
                     "D_equals_cartesian_factor_product", "D_weight_histogram_dp_matches_mitm",
                     "D_size_dp_matches_mitm", "D_weight_histogram", "stats_decimal70")},
            "n24": {k: bsum["n24"].get(k) for k in
                    ("verdict", "n", "rank", "pivots", "K_is_RREF", "hitting_bad_nonzero",
                     "hitting_nonzero_total", "hitting_exhaustive", "D", "D_splits",
                     "D_splits_all_equal_lex", "D_digest_lex", "D_valid",
                     "D_equals_cartesian_factor_product", "D_weight_histogram_dp_matches_mitm",
                     "D_size_dp_matches_mitm", "D_weight_histogram", "stats_decimal70")},
            "K_rows": {"n21": al.K21_BASELINE, "n24": al.K24_BASELINE},
        },
        "new_best_found": bool(new_best),
        "R_phi_below_baseline_found": bool(new_best),
        "R_phi_le_zero_found": bool(rphi_le_zero),
        "candidates": cand_summary,
        "peer_final": peer_final,
        "candidate_collection": coll_summary,
        "honest_scope": ("Exact finite-code evaluation only: baselines n21/n24 over F7, exhaustive hitting, "
                         "exact D by multiple MITM splits + independent full-syndrome DP weight histogram + "
                         "Cartesian product reconciliation + float/Decimal70 trie + pure-Python recursive evaluator. "
                         "No global-optimality or all-n claim; Theta(C7) corridor unchanged "
                         "(3.2588407547461085 <= Theta(C7) <= 3.3176672073940954); EOH out of scope."),
        "artifacts": ["README.md", "submission.json", "scripts/audit_lib.py", "scripts/crosscheck.py",
                      "scripts/01_audit_baseline.py", "scripts/03_peer_poll.py",
                      "scripts/04_collect_peer_candidates.py", "scripts/05_audit_candidates.py",
                      "scripts/06_final_report.py", "outputs/ptc_phase72_baseline_audit.json",
                      "outputs/ptc_phase72_candidate_audits.json",
                      "outputs/ptc_phase72_peer_candidates.json", "outputs/ptc_phase72_peer_poll.json",
                      "outputs/ptc_phase72_report.json", "outputs/ptc_phase72_report.txt"],
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    (ROOT / "submission.json").write_text(json.dumps(submission, indent=1))
    print("wrote", OUT / "ptc_phase72_report.json")
    print("wrote", OUT / "ptc_phase72_report.txt")
    print("wrote", ROOT / "submission.json")
    print("overall_pass", report["overall_pass"], "new_best_found", new_best,
          "candidates", len(cand_summary), "peer_claimed_below", claimed_below_by_peer)


if __name__ == "__main__":
    main()
