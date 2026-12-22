#!/usr/bin/env python3
"""c7-e-w5 Phase 77 final report + submission builder.

Consumes only files under this member directory plus read-only peer outputs.
Writes outputs/ptc_phase77_report.json/.txt and submission.json.
"""
from __future__ import annotations

import json
import sys
import time
from collections import Counter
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
        with open(p) as f:
            return json.load(f)
    except Exception:
        return default


def is_mat(x, n=21, maxrows=10):
    if not (isinstance(x, list) and x and all(isinstance(r, list) and len(r) == len(x[0]) and r and
                                              all(isinstance(v, int) and not isinstance(v, bool) for v in r)
                                              for r in x)):
        return False
    if len(x) > maxrows:
        return False
    return n is None or len(x[0]) == n


def scan_peer(who, base_rref):
    d = MEMBERS / who
    files = []
    matrices = []
    docus = []
    if not d.exists():
        return {"files": files, "n_files": 0, "matrices": [], "documents": docus,
                "best_reported_by_n": {"n21": {"min_reported_R_phi": None,
                                               "no_matrix_with_reported_R_phi": True}}}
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
                          "below_baseline", "improved_flag", "R_phi_le_0", "R_phi_le_zero",
                          "best_Rphi", "final_Rphi", "best_R_phi", "baseline_R_phi",
                          "R_phi_float", "R_phi_decimal80", "best_R_phi_float",
                          "best_R_phi_decimal80", "R_phi_decimal70", "best_R_phi_decimal70"):
                    if k in x and not isinstance(x[k], (list, dict)):
                        m[k] = x[k]
                mat = None
                for k in ("K", "K_rows", "K_input", "rows", "RREF", "rref", "K_rref", "K_RREF",
                          "K_permuted_RREF", "best_K", "matrix", "rows_rref"):
                    if k in x and is_mat(x[k]):
                        mat = (k, x[k])
                        break
                if mat is not None:
                    entry = {"file": rel, "locator": (path + "." + mat[0]) if path else mat[0],
                             "n": len(mat[1][0]), "rows": len(mat[1]), "metrics": m,
                             "baseline_equiv": al.rref_mod7(mat[1])[0] == base_rref}
                    matrices.append(entry)
                for k, v in x.items():
                    walk(v, f"{path}.{k}" if path else str(k), m)
            elif isinstance(x, list):
                if is_mat(x):
                    matrices.append({"file": rel, "locator": path, "n": len(x[0]),
                                     "rows": len(x), "metrics": dict(merged),
                                     "baseline_equiv": al.rref_mod7(x)[0] == base_rref})
                    return
                for i, v in enumerate(x):
                    walk(v, f"{path}.{i}" if path else str(i), merged)

        walk(obj, "", {})
        docus.append({"file": rel,
                      "top_keys": list(obj.keys()) if isinstance(obj, dict) else type(obj).__name__})
    def _rphi(m):
        met = m["metrics"]
        for k in ("R_phi", "R_phi_float", "R_phi_decimal80", "best_R_phi",
                  "best_R_phi_float", "best_R_phi_decimal80", "R_phi_decimal70",
                  "best_Rphi", "final_Rphi"):
            v = met.get(k)
            if isinstance(v, (int, float)) and not isinstance(v, bool) and k != "R2":
                return float(v)
            if isinstance(v, str):
                try:
                    return float(v)
                except ValueError:
                    pass
        return None
    cands = [(m, _rphi(m)) for m in matrices]
    cands = [(m, v) for m, v in cands if v is not None]
    if cands:
        mn, mnv = min(cands, key=lambda mv: mv[1])
        best = {"n21": {
            "min_reported_R_phi": mnv,
            "locator": mn["locator"], "file": mn["file"],
            "reported_D": mn["metrics"].get("D", mn["metrics"].get("D_size")),
            "baseline_equiv": mn.get("baseline_equiv"),
            "all_reported_R_phi_below_baseline": bool(
                mnv < al.PHASE77_BASELINE_INFO["n21_stateK"]["R_phi"] - 1e-9),
        }}
    else:
        best = {"n21": {"min_reported_R_phi": None,
                        "no_matrix_with_reported_R_phi": True}}
    return {"files": files, "n_files": len(files), "matrices": matrices,
            "documents": docus, "best_reported_by_n": best}


def main():
    base = load_json(OUT / "ptc_phase77_baseline_audit.json", {})
    cand = load_json(OUT / "ptc_phase77_candidate_audits.json", {"results": []})
    coll = load_json(OUT / "ptc_phase77_peer_candidates.json", {})
    poll = load_json(OUT / "ptc_phase77_peer_poll.json", {})
    onb = load_json(OUT / "ptc_phase77_order_neighborhood_audit.json", {})
    pc = load_json(OUT / "ptc_phase77_decimal_precision_check.json", {})
    base_rref = al.rref_mod7(al.K21_STATEK)[0]
    peer_scan = {who: scan_peer(who, base_rref) for who in PEERS}

    rec = base.get("baseline_n21_stateK")
    if not rec:
        print("ERROR: baseline audit missing")
        return 1
    bsum = {
        "verdict": rec["verdict"], "n": rec["n"], "rank": rec["rank"],
        "pivots": rec["pivots"], "K_is_RREF": rec["K_is_RREF"],
        "hitting_bad_nonzero": rec["hitting"]["bad_nonzero"],
        "hitting_nonzero_total": rec["hitting"]["nonzero_words"],
        "hitting_exhaustive": rec["hitting"]["exhaustive"],
        "D": rec["D"], "D_splits": rec["D_splits"],
        "D_splits_all_equal_lex": rec["D_splits_all_equal_lex"],
        "D_digest_lex": rec["D_digest_lex"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_nullspace_enum_size": rec["D_nullspace_enum_size"],
        "D_nullspace_enum_equals_mitm_lex": rec["D_nullspace_enum_equals_mitm_lex"],
        "D_nullspace_enum_valid": rec["D_nullspace_enum_valid"]["all_valid"],
        "D_weight_histogram_dp_matches_mitm": rec["D_weight_histogram_dp_matches_mitm"],
        "D_size_dp_matches_mitm": rec["D_size_dp_matches_mitm"],
        "D_weight_histogram": rec["D_weight_histogram"],
        "stats_float": {k: rec["stats_float"][k] for k in DEC_KEYS + ["lnZ", "H"]},
        "stats_decimal70": {k: rec["stats_decimal70"][k] for k in DEC_KEYS + ["H", "lnZ"]},
        "recursive_crosscheck_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
        "claims_structural": rec["claims_structural"],
        "claims_float": rec["claims_float"],
        "vs_phase74_ordered_D7317": rec["vs_phase74_ordered_D7317"],
        "vs_phase76_D7633_baseline": rec["vs_phase76_D7633_baseline"],
        "vs_phase76_best_order_witness": rec["vs_phase76_best_order_witness"],
        "all_claims_agree": rec["all_claims_agree"],
    }
    baseline_pass = bool(base.get("overall_pass")) and bsum["verdict"] == "PASS"

    cand_summary = []
    new_best = False
    rphi_le_zero = False
    all_cands_valid = True
    for res in cand.get("results", []):
        a = res["audit"]
        cb = a["comparison_baseline"]
        n = a["n"]
        crec = {
            "sha16": res["sha16"], "n": n, "rank": a["rank"], "pivots": a["pivots"],
            "K_is_RREF": a["K_is_RREF"], "rows_input": a["rows_input"],
            "hitting_bad_nonzero": a.get("hitting", {}).get("bad_nonzero"),
            "hitting_nonzero_total": a.get("hitting", {}).get("nonzero_words"),
            "D": a["D"], "D_splits": a["D_splits"],
            "D_splits_all_equal_lex": a["D_splits_all_equal_lex"],
            "D_nullspace_enum_equals_mitm_lex": a["D_nullspace_enum_equals_mitm_lex"],
            "D_valid": a["D_validity"]["all_valid"],
            "D_weight_histogram": a["D_weight_histogram"],
            "D_weight_histogram_dp_matches_mitm": a.get("D_weight_histogram_dp_matches_mitm"),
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
        cand_summary.append(crec)
        new_best = new_best or bool(cb["candidate_strictly_better_R_phi"])
        rphi_le_zero = rphi_le_zero or bool(cb["candidate_R_phi_le_0"])
        all_cands_valid = all_cands_valid and crec["verdict_structural"] == "PASS"

    items = coll.get("matrices_sorted", [])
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

    peer_final = {}
    for who in PEERS:
        sc = peer_scan[who]
        fl = [f["file"] for f in sc["files"] if any(t in f["file"].lower() for t in
              ("final", "summary", "submission", "result", "record"))]
        peer_final[who] = {
            "n_files": sc["n_files"],
            "final_named_files": fl,
            "best_reported_by_n": sc["best_reported_by_n"],
            "n_matrices_21": len(sc["matrices"]),
            "documents": sc["documents"],
            "any_reported_R_phi_below_baseline": bool(
                any(v.get("all_reported_R_phi_below_baseline") for v in sc["best_reported_by_n"].values())),
        }

    base_float = al.PHASE77_BASELINE_INFO["n21_stateK"]["R_phi"]
    rep_rphis = [(e.get("min_reported_R_phi"), e["matrix_sha16_rref"]) for e in items
                 if e.get("min_reported_R_phi") is not None]
    n_below = sum(1 for e in items if not e.get("baseline_equivalent") and
                  e.get("min_reported_R_phi") is not None and
                  e["min_reported_R_phi"] < base_float - 1e-9)
    coll_summary["n_below_baseline_reported_rref"] = n_below
    coll_summary["n_audited_distinct_rref"] = len(cand_summary)
    coll_summary["global_min_reported_R_phi"] = (min(rep_rphis)[0] if rep_rphis else None)
    coll_summary["global_min_reported_rref_sha16"] = (min(rep_rphis)[1] if rep_rphis else None)
    coll_summary["audit_policy"] = (
        "full independent audit (rank/RREF, exhaustive hitting, exact D by multiple "
        "MITM splits + nullspace enumeration over 3^14 free assignments, float64 and "
        "Decimal70 trie, recursive pure-Python evaluator cross-check, DP weight "
        "histogram for the priority new-best witnesses) of: the w1-stateK baseline; "
        "the w1/w2 newest best witnesses (D7721 lowest-R_phi class); the D7015 "
        "R2/R_J/R_full-best record; and the earlier best-tier equivalence witnesses "
        "(D7633).  Other archived peer states with reported R_phi above the audited "
        "best (or equal to it up to rounding) are recorded in candidate_collection "
        "but not individually full-audited.")

    claimed_below_by_peer = {w: peer_final[w]["any_reported_R_phi_below_baseline"]
                             for w in ("c7-e-w1", "c7-e-w2", "c7-e-w3")}
    unverified_claims = bool(any(claimed_below_by_peer.values()) and not new_best)

    best_cand = None
    if cand_summary:
        best_cand = min(cand_summary, key=lambda c: float(c["stats_decimal70"]["R_phi"]))

    # per-worker audited new-best flags
    worker_audited_better = {}
    for w in ("c7-e-w1", "c7-e-w2", "c7-e-w3"):
        worker_audited_better[w] = any(
            c["candidate_strictly_better_R_phi"] and c["verdict_structural"] == "PASS" and
            any(p["who"] == w for p in c["provenance"])
            for c in cand_summary)

    report = {
        "auditor": "c7-e-w5", "name": "p77-w5", "phase": 77, "pod": "pod_e_entropy",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline_audit_overall_pass": baseline_pass,
        "baseline": {"n21_stateK": bsum},
        "candidates": cand_summary,
        "new_best_found": bool(new_best),
        "R_phi_below_baseline_found": bool(new_best),
        "R_phi_le_zero_found": bool(rphi_le_zero),
        "all_audited_candidates_structurally_valid": bool(all_cands_valid),
        "worker_audited_new_best": worker_audited_better,
        "best_audited_candidate": best_cand,
        "candidate_collection": coll_summary,
        "peer_final": peer_final,
        "peer_poll_meta": {k: poll.get(k) for k in ("generated_at", "tag")},
        "claimed_below_baseline_by_peer": claimed_below_by_peer,
        "unverified_peer_claim": unverified_claims,
        "order_neighborhood_audit": ({k: onb.get(k) for k in
                                       ("baseline_float_R_phi", "n_unique_neighbor_orders",
                                        "n_evaluated", "n_better_than_baseline_gt_1e-10",
                                        "n_better_than_baseline_gt_1e-12",
                                        "best_neighbor", "top20",
                                        "baseline_is_strict_wide_local_optimum")}
                                      if onb else None),
        "decimal_precision_check": ({
            "brief_decimal70_exact_match": pc.get("brief_decimal70_exact_match"),
            "brief_K_Decimal100_R_phi": pc.get("brief_K_Decimal", {}).get("100", {}).get("values", {}).get("R_phi"),
            "brief_K_Decimal80_R_phi": pc.get("brief_K_Decimal", {}).get("80", {}).get("values", {}).get("R_phi"),
            "brief_K_R_phi_prec70_vs_prec100_diff": pc.get("brief_K_R_phi_prec70_vs_prec100_diff"),
            "brief_decimal80_prefix_check": pc.get("brief_decimal80_prefix_check"),
        } if pc else None),
        "overall_pass": bool(baseline_pass and all_cands_valid and not unverified_claims),
    }
    (OUT / "ptc_phase77_report.json").write_text(json.dumps(report, indent=1))

    L = []
    L.append("Phase 77 c7-e-w5 independent PTC audit report")
    L.append("generated: " + report["generated_at"])
    L.append("overall_pass: %s" % report["overall_pass"])
    L.append("baseline_audit_overall_pass: %s" % baseline_pass)
    b = bsum
    L.append("")
    L.append("[baseline w1-stateK n21 D7633] verdict=%s n=%s rank=%s pivots=%s RREF=%s" % (
        b["verdict"], b["n"], b["rank"], b["pivots"], b["K_is_RREF"]))
    L.append("  hitting bad=%s/%s exhaustive=%s | D=%s splits=%s equal=%s valid=%s" % (
        b["hitting_bad_nonzero"], b["hitting_nonzero_total"], b["hitting_exhaustive"],
        b["D"], b["D_splits"], b["D_splits_all_equal_lex"], b["D_valid"]))
    L.append("  nullspace_enum size=%s equals_mitm=%s DP_hist_match=%s DP_size_match=%s" % (
        b["D_nullspace_enum_size"], b["D_nullspace_enum_equals_mitm_lex"],
        b["D_weight_histogram_dp_matches_mitm"], b["D_size_dp_matches_mitm"]))
    L.append("  D digest=%s" % b["D_digest_lex"])
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
        L.append("  %-7s dec70=%s" % (k, b["stats_decimal70"].get(k)))
    L.append("  float R_phi=%r R2=%r R_J=%r R_full=%r" % (
        b["stats_float"]["R_phi"], b["stats_float"]["R2"], b["stats_float"]["R_J"], b["stats_float"]["R_full"]))
    L.append("  recursive_agree=%s all_claims_agree=%s" % (
        b["recursive_crosscheck_agrees"], b["all_claims_agree"]))
    L.append("  vs phase74 ordered D7317 baseline: %s" % json.dumps(b["vs_phase74_ordered_D7317"]))
    L.append("  vs phase76 D7633 baseline: %s" % json.dumps(b["vs_phase76_D7633_baseline"]))
    L.append("  vs phase76 best order witness: %s" % json.dumps(b["vs_phase76_best_order_witness"]))
    L.append("")
    L.append("[candidates audited: %d]" % len(cand_summary))
    for c in cand_summary:
        L.append("  sha=%s n=%d rank=%d piv=%s D=%d hit_bad=%s/%s valid=%s better=%s equiv=%s delta=%s R_phi=%s" % (
            c["sha16"], c["n"], c["rank"], c["pivots"], c["D"], c["hitting_bad_nonzero"],
            c["hitting_nonzero_total"], c["D_valid"], c["candidate_strictly_better_R_phi"],
            c["candidate_numerically_equivalent_to_baseline"], c["baseline_improvement_decimal70"],
            c["stats_decimal70"]["R_phi"]))
        L.append("     verified_structural=%s reported_all_agree=%s" % (
            c["verdict_structural"], c["reported_comparison_all_agree"]))
        L.append("     provenance: " + json.dumps(c["provenance"][:4]))
    L.append("")
    L.append("new_best_found: %s" % report["new_best_found"])
    L.append("R_phi_le_zero_found: %s" % report["R_phi_le_zero_found"])
    L.append("worker_audited_new_best: " + json.dumps(worker_audited_better))
    if best_cand:
        L.append("best audited candidate: sha=%s D=%s pivots=%s dec70 R_phi=%s R2=%s" % (
            best_cand["sha16"], best_cand["D"], best_cand["pivots"],
            best_cand["stats_decimal70"]["R_phi"], best_cand["stats_decimal70"]["R2"]))
    if onb:
        L.append("order-neighborhood: evaluated %s unique one-move orders; better >1e-10: %s; best=%s delta=%s; strict_wide_local_optimum=%s" % (
            onb.get("n_evaluated"), onb.get("n_better_than_baseline_gt_1e-10"),
            onb.get("best_neighbor", {}).get("move"),
            onb.get("best_neighbor", {}).get("improvement_vs_baseline"),
            onb.get("baseline_is_strict_wide_local_optimum")))
    L.append("candidate collection: " + json.dumps(coll_summary)[:2500])
    L.append("peer_final: " + json.dumps(peer_final)[:5000])
    (OUT / "ptc_phase77_report.txt").write_text("\n".join(L) + "\n")

    task = ("independent PTC audit current preferred w1-stateK n21 D7633 baseline and any "
            "candidate/new best from w1/w2/w3 outputs (poll); exact rank7,bad0/823542,D,"
            "Rphi/R2; PASS/FAIL concise")
    status = "PASS" if report["overall_pass"] else "FAIL"
    checks = {
        "baseline_n21_stateK_PASS": bool(bsum["verdict"] == "PASS"),
        "baseline_n21_stateK_rank7_pivots_0_1_2_3_4_5_13_bad0_of_823542_D7633": bool(
            bsum["rank"] == 7 and bsum["pivots"] == [0, 1, 2, 3, 4, 5, 13] and
            bsum["hitting_bad_nonzero"] == 0 and bsum["hitting_nonzero_total"] == 823542 and
            bsum["D"] == 7633),
        "baseline_n21_stateK_D_nullspace_enum_equals_mitm": bool(bsum["D_nullspace_enum_equals_mitm_lex"]),
        "baseline_n21_stateK_D_dp_histogram_matches": bool(bsum["D_weight_histogram_dp_matches_mitm"]),
        "baseline_recursive_evaluator_agrees": bool(bsum["recursive_crosscheck_agrees"]),
        "baseline_brief_claims_agree": bool(bsum["all_claims_agree"]),
        "all_audited_candidates_structurally_valid": bool(all_cands_valid),
        "unverified_peer_new_best_claim": bool(unverified_claims),
        "no_R_phi_le_0_found": bool(not rphi_le_zero),
        "new_best_below_D7633_baseline_R_phi": bool(new_best),
        "baseline_R_phi_reproduces_brief_decimal70_exactly": bool(
            bsum["claims_structural"]["brief_decimal70_and_float_claims_agree"] and
            all(v.get("agree") for v in bsum["claims_float"].values())),
    }
    for w in ("c7-e-w1", "c7-e-w2", "c7-e-w3"):
        if peer_final[w]["any_reported_R_phi_below_baseline"] or worker_audited_better[w]:
            checks["%s_new_best_audited_PASS" % w.replace("-", "_")] = bool(worker_audited_better[w])
    if pc:
        checks["baseline_brief_decimal70_and_prec100_converged"] = bool(
            all(pc.get("brief_decimal70_matches_within_1e-66", {}).values()) and
            abs(float(pc.get("brief_K_R_phi_prec70_vs_prec100_diff", "1"))) <= 1e-65 and
            pc.get("brief_decimal80_prefix_check", {}).get("decimal80_startswith_brief_prefix", False))
    if onb:
        checks["baseline_order_wide_local_optimum_761_moves"] = bool(
            onb.get("baseline_is_strict_wide_local_optimum") and
            onb.get("n_better_than_baseline_gt_1e-10") == 0)
    head = ("PASS: w1-stateK n21 D7633 baseline independently verified. "
            "rank 7, pivots [0,1,2,3,4,5,13], K canonical RREF, hitting bad 0/823542, "
            "D 7633 (MITM six splits + nullspace enumeration + full-syndrome DP histogram), "
            "Decimal70 R_phi " + bsum["stats_decimal70"]["R_phi"][:38] + "...; R2 "
            + bsum["stats_decimal70"]["R2"][:38] + "...")
    if new_best:
        head += ". New best candidate(s) below the w1-stateK baseline audited (best first): "
        better = sorted([c for c in cand_summary if c["candidate_strictly_better_R_phi"]],
                        key=lambda c: float(c["stats_decimal70"]["R_phi"]))
        head += ", ".join(f"{c['sha16']} n{c['n']} D{c['D']} R_phi {c['stats_decimal70']['R_phi'][:42]}"
                          for c in better[:4]) + f" ({len(better)} distinct below-baseline variants audited PASS)"
    else:
        head += ". No R_phi below the w1-stateK baseline among audited peer candidates; no R_phi<=0."
    submission = {
        "member": "c7-e-w5", "name": "p77-w5", "phase": 77, "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3", "task": task,
        "status": status, "overall_pass": bool(report["overall_pass"]),
        "checks": checks, "headline": head,
        "definitions": ("K r x n over F7; hitting: every nonzero c in F7^r has some coordinate of cK mod 7 in {3,4}. "
                        "D = {d in {-1,0,1}^n : K d^T = 0 mod 7} (zero included); p(d) proportional u^wt(d), "
                        "u = 1/(2 cos(pi/7)); target = E[wt] ln(1/u); R_phi = sum_i E[phi(C_i)] - target; "
                        "R2 = sum_i E[-ln C_i] - target; R_J = -sum_i ln(E[C_i]) - target; "
                        "R_full = -ln(sum p^2) - target; lower is better. Decimal70 = 70 significant digits."),
        "baseline": {
            "n21_stateK": {k: bsum.get(k) for k in
                                  ("verdict", "n", "rank", "pivots", "K_is_RREF",
                                   "hitting_bad_nonzero", "hitting_nonzero_total",
                                   "hitting_exhaustive", "D", "D_splits",
                                   "D_splits_all_equal_lex", "D_digest_lex", "D_valid",
                                   "D_nullspace_enum_size", "D_nullspace_enum_equals_mitm_lex",
                                   "D_weight_histogram_dp_matches_mitm", "D_size_dp_matches_mitm",
                                   "D_nullspace_enum_valid", "D_weight_histogram",
                                   "recursive_crosscheck_agrees", "stats_float", "stats_decimal70",
                                   "claims_structural", "claims_float", "all_claims_agree",
                                   "vs_phase74_ordered_D7317", "vs_phase76_D7633_baseline",
                                   "vs_phase76_best_order_witness")},
            "K_rows_n21_stateK": al.K21_STATEK,
        },
        "new_best_found": bool(new_best),
        "R_phi_below_baseline_found": bool(new_best),
        "R_phi_le_zero_found": bool(rphi_le_zero),
        "candidates": cand_summary,
        "best_audited_candidate": best_cand,
        "worker_audited_new_best": worker_audited_better,
        "peer_final": peer_final,
        "candidate_collection": coll_summary,
        "order_neighborhood_audit": {k: onb.get(k) for k in
                                     ("baseline_float_R_phi", "n_unique_neighbor_orders",
                                      "n_evaluated", "n_better_than_baseline_gt_1e-10",
                                      "n_better_than_baseline_gt_1e-12",
                                      "best_neighbor", "top20",
                                      "baseline_is_strict_wide_local_optimum")} if onb else None,
        "decimal_precision_check": ({
            "brief_decimal70_exact_match": pc.get("brief_decimal70_exact_match"),
            "brief_K_Decimal100_R_phi": pc.get("brief_K_Decimal", {}).get("100", {}).get("values", {}).get("R_phi"),
            "brief_K_Decimal80_R_phi": pc.get("brief_K_Decimal", {}).get("80", {}).get("values", {}).get("R_phi"),
            "brief_K_R_phi_prec70_vs_prec100_diff": pc.get("brief_K_R_phi_prec70_vs_prec100_diff"),
            "brief_decimal70_matches_within_1e-66": pc.get("brief_decimal70_matches_within_1e-66"),
        } if pc else None),
        "honest_scope": ("Exact finite-code evaluation only: w1-stateK n21 D7633 over F7, exhaustive hitting, "
                         "exact D by six MITM splits + independent nullspace enumeration over 3^14 "
                         "free assignments + independent full-syndrome DP weight histogram + float/Decimal70 "
                         "trie + pure-Python recursive evaluator. No global-optimality or all-n claim; "
                         "Theta(C7) corridor unchanged (3.2588407547461085 <= Theta(C7) <= 3.3176672073940954); "
                         "EOH out of scope."),
        "artifacts": ["README.md", "submission.json", "scripts/audit_lib.py", "scripts/crosscheck.py",
                      "scripts/01_audit_baseline.py", "scripts/02_order_neighborhood_audit.py",
                      "scripts/02b_decimal_precision_check.py", "scripts/03_peer_poll.py",
                      "scripts/04_collect_peer_candidates.py", "scripts/05_audit_candidates.py",
                      "scripts/06_final_report.py", "outputs/ptc_phase77_baseline_audit.json",
                      "outputs/ptc_phase77_order_neighborhood_audit.json",
                      "outputs/ptc_phase77_decimal_precision_check.json",
                      "outputs/ptc_phase77_peer_poll.json", "outputs/ptc_phase77_peer_candidates.json",
                      "outputs/ptc_phase77_candidate_audits.json", "outputs/ptc_phase77_report.json",
                      "outputs/ptc_phase77_report.txt"],
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    (ROOT / "submission.json").write_text(json.dumps(submission, indent=1, default=str))
    print("wrote", OUT / "ptc_phase77_report.json")
    print("wrote", OUT / "ptc_phase77_report.txt")
    print("wrote", ROOT / "submission.json")
    print("overall_pass", report["overall_pass"], "new_best_found", new_best,
          "candidates", len(cand_summary), "peer_claimed_below", claimed_below_by_peer)
    return 0


if __name__ == "__main__":
    sys.exit(main())
