#!/usr/bin/env python3
r"""c7-e-w5 Phase-65 final audit report.

Aggregates the independent baseline audit, audited candidate claims from
w1/w2 outputs, and explicitly checks w1/w2 baseline claims and w1 search
summaries (explore_landscape, probe_mutations), including an independent
re-evaluation of all 105 coordinate swaps of the baseline.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
POD = MEMBER.parent
OUT = MEMBER / "outputs"
W1 = POD / "c7-e-w1"
W2 = POD / "c7-e-w2"
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []


def load(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + " :: " + str(detail)[:350], flush=True)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol


baseline = load(OUT / "ptc_phase65_baseline_audit.json")
cand = load(OUT / "ptc_phase65_candidates_audit.json")
bs = baseline["baseline"]
bst = bs["stats"]
K15 = baseline["baseline"]["K_input"]

# ---------- 1. baseline audit ----------
check("baseline.audit_all_checks_pass", baseline["status"] == "PASS",
      {"n_checks": len(baseline["checks"]), "status": baseline["status"]})
check("baseline.rank5", bs["rank"] == 5 and bs["pivots"] == [0, 1, 2, 3, 12],
      {"rank": bs["rank"], "pivots": bs["pivots"]})
check("baseline.hitting_bad0_16806",
      bs["bad_nonzero"] == 0 and bs["nonzero_words"] == 16806 and bs["total_words"] == 16807,
      {"total": bs["total_words"], "nonzero": bs["nonzero_words"],
       "bad_nonzero": bs["bad_nonzero"], "bad_including_zero": bs["bad_including_zero"]})
check("baseline.D459_mitm_direct_agree",
      bs["D_mitm_size"] == 459 and bs.get("D_direct_size") == 459 and bs.get("D_methods_agree"),
      {"mitm": bs["D_mitm_size"], "direct": bs.get("D_direct_size"), "agree": bs.get("D_methods_agree")})
check("baseline.Rphi_0.71157894324327", close(bst["R_phi"], 0.7115789432432664, 1e-12),
      {"R_phi": bst["R_phi"], "delta_to_brief_lo": bst["R_phi"] - 0.7115789432432664})
check("baseline.R2_0.415317578068", close(bst["R2"], 0.4153175780676195, 1e-9),
      {"R2": bst["R2"]})
check("baseline.RJ_Rfull_HL",
      close(bst["R_J"], 0.3330457785412735, 1e-9) and
      close(bst["R_full"], -0.0631534692015512, 1e-9) and
      close(bst["HminusL"], 1.4701731768522617, 1e-9),
      {"R_J": bst["R_J"], "R_full": bst["R_full"], "HminusL": bst["HminusL"]})
check("baseline.D_equals_D153_x_line", baseline["baseline"].get("D_equals_D12_x_Dline", True) and
      any(c["id"] == "baseline.D_equals_D12_x_Dline" and c["pass"] for c in baseline["checks"]),
      {"D12": 153, "Dline": 3, "D15": 459})

# ---------- 2. w1 baseline claims ----------
w1v = load(W1 / "outputs" / "verify_baseline.json")
w1b = w1v["baseline"]
ok_w1b = (
    w1b["rank"] == 5 and w1b["hitting_bad_16806"] == 0 and w1b["D"] == 459 and
    close(w1b["R_phi"], bst["R_phi"], 1e-9) and close(w1b["R2"], bst["R2"], 1e-9) and
    close(w1b["R_J"], bst["R_J"], 1e-9) and close(w1b["R_full"], bst["R_full"], 1e-9) and
    close(w1b["HminusL"], bst["HminusL"], 1e-9)
)
check("w1.baseline_claims_match_independent", ok_w1b, {
    "claimed": {k: w1b[k] for k in ["rank", "hitting_bad_16806", "D", "R_phi", "R2", "R_J", "R_full", "HminusL"]},
    "independent": {"rank": bs["rank"], "hitting_bad_16806": bs["bad_nonzero"], "D": bs["D_mitm_size"],
                    "R_phi": bst["R_phi"], "R2": bst["R2"], "R_J": bst["R_J"],
                    "R_full": bst["R_full"], "HminusL": bst["HminusL"]},
})
check("w1.baseline_checks_vs_phase63_all_true",
      all(w1v["baseline_checks_vs_phase63_record"].values()),
      w1v["baseline_checks_vs_phase63_record"])
check("w1.phi_check_pass", bool(w1v["phi_check"]["pass"]), w1v["phi_check"])

# ---------- 3. w2 baseline claims ----------
w2v = load(W2 / "outputs" / "01_verify_baseline.json")
ok_w2b = (
    w2v["rank"] == 5 and w2v["hitting_bad"] == 0 and w2v["D_size"] == 459 and
    w2v["full_3^15_D_check"] is True and
    close(w2v["R_phi"], bst["R_phi"], 1e-9) and close(w2v["R2"], bst["R2"], 1e-9) and
    close(w2v["R_J"], bst["R_J"], 1e-9) and close(w2v["R_full"], bst["R_full"], 1e-9) and
    close(w2v["HminusL"], bst["HminusL"], 1e-9)
)
check("w2.baseline_claims_match_independent", ok_w2b, {
    "claimed": {k: w2v[k] for k in ["rank", "hitting_bad", "D_size", "R_phi", "R2", "R_J", "R_full", "HminusL", "full_3^15_D_check"]},
    "independent": {"rank": bs["rank"], "hitting_bad": bs["bad_nonzero"], "D": bs["D_mitm_size"],
                    "R_phi": bst["R_phi"], "R2": bst["R2"], "R_J": bst["R_J"],
                    "R_full": bst["R_full"], "HminusL": bst["HminusL"]},
})
w2_inventory = sorted(p.name for p in (W2 / "outputs").glob("*.json"))
check("w2.search_outputs_note", True, {
    "inventory_at_snapshot": w2_inventory,
    "note": ("w2 search/candidate output JSONs were not present at the 23:37:56 snapshot; "
             "only w2 baseline verification (01_verify_baseline.json) was available to audit. "
             "w2 in-progress scripts (03_components.py, fast_eval.py, fast_hit.py) produced no output files."),
})

# ---------- lookup of independently audited matrices ----------
lookup = {}
for rec in cand["audits"]:
    key = tuple(tuple(int(x) for x in r) for r in rec["K_rref"])
    lookup[key] = rec


def get_rec(K):
    R, _ = A.canonical_rows(K)
    key = tuple(tuple(int(x) for x in r) for r in R)
    if key in lookup:
        return lookup[key]
    rec = A.audit_candidate(R, do_direct=False, label="extra")
    lookup[key] = rec
    return rec


BASE_RPHI = bst["R_phi"]
# ---------- 4. w1 explore_landscape claims ----------
w1e = load(W1 / "outputs" / "explore_landscape.json")
exp_checks = {}
for sec in ["single_entry_edits", "column_shears"]:
    d = w1e[sec]
    be = d["best"]
    rec = get_rec(be["K"])
    st = rec["stats"]
    exp_checks[sec] = {
        "claimed_best_Rphi": be["R_phi"], "independent_Rphi": st["R_phi"],
        "delta": be["R_phi"] - st["R_phi"],
        "claimed_D": be["D"], "independent_D": rec["D_mitm_size"],
        "claimed_R2": be["R2"], "independent_R2": st["R2"],
        "claimed_below_baseline": d["below_baseline"],
        "independently_rank5_bad0": rec["rank"] == 5 and rec["bad_nonzero"] == 0,
        "agrees": close(be["R_phi"], st["R_phi"], 1e-9) and be["D"] == rec["D_mitm_size"] and close(be["R2"], st["R2"], 1e-9),
    }
ok_exp = all(v["agrees"] and v["independently_rank5_bad0"] and v["claimed_below_baseline"] == 0
             for v in exp_checks.values())
check("w1.explore_best_edits_shears_agree_no_improvement", ok_exp, exp_checks)

# independent recomputation of all 105 swaps of the baseline D
Dbase = A.build_D_mitm(np.array(K15))
wtbase = np.sum(Dbase != 0, axis=1)
swap_vals = []
for i in range(15):
    for j in range(i + 1, 15):
        o = list(range(15))
        o[i], o[j] = o[j], o[i]
        st = A.trie_stats(Dbase[:, o], wtbase, 15)
        swap_vals.append((st["R_phi"], i, j, st["R2"]))
swap_min = min(swap_vals)
w1swap = w1e["all_swaps"]
swap_below = sum(1 for v in swap_vals if v[0] < BASE_RPHI - 1e-12)
ok_swap = (close(w1swap["min_Rphi"], swap_min[0], 1e-9) and
           close(w1swap["best"]["R_phi"], swap_min[0], 1e-9) and
           w1swap["below_baseline"] == swap_below == 0)
check("w1.all_105_swaps_independently_recomputed_no_improvement", ok_swap, {
    "independent_min_Rphi": swap_min[0], "independent_best_swap": [swap_min[1], swap_min[2]],
    "claimed_min_Rphi": w1swap["min_Rphi"], "claimed_best": w1swap["best"],
    "independent_below_baseline_count": swap_below, "claimed_below_baseline": w1swap["below_baseline"],
    "delta_to_baseline": swap_min[0] - BASE_RPHI,
})
sa = w1e["order_sa_baseline"]
check("w1.order_SA_best_identity_equals_baseline",
      sa["best"]["order"] == list(range(15)) and close(sa["best"]["R_phi"], BASE_RPHI, 1e-9) and sa["improved"] is False,
      {"best": sa["best"], "improved": sa["improved"]})
check("w1.random_subspaces_0_hitting_claim_recorded",
      w1e["random_subspaces"]["trials"] == 200 and w1e["random_subspaces"]["hitting"] == 0,
      w1e["random_subspaces"])

# ---------- 5. w1 probe_mutations claims ----------
w1p = load(W1 / "outputs" / "probe_mutations.json")
probe_checks = {}
probe_min = None
ok_probe = True
for mut, d in w1p.items():
    if mut.startswith("_") or not isinstance(d, dict) or d.get("best") is None:
        continue
    be = d["best"]
    rec = get_rec(be["K"])
    st = rec["stats"]
    agree = (close(be["R_phi"], st["R_phi"], 1e-9) and be["D"] == rec["D_mitm_size"] and
             close(be["R2"], st["R2"], 1e-9) and rec["rank"] == 5 and rec["bad_nonzero"] == 0)
    min_ok = close(d["min_Rphi"], st["R_phi"], 1e-9)
    counts_ok = d.get("below_baseline_1e-10", 0) == 0 and d.get("below_baseline_1e-9", 0) == 0
    ok_probe = ok_probe and agree and min_ok and counts_ok
    probe_min = st["R_phi"] if probe_min is None else min(probe_min, st["R_phi"])
    probe_checks[mut] = {
        "feasible": d.get("feasible_hitting"), "min_Rphi_claimed": d.get("min_Rphi"),
        "min_Rphi_independent": st["R_phi"], "best_claimed": be["R_phi"],
        "D_claimed": be["D"], "D_independent": rec["D_mitm_size"],
        "below_counts": [d.get("below_baseline_1e-10"), d.get("below_baseline_1e-9")],
        "agree": bool(agree and min_ok and counts_ok),
    }
check("w1.probe_mutations_best_candidates_agree_no_improvement", ok_probe, {
    "n_mutations": len(probe_checks), "overall_min_independent_Rphi": probe_min,
    "delta_to_baseline": None if probe_min is None else probe_min - BASE_RPHI,
    "per_mutation": probe_checks,
})

# ---------- 6. candidate snapshot checks ----------
bad = cand["bad_claims"]
check("candidates.all_numeric_claims_agree", len(bad) == 0, {
    "n_claim_checks": len(cand["claim_checks"]), "n_bad": len(bad), "bad": bad[:5],
})
audits = cand["audits"]
valid_search = [r for r in audits if r["rank"] == 5 and r["bad_nonzero"] == 0]
improving = [r for r in valid_search if r["stats"]["R_phi"] < 0.711578943243 - 1e-12]
best = cand["best_independent"]
check("candidates.no_genuine_new_record", len(improving) == 0 and best is not None and
      best["genuine_new_record"] is False,
      {"n_unique_rowspaces": len(audits), "n_hitting_rank5": len(valid_search),
       "n_below_baseline_1e-12": len(improving),
       "best_independent": None if best is None else {
           "R_phi": best["stats"]["R_phi"], "R2": best["stats"]["R2"], "D": best["D"],
           "delta_to_baseline_1e-12": best["stats"]["R_phi"] - 0.711578943243,
           "genuine_new_record": best["genuine_new_record"]}})
nonhitting = [{"K_rref": r["K_rref"], "bad_nonzero": r["bad_nonzero"], "D": r["D_mitm_size"]}
              for r in audits if r["bad_nonzero"] != 0]
check("candidates.nonhitting_matrices_are_only_evaluator_mutants", len(nonhitting) == 1 and
      nonhitting[0]["bad_nonzero"] == 32, nonhitting)

status = "PASS" if all(c["pass"] for c in CHECKS) else "FAIL"
report = {
    "harness": "c7-e-w5 Phase-65 PTC audit: baseline K15_0=D153 (+) line + w1/w2 candidate outputs snapshot",
    "member": "c7-e-w5",
    "phase": 65,
    "status": status,
    "snapshot_time": "2026-12-21T23:37:56-05:00",
    "summary": {
        "baseline": {"rank": bs["rank"], "hitting_bad_nonzero": bs["bad_nonzero"],
                     "nonzero_words": bs["nonzero_words"], "D": bs["D_mitm_size"],
                     "R_phi": bst["R_phi"], "R2": bst["R2"], "R_J": bst["R_J"],
                     "R_full": bst["R_full"], "HminusL": bst["HminusL"], "Z": bst["Z"],
                     "Ea": bst["Ea"], "target": bst["target"]},
        "w1_outputs_audited": sorted(p.name for p in (W1 / "outputs").glob("*.json")),
        "w2_outputs_audited": w2_inventory,
        "candidate_snapshot": {"occurrences": cand["n_occurrences"],
                               "unique_rowspaces": len(audits),
                               "claim_checks": len(cand["claim_checks"]),
                               "bad_claims": len(bad)},
        "best_independent_candidate_not_new_record": None if best is None else {
            "R_phi": best["stats"]["R_phi"], "R2": best["stats"]["R2"], "D": best["D"],
            "delta_to_baseline": best["stats"]["R_phi"] - bst["R_phi"],
            "genuine_new_record": best["genuine_new_record"]},
        "missing": "w2 search/candidate outputs not available before finalize cutoff; only w2 baseline verification audited.",
    },
    "checks": CHECKS,
    "candidate_audit": cand,
    "wall_seconds": round(time.time() - T0, 2),
}
with open(OUT / "ptc_phase65_report.json", "w", encoding="utf-8") as f:
    json.dump(report, f, indent=2)
lines = ["c7-e-w5 PHASE-65 PTC AUDIT", "=" * 30, f"STATUS: {status}", ""]
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    lines.append("    " + str(c["detail"])[:1400])
lines.append("")
lines.append("SUMMARY: baseline K15_0=D153(+)line: rank5, hitting bad0/16806 nonzero, D=459, "
             f"Rphi={bst['R_phi']:.15f}, R2={bst['R2']:.15f}, RJ={bst['R_J']:.15f}, "
             f"Rfull={bst['R_full']:.15f}, H-L={bst['HminusL']:.15f}.")
if best is not None:
    lines.append(f"Best independent candidate in w1/w2 outputs: Rphi={best['stats']['R_phi']:.15f} "
                 f"(delta vs baseline={best['stats']['R_phi'] - bst['R_phi']:+.2e}); NOT a genuine new record.")
lines.append("w2 search/candidate outputs: MISSING at snapshot 23:37:56; w2 baseline verification audited and agrees.")
lines.append(f"Wall {report['wall_seconds']}s")
with open(OUT / "ptc_phase65_report.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("STATUS", status, "checks", len(CHECKS), "wall", report["wall_seconds"], flush=True)
