#!/usr/bin/env python3
r"""03_finalize.py -- merge Phase73 Pod E w2 worker states/queues, choose the
best exact n21 rank-7 hitting record, re-evaluate the top records from their
generator matrices, and write outputs/final_*.json + outputs/final_counts.txt.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
STATES = OUT / "states"
QUEUE = OUT / "queue"
sys.path.insert(0, str(HERE))
import p73_lib as P  # noqa: E402
import n21_lib as L  # noqa: E402

TOL = 1e-11


def key_rows(r):
    return tuple(tuple(int(x) for x in row) for row in r["K"])


def main():
    summary = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
               "member": "c7-pod-e/p73-w2", "phase": 73}
    # baseline verification file
    bv = P.read_json(OUT / "01_baseline_verification.json")
    if bv:
        summary["baseline_verification"] = {
            "all_pass": bv.get("all_pass"), "n_pass": bv.get("n_pass"),
            "n_checks": bv.get("n_checks"), "D": bv.get("D"),
            "stats": bv.get("stats"), "brute": bv.get("brute"),
            "elapsed_sec": bv.get("elapsed_sec")}
    summary["baseline_brief_R_phi"] = P.BASE_RPHI
    summary["baseline_brief_R2"] = P.BASE_R2
    summary["peer_ordered_seed_R_phi"] = P.PEER_RPHI

    # load worker states
    roles = []
    allrecs = {}
    total_counts = {}
    for p in sorted(STATES.glob("state_*.json")):
        st = P.read_json(p)
        if not isinstance(st, dict):
            roles.append({"file": p.name, "error": "unreadable"})
            continue
        cnt = st.get("counts", {}) or {}
        for k, v in cnt.items():
            if isinstance(v, (int, float)):
                total_counts[k] = total_counts.get(k, 0) + v
        ri = {"role": st.get("role", p.stem.replace("state_", "")),
              "seed": st.get("seed"), "seconds_budget": st.get("seconds_budget"),
              "elapsed_sec": st.get("elapsed_sec"), "complete": st.get("complete"),
              "best_R_phi": (st.get("best") or {}).get("R_phi"),
              "best_D": (st.get("best") or {}).get("D"),
              "archive_len": st.get("archive_len", len(st.get("archive") or [])),
              "counts": cnt}
        if "colfull" in st:
            ri["colfull"] = st["colfull"]
        roles.append(ri)
        for r in ([st.get("best")] if st.get("best") else []) + list(st.get("archive") or []):
            if isinstance(r, dict) and "K" in r:
                allrecs.setdefault(key_rows(r), r)
    # load queue records
    n_queue_lines = 0
    for qp in sorted(QUEUE.glob("*.jsonl")):
        try:
            with open(qp) as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    n_queue_lines += 1
                    try:
                        r = json.loads(line)
                    except Exception:
                        continue
                    if "K" in r:
                        allrecs.setdefault(key_rows(r), r)
        except Exception:
            pass
    # add seeds explicitly
    for K in (P.BASE_K, P.PEER_K):
        rec = P.record_from_K_full(K)
        if rec is not None:
            allrecs.setdefault(key_rows(rec), rec)

    recs = list(allrecs.values())
    recs.sort(key=lambda r: (float(r.get("R_phi", 1e9)), int(r.get("D", 10**9)), key_rows(r)))
    top_src = recs[:25]
    top_exact = []
    for r in top_src:
        rec = P.record_from_K_full(np.array(r["K"], dtype=np.int64), check_hitting=True)
        if rec is None:
            continue
        top_exact.append({"K": rec["K"], "rank": 7, "pivots": rec["pivots"],
                          "hit_bad": 0, "nonzero_total": 823542,
                          "D": rec["D"], "Z": rec["Z"], "E_a": rec["E_a"],
                          "target": rec["target"], "C_full": rec["C_full"],
                          "R_phi": rec["R_phi"], "R2": rec["R2"],
                          "R_J": rec["R_J"], "R_full": rec["R_full"]})
    top_exact.sort(key=lambda r: (r["R_phi"], r["D"], key_rows(r)))
    if not top_exact:
        raise SystemExit("no valid exact candidates")
    best = top_exact[0]
    improved_base = best["R_phi"] < P.BASE_RPHI - TOL
    improved_peer = best["R_phi"] < P.PEER_RPHI - 1e-9
    summary.update({
        "search": {
            "roles": roles,
            "workers": len([r for r in roles if "role" in r]),
            "all_workers_complete": all(bool(r.get("complete")) for r in roles if "role" in r),
            "aggregate_counts": total_counts,
            "merged_distinct_records": len(allrecs),
            "queue_lines_read": n_queue_lines,
        },
        "best": best,
        "best_equals_baseline": bool(abs(best["R_phi"] - P.BASE_RPHI) < 1e-9 and best["pivots"] == [0, 1, 2, 3, 4, 8, 12]),
        "improved_over_baseline": bool(improved_base),
        "improved_over_peer_ordered": bool(improved_peer),
        "delta_R_phi_vs_baseline": best["R_phi"] - P.BASE_RPHI,
        "delta_R_phi_vs_peer_ordered": best["R_phi"] - P.PEER_RPHI,
        "delta_R2_vs_baseline": best["R2"] - P.BASE_R2,
        "top_exact": top_exact[:15],
        "notes": [
            "Exact values are float64 natural-log prefix-trie evaluations (n21_lib.stats_from_D, phi_fast exact on [1/3,1]); independently cross-checked against tensor_lib numpy/scalar tries and free-variable D enumeration in 04_candidate_validation.json.",
            "PEER_RPHI is the Phase73 Pod S w1 ordered peer record (K_base columns reordered by PEER_ORDER=[0,2,3,1,5,4,...]); this worker independently re-verified its hitting/rank7/D7317/stats.",
            "Finite stochastic search is NOT a proof of global optimality; corridor unchanged; no all-n claim; no R_phi<=0 candidate."],
    })
    P.save_json(OUT / "final_summary.json", summary)
    P.save_json(OUT / "final_best_candidate.json", {
        "member": "c7-pod-e/p73-w2", "phase": 73, "best": best,
        "best_equals_baseline": summary["best_equals_baseline"],
        "improved_over_baseline": bool(improved_base),
        "improved_over_peer_ordered": bool(improved_peer),
        "baseline": {"R_phi": P.BASE_RPHI, "R2": P.BASE_R2, "D": 7317,
                     "pivots": [0, 1, 2, 3, 4, 8, 12], "K": P.BASE_K.tolist()},
        "peer_ordered_seed": {"R_phi": P.PEER_RPHI, "K": P.PEER_K.tolist(),
                              "order_perm": P.PEER_ORDER},
        "delta_R_phi_vs_baseline": best["R_phi"] - P.BASE_RPHI,
        "delta_R_phi_vs_peer_ordered": best["R_phi"] - P.PEER_RPHI,
    })
    P.save_json(OUT / "archive_top.json", top_exact[:30])
    P.save_json(OUT / "final_search_table.json", {
        "roles": roles, "aggregate_counts": total_counts,
        "all_workers_complete": summary["search"]["all_workers_complete"]})
    lines = []
    for r in roles:
        if "role" not in r:
            continue
        lines.append(f"{r['role']}\tseed={r['seed']}\tsec_budget={r['seconds_budget']}\t"
                     f"elapsed={r['elapsed_sec']}\tcomplete={r['complete']}\t"
                     f"best_Rphi={r['best_R_phi']!r}\tbest_D={r['best_D']}\t"
                     f"archive={r['archive_len']}\tcounts={json.dumps(r['counts'], sort_keys=True)}")
    lines.append("")
    lines.append("AGGREGATE_COUNTS " + json.dumps(total_counts, sort_keys=True))
    lines.append(f"BEST R_phi={best['R_phi']!r} R2={best['R2']!r} RJ={best['R_J']!r} "
                 f"Rfull={best['R_full']!r} D={best['D']} pivots={best['pivots']} rank=7 hit_bad=0/823542")
    lines.append(f"delta_vs_baseline={best['R_phi']-P.BASE_RPHI:.12e} "
                 f"delta_vs_peer_ordered={best['R_phi']-P.PEER_RPHI:.12e}")
    (OUT / "final_counts.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[-4:]))
    print("DONE finalize")


if __name__ == "__main__":
    main()
