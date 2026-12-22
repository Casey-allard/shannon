#!/usr/bin/env python3
"""07_collect_best.py -- merge all candidate records from this member's
queues/history/states/struct/peer_poll, exact re-evaluate the promising ones,
and report the best exact R_phi record + per-worker counts.

Reads (read-only) under this member's outputs/.  Writes:
  outputs/best_overall.json
  outputs/top_candidates.json
  outputs/worker_summary.json
  outputs/final_summary_auto.json
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p76_lib as M  # noqa: E402
import n21_lib as L  # noqa: E402
import p73_lib as P  # noqa: E402

BRIEF_RPHI = 0.9594114929005713


def collect_records_from_json(obj, out, source, depth=0):
    """Collect dict records containing K and optional R_phi."""
    if depth > 8:
        return
    if isinstance(obj, dict):
        if "K" in obj and isinstance(obj["K"], list):
            K = obj["K"]
            if isinstance(K, list) and len(K) == 7:
                r = obj.get("R_phi", obj.get("Rphi", None))
                out.append({"K": [[int(x) for x in row] for row in K],
                            "reported_R_phi": float(r) if isinstance(r, (int, float)) else None,
                            "source": source,
                            "src": obj.get("src", obj.get("tag", source)),
                            "D": obj.get("D"),
                            "R2": obj.get("R2")})
        for k, v in obj.items():
            if isinstance(v, (dict, list)):
                collect_records_from_json(v, out, source, depth + 1)
    elif isinstance(obj, list):
        for v in obj:
            if isinstance(v, (dict, list)):
                collect_records_from_json(v, out, source, depth + 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--filter", type=float, default=0.9615,
                    help="exact-evaluate candidates with reported R_phi below this")
    ap.add_argument("--out", default=str(OUT / "best_overall.json"))
    args = ap.parse_args()
    t0 = time.time()
    cands = []
    files = []
    for pat in ["queue/*.jsonl", "history/*.jsonl", "states/*.json",
                "struct/*.json", "peer_poll/candidates.jsonl",
                "peer_poll/top_candidates.json", "peer_poll/best_peer_candidate.json"]:
        files.extend(sorted(glob.glob(str(OUT / pat))))
    for fp in files:
        if not os.path.isfile(fp):
            continue
        try:
            txt = Path(fp).read_text(errors="ignore")
        except Exception:
            continue
        objs = []
        if fp.endswith(".jsonl"):
            for ln in txt.splitlines():
                try:
                    objs.append(json.loads(ln))
                except Exception:
                    pass
        else:
            try:
                objs.append(json.loads(txt))
            except Exception:
                continue
        for o in objs:
            collect_records_from_json(o, cands, os.path.relpath(fp, OUT))

    # dedupe by canonical RREF; keep min reported R_phi
    uniq = {}
    for c in cands:
        K = np.array(c["K"], dtype=np.int64) % 7
        rr = L.rref_mod7(K)
        if rr is None:
            continue
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        rep = c["reported_R_phi"]
        if key not in uniq or (rep is not None and (uniq[key]["reported_R_phi"] is None
                                                    or rep < uniq[key]["reported_R_phi"])):
            c = dict(c)
            c["R_canon"] = R
            c["pivots_canon"] = [int(x) for x in piv]
            uniq[key] = c
    n_unique = len(uniq)

    # exact re-evaluate promising candidates
    exact = []
    n_eval = 0
    n_eval_fail = 0
    for key, c in uniq.items():
        rep = c["reported_R_phi"]
        if rep is not None and rep >= args.filter:
            continue
        if rep is None and len(uniq) > 2000:
            continue
        rec = M.eval_K(np.array(c["K"], dtype=np.int64), check_hitting=True)
        n_eval += 1
        if rec is None:
            n_eval_fail += 1
            continue
        rec = dict(rec)
        rec["source"] = c["source"]
        rec["src"] = c.get("src")
        rec["reported_R_phi"] = rep
        exact.append(rec)
    exact.sort(key=lambda r: r["R_phi"])

    best = exact[0] if exact else None
    worker_summary = []
    counts_total = {"proposals": 0, "feasible_evals": 0, "rejected": 0,
                    "order_evals": 0, "chains": 0, "crossover": 0,
                    "repairs": 0, "repair_ok": 0, "repair_failed": 0,
                    "order_restarts": 0, "improvements": 0,
                    "beam_expansions": 0, "beam_levels": 0}
    for fp in sorted(glob.glob(str(OUT / "states" / "*.json"))):
        try:
            with open(fp) as f:
                d = json.load(f)
        except Exception:
            continue
        run = {"file": os.path.basename(fp), "role": d.get("role"),
               "elapsed_sec": d.get("elapsed_sec", d.get("elapsed")),
               "complete": d.get("complete", d.get("done")),
               "counts": d.get("counts", {}),
               "best_R_phi": (d.get("best") or {}).get("R_phi"),
               "best_D": (d.get("best") or {}).get("D")}
        worker_summary.append(run)
        for k, v in (d.get("counts") or {}).items():
            if isinstance(v, (int, float)):
                counts_total[k] = counts_total.get(k, 0) + v
    # special non-state workers: exhaustive sweeps / colfull / peer order
    special = []
    def _add_special(name, obj, keys):
        nonlocal counts_total
        if not isinstance(obj, dict):
            return
        c = obj.get("counts") or {}
        for k, v in c.items():
            if isinstance(v, (int, float)):
                counts_total[k] = counts_total.get(k, 0) + v
        ent = {"name": name, "elapsed_sec": obj.get("elapsed_sec"),
               "counts": c}
        for k in keys:
            if k in obj:
                ent[k] = obj[k]
        special.append(ent)
    ss = OUT / "single_sweep_results.json"
    if ss.exists():
        try:
            _add_special("single_sweep", json.loads(ss.read_text()),
                         ["modes", "base_R_phi", "complete", "n_improved"])
        except Exception:
            pass
    po = OUT / "peer_order_results.json"
    if po.exists():
        try:
            d = json.loads(po.read_text())
            po_counts = {"order_evals": int(d.get("n_candidates_processed", 0))}
            special.append({"name": "peer_order",
                            "elapsed_sec": d.get("elapsed_sec"),
                            "n_candidates_processed": d.get("n_candidates_processed"),
                            "n_improved": d.get("n_improved"),
                            "counts": po_counts})
        except Exception:
            pass
    for pat in ["02b_presweep*.json", "wide_audit_*.json", "order_neighborhood_audit*.json"]:
        for fp in sorted(glob.glob(str(OUT / pat))):
            try:
                obj = json.loads(Path(fp).read_text())
                ent = {"name": os.path.basename(fp), "raw": obj}
                special.append(ent)
            except Exception:
                pass
    for fp in sorted(glob.glob(str(OUT / "colfull_*.json"))):
        if fp.endswith("colfull_smoke.json"):
            continue
        try:
            _add_special(os.path.basename(fp), json.loads(Path(fp).read_text()),
                         ["tag", "selected_cols", "coverage", "n_improved", "base_R_phi"])
        except Exception:
            pass
    # beam states from 02_order_mix use counts inside state too; already included
    generated = time.strftime("%Y-%m-%d %H:%M:%S")
    out = {
        "generated": generated,
        "member": "c7-pod-e/p77-w1",
        "brief_baseline_R_phi": BRIEF_RPHI,
        "n_records_collected": len(cands),
        "n_unique_rref": n_unique,
        "n_exact_reevaluated": n_eval,
        "n_exact_fail": n_eval_fail,
        "n_exact_below_filter": len(exact),
        "best": L.compact(best) if best else None,
        "improves_vs_brief": bool(best and best["R_phi"] < BRIEF_RPHI - 1e-12),
        "delta_vs_brief": (best["R_phi"] - BRIEF_RPHI) if best else None,
        "top": [L.compact(r) for r in exact[:60]],
        "counts_total": counts_total,
        "worker_summary": worker_summary,
        "special_workers": special,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(args.out, "w") as f:
        json.dump(out, f)
    with open(OUT / "top_candidates.json", "w") as f:
        json.dump({"generated": generated, "best": L.compact(best) if best else None,
                   "baseline_R_phi": BRIEF_RPHI,
                   "top": [L.compact(r) for r in exact[:100]]}, f)
    with open(OUT / "worker_summary.json", "w") as f:
        json.dump({"generated": generated, "counts_total": counts_total,
                   "workers": worker_summary}, f)
    print(f"COLLECT generated={generated} collected={len(cands)} unique={n_unique} "
          f"exact_reeval={n_eval} fail={n_eval_fail} below_filter={len(exact)}")
    if best:
        print(f"BEST R_phi={best['R_phi']!r} R2={best['R2']!r} D={best['D']} "
              f"pivots={best['pivots']} src={best.get('source')} src2={best.get('src')}")
        print("delta_vs_brief", best["R_phi"] - BRIEF_RPHI)
    print("counts_total", counts_total)
    return 0


if __name__ == "__main__":
    sys.exit(main())
