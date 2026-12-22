#!/usr/bin/env python3
"""30_finalize_p77.py -- aggregate Phase77 Pod E w1 search results into
outputs/final/ (concise counts, best rows, exact metrics, validation refs).

Reads (all under this member's outputs/ unless overridden):
  best_overall.json            collector output (exact best record + counts)
  worker_summary.json          per-state counters
  01_baseline_verification.json
  validation_final.json        (exact validator output for the best)
  crosscheck_final.json        (zero-shared-code crosscheck output)
  00_selftest.json
  02b_presweep*.json, wide_audit_*.json, single_sweep_results.json,
  peer_order_results.json, colfull_*.json
  queue/*.jsonl
Writes outputs/final/{summary.json,summary_full.json,best_candidate.json,
best_rows.txt,counts.txt,search_table.json,archive_top.json,...} and copies
baseline/validation/crosscheck/selftest/wide-audit artifacts.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import shutil
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
FINAL = OUT / "final"
sys.path.insert(0, str(HERE))
import p76_lib as M  # noqa: E402
import n21_lib as L  # noqa: E402


def load_json_candidates(obj):
    """Extract a record dict with K from best_overall / top_candidates / plain."""
    if not isinstance(obj, dict):
        return None
    if "best" in obj and isinstance(obj["best"], dict) and "K" in obj["best"]:
        return obj["best"]
    if "K" in obj:
        return obj
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--best", default=str(OUT / "best_overall.json"))
    ap.add_argument("--validation", default=str(OUT / "validation_final.json"))
    ap.add_argument("--crosscheck", default=str(OUT / "crosscheck_final.json"))
    ap.add_argument("--allow-no-improvement", action="store_true")
    args = ap.parse_args()
    FINAL.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    errors = []

    # ---- baseline verification ----
    bv_path = OUT / "01_baseline_verification.json"
    bv = json.loads(bv_path.read_text()) if bv_path.exists() else {}
    bstats = bv.get("stats", {})
    bdec = bv.get("decimal80", {})
    # fast-path baseline metrics (M.eval_K -> buildD_fast -> stats_from_D)
    brec = M.eval_K(M.ORDERED_BASELINE)

    # ---- collector best ----
    bo = None
    if Path(args.best).exists():
        bo = json.loads(Path(args.best).read_text())
    rec_src = load_json_candidates(bo) if bo is not None else None
    if rec_src is None:
        rec_src = {
            "K": [[int(x) for x in r] for r in M.ORDERED_BASELINE.tolist()],
            "note": "no collector best yet; using preferred baseline",
        }
    K = np.array(rec_src["K"], dtype=np.int64) % 7
    rec = M.eval_K(K, check_hitting=True)
    if rec is None:
        raise SystemExit("best candidate is not a valid hitting rank-7 code")
    rec = dict(rec)
    rec["rank"] = 7
    rec["hit_bad"] = 0
    for k in ("source", "src", "reported_R_phi"):
        if k in rec_src:
            rec[k] = rec_src[k]
    Krows = [[int(x) for x in row] for row in rec["K"]]
    (FINAL / "best_candidate.json").write_text(json.dumps(rec, indent=1))
    rowtxt = "\n".join(str(r) for r in Krows) + "\n"
    (FINAL / "best_rows.txt").write_text(rowtxt)

    # ---- validation / crosscheck ----
    val = json.loads(Path(args.validation).read_text()) if Path(args.validation).exists() else {}
    cr = json.loads(Path(args.crosscheck).read_text()) if Path(args.crosscheck).exists() else {}
    for name, src in [("validation.json", args.validation),
                      ("crosscheck.json", args.crosscheck),
                      ("baseline_verification.json", str(bv_path)),
                      ("selftest.json", str(OUT / "00_selftest.json"))]:
        if Path(src).exists():
            shutil.copyfile(src, FINAL / name)
    for fp in sorted(glob.glob(str(OUT / "wide_audit_*.json"))):
        shutil.copyfile(fp, FINAL / os.path.basename(fp))
    for fp in sorted(glob.glob(str(OUT / "02b_presweep*.json"))):
        shutil.copyfile(fp, FINAL / os.path.basename(fp))
    for name in ("single_sweep_results.json", "single_sweep_wave2_results.json",
                 "single_sweep_wave3_results.json", "peer_order_results.json",
                 "recovered_order_records.json"):
        if (OUT / name).exists():
            shutil.copyfile(OUT / name, FINAL / name)
    for fp in sorted(glob.glob(str(OUT / "colfull_*.json"))):
        shutil.copyfile(fp, FINAL / os.path.basename(fp))
    if (OUT / "top_candidates.json").exists():
        shutil.copyfile(OUT / "top_candidates.json", FINAL / "archive_top.json")
    if (OUT / "worker_summary.json").exists():
        shutil.copyfile(OUT / "worker_summary.json", FINAL / "worker_summary.json")

    # ---- exact improvement assessment ----
    best_dec_s = None
    base_dec_s = bdec.get("R_phi")
    if cr.get("stats_decimal80"):
        best_dec_s = cr["stats_decimal80"].get("R_phi")
    base_Decimal = Decimal(base_dec_s) if base_dec_s else None
    best_Decimal = Decimal(best_dec_s) if best_dec_s else None
    exact_improved = None
    if base_Decimal is not None and best_Decimal is not None:
        exact_improved = bool(best_Decimal < base_Decimal)
    float_improved = bool(bstats and rec["R_phi"] < bstats["R_phi"] - 1e-12)
    if exact_improved is None:
        exact_improved = float_improved
    improved = bool(exact_improved)
    exact_impr_s = None
    if base_Decimal is not None and best_Decimal is not None:
        exact_impr_s = str(base_Decimal - best_Decimal)
    if not improved and not args.allow_no_improvement:
        pass  # report honestly; no failure

    # provenance: find the queue record matching final best K
    best_src = rec.get("src") or rec.get("source")
    if not best_src:
        for fp in glob.glob(str(OUT / "queue" / "*.jsonl")):
            try:
                with open(fp) as _f:
                    for ln in _f:
                        try:
                            r = json.loads(ln)
                        except Exception:
                            continue
                        if isinstance(r, dict) and r.get("K") == rec["K"] and abs(r.get("R_phi", -1) - rec["R_phi"]) < 1e-15:
                            best_src = f"{os.path.basename(fp)}:{r.get('src')}"
                            break
            except Exception:
                pass
            if best_src:
                break

    # ---- counts ----
    counts_total = dict(bo.get("counts_total", {})) if bo else {}
    workers = []
    if (OUT / "worker_summary.json").exists():
        ws = json.loads((OUT / "worker_summary.json").read_text())
        workers = ws.get("workers", [])
    queue_lines = {}
    for fp in sorted(glob.glob(str(OUT / "queue" / "*.jsonl"))):
        try:
            with open(fp) as f:
                n = sum(1 for _ in f)
        except Exception:
            n = 0
        if n:
            queue_lines[os.path.basename(fp)[:-6]] = n
    special = bo.get("special_workers", []) if bo else []
    wide_audits = []
    for fp in sorted(glob.glob(str(OUT / "wide_audit_*.json"))):
        try:
            a = json.loads(Path(fp).read_text())
            wide_audits.append({
                "file": os.path.basename(fp), "improved": a.get("improved"),
                "passes": [{"pass": p.get("pass"), "n_eval": p.get("n_eval"),
                            "improved": p.get("improved"), "completed": p.get("completed")}
                           for p in a.get("passes", [])],
                "elapsed_audit_s": a.get("elapsed_audit_s"),
                "end_best_R_phi": a.get("end_best_R_phi"),
                "counts": a.get("counts"),
            })
        except Exception as e:
            errors.append(f"wide_audit parse {fp}: {e!r}")
    presweeps = []
    for fp in sorted(glob.glob(str(OUT / "02b_presweep*.json"))):
        try:
            a = json.loads(Path(fp).read_text())
            presweeps.append({k: a.get(k) for k in
                              ("generated", "tag", "mode", "counts", "elapsed_sec",
                               "complete", "full")})
        except Exception as e:
            errors.append(f"presweep parse {fp}: {e!r}")

    # worker summary compact
    wcompact = []
    for w in workers:
        c = w.get("counts") or {}
        wcompact.append({
            "file": w.get("file"), "role": w.get("role"),
            "elapsed_sec": w.get("elapsed_sec"), "complete": w.get("complete"),
            "best_R_phi": w.get("best_R_phi"), "best_D": w.get("best_D"),
            "order_evals": c.get("order_evals"), "proposals": c.get("proposals"),
            "feasible_evals": c.get("feasible_evals"),
            "chains": c.get("chains"), "improved": c.get("improved"),
            "repairs": c.get("repairs"), "repair_ok": c.get("repair_ok"),
            "crossover": c.get("crossover"), "kicks": c.get("kicks"),
            "restarts": c.get("restarts"),
        })
    wcompact.sort(key=lambda r: str(r["file"]))

    # best record per |D| from collector top list
    top_by_D = {}
    for r in (bo or {}).get("top", []):
        if not isinstance(r, dict) or "R_phi" not in r or "K" not in r:
            continue
        D = r.get("D")
        if D is None:
            continue
        if D not in top_by_D or r["R_phi"] < top_by_D[D]["R_phi"]:
            top_by_D[D] = {k: r.get(k) for k in
                           ("R_phi", "R2", "R_J", "R_full", "D", "pivots", "src")}
    top_by_D_list = sorted(top_by_D.values(), key=lambda r: r["R_phi"])

    delta = None
    if bstats:
        delta = {k: rec[k] - bstats[k] for k in
                 ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")
                 if k in bstats and k in rec}
    summary = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p77-w1",
        "phase": 77, "goal_round": 76, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "timeline_task": "solve-phase77 (team board full; no separate task id)",
        "write_scope": "runs/phase77/pod_e_entropy/members/c7-e-w1/",
        "baseline": {
            "label": "Phase77 preferred w1-stateK n21 D7633",
            "pivots": bv.get("pivots"),
            "R_phi_stats_fastpath": brec["R_phi"],
            "R_phi_L_buildD_path": bstats.get("R_phi"),
            "R2": brec["R2"], "R_J": brec["R_J"],
            "R_full": brec["R_full"],
            "verification_stats_R_J": bstats.get("R_J"),
            "verification_stats_R_full": bstats.get("R_full"),
            "D": bv.get("D"), "rank": bv.get("rank"),
            "hit_bad": bv.get("hit_bad_staged"),
            "decimal70_R_phi": bdec.get("R_phi"),
            "verification_all_pass": bv.get("all_pass"),
            "verification_n_pass": bv.get("n_pass"),
            "verification_n_checks": bv.get("n_checks"),
        },
        "best": {
            "K": Krows, "pivots": rec["pivots"], "rank": 7,
            "src": rec.get("src"), "source": rec.get("source"),
            "hit_bad": 0, "D": rec["D"],
            "R_phi": rec["R_phi"], "R2": rec["R2"], "R_J": rec["R_J"],
            "R_full": rec["R_full"], "E_a": rec["E_a"],
            "target": rec["target"], "C_full": rec["C_full"], "Z": rec["Z"],
            "decimal70_R_phi": best_dec_s,
            "strictly_improved_vs_baseline": bool(improved),
            "delta_vs_baseline": delta,
            "exact_decimal_improvement": exact_impr_s,
            "src_match": best_src,
        },
        "validation": {
            "all_pass": val.get("all_pass"), "n_pass": val.get("n_pass"),
            "n_checks": val.get("n_checks"),
            "strictly_below_baseline": val.get("strictly_below_baseline"),
            "crosscheck_all_pass": cr.get("all_pass"),
            "crosscheck_n_pass": cr.get("n_pass"),
            "crosscheck_n_checks": cr.get("n_checks"),
        },
        "top_by_D": top_by_D_list,
        "search": {
            "workers": len(wcompact),
            "worker_table": wcompact,
            "counts_total": counts_total,
            "queue_lines": queue_lines,
            "queue_lines_total": int(sum(queue_lines.values())),
            "special_workers": [{k: v for k, v in s.items() if k not in ("raw", "top", "improved", "best")}
                                for s in special if isinstance(s, dict)],
            "wide_audits": wide_audits,
            "presweeps": presweeps,
        },
        "collector": {
            "n_records_collected": bo.get("n_records_collected") if bo else None,
            "n_unique_rref": bo.get("n_unique_rref") if bo else None,
            "n_exact_reevaluated": bo.get("n_exact_reevaluated") if bo else None,
            "improves_vs_brief": bo.get("improves_vs_brief") if bo else None,
            "delta_vs_brief": bo.get("delta_vs_brief") if bo else None,
        },
        "errors": errors,
    }
    (FINAL / "summary.json").write_text(json.dumps(summary, indent=1))
    full = dict(summary)
    full["worker_full"] = workers
    (FINAL / "summary_full.json").write_text(json.dumps(full, indent=1))
    (FINAL / "search_table.json").write_text(json.dumps(
        {"workers": wcompact, "special": special, "wide_audits": wide_audits,
         "presweeps": presweeps, "counts_total": counts_total,
         "queue_lines": queue_lines}, indent=1))

    # counts.txt concise human-readable
    lines = []
    lines.append(f"generated: {summary['generated']}")
    lines.append(f"baseline: R_phi={bstats.get('R_phi')!r} R2={bstats.get('R2')!r} "
                 f"D={bv.get('D')} piv={bv.get('pivots')} bad={bv.get('hit_bad_staged')} "
                 f"verify={bv.get('n_pass')}/{bv.get('n_checks')}")
    lines.append(f"best:     R_phi={rec['R_phi']!r} R2={rec['R2']!r} R_J={rec['R_J']!r} "
                 f"R_full={rec['R_full']!r} D={rec['D']} piv={rec['pivots']} bad0/823542")
    lines.append(f"exact_improved_vs_baseline: {improved}  delta_R_phi_float={delta.get('R_phi') if delta else None!r} exact_decimal_improvement={exact_impr_s}")
    lines.append(f"validation: {val.get('n_pass')}/{val.get('n_checks')} all_pass={val.get('all_pass')}; "
                 f"crosscheck: {cr.get('n_pass')}/{cr.get('n_checks')} all_pass={cr.get('all_pass')}")
    lines.append("workers:")
    for w in wcompact:
        lines.append(f"  {w['file']}: role={w['role']} elapsed={w['elapsed_sec']} complete={w['complete']} "
                     f"order_evals={w['order_evals']} proposals={w['proposals']} "
                     f"feasible_evals={w['feasible_evals']} chains={w['chains']} "
                     f"best={w['best_R_phi']!r} D={w['best_D']}")
    lines.append(f"queue_lines: {queue_lines} total={summary['search']['queue_lines_total']}")
    lines.append(f"counts_total: {counts_total}")
    for a in wide_audits:
        lines.append(f"wide_audit {a['file']}: improved={a['improved']} passes={a['passes']} elapsed={a['elapsed_audit_s']}")
    for p in presweeps:
        lines.append(f"presweep {p.get('tag')}: counts={p.get('counts')} elapsed={p.get('elapsed_sec')} complete={p.get('complete')}")
    lines.append("best_rows:")
    lines.extend(str(r) for r in Krows)
    (FINAL / "counts.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[:15]))
    print(f"FINALIZE done elapsed={round(time.time()-t0,2)}s improved={improved}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
