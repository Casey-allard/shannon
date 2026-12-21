"""Consolidate Round-2 saved logs into output.json / output.txt (no new search)."""
import json
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
getcontext().prec = 60


def readjson(p):
    return json.loads((HERE / p).read_text(encoding="utf-8"))


def parse_run(tag, seed):
    p = HERE / "logs" / f"lns2_{tag}_seed{seed}.jsonl"
    lines = [json.loads(x) for x in p.read_text().splitlines() if x.strip()]
    start = lines[0]
    statuses = [x for x in lines if x["event"] == "status"]
    improves = [x for x in lines if x["event"] == "improve"]
    last = statuses[-1] if statuses else {}
    return {
        "log": str(p.relative_to(HERE)),
        "rng_seed": seed,
        "tag": tag,
        "M0": start.get("M0"),
        "status_count": len(statuses),
        "last_status": last,
        "improvements": improves,
        "best_M_seen": max([x.get("best_M", -1) for x in statuses] + [start.get("M0", -1)]),
        "note": ("process stopped by Round-2 wrap-up (no 'done' line); last status logged "
                 "at the time shown. No improvement event occurred."),
    }


def main():
    # local verify output is pure JSON text
    vstart = json.loads((HERE / "logs" / "verify_start_M1120.txt").read_text())
    shared = readjson("logs/shared_verify_start_M1120.json")
    A = parse_run("A", 11)
    B = parse_run("B", 12)

    trial = [json.loads(x) for x in (HERE / "logs" / "lns2_trial_seed1.jsonl").read_text().splitlines() if x.strip()]
    trial_done = next(x for x in trial if x["event"] == "done")
    profs = {}
    for s in (2, 3):
        lines = [json.loads(x) for x in (HERE / "logs" / f"lns2_prof_seed{s}.jsonl").read_text().splitlines() if x.strip()]
        d = next((x for x in lines if x["event"] == "done"), None)
        if d:
            profs[str(s)] = {"iters": d["iters"], "seconds": d["seconds"], "rate": d["rate"],
                             "best_M": d["best_M"], "gains": d["gains"]}
    base = Decimal("3.2588407547461085")
    M = 1120
    rate = Decimal(M) ** (Decimal(1) / Decimal(6))
    threshold = int(base ** 6) + 1
    total_iters = int(A["last_status"].get("iters", 0)) + int(B["last_status"].get("iters", 0))
    out = {
        "agent": "lq-p1-w08",
        "pod": "pod1_d6_push",
        "round": 2,
        "task": "R2-1 / task-29",
        "start_witness": "runs/round2/pod1_d6_push/START_d6_M1120.json",
        "start_sha256": vstart["input_sha256"],
        "best_verified_M": M,
        "new_witness_above_1120": None,
        "claim": ("Starting from the exact d=6 M=1120 witness (sha256 ed86c4fe...), two parallel "
                  "fast LNS runs (RNG seeds 11 and 12) totalling about 216,704 iterations over ~13 min "
                  "found no zero-conflict set of size >1120 (best_M stayed 1120, gains=0 in both runs). "
                  "The fixed-cardinality swap parallel-tempering engine pt_swap_d6.py was implemented "
                  "and syntax-checked but not executed before the Round-2 wrap-up. Best verified d=6 M "
                  "remains 1120 (the START witness, re-verified locally and by the shared Pod-6 verifier), "
                  "an intermediate integer record only that does NOT beat the certified baseline "
                  "3.2588407547461085 (needs M>=1198)."),
        "status": "numerical",
        "certified_baseline": "3.2588407547461085",
        "minimal_M_to_beat_certified_baseline_d6": threshold,
        "M1120_rate": str(rate),
        "start_beats_certified_baseline": False,
        "classification": "M=1120 is an intermediate integer record only; NOT beating the certified baseline (needs M>=1198).",
        "verification_start_M1120": {
            "local_two_method": vstart,
            "shared_pod6_summary": shared.get("summary"),
            "shared_pod6_witness_status": [
                {"id": w.get("id"), "status": w.get("status"), "ok": w.get("ok"), "accepted": w.get("accepted"),
                 "sha256": w.get("details", {}).get("sha256"), "d": w.get("details", {}).get("d"),
                 "claimed_M": w.get("details", {}).get("claimed_M")}
                for w in shared.get("results", [])
            ],
        },
        "lns_runs": {"A_seed11": A, "B_seed12": B,
                     "combined_iterations_logged": total_iters},
        "lns_trial_and_profiling": {"trial_seed1": {k: trial_done[k] for k in
                                                    ("iters", "seconds", "rate", "M0", "final_M", "best_M",
                                                     "accepted", "gains", "rejects", "delta_hist")},
                                    "profiling": profs},
        "pt_engine": {"script": "pt_swap_d6.py", "syntax_checked": True, "executed": False,
                      "reason": "Round-2 wrap-up arrived before execution; system load average ~412, 14.8 GB swap in use."},
        "files": sorted(str(p.relative_to(HERE)) for p in HERE.rglob("*")
                        if p.is_file() and "tmp" not in p.parts),
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2))
    la = A["last_status"]
    lb = B["last_status"]
    lines = [
        "lq-p1-w08 Round-2 (pod1_d6_push) d=6 summary",
        "=" * 52,
        f"best verified M: {M} (START_d6_M1120.json, sha256 {vstart['input_sha256']})",
        "new witness above 1120: none (gains=0 in both LNS runs)",
        f"START local exact check: method1 conflicts={vstart['method1_direct_cyclic_conflicting_pairs']}, "
        f"method2 conflicts={vstart['method2_bigint_conflicting_pairs']}, distinct={vstart['distinct']}",
        f"START shared Pod-6 verifier: {shared.get('summary')}",
        f"M=1120 rate {rate} < baseline {base}; minimal M to beat baseline: {threshold}",
        f"LNS A seed11: last iters={la.get('iters')} t={la.get('t')}s rate={la.get('rate')} it/s "
        f"M={la.get('M')} best_M={la.get('best_M')} gains={la.get('gains')} accepted={la.get('accepted')} rejects={la.get('rejects')}",
        f"LNS B seed12: last iters={lb.get('iters')} t={lb.get('t')}s rate={lb.get('rate')} it/s "
        f"M={lb.get('M')} best_M={lb.get('best_M')} gains={lb.get('gains')} accepted={lb.get('accepted')} rejects={lb.get('rejects')}",
        f"combined LNS iterations: {total_iters}",
        "pt_swap_d6.py: implemented + syntax-checked, NOT executed (wrap-up)",
    ]
    (HERE / "output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
