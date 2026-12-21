#!/usr/bin/env python3
"""Merge sweep shard records into one JSONL and a per-rank summary JSON."""
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT_DIR = os.path.dirname(HERE)
OUT = os.path.join(AGENT_DIR, "outputs")
BEST_DIR = os.path.join(OUT, "best_frames")


def load_jsonl(path):
    recs = []
    if not os.path.exists(path):
        return recs
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                recs.append(json.loads(line))
            except Exception:
                pass
    return recs


def main():
    files = sorted(glob.glob(os.path.join(OUT, "sweep_records_*.jsonl")))
    seen = set()
    records = []
    for fp in files:
        tag = os.path.basename(fp).replace("sweep_records_", "").replace(".jsonl", "")
        for rec in load_jsonl(fp):
            rid = rec.get("run_id")
            if rid in seen:
                continue
            rec["record_file"] = os.path.basename(fp)
            rec["shard"] = tag
            seen.add(rid)
            records.append(rec)
    # append the warm-start probe as separate records (tagged warm_probe)
    wp = os.path.join(OUT, "warm_check_r5_12.json")
    if os.path.exists(wp):
        with open(wp) as fh:
            wj = json.load(fh)
        for rec in wj.get("runs", []):
            rid = "r%02d_warm_probe_s%d" % (rec["r"], rec["seed"])
            if rid in seen:
                continue
            rec2 = dict(rec)
            rec2["run_id"] = rid
            rec2["rank"] = rec["r"]
            rec2["optimizer"] = "adam"
            rec2["start"] = "warm_probe"
            rec2["shard"] = "warm_probe"
            rec2["record_file"] = "warm_check_r5_12.json"
            seen.add(rid)
            records.append(rec2)

    records.sort(key=lambda x: (x.get("rank", 0), x.get("best_Fo", float("inf"))))
    all_path = os.path.join(OUT, "sweep_records_all.jsonl")
    with open(all_path, "w") as fh:
        for rec in records:
            fh.write(json.dumps(rec) + "\n")

    ranks = sorted(set(int(x["rank"]) for x in records if "rank" in x))
    summary = {
        "description": "W01 merged rank sweep r=3..12, m=11, rank-one-per-site frame ansatz, complex.",
        "n_records": len(records),
        "record_files": [os.path.basename(f) for f in files],
        "ranks": ranks,
        "best_by_rank": {},
        "by_rank": {},
    }
    for r in ranks:
        rr = [x for x in records if int(x.get("rank", -1)) == r]
        ok = [x for x in rr if math.isfinite(x.get("best_Fo", float("inf")))]
        best = min(ok, key=lambda x: x["best_Fo"]) if ok else None
        by_opt = {}
        for x in ok:
            o = x.get("optimizer", "?")
            if o not in by_opt or x["best_Fo"] < by_opt[o]:
                by_opt[o] = float(x["best_Fo"])
        by_start = {}
        for x in ok:
            s = x.get("start", "?")
            if s not in by_start or x["best_Fo"] < by_start[s]:
                by_start[s] = float(x["best_Fo"])
        top = sorted(ok, key=lambda x: x["best_Fo"])[:8]
        top_clean = []
        for x in top:
            top_clean.append({
                "run_id": x.get("run_id"), "optimizer": x.get("optimizer"),
                "start": x.get("start"), "seed": x.get("seed"),
                "lr": x.get("lr"), "steps": x.get("steps"),
                "iterations": x.get("iterations"),
                "best_Fo": float(x["best_Fo"]),
                "initial_Fo": float(x.get("initial_Fo", float("nan"))),
                "runtime_sec": float(x.get("runtime_sec", float("nan"))),
                "saved_as_rank_best": bool(x.get("saved_as_rank_best", False)),
                "warm_mode": x.get("warm_mode"), "eps": x.get("eps"),
                "nonuniform": x.get("nonuniform"),
                "stationarity_grad_norm": x.get("stationarity_grad_norm"),
            })
        man = None
        mp = os.path.join(BEST_DIR, "r%02d_best.npz.manifest.json" % r)
        if os.path.exists(mp):
            with open(mp) as fh:
                man = json.load(fh)
        entry = {
            "rank": int(r),
            "n_runs": len(rr),
            "n_finite": len(ok),
            "n_errors": len(rr) - len(ok),
            "best_Fo": float(best["best_Fo"]) if best else None,
            "best_run_id": best.get("run_id") if best else None,
            "best_optimizer": best.get("optimizer") if best else None,
            "best_start": best.get("start") if best else None,
            "best_seed": best.get("seed") if best else None,
            "best_lam_sorted_abs": best.get("lam_sorted_abs") if best else None,
            "best_by_optimizer": by_opt,
            "best_by_start": by_start,
            "top_runs": top_clean,
            "best_frames_manifest": man,
        }
        summary["best_by_rank"][str(r)] = {
            "rank": int(r), "best_Fo": entry["best_Fo"],
            "best_run_id": entry["best_run_id"],
            "best_optimizer": entry["best_optimizer"],
            "best_start": entry["best_start"],
            "best_seed": entry["best_seed"],
            "best_lam_sorted_abs": entry["best_lam_sorted_abs"],
        }
        summary["by_rank"][str(r)] = entry

    summary["overall_best"] = {
        "rank": min(summary["best_by_rank"].values(),
                    key=lambda x: x["best_Fo"] if x["best_Fo"] is not None else float("inf"))["rank"],
        "best_Fo": min(v["best_Fo"] for v in summary["best_by_rank"].values()
                       if v["best_Fo"] is not None),
    }
    summary["candidate_flag_exists"] = os.path.exists(os.path.join(OUT, "CANDIDATE_FLAG.json"))
    W_out = os.path.join(OUT, "rank_sweep_summary.json")
    with open(W_out + ".tmp", "w") as fh:
        json.dump(summary, fh, indent=2)
    os.replace(W_out + ".tmp", W_out)
    print("merged %d records over ranks %s -> %s" % (len(records), ranks, W_out))
    print("best Fo by rank:")
    for r in ranks:
        v = summary["best_by_rank"][str(r)]
        print("  r=%2d  Fo=%.12g  (%s %s seed=%s)" %
              (r, v["best_Fo"], v["best_optimizer"], v["best_start"], v["best_seed"]))
    print("overall best:", summary["overall_best"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
