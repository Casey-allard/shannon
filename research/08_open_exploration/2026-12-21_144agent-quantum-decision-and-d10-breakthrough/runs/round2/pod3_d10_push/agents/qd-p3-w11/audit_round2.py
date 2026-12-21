#!/usr/bin/env python3
"""Round-2 Pod-3 witness audit ledger.

Scans runs/round2/pod3_d10_push/agents/* (all sibling agents, incl. lead) for
kind-tagged discrete_z7 / continuous_torus JSON witnesses.  For each NEW
canonical point set it:
  * records raw sha256, claimed_M, d, all paths/agents;
  * runs our own exact coset-bitset checker (d=10; exact integer popcounts);
  * runs the pinned campaign verifier v1.1.0 via subprocess and stores its JSON
    report under sibling_reports/audit_<canon>.json;
  * flags any accepted witness with d=10 M>134753 or any baseline-beating
    accepted witness.
Ledger is rewritten atomically after every witness.
"""
import argparse, hashlib, json, os, subprocess, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
AG = Path(__file__).resolve().parent
CAMPROOT = AG.parents[4]  # .../2026-12-21_144agent-quantum-decision-and-d10-breakthrough
R2 = CAMPROOT / "runs/round2/pod3_d10_push"
LEAD = R2 / "agents/qd-pod3"
VERIFIER = CAMPROOT / "checks/verify_lower_and_quantum.py"
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
LEDGER = AG / "audit_ledger.json"
REPORTS = AG / "sibling_reports"
REPORTS.mkdir(exist_ok=True)
URGENT = AG / "URGENT_NEW_RECORD.json"


def canon_hash(pts):
    return hashlib.sha256(repr(sorted(map(tuple, map(list, pts)))).encode()).hexdigest()


def scan():
    out = []
    if not (R2 / "agents").is_dir():
        return out
    for d in sorted((R2 / "agents").iterdir()):
        if not d.is_dir():
            continue
        for root, dirs, files in os.walk(d):
            dirs[:] = [x for x in dirs if x not in ("_cache", "cache", "__pycache__")]
            for fn in files:
                if not fn.endswith(".json"):
                    continue
                p = Path(root) / fn
                try:
                    sz = p.stat().st_size
                    if sz > 120_000_000:
                        continue
                    with open(p, "rb") as fh:
                        raw = fh.read()
                    obj = json.loads(raw)
                except Exception:
                    continue
                if isinstance(obj, dict) and obj.get("kind") in ("discrete_z7", "continuous_torus"):
                    pts = obj.get("points")
                    can = None
                    if obj.get("kind") == "discrete_z7" and isinstance(pts, list) and pts and isinstance(pts[0], list):
                        try:
                            can = canon_hash(pts)
                        except Exception:
                            can = None
                    if can is None:
                        can = "raw:" + hashlib.sha256(raw).hexdigest()
                    out.append({"agent": d.name, "path": str(p.relative_to(R2)),
                                "kind": obj.get("kind"), "d": obj.get("d"),
                                "claimed_M": obj.get("claimed_M"),
                                "len_points": len(pts) if isinstance(pts, list) else None,
                                "raw_sha256": hashlib.sha256(raw).hexdigest(),
                                "canon": can, "size": sz, "obj": obj})
    return out


def load_ledger():
    if LEDGER.exists():
        with open(LEDGER) as fh:
            return json.load(fh)
    return {"tool": "audit_round2.py", "entries": {}, "scan_log": []}


def save_ledger(led):
    tmp = LEDGER.with_suffix(".json.tmp")
    with open(tmp, "w") as fh:
        json.dump(led, fh, indent=1)
    os.replace(tmp, LEDGER)


def atomic_json(path, obj):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=1)
    os.replace(tmp, path)


def run_pass(led, log):
    items = scan()
    by_can = {}
    for it in items:
        by_can.setdefault(it["canon"], []).append(it)
    new_count = 0
    for can, group in sorted(by_can.items()):
        if can in led["entries"]:
            # update path list if new copies appeared
            e = led["entries"][can]
            paths = sorted(set(x["path"] for x in group))
            if paths != e.get("paths", []):
                e["paths"] = paths
                e["agents"] = sorted(set(x["agent"] for x in group))
            continue
        new_count += 1
        # representative: prefer path from an agent != qd-p3-w11, else first
        group_sorted = sorted(group, key=lambda x: (x["agent"] == "qd-p3-w11", x["path"]))
        rep = group_sorted[0]
        tag = can[:16]
        entry = {
            "canon": can, "kind": rep["kind"], "d": rep["d"],
            "claimed_M": rep["claimed_M"], "len_points": rep["len_points"],
            "raw_sha256_representative": rep["raw_sha256"],
            "paths": sorted(set(x["path"] for x in group)),
            "agents": sorted(set(x["agent"] for x in group)),
            "files_count": len(group),
            "representative_path": rep["path"],
            "first_seen": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "pinned": None, "own_checker": None,
            "urgent_flag": False,
        }
        log(f"NEW witness canon={tag} d={rep['d']} M={rep['claimed_M']} agent={rep['agent']} path={rep['path']}")
        rep_abs = R2 / rep["path"]
        # own exact checker for d=10 discrete_z7
        if rep["kind"] == "discrete_z7" and rep["d"] == 10:
            try:
                import coset_bitset_checker as cbc
                t0 = time.time()
                res, _ = cbc.check_independent(rep["obj"]["points"])
                entry["own_checker"] = {
                    "tool": "coset_bitset_checker.py", "independent": bool(res["independent"]),
                    "bad_fibers": int(res["bad_fibers"]), "M": int(res["M"]),
                    "distinct_points": int(res["distinct_points"]),
                    "has_duplicates": bool(res["has_duplicates"]),
                    "nonempty_cosets": int(res["nonempty_cosets"]),
                    "bad_word": int(res["max_fiber_size"]),
                    "seconds": round(time.time() - t0, 2)}
                log(f"  own checker independent={res['independent']} bad_fibers={res['bad_fibers']} ({entry['own_checker']['seconds']}s)")
            except Exception as exc:
                entry["own_checker"] = {"error": repr(exc)}
        else:
            entry["own_checker"] = {"skipped": f"not d=10 discrete_z7 (kind={rep['kind']}, d={rep['d']})"}
        # pinned verifier (fresh)
        rep_out = REPORTS / f"audit_{tag}.json"
        rep_stdout = REPORTS / f"audit_{tag}_stdout.txt"
        rep_stderr = REPORTS / f"audit_{tag}_stderr.txt"
        cmd = [PYTHON, "-B", "-W", "error", str(VERIFIER), "--witness", str(rep_abs), "--json-out", str(rep_out)]
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        t0 = time.time()
        try:
            with open(rep_stdout, "w") as fo, open(rep_stderr, "w") as fe:
                proc = subprocess.run(cmd, cwd=str(CAMPROOT), env=env, stdout=fo, stderr=fe)
            ptime = round(time.time() - t0, 2)
            if rep_out.exists():
                with open(rep_out) as fh:
                    pr = json.load(fh)
                res0 = pr["results"][0] if pr.get("results") else {}
                det = res0.get("details", {}) or {}
                entry["pinned"] = {
                    "ok": bool(pr.get("ok")), "accepted": bool(res0.get("accepted")),
                    "status": res0.get("status"), "returncode": proc.returncode,
                    "report": str(rep_out.relative_to(AG)),
                    "sha256_in_report": det.get("sha256"),
                    "M_in_report": det.get("claimed_M"),
                    "d_in_report": det.get("d"),
                    "beats_certified_baseline": det.get("beats_certified_baseline"),
                    "bound_certificate": det.get("bound_certificate"),
                    "methods": det.get("methods"),
                    "seconds": ptime,
                    "failing_checks": [c["name"] for c in res0.get("checks", []) if not c.get("ok")],
                }
                log(f"  pinned accepted={entry['pinned']['accepted']} status={entry['pinned']['status']} ({ptime}s)")
            else:
                entry["pinned"] = {"error": "no report produced", "returncode": proc.returncode, "seconds": ptime,
                                   "stderr_tail": rep_stderr.read_text()[-1000:] if rep_stderr.exists() else ""}
                log(f"  pinned ERROR rc={proc.returncode} ({ptime}s)")
        except Exception as exc:
            entry["pinned"] = {"error": repr(exc)}
            log(f"  pinned EXCEPTION {exc!r}")
        # urgent: accepted d10 M > 134753, or accepted beats baseline
        acc = bool(entry["pinned"].get("accepted")) if isinstance(entry["pinned"], dict) else False
        Mval = entry["len_points"] or entry["claimed_M"] or 0
        urgent = False
        if acc and entry["d"] == 10 and Mval > 134753:
            urgent = True
        if acc and entry["pinned"].get("beats_certified_baseline"):
            urgent = True
        entry["urgent_flag"] = urgent
        led["entries"][can] = entry
        if urgent:
            u = {"time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "canon": can, "d": entry["d"], "M": Mval,
                 "agent": rep["agent"], "wait_path": rep["path"],
                 "absolute_path": str(rep_abs),
                 "raw_sha256": rep["raw_sha256"],
                 "pinned_report": str(rep_out),
                 "pinned_accepted": acc, "pinned_status": entry["pinned"].get("status"),
                 "own_checker": entry["own_checker"]}
            atomic_json(URGENT, u)
            log(f"!!! URGENT NEW RECORD M={Mval} d={entry['d']} path={rep_abs} pinned={acc}")
        save_ledger(led)
    led["scan_log"].append({"time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "files": len(items),
                            "unique_canon": len(by_can), "new_verified": new_count,
                            "entries_total": len(led["entries"])})
    led["scan_log"] = led["scan_log"][-200:]
    save_ledger(led)
    return new_count, len(by_can), items


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--loop", action="store_true")
    ap.add_argument("--poll", type=int, default=20)
    ap.add_argument("--stop-file", default=str(AG / "AUDIT_STOP"))
    ap.add_argument("--max-passes", type=int, default=0)
    args = ap.parse_args()
    logpath = AG / "audit_round2_log.txt"

    def log(msg):
        line = f"[{time.strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        with open(logpath, "a") as fh:
            fh.write(line + "\n")

    passes = 0
    while True:
        led = load_ledger()
        try:
            new_count, ncan, items = run_pass(led, log)
            log(f"pass: files={len(items)} unique_canon={ncan} new_verified={new_count} entries={len(led['entries'])}")
        except Exception as exc:
            log(f"pass error: {exc!r}")
        passes += 1
        if not args.loop or (args.max_passes and passes >= args.max_passes):
            break
        if Path(args.stop_file).exists():
            log("stop file found; audit loop exiting")
            break
        time.sleep(args.poll)


if __name__ == "__main__":
    main()
