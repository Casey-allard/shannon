#!/usr/bin/env python3
"""c7-e-w5 Phase 75 peer poll: snapshot w1/w2/w3/pod_e outputs at audit time.

Writes only under members/c7-e-w5/outputs/.  Tolerant to peer schema drift;
it records file hashes/sizes/mtimes and extracts peer-stated claims (R_phi,
D, K, Decimal strings) without trusting or importing peer code.
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
POD = ROOT.parents[1]
MEMBERS = POD / "members"


def sha(p):
    try:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    except OSError:
        return None


def summarize_json(d):
    out = {}
    if not isinstance(d, dict):
        return out
    for k in ("status", "verdict", "overall_pass", "all_pass", "all_ok", "all_checks_ok",
              "complete", "n_checks", "n_pass", "n_checks_pass", "seconds",
              "elapsed_seconds", "best_Rphi", "baseline_Rphi", "headline", "name",
              "member", "role"):
        if k in d:
            v = d[k]
            if isinstance(v, (str, int, float, bool)) or v is None:
                out[k] = v
            elif isinstance(v, dict) and k == "headline":
                out[k] = json.dumps(v)[:1800]
    cands = []

    def walk(x, path=""):
        if isinstance(x, dict):
            if "R_phi" in x and any(k in x for k in ("K", "K_rows", "K_input")):
                cands.append({
                    "path": path,
                    "R_phi": x.get("R_phi"), "R2": x.get("R2"),
                    "R_J": x.get("R_J", x.get("RJ")),
                    "R_full": x.get("R_full", x.get("Rfull")),
                    "D": x.get("D", x.get("D_size")), "rank": x.get("rank"),
                    "pivots": x.get("pivots"), "n": x.get("n"),
                    "K_key": next(k for k in ("K", "K_rows", "K_input") if k in x),
                    "K_rows": len(x.get(next(k for k in ("K", "K_rows", "K_input") if k in x))),
                })
            for k, v in x.items():
                walk(v, f"{path}.{k}" if path else str(k))
        elif isinstance(x, list):
            for i, v in enumerate(x):
                walk(v, f"{path}.{i}" if path else str(i))

    walk(d)
    if cands:
        seen = set()
        cc = []
        for c in cands:
            key = (str(c["R_phi"]), str(c["D"]), c["K_rows"], c["pivots"] and str(c["pivots"]))
            if key not in seen:
                seen.add(key)
                cc.append(c)
        out["embedded_candidates"] = cc[:24]
    return out


def main():
    tag = time.strftime("%H%M%S")
    rep = {"generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
           "tag": tag, "peers": {}}
    for who in ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-e-w5", "c7-pod-e"]:
        d = MEMBERS / who
        files = []
        if d.exists():
            for p in sorted(d.rglob("*")):
                if p.is_file() and "__pycache__" not in p.parts and p.name != ".DS_Store":
                    files.append({"rel": str(p.relative_to(d)), "size": p.stat().st_size,
                                  "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                                             time.gmtime(p.stat().st_mtime)),
                                  "sha256": sha(p)})
        rec = {"files": files, "n_files": len(files)}
        summaries = {}
        od = d / "outputs"
        if od.exists():
            for p in sorted(od.glob("*.json")):
                if who == "c7-e-w5" and p.name.startswith("ptc_phase75_peer_poll"):
                    continue
                try:
                    s = json.loads(p.read_text())
                except Exception as e:
                    summaries[p.name] = {"parse_error": str(e)}
                    continue
                sm = summarize_json(s)
                if sm:
                    summaries[p.name] = sm
        rec["json_summaries"] = summaries
        sub = d / "submission.json"
        if sub.exists():
            try:
                s = json.loads(sub.read_text())
                rec["submission_status"] = s.get("status") or s.get("verdict")
                rec["submission_summary"] = summarize_json(s)
            except Exception as e:
                rec["submission_error"] = str(e)
        rep["peers"][who] = rec
    root_files = []
    for p in sorted(POD.iterdir()):
        if p.is_file():
            root_files.append({"rel": p.name, "size": p.stat().st_size,
                               "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                                          time.gmtime(p.stat().st_mtime))})
    rep["pod_root_files"] = root_files
    outp = OUT / f"ptc_phase75_peer_poll_{tag}.json"
    outp.write_text(json.dumps(rep, indent=1))
    (OUT / "ptc_phase75_peer_poll.json").write_text(json.dumps(rep, indent=1))
    for who, r in rep["peers"].items():
        print(who, "files:", r["n_files"], "submission:",
              r.get("submission_status", r.get("submission_error", "")))
        for fn, sm in r.get("json_summaries", {}).items():
            if "parse_error" in sm:
                print("  ", fn, "parse_error", sm["parse_error"][:80])
                continue
            keys = {k: sm[k] for k in sm if k in (
                "status", "verdict", "overall_pass", "all_pass", "all_ok", "all_checks_ok",
                "complete", "n_checks", "n_pass", "n_checks_pass", "best_Rphi",
                "baseline_Rphi")}
            if "embedded_candidates" in sm:
                keys["cands"] = [(c["path"], c["R_phi"], c["R2"], c["D"], c["n"])
                                 for c in sm["embedded_candidates"][:4]]
            print("  ", fn, json.dumps(keys)[:400])
        if "submission_summary" in r:
            sm = r["submission_summary"]
            keys = {k: sm[k] for k in sm if k in (
                "status", "verdict", "overall_pass", "all_pass", "all_ok",
                "all_checks_ok", "n_checks", "n_pass")}
            if "embedded_candidates" in sm:
                keys["cands"] = [(c["path"], c["R_phi"], c["R2"], c["D"], c["n"])
                                 for c in sm["embedded_candidates"][:4]]
            print("   submission:", json.dumps(keys)[:400])
    print("root files:", [f["rel"] for f in root_files])
    print("wrote", outp)


if __name__ == "__main__":
    main()
