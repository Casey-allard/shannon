#!/usr/bin/env python3
"""c7-e-w5 Phase 76 peer poll: snapshot w1/w2/w3/pod_e outputs at audit time."""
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


def summarize_json(d, who):
    """Best-effort extraction of candidate claims (tolerant to schema drift)."""
    out = {}
    if not isinstance(d, dict):
        return out
    for k in ("status", "verdict", "overall_pass", "all_ok", "all_pass", "complete",
              "seconds", "elapsed_seconds", "proposals", "valid_evals", "best_Rphi",
              "baseline", "baseline_Rphi", "best", "candidates", "record", "records"):
        if k in d:
            v = d[k]
            if isinstance(v, (str, int, float, bool)) or v is None:
                out[k] = v
            elif k in ("best", "record"):
                if isinstance(v, dict):
                    out[k] = {kk: v.get(kk) for kk in
                              ("R_phi", "R2", "R_J", "R_full", "D", "n", "rank", "pivots",
                               "hit_bad", "hitting_bad", "K", "K_rows", "source", "tag") if kk in v}
            elif k in ("baseline",):
                if isinstance(v, dict):
                    out[k] = {kk: v.get(kk) for kk in
                              ("R_phi", "R2", "D", "rank", "pivots", "hit_bad", "hitting_bad")
                              if kk in v}
    # collect any nested dict carrying R_phi and K-like matrix
    cands = []

    def walk(x, path=""):
        if isinstance(x, dict):
            if "R_phi" in x and any(k in x for k in ("K", "K_rows", "K_input")):
                cands.append({
                    "path": path,
                    "R_phi": x.get("R_phi"), "R2": x.get("R2"),
                    "R_J": x.get("R_J", x.get("RJ")), "R_full": x.get("R_full", x.get("Rfull")),
                    "D": x.get("D", x.get("D_size")), "rank": x.get("rank"),
                    "pivots": x.get("pivots"), "n": x.get("n"),
                    "hit_bad": x.get("hit_bad", x.get("hitting_bad", x.get("bad"))),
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
        # keep unique by (R_phi,D,K_rows) and minimal summary
        seen = set()
        cc = []
        for c in cands:
            key = (c["R_phi"], c["D"], c["K_rows"], c["path"])
            if key not in seen:
                seen.add(key)
                cc.append(c)
        out["embedded_candidates"] = cc[:12]
    return out


def main():
    tag = time.strftime("%H%M%S")
    rep = {"generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
           "tag": tag, "peers": {}}
    for who in ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]:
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
        # scan json outputs for claims
        summaries = {}
        if d.exists():
            for p in sorted((d / "outputs").glob("*.json")) if (d / "outputs").exists() else []:
                if p.name.startswith("."):
                    continue
                try:
                    s = json.loads(p.read_text())
                except Exception as e:
                    summaries[p.name] = {"parse_error": str(e)}
                    continue
                sm = summarize_json(s, who)
                if sm:
                    summaries[p.name] = sm
        rec["json_summaries"] = summaries
        sub = d / "submission.json"
        if sub.exists():
            try:
                s = json.loads(sub.read_text())
                rec["submission_status"] = s.get("status")
                rec["submission_summary"] = summarize_json(s, who)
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
    outp = OUT / f"ptc_phase76_peer_poll_{tag}.json"
    outp.write_text(json.dumps(rep, indent=1))
    (OUT / "ptc_phase76_peer_poll.json").write_text(json.dumps(rep, indent=1))
    for who, r in rep["peers"].items():
        print(who, "files:", r["n_files"], "submission:", r.get("submission_status"))
        for fn, sm in r.get("json_summaries", {}).items():
            if "parse_error" in sm:
                print("  ", fn, "parse_error", sm["parse_error"][:80]); continue
            keys = {k: sm[k] for k in sm if k in ("status", "verdict", "overall_pass", "all_ok",
                                                  "complete", "best_Rphi", "seconds")}
            if "best" in sm and isinstance(sm["best"], dict):
                b = sm["best"]
                keys["best"] = {k: b.get(k) for k in ("R_phi", "R2", "D", "rank", "source", "tag") if k in b}
            if "embedded_candidates" in sm:
                keys["cands"] = [(c["path"], c["R_phi"], c["D"])
                                 for c in sm["embedded_candidates"][:3]]
            print("  ", fn, json.dumps(keys)[:400])
    print("root files:", [f["rel"] for f in root_files])
    print("wrote", outp)


if __name__ == "__main__":
    main()
