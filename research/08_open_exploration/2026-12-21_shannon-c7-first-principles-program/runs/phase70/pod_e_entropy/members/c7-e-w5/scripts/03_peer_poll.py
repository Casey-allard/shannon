#!/usr/bin/env python3
"""c7-e-w5 brief peer poll: snapshot w1/w2/w3/pod_e outputs at audit time."""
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
SNAP_TAG = time.strftime("%H%M%S")


def sha(p):
    try:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    except OSError:
        return None


def main():
    rep = {"generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "tag": SNAP_TAG, "peers": {}}
    for who in ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]:
        d = MEMBERS / who
        files = []
        if d.exists():
            for p in sorted(d.rglob("*")):
                if p.is_file() and "__pycache__" not in p.parts:
                    files.append({"rel": str(p.relative_to(d)), "size": p.stat().st_size,
                                  "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(p.stat().st_mtime)),
                                  "sha256": sha(p)})
        rec = {"files": files, "n_files": len(files)}
        # salient extracted claims (tolerant to partial/in-progress outputs)
        sub = d / "submission.json"
        if sub.exists():
            try:
                s = json.loads(sub.read_text())
                rec["submission_status"] = s.get("status")
                rec["submission_keys"] = list(s)[:20]
            except Exception as e:  # partial write
                rec["submission_error"] = str(e)
        if who == "c7-e-w1":
            p = d / "outputs/01_phase70_w1_products.json"
            if p.exists():
                try:
                    w = json.loads(p.read_text())
                    rec["claims"] = {
                        "status": w.get("status"),
                        "n21_new": {k: w["products"]["n21_new"].get(k) for k in ["rank", "pivots", "D"]} |
                                   {"R_phi": w["products"]["n21_new"]["stats"]["R_phi"]},
                        "n24_new": {k: w["products"]["n24_new"].get(k) for k in ["rank", "pivots", "D"]} |
                                   {"R_phi": w["products"]["n24_new"]["stats"]["R_phi"]},
                        "improvements": {k: v["improvement_vs_old_record"] for k, v in w["improvements"].items()},
                    }
                except Exception as e:
                    rec["claims_error"] = str(e)
        elif who == "c7-e-w2":
            p = d / "outputs/01_verification.json"
            if p.exists():
                try:
                    w = json.loads(p.read_text())
                    rec["claims_partial"] = {
                        "keys": list(w.keys()),
                        "all_factors_ok": w.get("all_factors_ok"),
                        "all_products_ok": w.get("all_products_ok"),
                        "all_ok": w.get("all_ok"),
                        "product_keys": list(w.get("products", {}).keys()),
                    }
                except Exception as e:
                    rec["claims_error"] = str(e)
            lg = d / "outputs/01_verification.log"
            if lg.exists():
                lines = [ln.strip() for ln in lg.read_text(errors="replace").splitlines()
                         if ln.startswith("n21:") or ln.startswith("n24:")]
                rec["log_product_lines_tail"] = lines[-10:]
        elif who == "c7-e-w3":
            p = d / "outputs/00_summary.json"
            if p.exists():
                try:
                    w = json.loads(p.read_text())
                    h = w.get("headline", {})
                    rec["claims"] = {
                        "all_checks_ok": w.get("all_checks_ok"),
                        "n18": {k: h.get("n18_D2069_verified", {}).get(k) for k in
                                ["rank", "pivots", "hitting_bad", "D", "R_phi_decimal80"]},
                        "n21_R_phi_decimal80": h.get("predicted_n21_new", {}).get("R_phi_decimal80"),
                        "n24_R_phi_decimal80": h.get("predicted_n24_new", {}).get("R_phi_decimal80"),
                        "is_new_n21_record": h.get("predicted_n21_new", {}).get("is_new_n21_record"),
                        "is_new_n24_record": h.get("predicted_n24_new", {}).get("is_new_n24_record"),
                    }
                except Exception as e:
                    rec["claims_error"] = str(e)
        rep["peers"][who] = rec
    # root outputs
    root_files = []
    for p in sorted(POD.iterdir()):
        if p.is_file():
            root_files.append({"rel": p.name, "size": p.stat().st_size,
                               "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(p.stat().st_mtime))})
    rep["pod_root_files"] = root_files
    outp = OUT / f"ptc_phase70_peer_poll_{SNAP_TAG}.json"
    outp.write_text(json.dumps(rep, indent=1))
    (OUT / "ptc_phase70_peer_poll.json").write_text(json.dumps(rep, indent=1))
    for who, r in rep["peers"].items():
        print(who, "files:", r["n_files"], "claims:", json.dumps(r.get("claims", r.get("claims_partial", {})))[:400])
        if "log_product_lines_tail" in r:
            print("   log tail:", r["log_product_lines_tail"][-2:])
    print("root files:", [f["rel"] for f in root_files])
    print("wrote", outp)


if __name__ == "__main__":
    main()
