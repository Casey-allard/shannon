#!/usr/bin/env python3
"""c7-e-w5 Phase 71: scan peer (w1/w2/w3) outputs for candidate matrices.

Read-only scan of members/c7-e-w1, c7-e-w2, c7-e-w3, c7-pod-e outputs.
Collects every dict having numeric R_phi and a 6x18 int matrix under
K / K_rows / K_input, deduplicates by RREF, and reports provenance paths.
Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

BASELINE_RPHI = 0.8201487036600299
PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]


def is_mat(x, rows=6, cols=18):
    return (isinstance(x, list) and len(x) == rows and
            all(isinstance(r, list) and len(r) == cols and
                all(isinstance(v, int) and not isinstance(v, bool) for v in r) for r in x))


def walk(x, path, found):
    if isinstance(x, dict):
        kk = next((k for k in ("K", "K_rows", "K_input") if k in x), None)
        if kk is not None and "R_phi" in x and is_mat(x[kk]):
            found.append((path + "." + kk, x))
        for k, v in x.items():
            walk(v, f"{path}.{k}" if path else str(k), found)
    elif isinstance(x, list):
        for i, v in enumerate(x):
            walk(v, f"{path}.{i}" if path else str(i), found)


def main():
    scan = {}
    files_scanned = []
    for who in PEERS:
        d = MEMBERS / who
        od = d / "outputs"
        if not od.exists():
            continue
        for p in sorted(od.glob("*.json")):
            if p.name.startswith("."):
                continue
            try:
                obj = json.loads(p.read_text())
            except Exception as e:
                files_scanned.append({"file": str(p.relative_to(MEMBERS)), "error": str(e)})
                continue
            files_scanned.append({"file": str(p.relative_to(MEMBERS)),
                                  "size": p.stat().st_size,
                                  "mtime": time.strftime("%Y-%m-%dT%H:%M:%S",
                                                         time.localtime(p.stat().st_mtime))})
            found = []
            walk(obj, "", found)
            for loc, rec in found:
                kk = next(k for k in ("K", "K_rows", "K_input") if k in rec)
                try:
                    K = [[int(v) % 7 for v in r] for r in rec[kk]]
                except Exception:
                    continue
                R, piv = al.rref_mod7(K)
                key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
                en = scan.setdefault(key, {
                    "matrix_sha16_rref": key, "K_rref": R, "rank": len(R), "pivots": piv,
                    "min_reported_R_phi": None, "reported_D_values": [],
                    "provenance": [],
                })
                rp = rec.get("R_phi")
                if isinstance(rp, (int, float)):
                    if en["min_reported_R_phi"] is None or rp < en["min_reported_R_phi"]:
                        en["min_reported_R_phi"] = float(rp)
                dd = rec.get("D", rec.get("D_size"))
                if isinstance(dd, int) and dd not in en["reported_D_values"]:
                    en["reported_D_values"].append(dd)
                en["provenance"].append({
                    "who": who, "file": str(p.relative_to(MEMBERS)), "locator": loc,
                    "reported_R_phi": rp, "reported_R2": rec.get("R2"),
                    "reported_R_J": rec.get("R_J", rec.get("RJ")),
                    "reported_R_full": rec.get("R_full", rec.get("Rfull")),
                    "reported_D": dd, "reported_rank": rec.get("rank"),
                    "reported_pivots": rec.get("pivots"),
                    "reported_hit_bad": rec.get("hit_bad", rec.get("hitting_bad")),
                    "reported_n": rec.get("n"),
                })
    # also scan top-level submission.json / README-independent final files
    for who in ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]:
        d = MEMBERS / who
        for name in ("submission.json", "final_summary.json", "result.json"):
            p = d / name
            if p.exists():
                try:
                    obj = json.loads(p.read_text())
                except Exception:
                    continue
                files_scanned.append({"file": str(p.relative_to(MEMBERS)),
                                      "size": p.stat().st_size})
                found = []
                walk(obj, "", found)
                for loc, rec in found:
                    kk = next(k for k in ("K", "K_rows", "K_input") if k in rec)
                    K = [[int(v) % 7 for v in r] for r in rec[kk]]
                    R, piv = al.rref_mod7(K)
                    key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
                    en = scan.setdefault(key, {
                        "matrix_sha16_rref": key, "K_rref": R, "rank": len(R), "pivots": piv,
                        "min_reported_R_phi": None, "reported_D_values": [], "provenance": [],
                    })
                    rp = rec.get("R_phi")
                    if isinstance(rp, (int, float)) and (en["min_reported_R_phi"] is None or rp < en["min_reported_R_phi"]):
                        en["min_reported_R_phi"] = float(rp)
                    dd = rec.get("D", rec.get("D_size"))
                    if isinstance(dd, int) and dd not in en["reported_D_values"]:
                        en["reported_D_values"].append(dd)
                    en["provenance"].append({"who": who, "file": str(p.relative_to(MEMBERS)),
                                             "locator": loc, "reported_R_phi": rp,
                                             "reported_D": dd, "reported_rank": rec.get("rank")})
    # order by min reported R_phi
    items = sorted(scan.values(),
                   key=lambda e: (e["min_reported_R_phi"] is None, e["min_reported_R_phi"]))
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline_R_phi": BASELINE_RPHI,
        "files_scanned": files_scanned,
        "n_distinct_rref_matrices": len(items),
        "matrices_sorted": items,
    }
    (OUT / "ptc_phase84_peer_candidates.json").write_text(json.dumps(out, indent=1))
    print("files scanned:", len(files_scanned), "distinct RREF matrices:", len(items))
    for e in items[:15]:
        prov = e["provenance"]
        print("  %s rank=%d piv=%s repD=%s minRepRphi=%s nprov=%d ex: %s::%s" % (
            e["matrix_sha16_rref"], e["rank"], e["pivots"], e["reported_D_values"],
            e["min_reported_R_phi"], len(prov),
            prov[0]["file"] if prov else "?", prov[0]["locator"] if prov else "?"))
        for pv in prov[:2]:
            print("       ", pv["who"], pv["file"], pv["locator"], "Rphi=", pv["reported_R_phi"], "D=", pv["reported_D"])


if __name__ == "__main__":
    main()
