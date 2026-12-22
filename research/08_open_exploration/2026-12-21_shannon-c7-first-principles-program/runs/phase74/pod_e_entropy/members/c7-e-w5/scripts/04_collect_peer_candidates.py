#!/usr/bin/env python3
"""c7-e-w5 Phase 74: scan peer (w1/w2/w3/pod_e) outputs for n21 candidates.

Read-only scan.  Collects every embedded matrix with 21 or 24 columns and
<=10 rows (and any dict carrying such a matrix under a K-like key), together
with nearest reported scalar claims and provenance paths.  Deduplicates by
RREF; flags matrices equal to the pinned n21 D7317 baseline.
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

PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]
NCAND = (21,)
METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "RJ", "Rfull", "D", "D_size", "rank",
               "pivots", "hit_bad", "hitting_bad", "bad", "n", "Z", "Ea", "E_a", "Ea_float",
               "target", "C_full", "HminusL", "best_Rphi", "final_Rphi", "improved",
               "improved_vs_baseline", "below_baseline", "R_phi_le_0", "R_phi_le_zero", "Rphi", "r_phi", "baseline_R_phi", "peer_ordered_R_phi", "best_R_phi", "R_phi_float", "float_R_phi", "best_R_phi_float", "R_phi_decimal80", "R_phi_decimal70", "published_R_phi", "published_D"]


def is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def matrix_shape(x):
    if isinstance(x, list) and x and all(isinstance(r, list) and len(r) == len(x[0]) and r and
                                         all(is_int(v) for v in r) for r in x):
        return (len(x), len(x[0]))
    return None


def snap_metrics(d):
    out = {}
    if isinstance(d, dict):
        for k in METRIC_KEYS:
            if k in d and not isinstance(d[k], (list, dict)):
                out[k] = d[k]
        # tolerate peer schemas that nest floats/Decimal strings in sub-dicts
        for sub in ("float", "stats", "stats_float", "metrics"):
            sx = d.get(sub)
            if isinstance(sx, dict):
                for k in ("R_phi", "R2", "R_J", "R_full", "RJ", "Rfull", "Z", "Ea", "E_a",
                          "target", "C_full", "HminusL", "D", "D_size"):
                    if k in sx and not isinstance(sx[k], (list, dict)) and k not in out:
                        out[k] = sx[k]
        for sub, tag in (("decimal80", "R_phi_decimal80"), ("decimal70", "R_phi_decimal80"),
                         ("decimal70", "R_phi_decimal70"), ("decimal80", "R2_decimal80")):
            sx = d.get(sub)
            if isinstance(sx, dict) and isinstance(sx.get("R_phi"), str) and tag not in out:
                out[tag] = sx["R_phi"]
    return out


def parse_rphi(rep):
    rp = rep.get("R_phi", rep.get("best_Rphi", rep.get("final_Rphi",
              rep.get("published_R_phi", rep.get("best_R_phi", rep.get("R_phi_float", rep.get("float_R_phi")))))))
    if isinstance(rp, str):
        try:
            rp = float(rp)
        except ValueError:
            rp = None
    if rp is None:
        for k in ("R_phi_decimal80", "R_phi_decimal70", "R_phi_best"):
            v = rep.get(k)
            if isinstance(v, str):
                try:
                    rp = float(v)
                    break
                except ValueError:
                    pass
            elif isinstance(v, (int, float)):
                rp = float(v)
                break
    return rp


def walk(x, path, anc, found):
    if isinstance(x, dict):
        # metrics in this dict plus nearest ancestors (shallow first, own overrides)
        merged = {}
        for a in reversed(anc):
            merged.update(snap_metrics(a))
        merged.update(snap_metrics(x))
        mymat = None
        for k in ("K", "K_rows", "K_input", "rows", "RREF", "rref", "K_rref", "K_RREF", "K_permuted_RREF", "K_permuted_raw", "K_best", "best_K", "matrix", "rows_rref"):
            if k in x:
                sh = matrix_shape(x[k])
                if sh and sh[1] in NCAND and 1 <= sh[0] <= 10:
                    mymat = (k, x[k])
                    break
        if mymat is not None:
            found.append({"locator": path + "." + mymat[0] if path else mymat[0],
                          "matrix": mymat[1], "reported": merged})
        for k, v in x.items():
            walk(v, f"{path}.{k}" if path else str(k), anc + [x], found)
    elif isinstance(x, list):
        sh = matrix_shape(x)
        if sh and sh[1] in NCAND and 1 <= sh[0] <= 10:
            merged = {}
            for a in reversed(anc):
                merged.update(snap_metrics(a))
            found.append({"locator": path, "matrix": x, "reported": merged})
            return
        for i, v in enumerate(x):
            walk(v, f"{path}.{i}" if path else str(i), anc, found)


def main():
    scan = {}
    files_scanned = []
    base = {}
    for nm, K in [("n21", al.K21_ORDERED)]:
        R, piv = al.rref_mod7(K)
        base[nm] = {"rref": R, "rank": len(R), "pivots": piv,
                    "digest": hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]}
    targets = []
    for who in PEERS:
        d = MEMBERS / who
        if not d.exists():
            continue
        candidates = []
        for p in sorted(d.rglob("*.json")):
            if "__pycache__" in p.parts or p.name.startswith("."):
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
            walk(obj, "", [], found)
            for ent in found:
                candidates.append((p, ent))
        for p, ent in candidates:
            K = [[int(v) % 7 for v in r] for r in ent["matrix"]]
            R, piv = al.rref_mod7(K)
            key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
            en = scan.setdefault(key, {
                "matrix_sha16_rref": key, "K_rref": R, "rank": len(R), "pivots": piv,
                "n": len(R[0]) if R else (len(K[0]) if K else 0),
                "rows_input": len(K),
                "baseline_equivalent": None,
                "min_reported_R_phi": None,
                "reported_D_values": [],
                "provenance": [],
            })
            pvkey = (who, str(p.relative_to(MEMBERS)), ent["locator"])
            if any((q["who"], q["file"], q["locator"]) == pvkey for q in en["provenance"]):
                continue
            if en["baseline_equivalent"] is None:
                eq = []
                for nm, b in base.items():
                    if b["digest"] == key:
                        eq.append(nm)
                en["baseline_equivalent"] = eq
            rp = parse_rphi(ent["reported"])
            if isinstance(rp, (int, float)):
                if en["min_reported_R_phi"] is None or rp < en["min_reported_R_phi"]:
                    en["min_reported_R_phi"] = float(rp)
            dd = ent["reported"].get("D", ent["reported"].get("D_size", ent["reported"].get("published_D")))
            if isinstance(dd, int) and dd not in en["reported_D_values"]:
                en["reported_D_values"].append(dd)
            en["provenance"].append({
                "who": who, "file": str(p.relative_to(MEMBERS)), "locator": ent["locator"],
                "reported": ent["reported"], "input_rows": len(K),
            })
    items = sorted(scan.values(),
                   key=lambda e: (e["baseline_equivalent"] == [] if e["baseline_equivalent"] else True,
                                  e["min_reported_R_phi"] if e["min_reported_R_phi"] is not None else 1e9))
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline_R_phi": {"n21": al.PHASE74_BASELINE_INFO["n21_ordered_D7317"]["R_phi"]},
        "baseline_rref_digests": base,
        "files_scanned": files_scanned,
        "n_distinct_rref_matrices": len(items),
        "matrices_sorted": items,
    }
    (OUT / "ptc_phase74_peer_candidates.json").write_text(json.dumps(out, indent=1))
    print("files scanned:", len(files_scanned), "distinct RREF matrices:", len(items))
    for e in items:
        prov = e["provenance"]
        print("  %s n=%d rank=%d piv=%s rows=%d base=%s repD=%s minRepRphi=%s nprov=%d ex=%s::%s" % (
            e["matrix_sha16_rref"], e["n"], e["rank"], e["pivots"], e["rows_input"],
            e["baseline_equivalent"], e["reported_D_values"], e["min_reported_R_phi"],
            len(prov), prov[0]["file"], prov[0]["locator"]))
        for pv in prov[:3]:
            print("       ", pv["who"], pv["file"], pv["locator"],
                  "reported:", json.dumps(pv["reported"])[:300])
    # also list all peer output files so the poll log is self-contained
    print("files:")
    for f in files_scanned[:80]:
        print("   ", f)


if __name__ == "__main__":
    main()
