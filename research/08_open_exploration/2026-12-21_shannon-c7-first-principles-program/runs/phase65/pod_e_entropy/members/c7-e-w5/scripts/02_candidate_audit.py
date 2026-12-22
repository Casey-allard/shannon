#!/usr/bin/env python3
r"""c7-e-w5 Phase-65 candidate audit.

Recursively scans w1/w2 output JSON files for 5x15 generator matrices,
independently re-evaluates every distinct row space (rank, hitting, D,
Rphi/R2/RJ/Rfull/H-L), and checks any nearby claimed values.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
POD = MEMBER.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

BASE_RPHI = 0.7115789432432664
BASE_R2 = 0.4153175780676195
BASE_TOL = 1e-12


def as_matrix(v):
    """Return (5,15) int matrix if v looks like one, else None."""
    if not isinstance(v, (list, tuple)):
        return None
    # flattened 75 ints
    if len(v) == 75 and all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in v):
        arr = np.array(v)
        if np.all(arr == np.round(arr)):
            return arr.reshape(5, 15).astype(int).tolist()
        return None
    if len(v) != 5:
        return None
    rows = []
    for row in v:
        if not isinstance(row, (list, tuple)) or len(row) != 15:
            return None
        if not all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in row):
            return None
        if any(float(x) != round(float(x)) for x in row):
            return None
        rows.append([int(round(float(x))) for x in row])
    arr = np.array(rows)
    if np.any(arr < 0) or np.any(arr > 6):
        return None
    return rows


CLAIM_KEYS = {
    "R_phi": ["R_phi", "Rphi", "rphi", "RΦ", "R_Phi"],
    "R2": ["R2", "R_2", "r2"],
    "R_J": ["R_J", "RJ", "r_J"],
    "R_full": ["R_full", "Rfull", "r_full"],
    "HminusL": ["HminusL", "H_L", "HL", "HminusL"],
    "D": ["D", "D_size", "Dsize"],
    "rank": ["rank"],
    "bad": ["hitting_bad", "hitting_bad_16806", "bad", "bad_nonzero", "hit_bad"],
}


def nearby_claims(d):
    """Extract claim scalar values from a dict (direct keys only)."""
    claims = {}
    if not isinstance(d, dict):
        return claims
    for canon, keys in CLAIM_KEYS.items():
        for k in keys:
            if k in d and isinstance(d[k], (int, float)) and not isinstance(d[k], bool):
                claims[canon] = d[k]
                break
    # nested direct subdict names
    for sub in ["metrics", "stats", "record", "baseline", "summary"]:
        if sub in d and isinstance(d[sub], dict):
            for canon, keys in CLAIM_KEYS.items():
                if canon in claims:
                    continue
                for k in keys:
                    if k in d[sub] and isinstance(d[sub][k], (int, float)) and not isinstance(d[sub][k], bool):
                        claims[canon] = d[sub][k]
                        break
    for pk in ["perm", "order", "coordinate_order", "col_perm", "column_order"]:
        if pk in d and isinstance(d[pk], (list, tuple)) and len(d[pk]) == 15 and sorted(d[pk]) == list(range(15)):
            claims["perm"] = list(d[pk])
            break
    return claims


def scan(obj, path, out):
    if isinstance(obj, dict):
        for k, v in obj.items():
            p = f"{path}.{k}"
            M = as_matrix(v)
            if M is not None:
                out.append({"path": p, "K": M, "claims": nearby_claims(obj)})
            else:
                scan(v, p, out)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            p = f"{path}[{i}]"
            M = as_matrix(v)
            if M is not None:
                out.append({"path": p, "K": M, "claims": {}})
            else:
                scan(v, p, out)


def main():
    t0 = time.time()
    members = [("w1", POD / "c7-e-w1"), ("w2", POD / "c7-e-w2")]
    assert POD.name == "members", POD
    inventory = {}
    occurrences = []
    for name, mem in members:
        outs = mem / "outputs"
        files = sorted(outs.glob("*.json")) if outs.exists() else []
        inventory[name] = [p.name for p in files]
        for fp in files:
            try:
                with open(fp, encoding="utf-8") as f:
                    d = json.load(f)
            except Exception as e:  # noqa: BLE001
                inventory.setdefault(name + "_unreadable", []).append({fp.name: str(e)[:200]})
                continue
            tmp = []
            scan(d, fp.name, tmp)
            for rec in tmp:
                rec["file"] = fp.name
                rec["member"] = name
                occurrences.append(rec)
    print("inventory", inventory, "occurrences", len(occurrences), flush=True)

    # dedupe by canonical RREF key
    unique = {}
    for rec in occurrences:
        R, piv = A.canonical_rows(rec["K"])
        key = tuple(tuple(r) for r in R)
        if key not in unique:
            unique[key] = {"K_rref": R, "pivots": piv, "rank": len(R), "occurrences": []}
        unique[key]["occurrences"].append({
            "member": rec["member"], "file": rec["file"], "path": rec["path"],
            "claims": rec["claims"],
        })

    audits = []
    for key, info in unique.items():
        R = info["K_rref"]
        rec = A.audit_candidate(R, do_direct=False, label="candidate")
        rec["pivots"] = info["pivots"]
        rec["occurrences"] = info["occurrences"]
        # any claimed permutation -> evaluate ordered stats too
        perms = []
        for occ in info["occurrences"]:
            if "perm" in occ["claims"]:
                pm = occ["claims"]["perm"]
                if pm not in perms:
                    perms.append(pm)
        if perms:
            Dm = A.build_D_mitm(np.array(R))
            wt = np.sum(Dm != 0, axis=1)
            ordered = []
            for pm in perms:
                st = A.trie_stats(Dm[:, pm], wt, n=15)
                ordered.append({"perm": pm, "R_phi": st["R_phi"], "R2": st["R2"], "R_J": st["R_J"]})
            rec["ordered_perms"] = ordered
        audits.append(rec)
        print("AUDIT", len(audits) - 1, "rank", rec["rank"], "bad", rec["bad_nonzero"],
              "D", rec["D_mitm_size"], "Rphi", rec["stats"]["R_phi"], "R2", rec["stats"]["R2"],
              "file", info["occurrences"][0]["file"], flush=True)

    # compare claims against independent values
    claim_checks = []
    for rec in audits:
        ind = {
            "R_phi": rec["stats"]["R_phi"], "R2": rec["stats"]["R2"],
            "R_J": rec["stats"]["R_J"], "R_full": rec["stats"]["R_full"],
            "HminusL": rec["stats"]["HminusL"], "D": rec["D_mitm_size"],
            "rank": rec["rank"], "bad": rec["bad_nonzero"],
        }
        for occ in rec["occurrences"]:
            cl = occ["claims"]
            for ck in ["R_phi", "R2", "R_J", "R_full", "HminusL"]:
                if ck in cl and isinstance(cl[ck], (int, float)):
                    diff = float(cl[ck]) - float(ind[ck])
                    claim_checks.append({
                        "member": occ["member"], "file": occ["file"], "path": occ["path"],
                        "metric": ck, "claimed": cl[ck], "independent": ind[ck],
                        "diff": diff, "agree_1e-9": abs(diff) <= 1e-9,
                    })
            for ck in ["D", "rank", "bad"]:
                if ck in cl and isinstance(cl[ck], (int, float)):
                    ok = int(cl[ck]) == int(ind[ck])
                    claim_checks.append({
                        "member": occ["member"], "file": occ["file"], "path": occ["path"],
                        "metric": ck, "claimed": cl[ck], "independent": ind[ck],
                        "agree_exact": ok,
                    })
    bad_claims = [c for c in claim_checks if ("agree_1e-9" in c and not c["agree_1e-9"]) or
                  ("agree_exact" in c and not c["agree_exact"])]

    best = min((r for r in audits if r["rank"] == 5 and r["bad_nonzero"] == 0),
               key=lambda r: r["stats"]["R_phi"], default=None)
    report = {
        "harness": "c7-e-w5 Phase-65 candidate audit (w1/w2 outputs snapshot)",
        "member": "c7-e-w5",
        "phase": 65,
        "inventory": inventory,
        "n_occurrences": len(occurrences),
        "n_unique_rowspaces": len(audits),
        "audits": audits,
        "claim_checks": claim_checks,
        "bad_claims": bad_claims,
        "best_independent": None if best is None else {
            "K_rref": best["K_rref"], "rank": best["rank"], "hitting_bad": best["bad_nonzero"],
            "D": best["D_mitm_size"],
            "stats": {k: best["stats"][k] for k in
                      ["Z", "Ea", "target", "H", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]},
            "logical_improvement_vs_baseline": best["stats"]["R_phi"] - BASE_RPHI,
            "genuine_new_record": bool(best["stats"]["R_phi"] < BASE_RPHI - BASE_TOL),
            "occurrences": [{"member": o["member"], "file": o["file"], "path": o["path"]} for o in best["occurrences"]],
        },
        "wall_seconds": round(time.time() - t0, 2),
    }
    with open(OUT / "ptc_phase65_candidates_audit.json", "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print("DONE unique", len(audits), "bad_claims", len(bad_claims), "best_Rphi",
          None if best is None else best["stats"]["R_phi"], "wall", report["wall_seconds"], flush=True)
    if bad_claims:
        print("BAD CLAIMS:", json.dumps(bad_claims[:10], indent=1)[:2000], flush=True)


if __name__ == "__main__":
    main()
