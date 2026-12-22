#!/usr/bin/env python3
"""p83-w5 Phase 83 peer poll: scan phase83 outputs for n27 (27-column) candidate matrices.

Read-only scan of runs/phase83 (excluding own member dir).  Collects every
embedded integer matrix with 27 columns and 1..20 rows from JSON/JSONL/npy
(and JSON-matrix text fragments in .md/.txt/.log), deduplicates by RREF,
records nearest reported scalar claims and provenance.  Writes only under
members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
PHASE83 = ROOT.parents[2]
sys.path.insert(0, str(HERE))
import ptc83_lib as a  # noqa: E402
import p83_lib as p83  # noqa: E402

SELF = "c7-e-w5"
NCOLS = 27
NONMATRIX_KEYS = {"orders", "order", "perm", "perms", "permutation", "permutations",
                  "col_order", "colorder", "pivots", "pivot", "row_order", "rorder",
                  "bits", "mask", "masks", "weights", "coords", "coordinates",
                  "free_cols", "pivot_cols", "columns"}
MATRIX_KEYS = ("K", "K_rows", "K_input", "rows", "RREF", "rref", "K_rref", "K_RREF",
               "K_permuted_RREF", "K_permuted_raw", "K_best", "best_K", "matrix",
               "rows_rref", "K_canonical", "K_rref_best", "K_candidate", "K_new_best",
               "candidate_K", "best_matrix", "K_final", "K_best_rref", "K_ordered",
               "K_ordered_rref", "K_perm", "K_rref_ordered", "K_ref", "K_new",
               "K_cand", "K_best_candidate", "K_improved", "K_rref_new", "best_rows",
               "BEST_ROWS", "best_K_rows", "candidate_rows", "K27", "K_new_best_rref",
               "K_rows_best", "rows_best", "RREF_rows", "K_best_rows", "K27_rows",
               "K_after", "K_before", "K_current", "current_K", "state_K",
               "K_rows_best_rref", "K_proposal", "K_replacement", "new_K",
               "candidate_matrix", "K_matrix", "K_27", "K27_matrix", "best_matrix_rows",
               "K_best_so_far", "best_code", "K_code", "K_gen")
METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "RJ", "Rfull", "Rphi", "r_phi",
               "D", "D_size", "rank", "pivots", "hit_bad", "hitting_bad", "bad",
               "n", "Z", "Ea", "E_a", "Ea_float", "target", "C_full", "HminusL",
               "best_Rphi", "final_Rphi", "improved", "improved_vs_baseline",
               "below_baseline", "R_phi_le_0", "R_phi_le_zero", "baseline_R_phi",
               "best_R_phi", "R_phi_float", "float_R_phi", "best_R_phi_float",
               "R_phi_decimal80", "R_phi_decimal70", "R_phi_decimal100",
               "R_phi_decimal120", "R_phi_decimal160", "published_R_phi",
               "published_D", "R_phi_dec100", "R_phi_dec70", "R_phi_dec80",
               "R_phi_dec120", "R_phi_decimal", "best_R_phi_decimal100",
               "R_phi_best", "R_phi_value", "Rphi_float", "Rphi_decimal100",
               "R_phi_exact", "R_phi_100", "best_R_phi_decimal120"]
SUBDICTS = ("float", "stats", "stats_float", "stats_decimal100", "stats_decimal120",
            "stats_decimal80", "stats_decimal70", "stats_decimal160", "best", "result",
            "final", "validation", "audit", "summary", "stats_float64",
            "stats_float_direct", "claimed", "report", "best_metrics", "metrics")
TEXT_MATRIX_RE = re.compile(r"\[\s*\[(?:\s*-?\d+\s*,){26}\s*-?\d+\s*\](?:\s*,\s*\[\s*(?:-?\d+\s*,){26}\s*-?\d+\s*\])*\s*\]")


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
        for sub in SUBDICTS:
            sx = d.get(sub)
            if isinstance(sx, dict):
                for k in ("R_phi", "R2", "R_J", "R_full", "RJ", "Rfull", "Rphi", "Z",
                          "Ea", "E_a", "target", "C_full", "HminusL", "D", "D_size",
                          "rank", "pivots", "hit_bad", "hitting_bad", "bad",
                          "R_phi_decimal100", "R_phi_decimal120", "R_phi_decimal80",
                          "R_phi_decimal70", "Rphi_decimal100", "Rphi_float"):
                    if k in sx and not isinstance(sx[k], (list, dict)) and k not in out:
                        out[k] = sx[k]
    return out


def parse_rphi(rep):
    for k in ("R_phi", "Rphi", "r_phi", "best_Rphi", "final_Rphi", "published_R_phi",
              "best_R_phi", "R_phi_float", "Rphi_float", "float_R_phi",
              "best_R_phi_float", "best_R_phi_decimal100", "R_phi_decimal100",
              "R_phi_dec100", "R_phi_decimal120", "R_phi_decimal160",
              "R_phi_decimal80", "R_phi_dec80", "R_phi_decimal70", "R_phi_dec70",
              "R_phi_decimal", "Rphi_decimal100", "R_phi_exact", "R_phi_100",
              "best_R_phi_value"):
        v = rep.get(k)
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            return float(v)
        if isinstance(v, str):
            try:
                return float(v)
            except ValueError:
                pass
    return None


def walk(x, path, anc, found):
    if isinstance(x, dict):
        merged = {}
        for a_ in reversed(anc):
            merged.update(snap_metrics(a_))
        merged.update(snap_metrics(x))
        mymat = None
        for k in MATRIX_KEYS:
            if k in x:
                sh = matrix_shape(x[k])
                if sh and sh[1] == NCOLS and 1 <= sh[0] <= 20:
                    mymat = (k, x[k])
                    break
        if mymat is not None:
            found.append({"locator": (path + "." + mymat[0]) if path else mymat[0],
                          "matrix": mymat[1], "reported": merged})
        for k, v in x.items():
            if k in NONMATRIX_KEYS:
                continue
            walk(v, f"{path}.{k}" if path else str(k), anc + [x], found)
    elif isinstance(x, list):
        sh = matrix_shape(x)
        if sh and sh[1] == NCOLS and 1 <= sh[0] <= 20:
            merged = {}
            for a_ in reversed(anc):
                merged.update(snap_metrics(a_))
            found.append({"locator": path, "matrix": x, "reported": merged})
            return
        for i, v in enumerate(x):
            walk(v, f"{path}.{i}" if path else str(i), anc, found)


def accepted_matrix(K):
    if len(K) < 3 or len(K[0]) != NCOLS:
        return None
    R, piv = a.rref_mod7([[int(v) % 7 for v in row] for row in K])
    if len(R) < 3:
        return None
    return R, piv


def add_matrix(scan, K, rel, locator, reported, input_rows):
    acc = accepted_matrix(K)
    if acc is None:
        return
    R, piv = acc
    key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
    en = scan.setdefault(key, {
        "matrix_sha16_rref": key, "K_rref": R, "rank": len(R), "pivots": piv,
        "n": len(R[0]) if R else (len(K[0]) if K else 0),
        "rows_input": len(K), "baseline_equivalent": False,
        "min_reported_R_phi": None, "reported_D_values": [], "provenance": [],
    })
    pvkey = (str(rel), locator)
    if any((q["file"], q["locator"]) == pvkey for q in en["provenance"]):
        return
    rp = parse_rphi(reported)
    if isinstance(rp, (int, float)):
        if en["min_reported_R_phi"] is None or rp < en["min_reported_R_phi"]:
            en["min_reported_R_phi"] = float(rp)
    dd = reported.get("D", reported.get("D_size", reported.get("published_D")))
    if isinstance(dd, int) and dd not in en["reported_D_values"]:
        en["reported_D_values"].append(dd)
    en["provenance"].append({"file": str(rel), "locator": locator,
                             "reported": reported, "input_rows": len(K)})


def main():
    ts = time.strftime("%H%M%S")
    base_rref, base_piv = a.rref_mod7(p83.K27_BASELINE)
    base_key = hashlib.sha256(json.dumps(base_rref).encode()).hexdigest()[:16]
    base_rphi = p83.PHASE83_FLOAT_CLAIMS["R_phi"]
    scan = {}
    files_scanned = []
    files_error = []
    all_files = []
    for ext in ("*.json", "*.jsonl", "*.npy", "*.md", "*.txt", "*.log"):
        all_files += list(PHASE83.rglob(ext))
    all_files = sorted(set(all_files))
    for p in all_files:
        rel = p.relative_to(PHASE83)
        if "__pycache__" in rel.parts or p.name.startswith("."):
            continue
        if rel.parts[:3] == ("pod_e_entropy", "members", SELF):
            continue
        if p.name == "PHASE83_BRIEF.md":
            continue
        try:
            if p.suffix == ".npy":
                arr = np.load(p, allow_pickle=False)
                if arr.ndim == 2 and arr.shape[1] == NCOLS and arr.shape[0] <= 20 and \
                        np.issubdtype(arr.dtype, np.integer):
                    add_matrix(scan, arr.astype(int).tolist(), rel, "nparray", {}, len(arr))
                files_scanned.append({"file": str(rel), "size": p.stat().st_size,
                                      "mtime": time.strftime("%Y-%m-%dT%H:%M:%S",
                                                             time.localtime(p.stat().st_mtime))})
                continue
            if p.suffix in (".md", ".txt", ".log"):
                txt = p.read_text(errors="ignore")
                hits = TEXT_MATRIX_RE.findall(txt)
                if hits:
                    for hi, h in enumerate(hits):
                        try:
                            M = json.loads(h)
                        except Exception:
                            continue
                        add_matrix(scan, M, rel, f"textmatrix{hi}", {}, len(M))
                    files_scanned.append({"file": str(rel), "size": p.stat().st_size,
                                          "mtime": time.strftime("%Y-%m-%dT%H:%M:%S",
                                                                 time.localtime(p.stat().st_mtime))})
                continue
            entries = []
            if p.suffix == ".jsonl":
                try:
                    for ln, line in enumerate(p.read_text().splitlines(), 1):
                        line = line.strip()
                        if not line:
                            continue
                        try:
                            entries.append((f"line{ln}", json.loads(line)))
                        except Exception:
                            continue
                except Exception as e:
                    files_error.append({"file": str(rel), "error": str(e)[:200]})
                    continue
            else:
                try:
                    entries.append(("", json.loads(p.read_text())))
                except Exception as e:
                    files_error.append({"file": str(rel), "error": str(e)[:200]})
                    continue
            files_scanned.append({"file": str(rel), "size": p.stat().st_size,
                                  "mtime": time.strftime("%Y-%m-%dT%H:%M:%S",
                                                         time.localtime(p.stat().st_mtime))})
            found = []
            for prefix, obj in entries:
                walk(obj, prefix, [], found)
            for ent in found:
                K = [[int(v) % 7 for v in r] for r in ent["matrix"]]
                add_matrix(scan, K, rel, ent["locator"], ent["reported"], len(K))
        except Exception as e:  # noqa: BLE001
            files_error.append({"file": str(rel), "error": str(e)[:200]})
    for en in scan.values():
        en["baseline_equivalent"] = bool(en["matrix_sha16_rref"] == base_key)
    items = sorted(scan.values(),
                   key=lambda e: (e["baseline_equivalent"],
                                  e["min_reported_R_phi"] if e["min_reported_R_phi"] is not None else 1e9,
                                  e["matrix_sha16_rref"]))
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "auditor": "c7-pod-e/p83-w5",
        "phase": 83,
        "baseline": {"sha16_rref": base_key, "pivots": base_piv,
                     "R_phi_float": base_rphi, "D": 84931},
        "files_scanned": files_scanned,
        "files_error": files_error,
        "n_distinct_rref_matrices": len(items),
        "n_files_scanned": len(files_scanned),
        "n_distinct_nonbaseline": sum(1 for e in items if not e["baseline_equivalent"]),
        "matrices_sorted": items,
    }
    (OUT / f"ptc_phase83_peer_poll_{ts}.json").write_text(json.dumps(out, indent=1))
    (OUT / "ptc_phase83_peer_candidates.json").write_text(json.dumps(out, indent=1))
    print(f"files scanned: {len(files_scanned)} errors: {len(files_error)} distinct RREF: {len(items)}")
    print(f"distinct non-baseline: {out['n_distinct_nonbaseline']}")
    for e in items:
        prov = e["provenance"]
        print("  %s n=%d rank=%d piv=%s rows=%d base=%s repD=%s minRepRphi=%s nprov=%d ex=%s::%s" % (
            e["matrix_sha16_rref"], e["n"], e["rank"], e["pivots"], e["rows_input"],
            e["baseline_equivalent"], e["reported_D_values"], e["min_reported_R_phi"],
            len(prov), prov[0]["file"], prov[0]["locator"]))
        for pv in prov[:2]:
            print("       ", pv["file"], pv["locator"],
                  "reported:", json.dumps(pv["reported"])[:260])
    print("files:")
    for f in files_scanned:
        print("   ", f["file"], f["mtime"], f["size"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
