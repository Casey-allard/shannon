#!/usr/bin/env python3
"""c7-e-w5 Phase 84: scan ALL peer phase84 outputs for 6x18 candidate matrices.

Read-only scan of runs/phase84/** (own member dir excluded). Collects every
dict/list carrying a 6x18 int matrix in 0..6 (under any key), deduplicates by
RREF sha16, records provenance + reported metrics. Writes only under
members/c7-e-w5/outputs/.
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
RUNS = ROOT.parents[3]  # runs/
PHASE = ROOT.parents[2]  # phase84/
OWN = ROOT
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

BASELINE_RPHI = 0.8201487036600299
BASELINE_RREF_SHA = hashlib.sha256(
    json.dumps(al.rref_mod7(al.K18_D2069)[0]).encode()).hexdigest()[:16]


def mat_of(x):
    """Return 6x18 int matrix if x is one, else None."""
    if not (isinstance(x, list) and len(x) in (6, 7, 8, 9, 10, 11, 12) and
            all(isinstance(r, list) for r in x) and x):
        return None
    if not all(len(r) == len(x[0]) for r in x):
        return None
    if len(x[0]) < 18 or len(x[0]) > 27:
        return None
    if not all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
        return None
    return x


def walk(x, path, found, inherited=None):
    if isinstance(x, dict):
        # context metrics available at this dict
        ctx = dict(inherited or {})
        for k in ("R_phi", "R2", "R_J", "RJ", "R_full", "Rfull", "D", "D_size",
                  "rank", "pivots", "bad", "hit_bad", "hitting_bad", "n", "Z", "target"):
            if k in x and isinstance(x[k], (int, float, str, list)) and not isinstance(x[k], bool):
                ctx[k] = x[k]
        # direct matrix-valued keys
        for k, v in x.items():
            m = mat_of(v)
            if m is not None:
                rec = {}
                for kk, vv in ctx.items():
                    if kk in ("R_phi", "R2", "R_J", "RJ", "R_full", "Rfull", "D", "D_size",
                              "rank", "pivots", "bad", "hit_bad", "hitting_bad", "n"):
                        rec[kk] = vv
                found.append((path + "." + str(k), rec, [list(map(int, r)) for r in m]))
        for k, v in x.items():
            walk(v, f"{path}.{k}" if path else str(k), found, ctx)
    elif isinstance(x, list):
        for i, v in enumerate(x):
            walk(v, f"{path}.{i}" if path else str(i), found, inherited)


def main():
    scan = {}
    files_scanned = []
    n_json = n_jsonl = 0
    for p in sorted(PHASE.rglob("*")):
        if not p.is_file():
            continue
        if OWN in p.parents:
            continue
        if p.name == ".DS_Store" or "__pycache__" in p.parts:
            continue
        rel = str(p.relative_to(PHASE))
        objs = []
        if p.suffix == ".json":
            try:
                objs = [json.loads(p.read_text())]
                n_json += 1
            except Exception as e:
                files_scanned.append({"file": rel, "error": str(e)[:120]})
                continue
        elif p.suffix == ".jsonl":
            try:
                objs = [json.loads(line) for line in p.read_text().splitlines() if line.strip()]
                n_jsonl += 1
            except Exception as e:
                files_scanned.append({"file": rel, "error": str(e)[:120]})
                continue
        else:
            continue
        st = p.stat()
        files_scanned.append({"file": rel, "size": st.st_size,
                              "mtime": time.strftime("%Y-%m-%dT%H:%M:%S%z",
                                                     time.localtime(st.st_mtime))})
        found = []
        for j, obj in enumerate(objs):
            walk(obj, f"line{j}" if p.suffix == ".jsonl" else "", found)
        for loc, rec, K in found:
            Km = [[int(v) % 7 for v in r] for r in K]
            R, piv = al.rref_mod7(Km)
            if not R or len(R[0]) != 18:
                # not n18 (other n candidates: keep for info, marked)
                key = "OTHER_" + hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
                en = scan.setdefault(key, {"matrix_sha16_rref": key, "n": len(R[0]) if R else None,
                                           "rank": len(R), "pivots": piv, "K_rref": R,
                                           "min_reported_R_phi": None, "reported_D_values": [],
                                           "provenance": []})
                if isinstance(rec.get("R_phi"), (int, float)):
                    rp = float(rec["R_phi"])
                    if en["min_reported_R_phi"] is None or rp < en["min_reported_R_phi"]:
                        en["min_reported_R_phi"] = rp
                en["provenance"].append({"file": rel, "locator": loc,
                                         "reported_R_phi": rec.get("R_phi"),
                                         "reported_D": rec.get("D", rec.get("D_size")),
                                         "who": "/".join(rel.split("/")[:2]),
                                         "mtime": files_scanned[-1]["mtime"]})
                continue
            key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
            en = scan.setdefault(key, {
                "matrix_sha16_rref": key, "n": 18, "K_rref": R, "rank": len(R),
                "pivots": piv, "is_baseline_rref": key == BASELINE_RREF_SHA,
                "min_reported_R_phi": None, "min_reported_R_phi_file": None,
                "reported_D_values": [], "provenance": [],
            })
            rp = rec.get("R_phi")
            if isinstance(rp, (int, float)) and not isinstance(rp, bool):
                rp = float(rp)
                if en["min_reported_R_phi"] is None or rp < en["min_reported_R_phi"]:
                    en["min_reported_R_phi"] = rp
                    en["min_reported_R_phi_file"] = rel
            dd = rec.get("D", rec.get("D_size"))
            if isinstance(dd, int) and not isinstance(dd, bool) and dd not in en["reported_D_values"]:
                en["reported_D_values"].append(dd)
            en["provenance"].append({
                "who": "/".join(rel.split("/")[:2]),
                "file": rel, "locator": loc,
                "reported_R_phi": rec.get("R_phi"), "reported_R2": rec.get("R2"),
                "reported_R_J": rec.get("R_J", rec.get("RJ")),
                "reported_R_full": rec.get("R_full", rec.get("Rfull")),
                "reported_D": dd, "reported_rank": rec.get("rank"),
                "reported_pivots": rec.get("pivots"),
                "reported_hit_bad": rec.get("bad", rec.get("hit_bad", rec.get("hitting_bad"))),
                "reported_n": rec.get("n"), "mtime": files_scanned[-1]["mtime"],
            })
    items = sorted(scan.values(), key=lambda e: (e["min_reported_R_phi"] is None,
                                                 e["min_reported_R_phi"]))
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline_R_phi": BASELINE_RPHI,
        "baseline_rref_sha16": BASELINE_RREF_SHA,
        "n_json_files": n_json, "n_jsonl_files": n_jsonl,
        "files_scanned": files_scanned,
        "n_distinct_rref_matrices": len(items),
        "n_n18_distinct": sum(1 for e in items if e.get("n") == 18),
        "n_n18_nonbaseline": sum(1 for e in items if e.get("n") == 18 and not e.get("is_baseline_rref")),
        "matrices_sorted": items,
    }
    (OUT / "ptc_phase84_candidate_inventory.json").write_text(json.dumps(out, indent=1))
    print("json files:", n_json, "jsonl:", n_jsonl)
    print("distinct RREF: %d total, %d n18, %d n18 nonbaseline (baseline %s)" % (
        len(items), out["n_n18_distinct"], out["n_n18_nonbaseline"], BASELINE_RREF_SHA))
    for e in items:
        if e.get("n") != 18:
            continue
        prov = e["provenance"]
        print("  %s rank=%d piv=%s base=%s repD=%s minRepRphi=%s nprov=%d ex=%s::%s" % (
            e["matrix_sha16_rref"], e["rank"], e["pivots"], e.get("is_baseline_rref"),
            e["reported_D_values"], e["min_reported_R_phi"], len(prov),
            prov[0]["file"] if prov else "?", prov[0]["locator"] if prov else "?"))
        for pv in prov[:2]:
            print("       ", pv["who"], pv["file"], pv["locator"],
                  "Rphi=", pv["reported_R_phi"], "D=", pv["reported_D"])
        if len(prov) > 2:
            print("        ... +%d more provenance" % (len(prov) - 2))
    others = [e for e in items if e.get("n") != 18]
    if others:
        print("non-n18 matrices (ignored for n18 audit):", len(others),
              sorted({e.get("n") for e in others}))


if __name__ == "__main__":
    main()
