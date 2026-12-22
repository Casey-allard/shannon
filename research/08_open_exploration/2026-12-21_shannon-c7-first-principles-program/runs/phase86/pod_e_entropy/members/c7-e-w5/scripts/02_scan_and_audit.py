#!/usr/bin/env python3
"""Phase 86 c7-e-w5: snapshot + scan peer outputs (w1/w2/w3/pod-e) for n12
candidate matrices, dedupe by RREF, and independently audit every distinct
rank-4 n12 code (rank, pivots, hitting, D, float metrics); Decimal-audit near-band
candidates. Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
POD = MEMBERS.parent  # runs/phase86/pod_e_entropy
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

BASELINE_AUDIT = OUT / "ptc_phase86_baseline_audit.json"
BASELINE_RPHI_FLOAT = 0.5590882802896155
BASELINE_RPHI_DEC = "0.559088280289615205663072590188940904292717382151822745416283411446101368182433957127978878894782636"
NEAR_BAND = 2.0e-3
PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]


def sha(p):
    try:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    except OSError:
        return None


def mat_of(x):
    """Return a list-of-lists int matrix with 12 columns and <= 12 rows, else None."""
    if not (isinstance(x, list) and 1 <= len(x) <= 12 and all(isinstance(r, list) for r in x)):
        return None
    if not all(len(r) == 12 for r in x):
        return None
    if not all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
        return None
    return [[int(v) for v in r] for r in x]


def walk(x, path, found, inherited=None):
    if isinstance(x, dict):
        ctx = dict(inherited or {})
        for k in ("R_phi", "Rphi", "R2", "R_J", "RJ", "R_full", "Rfull", "D", "D_size",
                  "rank", "pivots", "bad", "hit_bad", "hitting_bad", "n", "Z", "target",
                  "Ea", "C_full", "seed", "tag", "candidate_tag", "label", "note"):
            if k in x and isinstance(x[k], (int, float, str, list)) and not isinstance(x[k], bool):
                ctx[k] = x[k]
        for k, v in x.items():
            m = mat_of(v)
            if m is not None:
                rec = {kk: vv for kk, vv in ctx.items()
                       if kk in ("R_phi", "Rphi", "R2", "R_J", "RJ", "R_full", "Rfull", "D",
                                 "D_size", "rank", "pivots", "bad", "hit_bad", "hitting_bad",
                                 "n", "seed", "tag", "candidate_tag", "label", "note")}
                rec["matrix_key"] = str(k)
                found.append((path + "." + str(k), rec, m))
        for k, v in x.items():
            walk(v, f"{path}.{k}" if path else str(k), found, ctx)
    elif isinstance(x, list):
        for i, v in enumerate(x):
            walk(v, f"{path}.{i}" if path else str(i), found, inherited)


def collect():
    files = []
    found_all = []
    for who in PEERS:
        d = MEMBERS / who
        if not d.exists():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file() or "__pycache__" in p.parts or p.name == ".DS_Store":
                continue
            rel = str(p.relative_to(POD))
            st = p.stat()
            entry = {"who": who, "file": rel, "size": st.st_size,
                     "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(st.st_mtime))}
            if p.suffix == ".json":
                try:
                    objs = [json.loads(p.read_text())]
                except Exception as e:
                    entry["parse_error"] = str(e)[:100]
                    files.append(entry)
                    continue
            elif p.suffix == ".jsonl":
                try:
                    objs = [json.loads(ln) for ln in p.read_text().splitlines() if ln.strip()]
                except Exception as e:
                    entry["parse_error"] = str(e)[:100]
                    files.append(entry)
                    continue
            else:
                files.append(entry)
                continue
            entry["sha256"] = sha(p)
            files.append(entry)
            found = []
            for j, obj in enumerate(objs):
                walk(obj, f"line{j}" if p.suffix == ".jsonl" else "", found)
            for loc, rec, m in found:
                found_all.append({"who": who, "file": rel, "locator": loc,
                                  "reported": rec, "K": m})
    # also scan pod root files if any
    for p in sorted(POD.iterdir()):
        if p.is_file() and p.suffix == ".json":
            try:
                obj = json.loads(p.read_text())
            except Exception:
                continue
            found = []
            walk(obj, "", found)
            for loc, rec, m in found:
                found_all.append({"who": "pod-e-root", "file": str(p.relative_to(POD)),
                                  "locator": loc, "reported": rec, "K": m})
    return files, found_all


def audit_K(K, do_decimal=False, dec_prec=100):
    Km = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(Km)
    n = len(Km[0])
    rec = {"K_input": Km, "K_rref": R, "is_rref": R == Km, "n": n,
           "rank": len(R), "pivots": piv}
    if len(R) == 0:
        rec["error"] = "zero rank"
        return rec
    if len(R) != 4:
        rec["error"] = "rank_not_4"
        rec["candidate_eligible"] = False
        return rec
    rec["candidate_eligible"] = True
    h = L.hitting_brute(R)
    rec["hitting"] = {k: h[k] for k in ("bad_nonzero", "bad_including_zero", "nonzero_words",
                                        "total_words", "hitting_ok")}
    D = L.build_D_mitm(R)
    rec["D"] = int(len(D))
    rec["D_digest_lex"] = L.D_digest_lex(D)
    rec["D_weight_hist"] = L.weight_hist(D)
    rec["D_valid"] = L.D_valid(R, D)
    tf = L.trie_float(D)
    rec["float"] = tf
    if do_decimal:
        td = L.trie_decimal(D, prec=dec_prec)
        rec["decimal"] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
                          for k, v in td.items() if k not in ("levels",)}
    return rec


def main():
    tag = time.strftime("%H%M%S")
    t0 = time.time()
    files, found = collect()
    print(f"snapshot {tag}: {len(files)} peer files, {len(found)} raw n12 matrix occurrences")
    # dedupe by RREF
    groups = {}
    for item in found:
        R, piv = L.rref_mod7(item["K"])
        key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
        g = groups.setdefault(key, {"matrix_sha16_rref": key, "K_rref": R,
                                    "rank": len(R), "pivots": piv,
                                    "provenance": []})
        g["provenance"].append({"who": item["who"], "file": item["file"],
                                "locator": item["locator"], "reported": item["reported"]})
    print(f"distinct RREF n12 matrices: {len(groups)}")
    baseline_K = L.K12_D153
    base_R, base_piv = L.rref_mod7(baseline_K)
    base_key = hashlib.sha256(json.dumps(base_R).encode()).hexdigest()[:16]
    base = json.loads(BASELINE_AUDIT.read_text())
    base_float = float(base["baseline"]["float"]["R_phi"])
    base_dec100 = base["baseline"]["decimal"]["100"]["R_phi"]
    base_dec120 = base["baseline"]["decimal"]["120"]["R_phi"]
    # audit every distinct rank-4 code (float first); rank!=4 RREFs are
    # intermediate/gauge matrices and cannot be new rank-4 hitting records.
    audits = {}
    n_non_rank4 = 0
    for key, g in groups.items():
        R = g["K_rref"]
        if key == base_key:
            aud = audit_K(R, do_decimal=False)
            aud["same_as_baseline_RREF"] = True
        else:
            aud = audit_K(R, do_decimal=False)
            aud["same_as_baseline_RREF"] = False
        audits[key] = aud
        if not aud.get("candidate_eligible", False):
            n_non_rank4 += 1
    # classify by float Rphi
    near = []
    for key, g in groups.items():
        a = audits[key]
        if "float" not in a:
            continue
        rp = a["float"]["R_phi"]
        a["delta_float_vs_baseline"] = rp - base_float
        a["strictly_lower_float"] = bool(rp < base_float - 1e-12)
        a["strictly_higher_float"] = bool(rp > base_float + 1e-12)
        if rp <= base_float + NEAR_BAND:
            near.append(key)
    # Decimal audit for near-band (including baseline and any lower)
    print(f"near-band candidates (float Rphi <= baseline + {NEAR_BAND}): {len(near)}")
    for key in near:
        a = audits[key]
        R = groups[key]["K_rref"]
        D = L.build_D_mitm(R)
        td = L.trie_decimal(D, prec=120)
        dec = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v) for k, v in td.items()}
        a["decimal"] = dec
        # compare with baseline Decimal120
        rp = dec["R_phi"]
        rpD = Decimal(rp)
        bD = Decimal(base_dec120)
        if rpD == bD or abs(rpD - bD) < Decimal(10) ** (-110):
            a["decimal_relation"] = "exact_tie_baseline"
        elif rpD < bD:
            a["decimal_relation"] = "STRICTLY_LOWER"
        else:
            a["decimal_relation"] = "higher"
    # inventory sorted
    items = []
    for key, g in groups.items():
        a = audits[key]
        items.append({
            "matrix_sha16_rref": key, "same_as_baseline_RREF": key == base_key,
            "candidate_eligible": a.get("candidate_eligible", False),
            "rank": g["rank"], "pivots": g["pivots"], "D": a.get("D"),
            "hitting_bad": a.get("hitting", {}).get("bad_nonzero"),
            "n_reported": len(g["provenance"]),
            "min_reported_Rphi": min([pv["reported"].get("R_phi", pv["reported"].get("Rphi"))
                                      for pv in g["provenance"]
                                      if isinstance(pv["reported"].get("R_phi", pv["reported"].get("Rphi")), (int, float))] or [None]),
            "float_Rphi": a.get("float", {}).get("R_phi"),
            "float_R2": a.get("float", {}).get("R2"),
            "float_RJ": a.get("float", {}).get("R_J"),
            "float_Rfull": a.get("float", {}).get("R_full"),
            "decimal_Rphi": a.get("decimal", {}).get("R_phi"),
            "decimal_R2": a.get("decimal", {}).get("R2"),
            "decimal_RJ": a.get("decimal", {}).get("R_J"),
            "decimal_Rfull": a.get("decimal", {}).get("R_full"),
            "decimal_relation": a.get("decimal_relation"),
            "delta_float_vs_baseline": a.get("delta_float_vs_baseline"),
            "strictly_lower_float": a.get("strictly_lower_float", False),
            "strictly_lower_decimal": a.get("decimal_relation") == "STRICTLY_LOWER",
            "checks_D_valid": a.get("D_valid", {}).get("all_valid"),
            "hitting_ok": a.get("hitting", {}).get("hitting_ok"),
            "provenance": [{"who": pv["who"], "file": pv["file"], "locator": pv["locator"],
                            "reported_Rphi": pv["reported"].get("R_phi", pv["reported"].get("Rphi")),
                            "reported_D": pv["reported"].get("D", pv["reported"].get("D_size")),
                            "reported_tag": pv["reported"].get("tag", pv["reported"].get("candidate_tag", pv["reported"].get("label")))}
                           for pv in g["provenance"][:6]],
            "provenance_count": len(g["provenance"]),
        })
    items.sort(key=lambda e: (e["float_Rphi"] is None, e["float_Rphi"]))
    lower = [it for it in items if it.get("strictly_lower_decimal")]
    ties = [it for it in items if it.get("decimal_relation") == "exact_tie_baseline"]
    near_higher = [it for it in items if it.get("decimal_relation") == "higher"]
    failed = [it for it in items if it["candidate_eligible"] and (
        it["hitting_ok"] is False or not it["checks_D_valid"]
        or (it["hitting_bad"] not in (0,) and it["float_Rphi"] is not None
            and it["float_Rphi"] <= base_float + NEAR_BAND))]
    summary = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "tag": tag, "peer_files": files,
        "n_peer_files": len(files),
        "n_raw_matrix_occurrences": len(found),
        "n_distinct_rref": len(groups),
        "n_rank4_audited": len(groups) - n_non_rank4,
        "baseline_rref_sha16": base_key,
        "baseline_float_Rphi": base_float,
        "baseline_decimal_Rphi": base_dec100,
        "baseline_decimal120_Rphi": base_dec120,
        "n_non_rank4_intermediate_matrices": n_non_rank4,
        "n_near_band": len(near),
        "n_strictly_lower_float": sum(1 for it in items if it.get("strictly_lower_float")),
        "n_strictly_lower_decimal": len(lower),
        "n_decimal_exact_ties": len(ties),
        "n_near_higher": len(near_higher),
        "n_invalid_near_or_lower": len(failed),
        "any_new_best": len(lower) > 0,
        "inventory_sorted": items,
        "audits_by_key": audits,
    }
    latest = OUT / "ptc_phase86_candidates_audit.json"
    latest.write_text(json.dumps(L.strip_private(summary), indent=1))
    (OUT / f"ptc_phase86_poll_{tag}.json").write_text(json.dumps(L.strip_private(summary), indent=1))
    # candidate inventory only (compact)
    inv = {k: v for k, v in summary.items() if k != "audits_by_key"}
    (OUT / "ptc_phase86_candidate_inventory.json").write_text(json.dumps(L.strip_private(inv), indent=1))
    print(f"distinct={len(groups)} non_rank4={n_non_rank4} near={len(near)} lower={len(lower)} ties={len(ties)} near_higher={len(near_higher)} invalid_near={len(failed)}")
    for it in items[:12]:
        print(" ", it["matrix_sha16_rref"], "rank", it["rank"], "piv", it["pivots"], "D", it["D"],
              "Rphi_float", it["float_Rphi"], "rel", it["decimal_relation"],
              "rep_min", it["min_reported_Rphi"], "nprov", it["provenance_count"])
    print(f"wall {time.time()-t0:.1f}s -> {latest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
