#!/usr/bin/env python3
"""Phase 89 c7-e-w5: snapshot + scan peer outputs (w1/w2/w3/pod-e) for n9
candidate matrices, dedupe by RREF, and independently audit every distinct
rank-3 n9 code (rank, pivots, hitting, D, float metrics); Decimal-audit all
near-band candidates. Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
POD = MEMBERS.parent  # runs/phase89/pod_e_entropy
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

BASELINE_AUDIT = OUT / "ptc_phase89_baseline_audit.json"
# exact converged Decimal from 01_audit_baseline.py (loaded dynamically)
NEAR_BAND = 2.0e-3
PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]
NCOLS = 9
CLAIM_KEYS = ("R_phi", "Rphi", "R_phi_float", "Rphi_float")
CLAIMS = []


def scan_claims(obj, who, file, in_check=False, suppress=False):
    if isinstance(obj, dict):
        is_check = ("check" in obj and ("ok" in obj or "detail" in obj))
        noisy = any(("diff" in str(kk).lower() or "delta" in str(kk).lower()
                     or "residual" in str(kk).lower()) for kk in obj.keys())
        for k, v in obj.items():
            kl = str(k).lower()
            sub_suppress = (suppress or noisy or in_check or is_check
                            or "diff" in kl or "delta" in kl or "residual" in kl)
            # do not treat verification-check residuals/differences as Rphi claims
            if k == "detail" and is_check:
                continue
            if (not sub_suppress and k in CLAIM_KEYS
                    and isinstance(v, (int, float, str)) and not isinstance(v, bool)):
                try:
                    fv = float(v)
                except Exception:
                    fv = None
                if fv is not None and np.isfinite(fv):
                    CLAIMS.append({"who": who, "file": file, "key": k, "value": fv,
                                   "raw": str(v)[:80]})
            scan_claims(v, who, file, in_check or is_check,
                        sub_suppress or suppress)
    elif isinstance(obj, list):
        for v in obj:
            scan_claims(v, who, file, in_check, suppress)


def sha(p):
    try:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    except OSError:
        return None


def mat_of(x):
    """Return a list-of-lists int matrix with NCOLS columns and 1..12 rows."""
    if not (isinstance(x, list) and 1 <= len(x) <= 12 and all(isinstance(r, list) for r in x)):
        return None
    if not all(len(r) == NCOLS for r in x):
        return None
    if not all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
        return None
    return [[int(v) for v in r] for r in x]


REPORT_KEYS = ("R_phi", "Rphi", "R2", "R_J", "RJ", "R_full", "Rfull", "D", "D_size",
               "rank", "pivots", "bad", "hit_bad", "hitting_bad", "n", "Z", "target",
               "Ea", "C_full", "seed", "tag", "candidate_tag", "label", "note")


def walk(x, path, found, inherited=None):
    if isinstance(x, dict):
        ctx = dict(inherited or {})
        for k in REPORT_KEYS:
            if k in x and isinstance(x[k], (int, float, str, list)) and not isinstance(x[k], bool):
                ctx[k] = x[k]
        for k, v in x.items():
            m = mat_of(v)
            if m is None and isinstance(v, str) and v.lstrip().startswith("[["):
                try:
                    mv = json.loads(v)
                except Exception:
                    mv = None
                if mv is not None and isinstance(mv, list):
                    m = mat_of(mv)
            if m is not None:
                rec = {kk: vv for kk, vv in ctx.items() if kk in REPORT_KEYS}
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
            elif p.suffix in (".md", ".log", ".txt", ".out", ".py"):
                # lightweight fallback: bracket-literal matrices in text/logs
                try:
                    txt = p.read_text(errors="replace")
                except Exception:
                    files.append(entry)
                    continue
                entry["sha256"] = sha(p)
                files.append(entry)
                import re
                nfound = 0
                for m in re.finditer(r"\[\[\s*[0-9][0-9,\s\[\]]*\]\]", txt):
                    try:
                        v = json.loads(m.group(0))
                    except Exception:
                        continue
                    mm = mat_of(v)
                    if mm is not None:
                        found_all.append({"who": who, "file": rel,
                                          "locator": f"text_regex@{m.start()}",
                                          "reported": {}, "K": mm})
                        nfound += 1
                entry["text_matrix_occurrences"] = nfound
                continue
            else:
                files.append(entry)
                continue
            entry["sha256"] = sha(p)
            files.append(entry)
            found = []
            for j, obj in enumerate(objs):
                walk(obj, f"line{j}" if p.suffix == ".jsonl" else "", found)
                scan_claims(obj, who, rel)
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
            scan_claims(obj, "pod-e-root", str(p.relative_to(POD)))
            for loc, rec, m in found:
                found_all.append({"who": "pod-e-root", "file": str(p.relative_to(POD)),
                                  "locator": loc, "reported": rec, "K": m})
    return files, found_all


def audit_K(K, do_decimal=False, dec_prec=120):
    Km = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(Km)
    n = len(Km[0])
    rec = {"K_input": Km, "K_rref": R, "is_rref": R == Km, "n": n,
           "rank": len(R), "pivots": piv}
    if len(R) == 0:
        rec["error"] = "zero rank"
        rec["candidate_eligible"] = False
        return rec
    if len(R) != 3:
        rec["error"] = "rank_not_3"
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
    base = json.loads(BASELINE_AUDIT.read_text())
    base_float = float(base["baseline"]["float"]["R_phi"])
    base_dec100 = base["baseline"]["decimal"]["100"]["R_phi"]
    base_dec120 = base["baseline"]["decimal"]["120"]["R_phi"]
    base_dec = Decimal(base_dec120)
    files, found = collect()
    print(f"snapshot {tag}: {len(files)} peer files, {len(found)} raw n9 matrix occurrences")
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
    print(f"distinct RREF n9 matrices: {len(groups)}")
    baseline_K = L.K9_D47_PHASE89
    base_R, base_piv = L.rref_mod7(baseline_K)
    base_key = hashlib.sha256(json.dumps(base_R).encode()).hexdigest()[:16]
    audits = {}
    n_non_rank3 = 0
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
            n_non_rank3 += 1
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
    print(f"near-band candidates (float Rphi <= baseline + {NEAR_BAND}): {len(near)}")
    for key in near:
        a = audits[key]
        R = groups[key]["K_rref"]
        D = L.build_D_mitm(R)
        td = L.trie_decimal(D, prec=120)
        dec = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v) for k, v in td.items()}
        a["decimal"] = dec
        rpD = Decimal(dec["R_phi"])
        if rpD == base_dec or abs(rpD - base_dec) < Decimal(10) ** (-110):
            a["decimal_relation"] = "exact_tie_baseline"
        elif rpD < base_dec:
            a["decimal_relation"] = "STRICTLY_LOWER"
        else:
            a["decimal_relation"] = "higher"
    items = []
    for key, g in groups.items():
        a = audits[key]
        rvals = [pv["reported"].get("R_phi", pv["reported"].get("Rphi"))
                 for pv in g["provenance"]]
        rvals = [v for v in rvals if isinstance(v, (int, float))]
        items.append({
            "matrix_sha16_rref": key, "same_as_baseline_RREF": key == base_key,
            "candidate_eligible": a.get("candidate_eligible", False),
            "rank": g["rank"], "pivots": g["pivots"], "D": a.get("D"),
            "hitting_bad": a.get("hitting", {}).get("bad_nonzero"),
            "n_reported": len(g["provenance"]),
            "min_reported_Rphi": min(rvals) if rvals else None,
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
        "n_rank3_audited": len(groups) - n_non_rank3,
        "baseline_rref_sha16": base_key,
        "baseline_float_Rphi": base_float,
        "baseline_decimal_Rphi": base_dec120,
        "n_non_rank3_intermediate_matrices": n_non_rank3,
        "n_near_band": len(near),
        "n_strictly_lower_float": sum(1 for it in items if it.get("strictly_lower_float")),
        "n_strictly_lower_decimal": len(lower),
        "n_decimal_exact_ties": len(ties),
        "n_near_higher": len(near_higher),
        "n_invalid_near_or_lower": len(failed),
        "any_new_best": len(lower) > 0,
        "numeric_claim_scan": {
            "n_claims": len(CLAIMS),
            "min_claim": min([c["value"] for c in CLAIMS], default=None),
            "n_nonpositive_claims": sum(1 for c in CLAIMS if c["value"] <= 0),
            "n_claims_below_baseline_minus_1e-9":
                sum(1 for c in CLAIMS if c["value"] < base_float - 1e-9),
            "lowest_claims": sorted(CLAIMS, key=lambda c: c["value"])[:20],
        },
        "inventory_sorted": items,
        "audits_by_key": audits,
    }
    latest = OUT / "ptc_phase89_candidates_audit.json"
    latest.write_text(json.dumps(L.strip_private(summary), indent=1))
    (OUT / f"ptc_phase89_poll_{tag}.json").write_text(json.dumps(L.strip_private(summary), indent=1))
    inv = {k: v for k, v in summary.items() if k != "audits_by_key"}
    (OUT / "ptc_phase89_candidate_inventory.json").write_text(json.dumps(L.strip_private(inv), indent=1))
    print(f"distinct={len(groups)} non_rank3={n_non_rank3} near={len(near)} lower={len(lower)} ties={len(ties)} near_higher={len(near_higher)} invalid_near={len(failed)}")
    for it in items[:12]:
        print(" ", it["matrix_sha16_rref"], "rank", it["rank"], "piv", it["pivots"], "D", it["D"],
              "Rphi_float", it["float_Rphi"], "rel", it["decimal_relation"],
              "rep_min", it["min_reported_Rphi"], "nprov", it["provenance_count"])
    print(f"wall {time.time()-t0:.1f}s -> {latest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
