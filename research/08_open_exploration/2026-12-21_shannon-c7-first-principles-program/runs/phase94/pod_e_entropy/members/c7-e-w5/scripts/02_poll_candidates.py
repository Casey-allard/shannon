#!/usr/bin/env python3
"""Phase 94 c7-e-w5: poll w1/w2/w3/pod-e outputs for n30 candidate matrices /
claim values, dedupe by RREF, independently audit distinct rank-10 n30 codes
(rank, pivots, D by full-K30 MITM 15/15, D validity, float trie), Decimal70
for near-band ones; report any strictly-lower RREF; full direct handing and
Decimal120 for any genuinely lower candidate.

Usage: 02_poll_candidates.py [--max-full N] [--near-band 1e-2]
       [--decimal-band 2e-5] [--tag HHMMSS]

Writes outputs/ptc_phase94_candidates_audit.json,
outputs/ptc_phase94_candidate_inventory.json and
outputs/ptc_phase94_poll_<tag>.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
POD = MEMBERS.parent  # runs/phase94/pod_e_entropy
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p94_lib as P94  # noqa: E402
import dec_fast as F  # noqa: E402
import numpy as np  # noqa: E402

BASELINE_AUDIT = OUT / "ptc_phase94_baseline_audit.json"
PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]
NCOLS = 30
CLAIMS = []
REPORT_KEYS = ("R_phi", "Rphi", "R_phi_float", "Rphi_float", "best_R_phi",
               "best_Rphi", "float_R_phi", "float_Rphi", "R_phi_float64",
               "decimal_R_phi", "R_phi_decimal", "D", "D_size", "rank",
               "pivots", "bad", "hit_bad", "hitting_bad", "n", "Z", "target",
               "Ea", "C_full", "seed", "tag", "candidate_tag", "label", "note",
               "status", "improved", "new_best")


def is_rphi_key(k):
    kl = str(k).lower()
    return ("r_phi" in kl or "rphi" in kl) and not any(
        x in kl for x in ("diff", "delta", "residual", "tol", "thresh",
                          "target", "old", "baseline"))


def scan_claims(obj, who, file, in_check=False, suppress=False):
    if isinstance(obj, dict):
        is_check = ("check" in obj and ("ok" in obj or "detail" in obj))
        noisy = any(("diff" in str(kk).lower() or "delta" in str(kk).lower()
                     or "residual" in str(kk).lower()
                     or str(kk).lower() in ("dev", "deviation", "deviations"))
                    for kk in obj.keys())
        for k, v in obj.items():
            kl = str(k).lower()
            sub_suppress = (suppress or noisy or in_check or is_check
                            or "diff" in kl or "delta" in kl or "residual" in kl
                            or "threshold" in kl or "thresh" in kl
                            or kl in ("dev", "deviation", "deviations"))
            if k == "detail" and is_check:
                continue
            if (not sub_suppress and is_rphi_key(k)
                    and isinstance(v, (int, float, str)) and not isinstance(v, bool)):
                try:
                    fv = float(v)
                except Exception:
                    fv = None
                if fv is not None and np.isfinite(fv):
                    CLAIMS.append({"who": who, "file": file, "key": k,
                                   "value": fv, "raw": str(v)[:90]})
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
    """Return (K_rows, transposed_flag) for a 30-column F7 matrix."""
    if not (isinstance(x, list) and len(x) >= 1 and all(isinstance(r, list) for r in x)):
        return None
    if 1 <= len(x) <= 16 and all(len(r) == NCOLS for r in x):
        if all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
            return [[int(v) for v in r] for r in x], False
    # transposed representation: 30 rows of r columns (r = rank)
    if len(x) == NCOLS and 1 <= len(x[0]) <= 16 and all(len(r) == len(x[0]) for r in x):
        if all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
            r = len(x[0])
            K = [[int(x[c][j]) for c in range(NCOLS)] for j in range(r)]
            return K, True
    return None


def walk(x, path, found, inherited=None):
    if isinstance(x, dict):
        ctx = dict(inherited or {})
        for k, v in x.items():
            if k in REPORT_KEYS and isinstance(v, (int, float, str)) \
                    and not isinstance(v, bool):
                ctx[k] = v
            elif k == "pivots" and isinstance(v, list) and len(v) <= 16:
                ctx[k] = v
            elif is_rphi_key(k) and isinstance(v, (int, float, str)) \
                    and not isinstance(v, bool):
                ctx[k] = v
        for k, v in x.items():
            m = mat_of(v)
            if m is None and isinstance(v, str) and v.lstrip().startswith("[["):
                try:
                    mv = json.loads(v)
                except Exception:
                    mv = None
                if isinstance(mv, list):
                    m = mat_of(mv)
            if m is not None:
                rec = {kk: vv for kk, vv in ctx.items() if kk in REPORT_KEYS}
                rec["matrix_key"] = str(k)
                rec["transposed"] = bool(m[1])
                found.append((path + "." + str(k), rec, m[0]))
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
            if p.suffix not in (".json", ".jsonl", ".md", ".log", ".txt", ".out"):
                continue
            rel = str(p.relative_to(POD))
            try:
                st = p.stat()
            except OSError:
                continue
            entry = {"who": who, "file": rel, "size": st.st_size,
                     "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                                 time.gmtime(st.st_mtime))}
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
                try:
                    txt = p.read_text(errors="replace")
                except Exception:
                    files.append(entry)
                    continue
                entry["sha256"] = sha(p)
                files.append(entry)
                nfound = 0
                for m in re.finditer(r"\[\[\s*-?[0-9][0-9,\s\[\]]*\]\]", txt):
                    try:
                        v = json.loads(m.group(0))
                    except Exception:
                        continue
                    mm = mat_of(v)
                    if mm is not None:
                        found_all.append({"who": who, "file": rel,
                                          "locator": f"text_regex@{m.start()}",
                                          "reported": {}, "K": mm[0],
                                          "transposed": mm[1]})
                        nfound += 1
                entry["text_matrix_occurrences"] = nfound
                for cm in re.finditer(
                        r"(?:best[ _-]?r[ _-]?phi|best[ _-]?rphi|R_phi|Rphi)"
                        r"[^0-9\-+]{0,14}(-?\d+\.\d+)", txt, flags=re.IGNORECASE):
                    try:
                        fv = float(cm.group(1))
                    except Exception:
                        continue
                    if np.isfinite(fv):
                        CLAIMS.append({"who": who, "file": rel,
                                       "key": "text_" + cm.group(0)[:40].split()[0],
                                       "value": fv, "raw": cm.group(0)[:80]})
                continue
            entry["sha256"] = sha(p)
            files.append(entry)
            found = []
            for j, obj in enumerate(objs):
                walk(obj, f"line{j}" if p.suffix == ".jsonl" else "", found)
                scan_claims(obj, who, rel)
            for loc, rec, m in found:
                found_all.append({"who": who, "file": rel, "locator": loc,
                                  "reported": rec, "K": m,
                                  "transposed": rec.get("transposed", False)})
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
                                  "locator": loc, "reported": rec, "K": m,
                                  "transposed": rec.get("transposed", False)})
    return files, found_all


def audit_K(K, base_key, do_full_hit=False, decimal_prec=70):
    Km = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(Km)
    ncol = len(Km[0]) if Km else 0
    rec = {"K_input_rows": len(Km), "n": ncol, "K_rref": R, "is_rref": R == Km,
           "rank": len(R), "pivots": piv}
    if len(R) != 10:
        rec["candidate_eligible"] = False
        rec["error"] = f"rank_not_10 ({len(R)})"
        return rec
    rec["candidate_eligible"] = True
    rec["is_baseline_RREF"] = bool(
        hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16] == base_key)
    rng = np.random.default_rng(940777)
    A = np.array(R, dtype=np.int64)
    cs = rng.integers(0, L.P, size=(20000, 10))
    zero_rows = ~np.any(cs, axis=1)
    cs[zero_rows, 0] = 1
    V = (cs @ A) % L.P
    hit = np.any((V == 3) | (V == 4), axis=1)
    rec["hitting_random_20000"] = {"bad": int(np.sum(~hit)), "tested": 20000,
                                   "hitting_ok": bool(np.all(hit))}
    rec["hitting_random_pass"] = bool(np.all(hit))
    if do_full_hit:
        t0 = time.time()
        h = P94.hitting_full_n30(R)
        h["wall_seconds"] = round(time.time() - t0, 2)
        rec["hitting_full_282475248"] = h
    t0 = time.time()
    D = P94.build_D_mitm_fast(R, split_left=15)
    rec["D_wall_seconds"] = round(time.time() - t0, 2)
    rec["D"] = int(len(D))
    rec["D_digest_lex"] = L.D_digest_lex(D)
    rec["D_weight_hist"] = L.weight_hist(D)
    rec["D_valid"] = L.D_valid(R, D)
    tf = L.trie_float(D)
    rec["float"] = {k: float(v) for k, v in tf.items()}
    rec["_D"] = D
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-full", type=int, default=16)
    ap.add_argument("--near-band", type=float, default=1e-2)
    ap.add_argument("--decimal-band", type=float, default=2e-5)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    getcontext().prec = 220
    tag = args.tag or time.strftime("%H%M%S")
    t0 = time.time()
    base = json.loads(BASELINE_AUDIT.read_text())
    base_float = float(base["baseline"]["float_trie"]["R_phi"])
    base_dec = Decimal(base["baseline"]["additive_decimal180"]["R_phi"])
    base_r2 = Decimal(base["baseline"]["additive_decimal180"]["R2"])
    base_key = hashlib.sha256(json.dumps(P94.K30_ROWS).encode()).hexdigest()[:16]
    print(f"poll {tag}: baseline Rphi float={base_float!r} "
          f"dec={str(base_dec)[:60]}... key={base_key}", flush=True)
    files, found = collect()
    print(f"snapshot: {len(files)} peer files, {len(found)} raw matrix occurrences, "
          f"{len(CLAIMS)} numeric claims", flush=True)
    groups = {}
    for item in found:
        R, piv = L.rref_mod7(item["K"])
        key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
        g = groups.setdefault(key, {"matrix_sha16_rref": key, "K_rref": R,
                                    "rank": len(R), "pivots": piv, "provenance": []})
        g["provenance"].append({"who": item["who"], "file": item["file"],
                                "locator": item["locator"],
                                "reported": item["reported"]})
    print(f"distinct RREF n30 matrices: {len(groups)} "
          f"(baseline key={base_key})", flush=True)

    def priority(g):
        vals = []
        for pv in g["provenance"]:
            for k, v in pv["reported"].items():
                if is_rphi_key(k):
                    try:
                        vals.append(float(v))
                    except Exception:
                        pass
        return (min(vals) if vals else base_float + args.near_band)

    cand_keys = [k for k in groups if k != base_key and groups[k]["rank"] == 10]
    cand_keys.sort(key=lambda k: priority(groups[k]))
    audits = {}
    n_audited = 0
    skipped = []
    for key in cand_keys:
        R = groups[key]["K_rref"]
        g = groups[key]
        vals = []
        for pv in g["provenance"]:
            for kk, vv in pv["reported"].items():
                if is_rphi_key(kk):
                    try:
                        vals.append(float(vv))
                    except Exception:
                        pass
        min_rep = min(vals) if vals else None
        flags = []
        for pv in g["provenance"]:
            for kk, vv in pv["reported"].items():
                if kk in ("improved", "new_best", "strictly_lower") and vv is True:
                    flags.append(kk)
        if min_rep is not None and min_rep > base_float + args.near_band and not flags:
            audits[key] = {"candidate_eligible": True, "rank": len(R),
                           "pivots": g["pivots"], "K_rref": R,
                           "skipped_reason": "reported_higher_than_near_band",
                           "min_reported_Rphi": min_rep}
            skipped.append({"key": key, "min_reported": min_rep})
            continue
        if n_audited >= args.max_full:
            skipped.append({"key": key, "min_reported": min_rep,
                            "reason": "audit_budget"})
            audits[key] = {"candidate_eligible": True, "rank": len(R),
                           "pivots": g["pivots"], "K_rref": R,
                           "skipped_reason": "audit_budget",
                           "min_reported_Rphi": min_rep}
            continue
        n_audited += 1
        print(f"[audit {n_audited}] {key} piv={g['pivots']} min_rep={min_rep} "
              f"prov={len(g['provenance'])}", flush=True)
        try:
            aud = audit_K(R, base_key, do_full_hit=False)
        except Exception as e:
            aud = {"candidate_eligible": True, "rank": len(R), "error": repr(e)[:200]}
        aud["min_reported_Rphi"] = min_rep
        audits[key] = aud
        print(f"   -> D={aud.get('D')} float_Rphi={aud.get('float', {}).get('R_phi')!r} "
              f"({aud.get('D_wall_seconds')}s)", flush=True)
    # near-band / lower: Decimal precision audit
    for key, g in groups.items():
        if key == base_key:
            audits[key] = {"candidate_eligible": True, "rank": 10, "pivots": g["pivots"],
                           "K_rref": g["K_rref"], "same_as_baseline_RREF": True,
                           "D": 362887, "float": {"R_phi": base_float},
                           "decimal": {"R_phi": str(base_dec), "R2": str(base_r2)}}
            continue
        a = audits.get(key)
        if a is None:
            a = {"candidate_eligible": False, "rank": g["rank"], "pivots": g["pivots"],
                 "K_rref": g["K_rref"], "error": f"rank_not_10 ({g['rank']})"}
            audits[key] = a
            continue
        if "float" not in a:
            continue
        rp = a["float"]["R_phi"]
        a["delta_float_vs_baseline"] = rp - base_float
        a["strictly_lower_float"] = bool(rp < base_float - 1e-9)
        a["strictly_higher_float"] = bool(rp > base_float + 1e-9)
        if rp <= base_float + args.decimal_band:
            D = a.get("_D")
            if D is None:
                D = P94.build_D_mitm_fast(g["K_rref"], split_left=15)
            t0d = time.time()
            td = F.trie_decimal_fast(D, prec=70)
            a["decimal70_wall_seconds"] = round(time.time() - t0d, 1)
            a["decimal70"] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
                              for k, v in td.items() if not isinstance(v, dict)}
            rpD = td["R_phi"]
            if abs(rpD - base_dec) < Decimal(10) ** (-45):
                a["decimal_relation"] = "exact_tie_baseline"
            elif rpD < base_dec:
                a["decimal_relation"] = "STRICTLY_LOWER"
            else:
                a["decimal_relation"] = "higher"
            if a["decimal_relation"] == "STRICTLY_LOWER":
                # full direct hitting brute and higher-precision Decimal120
                print(f"   *** STRICTLY LOWER candidate {key}; full hitting + Decimal120",
                      flush=True)
                full = audit_K(g["K_rref"], base_key, do_full_hit=True)
                for kk in ("hitting_full_282475248",):
                    if kk in full:
                        a[kk] = full[kk]
                td120 = F.trie_decimal_fast(D, prec=120)
                a["decimal120"] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
                                   for k, v in td120.items() if not isinstance(v, dict)}
                a["decimal120_wall_seconds"] = None
                a["derived_delta_vs_baseline"] = L.dec_to_str(td120["R_phi"] - base_dec)
                # save candidate matrix for deep audit/propagation
                fn = OUT / f"ptc_phase94_lower_candidate_{key}.json"
                fn.write_text(json.dumps({
                    "matrix_sha16_rref": key, "K_rref": g["K_rref"],
                    "pivots": g["pivots"], "D": a["D"],
                    "float_R_phi": rp, "decimal120_R_phi": a["decimal120"]["R_phi"],
                    "delta_vs_baseline": a["derived_delta_vs_baseline"],
                    "provenance": g["provenance"][:8]}, indent=1))
                a["saved_candidate_file"] = str(fn.relative_to(ROOT))
    items = []
    for key, g in groups.items():
        a = audits[key]
        rvals = []
        for pv in g["provenance"]:
            for kk, vv in pv["reported"].items():
                if is_rphi_key(kk):
                    try:
                        rvals.append(float(vv))
                    except Exception:
                        pass
        dec = a.get("decimal120") or a.get("decimal70") or a.get("decimal") or {}
        items.append({
            "matrix_sha16_rref": key,
            "same_as_baseline_RREF": key == base_key,
            "candidate_eligible": bool(a.get("candidate_eligible", False)),
            "rank": g["rank"], "pivots": g["pivots"],
            "D": a.get("D"),
            "hitting_random_bad": a.get("hitting_random_20000", {}).get("bad"),
            "hitting_full_bad": a.get("hitting_full_282475248", {}).get("bad_nonzero"),
            "n_reported": len(g["provenance"]),
            "min_reported_Rphi": min(rvals) if rvals else None,
            "float_Rphi": a.get("float", {}).get("R_phi"),
            "float_R2": a.get("float", {}).get("R2"),
            "decimal_Rphi": dec.get("R_phi"),
            "decimal_R2": dec.get("R2"),
            "decimal_relation": a.get("decimal_relation"),
            "strictly_lower_float": a.get("strictly_lower_float", False),
            "strictly_lower_decimal": a.get("decimal_relation") == "STRICTLY_LOWER",
            "D_valid": (a.get("D_valid") or {}).get("all_valid"),
            "skipped_reason": a.get("skipped_reason"),
            "provenance": [{"who": pv["who"], "file": pv["file"],
                            "locator": pv["locator"],
                            "reported_Rphi": {kk: vv for kk, vv in pv["reported"].items()
                                              if is_rphi_key(kk)},
                            "reported_D": pv["reported"].get("D", pv["reported"].get("D_size")),
                            "reported_tag": pv["reported"].get("tag", pv["reported"].get("label"))}
                           for pv in g["provenance"][:6]],
            "provenance_count": len(g["provenance"]),
        })
    items.sort(key=lambda e: (e["float_Rphi"] is None, e["float_Rphi"]))
    lower = [it for it in items if it.get("strictly_lower_decimal")]
    ties = [it for it in items if it.get("decimal_relation") == "exact_tie_baseline"]
    near = [it for it in items if it.get("float_Rphi") is not None
            and it.get("float_Rphi") <= base_float + args.decimal_band]
    claim_vals = sorted(CLAIMS, key=lambda c: c["value"])
    invalid_lower = [it for it in lower if it["hitting_full_bad"] not in (0,)
                     or not it["D_valid"]]
    summary = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "tag": tag, "peer_files": files, "n_peer_files": len(files),
        "n_raw_matrix_occurrences": len(found),
        "n_distinct_rref": len(groups),
        "n_rank10_distinct": sum(1 for g in groups.values() if g["rank"] == 10),
        "n_rank10_audited_full": n_audited,
        "n_skipped": len(skipped), "skipped": skipped[:50],
        "baseline_rref_sha16": base_key,
        "baseline_float_Rphi": base_float,
        "baseline_decimal_Rphi": str(base_dec),
        "n_near_band": len(near),
        "n_strictly_lower_float": sum(1 for it in items if it.get("strictly_lower_float")),
        "n_strictly_lower_decimal": len(lower),
        "n_decimal_exact_ties": len(ties),
        "n_invalid_lower": len(invalid_lower),
        "any_new_best": len(lower) > 0,
        "lower_candidates": [it["matrix_sha16_rref"] for it in lower],
        "numeric_claim_scan": {
            "n_claims": len(CLAIMS),
            "min_claim": claim_vals[0] if claim_vals else None,
            "min_claim_value": claim_vals[0]["value"] if claim_vals else None,
            "lowest_claims": claim_vals[:15],
            "n_claims_below_baseline_minus_1e-9":
                sum(1 for c in CLAIMS if c["value"] < base_float - 1e-9),
            "n_claims_nonpositive": sum(1 for c in CLAIMS if c["value"] <= 0),
        },
        "inventory_sorted": items,
        "audits_by_key": audits,
    }
    text = json.dumps(L.strip_private(summary), indent=1)
    (OUT / "ptc_phase94_candidates_audit.json").write_text(text)
    (OUT / f"ptc_phase94_poll_{tag}.json").write_text(text)
    inv = {k: v for k, v in summary.items() if k != "audits_by_key"}
    (OUT / "ptc_phase94_candidate_inventory.json").write_text(
        json.dumps(L.strip_private(inv), indent=1))
    print(f"distinct={len(groups)} rank10={summary['n_rank10_distinct']} "
          f"audited={n_audited} near={len(near)} lower={len(lower)} ties={len(ties)} "
          f"skipped={len(skipped)} claims={len(CLAIMS)} "
          f"min_claim={claim_vals[0]['value'] if claim_vals else None}", flush=True)
    for it in items[:15]:
        print(" ", it["matrix_sha16_rref"], "rank", it["rank"], "piv", it["pivots"],
              "D", it["D"], "Rphi_float", it["float_Rphi"],
              "rel", it["decimal_relation"], "min_rep", it["min_reported_Rphi"],
              "nprov", it["provenance_count"], flush=True)
    print(f"wall {time.time()-t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
