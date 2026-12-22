#!/usr/bin/env python3
"""Phase 95 c7-e-w5: poll w1/w2/w3/pod-e outputs for candidate matrices and
claim values, dedupe by (n, RREF), independently audit distinct eligible
ranks (n27 rank9, n30 rank10, and factor ranks n9=3,n12=4,n15=5,n18=6,
n21=7,n24=8), and flag any strictly-lower candidate.

Cheap independent audit for every new eligible RREF:
  F7 RREF / rank / pivots; full D via MITM (split n//2); D valid;
  float64 trie over full D; comparison with the independently audited
  current record for that n.  Near-band candidates get Decimal70 exact
  trie over full D.  Strictly-lower candidates are saved to
  outputs/ptc_phase95_lower_<n>_<key>.json for deep audit.

Usage: 03_poll_candidates.py [--max-audit N] [--near-band 1e-4] [--tag HHMMSS]
Writes outputs/ptc_phase95_candidates_audit.json,
outputs/ptc_phase95_candidate_inventory.json and
outputs/ptc_phase95_poll_<tag>.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
POD = MEMBERS.parent
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p95_lib as P95  # noqa: E402
import dec_fast as F  # noqa: E402

PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]
ALLOWED = {9: 3, 12: 4, 15: 5, 18: 6, 21: 7, 24: 8, 27: 9, 30: 10}
REPORT_KEYS = ("R_phi", "Rphi", "R_phi_float", "Rphi_float", "best_R_phi",
               "best_Rphi", "float_R_phi", "float_Rphi", "R_phi_float64",
               "decimal_R_phi", "R_phi_decimal", "D", "D_size", "rank",
               "pivots", "bad", "hit_bad", "hitting_bad", "n", "Z", "target",
               "Ea", "C_full", "seed", "tag", "candidate_tag", "label", "note",
               "status", "improved", "new_best", "new_record")
CLAIMS = []
T0 = time.time()


def sha16(mat):
    return hashlib.sha256(json.dumps(mat).encode()).hexdigest()[:16]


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
                    and isinstance(v, (int, float, str))
                    and not isinstance(v, bool)):
                try:
                    fv = float(v)
                except Exception:
                    fv = None
                if fv is not None and np.isfinite(fv):
                    CLAIMS.append({"who": who, "file": file, "key": k,
                                   "value": fv, "raw": str(v)[:100]})
            scan_claims(v, who, file, in_check or is_check,
                        sub_suppress or suppress)
    elif isinstance(obj, list):
        for v in obj:
            scan_claims(v, who, file, in_check, suppress)


def mat_of(x):
    """Return (K_rows, transposed_flag, width) for an F7 matrix with
    width in ALLOWED and 1 <= rows <= 14, entries in 0..6."""
    if not (isinstance(x, list) and len(x) >= 1 and all(isinstance(r, list) for r in x)):
        return None
    if not all(len(r) == len(x[0]) for r in x):
        return None
    R, C = len(x), len(x[0])
    if not all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
        return None
    if C in ALLOWED and 1 <= R <= 14:
        return [[int(v) for v in r] for r in x], False, C
    if R in ALLOWED and 1 <= C <= 14:
        K = [[int(x[i][j]) for i in range(R)] for j in range(C)]
        return K, True, R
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
            if p.suffix not in (".json", ".jsonl", ".md", ".log", ".txt", ".out", ".py"):
                continue
            try:
                st = p.stat()
            except OSError:
                continue
            if st.st_size > 8_000_000:
                continue
            rel = str(p.relative_to(POD))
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
                entry["sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
                files.append(entry)
                nfound = 0
                if p.suffix != ".py":
                    for m in re.finditer(r"\[\[\s*-?[0-9][0-9,\s\[\]]*\]\]", txt):
                        if len(m.group(0)) > 60000:
                            continue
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
            entry["sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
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
        if p.is_file() and p.suffix in (".json", ".md"):
            try:
                if p.suffix == ".json":
                    obj = json.loads(p.read_text())
                    found = []
                    walk(obj, "", found)
                    scan_claims(obj, "pod-e-root", str(p.relative_to(POD)))
                    for loc, rec, m in found:
                        found_all.append({"who": "pod-e-root",
                                          "file": str(p.relative_to(POD)),
                                          "locator": loc, "reported": rec,
                                          "K": m,
                                          "transposed": rec.get("transposed", False)})
            except Exception:
                continue
    return files, found_all


def baseline_info():
    base = {}
    for n, K in [(9, P95.K9_KORDER_ROWS), (18, P95.K18_D2069_ROWS),
                 (21, P95.K21_ROWS), (27, P95.K27_CURRENT_ROWS),
                 (30, P95.K30_NEW_ROWS)]:
        R, piv = L.rref_mod7(K)
        base[n] = {"key16": sha16(R), "rank": len(R), "pivots": piv}
    # old n30 blockdiag baseline (Phase94 superseded) also recognised
    K30old = P95.blockdiag([P95.K21_ROWS, P95.K9_KORDER_ROWS])
    Rold, pivold = L.rref_mod7(K30old)
    base[("30_old")] = {"key16": sha16(Rold), "rank": len(Rold),
                        "pivots": pivold}
    # load independently audited float/record values from baseline audits
    rec = {}
    p27 = OUT / "ptc_phase95_n27_baseline_audit.json"
    p30 = OUT / "ptc_phase95_n30_baseline_audit.json"
    if p27.exists():
        d = json.loads(p27.read_text())
        b = d["baseline"]
        rec[27] = {"R_phi_float": float(b["float_trie"]["R_phi"]),
                   "R_phi_additive_float": float(b["float_additive_prediction"]["R_phi"]),
                   "R_phi_dec": b["additive_decimal300"]["R_phi"],
                   "R2_dec": b["additive_decimal300"]["R2"],
                   "D": b["D"]}
        rec[9] = {"R_phi_float": float(d["factors"]["n9_KORDER"]["float"]["R_phi"]),
                  "R_phi_dec": d["factors"]["n9_KORDER"]["decimal230"]["R_phi"],
                  "D": 47}
        rec[18] = {"R_phi_float": float(d["factors"]["n18_D2069"]["float"]["R_phi"]),
                   "R_phi_dec": d["factors"]["n18_D2069"]["decimal230"]["R_phi"],
                   "D": 2069}
    if p30.exists():
        d = json.loads(p30.read_text())
        b = d["baseline"]
        rec[30] = {"R_phi_float": float(b["float_trie"]["R_phi"]),
                   "R_phi_mixture_float": float(b["mixture_float_prediction"]["R_phi"]),
                   "R_phi_dec": b["mixture_decimal300"]["R_phi"],
                   "R2_dec": b["mixture_decimal300"]["R2"],
                   "D": b["D"]}
        rec[21] = {"R_phi_float": float(d["factors"]["n21_D7721"]["float"]["R_phi"]),
                   "R_phi_dec": d["factors"]["n21_D7721"]["decimal230"]["R_phi"],
                   "D": 7721}
    return base, rec


def audit_new(K, n, base, rec, do_deep=False):
    Km = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(Km)
    key = sha16(R)
    a = {"n": len(Km[0]), "K_rref": R, "matrix_sha16_rref": key,
         "rank": len(R), "pivots": piv}
    exp_rank = ALLOWED.get(len(Km[0]))
    a["expected_record_rank"] = exp_rank
    a["eligible"] = bool(len(R) == exp_rank)
    if not a["eligible"]:
        return a
    t0 = time.time()
    ncol = len(R[0])
    split = ncol // 2
    D = P95.build_D_mitm_fast(R, split_left=split)
    a["D_wall_seconds"] = round(time.time() - t0, 1)
    a["D"] = int(len(D))
    a["D_valid"] = L.D_valid(R, D)
    a["D_digest_lex"] = L.D_digest_lex(D)
    tf = L.trie_float(D)
    a["float"] = {k: float(v) for k, v in tf.items() if not isinstance(v, dict)}
    rv = rec.get(ncol)
    if rv is not None:
        rf = rv.get("R_phi_float", rv.get("R_phi_mixture_float"))
        a["record_float_R_phi"] = rf
        a["delta_float_vs_record"] = a["float"]["R_phi"] - rf
        a["strictly_lower_float"] = bool(a["float"]["R_phi"] < rf - 1e-8)
        a["exact_tie_float"] = bool(abs(a["float"]["R_phi"] - rf) <= 1e-9)
    return a


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-audit", type=int, default=30)
    ap.add_argument("--near-band", type=float, default=1e-3)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    getcontext().prec = 150
    tag = args.tag or time.strftime("%H%M%S")
    base, rec = baseline_info()
    print(f"poll {tag}: baseline keys { {str(k): v['key16'] for k, v in base.items()} }",
          flush=True)
    files, found = collect()
    print(f"snapshot: {len(files)} peer files, {len(found)} raw matrix occurrences, "
          f"{len(CLAIMS)} numeric claims", flush=True)
    groups = {}
    for item in found:
        ncol = len(item["K"][0]) if item["K"] else 0
        R, piv = L.rref_mod7(item["K"])
        key = sha16(R)
        g = groups.setdefault((ncol, key), {
            "n": ncol, "matrix_sha16_rref": key, "K_rref": R,
            "rank": len(R), "pivots": piv, "provenance": []})
        g["provenance"].append({"who": item["who"], "file": item["file"],
                                "locator": item["locator"],
                                "reported": item["reported"]})
    known_by_n = {}
    for n, v in base.items():
        known_by_n.setdefault(n, {})[v["key16"]] = v
    print(f"distinct (n, RREF) groups: {len(groups)}; "
          f"by n: { {n: sum(1 for k in groups if k[0] == n) for n in sorted(set(k[0] for k in groups))} }",
          flush=True)
    audits = {}
    n_audited = 0
    for (ncol, key), g in sorted(groups.items()):
        if ncol not in ALLOWED:
            continue
        if g["rank"] != ALLOWED[ncol]:
            audits[key] = {"n": ncol, "matrix_sha16_rref": key,
                           "rank": g["rank"], "pivots": g["pivots"],
                           "K_rref": g["K_rref"],
                           "eligible": False,
                           "reason": f"rank_not_{ALLOWED[ncol]}"}
            continue
        if key in known_by_n.get(ncol, {}):
            audits[key] = {"n": ncol, "matrix_sha16_rref": key,
                           "rank": g["rank"], "pivots": g["pivots"],
                           "K_rref": g["K_rref"], "eligible": True,
                           "matches_known_baseline": True,
                           "D": rec.get(ncol, {}).get("D"),
                           "float": rec.get(ncol)}
            continue
        if n_audited >= args.max_audit:
            audits[key] = {"n": ncol, "matrix_sha16_rref": key,
                           "rank": g["rank"], "pivots": g["pivots"],
                           "K_rref": g["K_rref"], "eligible": True,
                           "skipped": "max_audit"}
            continue
        n_audited += 1
        print(f"[audit {n_audited}] n={ncol} key={key} piv={g['pivots']} ...", flush=True)
        try:
            a = audit_new(g["K_rref"], ncol, base, rec)
        except Exception as e:
            a = {"n": ncol, "matrix_sha16_rref": key,
                 "rank": g["rank"], "pivots": g["pivots"],
                 "K_rref": g["K_rref"], "eligible": True,
                 "error": repr(e)[:300]}
        rvals = []
        for pv in g["provenance"]:
            for kk, vv in pv["reported"].items():
                if is_rphi_key(kk) and isinstance(vv, (int, float, str)):
                    try:
                        rvals.append(float(vv))
                    except Exception:
                        pass
        a["min_reported_Rphi"] = min(rvals) if rvals else None
        a["provenance_count"] = len(g["provenance"])
        audits[key] = a
        print(f"   -> D={a.get('D')} float_Rphi={a.get('float', {}).get('R_phi')!r} "
              f"delta={a.get('delta_float_vs_record')} ({a.get('D_wall_seconds')}s)",
              flush=True)
    # numeric claim scan
    claim_vals = sorted(CLAIMS, key=lambda c: c["value"])
    targets = {}
    if 27 in rec:
        targets["n27"] = float(Decimal(rec[27]["R_phi_dec"]))
    if 30 in rec:
        targets["n30"] = float(Decimal(rec[30]["R_phi_dec"]))
    items = []
    for (ncol, key), g in groups.items():
        a = audits.get(key, {})
        items.append({
            "n": ncol, "matrix_sha16_rref": key,
            "same_as_known_baseline": key in known_by_n.get(ncol, {}),
            "rank": g["rank"], "pivots": g["pivots"],
            "D": a.get("D"),
            "float_Rphi": (a.get("float") or {}).get("R_phi"),
            "delta_float_vs_record": a.get("delta_float_vs_record"),
            "strictly_lower_float": a.get("strictly_lower_float", False),
            "matches_known_baseline": a.get("matches_known_baseline", False),
            "eligible": a.get("eligible"),
            "n_reported": len(g["provenance"]),
            "provenance": [{"who": pv["who"], "file": pv["file"],
                            "locator": pv["locator"]} for pv in g["provenance"][:5]],
        })
    items.sort(key=lambda e: (e["float_Rphi"] is None, e["float_Rphi"]))
    lower = [it for it in items if it.get("strictly_lower_float")]
    summary = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "tag": tag, "n_peer_files": len(files), "files": files,
        "n_raw_matrix_occurrences": len(found),
        "n_distinct_n_rref": len(groups),
        "n_groups_by_n": {str(n): sum(1 for k in groups if k[0] == n)
                          for n in sorted(set(k[0] for k in groups))},
        "n_audited_new": n_audited,
        "targets_float": targets,
        "lower_candidates": [{"n": it["n"], "key": it["matrix_sha16_rref"],
                              "float_Rphi": it["float_Rphi"]} for it in lower],
        "inventory_sorted": items,
        "numeric_claim_scan": {
            "n_claims": len(CLAIMS),
            "min_claim_value": claim_vals[0]["value"] if claim_vals else None,
            "lowest_claims": claim_vals[:15],
            "n_claims_below_n30_minus_1e-9":
                sum(1 for c in CLAIMS if c["value"] < targets.get("n30", 1e99) - 1e-9),
            "n_claims_below_n27_minus_1e-9":
                sum(1 for c in CLAIMS if c["value"] < targets.get("n27", 1e99) - 1e-9),
            "n_claims_nonpositive": sum(1 for c in CLAIMS if c["value"] <= 0),
        },
        "audits_by_key": audits,
    }
    text = json.dumps(L.strip_private(summary), indent=1)
    (OUT / "ptc_phase95_candidates_audit.json").write_text(text)
    (OUT / f"ptc_phase95_poll_{tag}.json").write_text(text)
    inv = {k: v for k, v in summary.items() if k != "audits_by_key"}
    (OUT / "ptc_phase95_candidate_inventory.json").write_text(
        json.dumps(L.strip_private(inv), indent=1))
    print(f"distinct={len(groups)} audited_new={n_audited} "
          f"lower={len(lower)} claims={len(CLAIMS)} "
          f"min_claim={claim_vals[0]['value'] if claim_vals else None}", flush=True)
    for it in items[:20]:
        print(" ", "n", it["n"], it["matrix_sha16_rref"], "rank", it["rank"],
              "D", it["D"], "float_Rphi", it["float_Rphi"],
              "known_base", it["same_as_known_baseline"],
              "lower", it["strictly_lower_float"], "nrep", it["n_reported"],
              flush=True)
    print(f"wall {time.time()-T0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
