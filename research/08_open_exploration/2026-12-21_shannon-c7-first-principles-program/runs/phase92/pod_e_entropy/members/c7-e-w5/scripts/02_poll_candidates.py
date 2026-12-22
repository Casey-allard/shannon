#!/usr/bin/env python3
"""Phase 92 c7-e-w5: poll w1/w2/w3/pod-e outputs for candidate coordinate
orders and candidate matrices; independently validate them.

* Every distinct order that is a permutation of 0..20 is evaluated by the
  direct float trie on the independently rebuilt n21 D7721 signed kernel D.
* Orders within float near-band of the baseline (or marked lower/new-best)
  are additionally evaluated by the exact Decimal trie (prec=120, cached in
  outputs/ptc_phase92_order_decimal_cache.json) and classified against the
  audited baseline Decimal value.
* Every distinct 7x21 candidate matrix (or transposed) whose RREF differs
  from the baseline is audited: rank/pivots, random + exhaustive hitting,
  D by MITM, D validity, float trie (and Decimal if near-band/lower).

Usage: 02_poll_candidates.py [--near-band FLOAT] [--tag HHMMSS] [--max-dec N]
Writes outputs/ptc_phase92_candidates_audit.json,
       outputs/ptc_phase92_candidate_inventory.json,
       outputs/ptc_phase92_poll_<tag>.json.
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
OUT.mkdir(parents=True, exist_ok=True)
MEMBERS = ROOT.parent
POD = MEMBERS.parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import audit_lib as L  # noqa: E402
import p92_lib as P92  # noqa: E402
import independent_check as IC  # noqa: E402

PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]
NCOLS = 21
BASE_ORDER = list(range(21))
CLAIMS = []
FILE_RECORDS = []


def is_rphi_key(k):
    kl = str(k).lower()
    if any(x in kl for x in ("diff", "delta", "residual", "tol", "thresh",
                             "target", "old", "baseline")):
        return False
    return ("r_phi" in kl or "rphi" in kl or "rphi_" in kl)


def as_float(v):
    if isinstance(v, bool):
        return None
    if isinstance(v, (int, float)):
        fv = float(v)
    elif isinstance(v, str):
        try:
            fv = float(v)
        except Exception:
            return None
    else:
        return None
    return fv if np.isfinite(fv) else None


def as_order(v):
    if not isinstance(v, list) or len(v) != NCOLS:
        return None
    if not all(isinstance(x, int) and not isinstance(x, bool) for x in v):
        return None
    if sorted(v) != list(range(NCOLS)):
        return None
    return [int(x) for x in v]


def parse_order_text(s):
    if not isinstance(s, str) or len(s) > 5000:
        return None
    t = s.strip()
    if t.startswith("[") and t.endswith("]"):
        try:
            v = json.loads(t)
            o = as_order(v)
            if o is not None:
                return o
        except Exception:
            pass
    for m in re.finditer(r"\d+", t):
        pass
    nums = [int(x) for x in re.findall(r"-?\d+", t)]
    if len(nums) == NCOLS and sorted(nums) == list(range(NCOLS)):
        return nums
    return None


def mat_of(x):
    """Return (K_rows, transposed_flag) for a F7 matrix with 21 columns."""
    if not (isinstance(x, list) and len(x) >= 1 and all(isinstance(r, list) for r in x)):
        return None
    if 1 <= len(x) <= 14 and all(len(r) == NCOLS for r in x):
        if all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
            return [[int(v) for v in r] for r in x], False
    if len(x) == NCOLS and 1 <= len(x[0]) <= 14 and all(len(r) == len(x[0]) for r in x):
        if all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
            r = len(x[0])
            K = [[int(x[c][j]) for c in range(NCOLS)] for j in range(r)]
            return K, True
    return None


REPORT_KEYS = ("R_phi", "Rphi", "R_phi_float", "Rphi_float", "best_R_phi",
               "best_Rphi", "float_R_phi", "float_Rphi", "opt_Rphi",
               "opt_Rphi_float", "opt_Rphi_decimal", "decimal_R_phi",
               "R_phi_decimal", "D", "D_size", "rank", "pivots", "bad",
               "hit_bad", "hitting_bad", "n", "Z", "target", "Ea", "C_full",
               "seed", "tag", "candidate_tag", "label", "method", "note",
               "status", "improved", "new_best", "opt_total", "identity_Rphi",
               "all_pass", "all_checks_ok", "verdict")


def scan_claims(obj, who, file, in_check=False, suppress=False):
    if isinstance(obj, dict):
        is_check = ("check" in obj and ("ok" in obj or "pass" in obj or "detail" in obj))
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
                fv = as_float(v)
                if fv is not None:
                    CLAIMS.append({"who": who, "file": file, "key": k,
                                   "value": fv, "raw": str(v)[:120]})
            scan_claims(v, who, file, in_check or is_check,
                        sub_suppress or suppress)
    elif isinstance(obj, list):
        for v in obj:
            scan_claims(v, who, file, in_check, suppress)


def walk_json(obj, path, who, file, found_orders, found_matrices, inherited=None):
    if isinstance(obj, dict):
        ctx = dict(inherited or {})
        for k, v in obj.items():
            if k in REPORT_KEYS and isinstance(v, (int, float, str, bool)):
                ctx[k] = v
            elif is_rphi_key(k) and isinstance(v, (int, float, str)) and not isinstance(v, bool):
                ctx[k] = v
        for k, v in obj.items():
            loc = path + "." + str(k) if path else str(k)
            rep = {kk: vv for kk, vv in ctx.items() if kk in REPORT_KEYS or is_rphi_key(kk)}
            if isinstance(v, list) or isinstance(v, str):
                o = as_order(v) if isinstance(v, list) else parse_order_text(v)
                if o is not None:
                    found_orders.append({"who": who, "file": file, "locator": loc,
                                         "key": str(k), "order": o,
                                         "reported": rep})
            m = None
            if isinstance(v, list):
                m = mat_of(v)
            elif isinstance(v, str) and v.lstrip().startswith("[["):
                try:
                    mv = json.loads(v)
                    if isinstance(mv, list):
                        m = mat_of(mv)
                except Exception:
                    pass
            if m is not None:
                found_matrices.append({"who": who, "file": file, "locator": loc,
                                       "key": str(k), "K": m[0],
                                       "transposed": bool(m[1]),
                                       "reported": rep})
            walk_json(v, loc, who, file, found_orders, found_matrices, ctx)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            loc = (path + "." if path else "") + str(i)
            if isinstance(v, list) or isinstance(v, str):
                o = as_order(v) if isinstance(v, list) else parse_order_text(v)
                if o is not None:
                    found_orders.append({"who": who, "file": file, "locator": loc,
                                         "key": str(path).split(".")[-1],
                                         "order": o, "reported": {}})
            walk_json(v, loc, who, file, found_orders, found_matrices, inherited)


def sha256_file(p):
    try:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    except OSError:
        return None


def collect():
    files = []
    found_orders = []
    found_matrices = []
    scopes = []
    for who in PEERS:
        d = MEMBERS / who
        if not d.exists():
            continue
        scopes.append((who, d / "outputs", d))
    for who, odir, mdir in scopes:
        cand_files = []
        if odir.exists():
            cand_files += sorted(odir.rglob("*"))
        # top-level member reports (if any) excluding scripts/
        if mdir.exists():
            cand_files += [p for p in sorted(mdir.iterdir()) if p.is_file()]
        for p in cand_files:
            if not p.is_file() or "__pycache__" in p.parts or p.name == ".DS_Store":
                continue
            if p.suffix.lower() not in (".json", ".jsonl", ".log", ".txt", ".md", ".out", ".csv"):
                continue
            rel = str(p.relative_to(POD))
            try:
                st = p.stat()
                txt = p.read_text(errors="replace")
            except OSError:
                continue
            entry = {"who": who, "file": rel, "size": st.st_size,
                     "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                                time.gmtime(st.st_mtime)),
                     "sha256": sha256_file(p)}
            files.append(entry)
            if p.suffix == ".json":
                try:
                    objs = [json.loads(txt)]
                except Exception as e:
                    entry["parse_error"] = str(e)[:100]
                    objs = []
            elif p.suffix == ".jsonl":
                objs = []
                for ln in txt.splitlines():
                    if ln.strip():
                        try:
                            objs.append(json.loads(ln))
                        except Exception:
                            pass
            else:
                objs = []
            for j, obj in enumerate(objs):
                scan_claims(obj, who, rel)
                walk_json(obj, "line%d" % j if p.suffix == ".jsonl" else "",
                          who, rel, found_orders, found_matrices)
            if p.suffix in (".md", ".log", ".txt", ".out", ".csv"):
                # matrices in text
                for m in re.finditer(r"\[\[\s*-?[0-9][0-9,\s\[\]]*\]\]", txt):
                    try:
                        v = json.loads(m.group(0))
                    except Exception:
                        continue
                    mm = mat_of(v)
                    if mm is not None:
                        found_matrices.append({"who": who, "file": rel,
                                               "locator": f"text_regex@{m.start()}",
                                               "key": "text_matrix", "K": mm[0],
                                               "transposed": mm[1], "reported": {}})
                # orders in text: bracketed lists
                for m in re.finditer(
                        r"\[\s*((?:\d{1,2}\s*,\s*){20}\d{1,2})\s*\]", txt):
                    o = parse_order_text(m.group(1))
                    if o is not None:
                        found_orders.append({"who": who, "file": rel,
                                             "locator": f"text_bracket@{m.start()}",
                                             "key": "text_bracket", "order": o,
                                             "reported": {}})
                # orders in text: ORDER: ... or order = ...
                for m in re.finditer(
                        r"(?i)(?:order|best[ _-]?order|opt[ _-]?order)[^\n0-9]{0,12}"
                        r"((?:\d{1,2}[\s,]+){20}\d{1,2})", txt):
                    o = parse_order_text(m.group(1))
                    if o is not None:
                        found_orders.append({"who": who, "file": rel,
                                             "locator": f"text_order@{m.start()}",
                                             "key": "text_order", "order": o,
                                             "reported": {}})
                # bare 21-int permutation lines (e.g. json-ish or space list)
                for ln in txt.splitlines():
                    if len(ln) > 400:
                        continue
                    nums = re.findall(r"-?\d+", ln)
                    if len(nums) == NCOLS:
                        try:
                            arr = [int(x) for x in nums]
                        except Exception:
                            continue
                        if sorted(arr) == list(range(NCOLS)):
                            found_orders.append({"who": who, "file": rel,
                                                 "locator": "text_line_21ints",
                                                 "key": "text_line", "order": arr,
                                                 "reported": {}})
                # numeric R_phi claims in text
                for cm in re.finditer(
                        r"(?:best[ _-]?r[ _-]?phi|best[ _-]?rphi|opt[ _-]?rphi|"
                        r"R_phi|Rphi|R_phi_float|Rphi_float)"
                        r"[^0-9\-+]{0,18}(-?\d+\.\d+)", txt, flags=re.IGNORECASE):
                    fv = as_float(cm.group(1))
                    if fv is not None:
                        CLAIMS.append({"who": who, "file": rel,
                                       "key": "text_" + cm.group(0)[:40].split()[0],
                                       "value": fv, "raw": cm.group(0)[:100]})
    # pod-e root result files
    for p in sorted(POD.iterdir()):
        if p.is_file() and p.suffix in (".json", ".log", ".txt", ".md"):
            try:
                txt = p.read_text(errors="replace")
                st = p.stat()
            except OSError:
                continue
            rel = str(p.relative_to(POD))
            files.append({"who": "pod-e-root", "file": rel, "size": st.st_size,
                          "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                                     time.gmtime(st.st_mtime)),
                          "sha256": sha256_file(p)})
            if p.suffix == ".json":
                try:
                    obj = json.loads(txt)
                except Exception:
                    continue
                scan_claims(obj, "pod-e-root", rel)
                walk_json(obj, "", "pod-e-root", rel, found_orders, found_matrices)
    return files, found_orders, found_matrices


def rref_key(K):
    R, piv = L.rref_mod7(K)
    h = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
    return h, R, piv


def audit_matrix(R, base_key, do_full_hit=True):
    """Audit a distinct rank-7 candidate matrix R (canonical RREF rows)."""
    rec = {"K_rref": R, "rank": len(R), "pivots": L.rref_mod7(R)[1],
           "n": NCOLS, "is_rref": True}
    rng = np.random.default_rng(927721)
    A = np.array(R, dtype=np.int64)
    cs = rng.integers(0, L.P, size=(20000, 7))
    cs[~np.any(cs, axis=1), 0] = 1
    V = (cs @ A) % L.P
    hit = np.any((V == 3) | (V == 4), axis=1)
    rec["hitting_random_20000"] = {"bad": int(np.sum(~hit)),
                                   "hitting_ok": bool(np.all(hit))}
    if not np.all(hit):
        rec["candidate_eligible"] = False
        rec["error"] = "random_hitting_fail"
        return rec
    rec["candidate_eligible"] = True
    if do_full_hit:
        t = time.time()
        hA = L.hitting_brute(R)
        rec["hitting_full_vectorized"] = hA
        rec["hitting_full_seconds"] = round(time.time() - t, 2)
        if hA["bad_nonzero"] != 0:
            rec["candidate_eligible"] = False
            rec["error"] = "exhaustive_hitting_fail"
            return rec
    t = time.time()
    D = L.build_D_mitm(R, split_left=10)
    rec["D"] = int(len(D))
    rec["D_digest_lex"] = L.D_digest_lex(D)
    rec["D_weight_hist"] = L.weight_hist(D)
    rec["D_valid"] = L.D_valid(R, D)
    rec["D_seconds"] = round(time.time() - t, 2)
    tf = L.trie_float(D)
    rec["float"] = {k: float(v) for k, v in tf.items()}
    rec["_D"] = D
    rec["_float"] = tf
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--near-band", type=float, default=1e-6)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--max-dec", type=int, default=12)
    ap.add_argument("--skip-matrix-audit", action="store_true")
    args = ap.parse_args()
    getcontext().prec = 240
    tag = args.tag or time.strftime("%H%M%S")
    t0 = time.time()
    base_audit_path = OUT / "ptc_phase92_baseline_audit.json"
    if base_audit_path.exists():
        ba = json.loads(base_audit_path.read_text())
        base_float = float(ba.get("float_R_phi", P92.CLAIMS["R_phi_float"]))
        base_dec = Decimal(ba["decimal_identity"]["160"]["R_phi"])
        base_dec2 = Decimal(ba["decimal_identity"]["160"]["R2"])
    else:
        base_float = P92.CLAIMS["R_phi_float"]
        base_dec = Decimal(P92.W3_DECIMAL220_RPHI)
        base_dec2 = None
    base_key = rref_key(P92.K21_D7721_ROWS)[0]
    print(f"poll {tag}: baseline float={base_float!r} dec={str(base_dec)[:70]} "
          f"key={base_key}", flush=True)

    # independent rebuild of baseline D
    Dbase = L.build_D_mitm(np.array(P92.K21_D7721_ROWS, dtype=np.int64),
                           split_left=10)
    assert Dbase.shape == (7721, 21)

    files, raw_orders, raw_mats = collect()
    print(f"snapshot: {len(files)} files; raw order occurrences={len(raw_orders)}; "
          f"raw matrix occurrences={len(raw_mats)}; numeric claims={len(CLAIMS)}",
          flush=True)
    # ---- group orders ----
    ogroups = {}
    for it in raw_orders:
        key = ",".join(str(x) for x in it["order"])
        g = ogroups.setdefault(key, {"order": it["order"], "provenance": [],
                                     "reported": []})
        g["provenance"].append({"who": it["who"], "file": it["file"],
                                "locator": it["locator"], "key": it["key"]})
        if it.get("reported"):
            g["reported"].append(it["reported"])
    # ---- group matrices by RREF ----
    mgroups = {}
    for it in raw_mats:
        R, piv = L.rref_mod7(it["K"])
        key, R, piv = rref_key(it["K"])
        g = mgroups.setdefault(key, {"matrix_sha16_rref": key, "K_rref": R,
                                     "rank": len(R), "pivots": piv,
                                     "provenance": []})
        g["provenance"].append({"who": it["who"], "file": it["file"],
                                "locator": it["locator"],
                                "reported": it.get("reported", {})})
    print(f"distinct orders={len(ogroups)}; distinct RREF matrices={len(mgroups)} "
          f"(baseline key={base_key})", flush=True)

    # ---- Decimal cache ----
    cache_path = OUT / "ptc_phase92_order_decimal_cache.json"
    cache = {}
    if cache_path.exists():
        try:
            cache = json.loads(cache_path.read_text())
        except Exception:
            cache = {}
    def order_dec_key(order, prec):
        return ",".join(str(x) for x in order) + f"@prec{prec}"

    order_results = []
    n_dec = 0
    # first pass: float-evaluate every distinct order; prioritize strictly lower
    prelim = []
    for key, g in sorted(ogroups.items(), key=lambda kv: kv[0]):
        order = g["order"]
        tf = L.trie_float(Dbase, order=np.array(order, dtype=np.int64))
        rep_vals = []
        for rep in g["reported"]:
            for kk, vv in rep.items():
                if is_rphi_key(kk):
                    fv = as_float(vv)
                    if fv is not None:
                        rep_vals.append(fv)
        min_rep = min(rep_vals) if rep_vals else None
        marked_lower = any(isinstance(vv, bool) and vv is True
                           for rep in g["reported"]
                           for kk, vv in rep.items()
                           if kk in ("improved", "new_best", "strictly_lower"))
        must_dec = (tf["R_phi"] < base_float - 1e-10 or
                    (min_rep is not None and min_rep < base_float - 1e-10) or
                    marked_lower)
        prelim.append((key, g, tf, min_rep, marked_lower, must_dec))
    prelim.sort(key=lambda x: (not x[5], x[2]["R_phi"]))
    for key, g, tf, min_rep, marked_lower, must_dec in prelim:
        order = g["order"]
        interesting = (tf["R_phi"] <= base_float + args.near_band or
                       (min_rep is not None and min_rep <= base_float + args.near_band) or
                       marked_lower)
        dec = None
        dec_prec = None
        if (interesting and n_dec < args.max_dec) or (must_dec and n_dec < max(args.max_dec, 100)):
            for prec in (120,):
                ck = order_dec_key(order, prec)
                dec = cache.get(ck)
                if dec is None:
                    t = time.time()
                    td = IC.trie_decimal_fast(Dbase, order=order, prec=prec)
                    dec = {k: (L.dec_to_str(td[k]) if isinstance(td[k], Decimal) else td[k])
                           for k in ("R_phi", "R2", "R_J", "R_full",
                                     "Ea", "target", "Z", "C_full")}
                    dec["prec"] = prec
                    dec["wall_seconds"] = round(time.time() - t, 2)
                    cache[ck] = dec
                    cache_path.write_text(json.dumps(cache, indent=1))
                    print(f"   order Decimal{prec} Rphi={dec['R_phi'][:90]} "
                          f"({dec['wall_seconds']}s)", flush=True)
                dec_prec = prec
            n_dec += 1
        rec = {
            "order": order,
            "is_identity": order == BASE_ORDER,
            "order_sha16": hashlib.sha256(key.encode()).hexdigest()[:16],
            "float_Rphi": float(tf["R_phi"]),
            "float_R2": float(tf["R2"]),
            "float_delta_vs_baseline": float(tf["R_phi"] - base_float),
            "near_band": bool(interesting),
            "min_reported_Rphi": min_rep,
            "marked_lower": bool(marked_lower),
            "provenance_count": len(g["provenance"]),
            "provenance": g["provenance"][:8],
            "reported_contexts": g["reported"][:4],
        }
        if dec is not None:
            dd = Decimal(dec["R_phi"])
            rec["decimal_Rphi"] = dec["R_phi"]
            rec["decimal_R2"] = dec["R2"]
            rec["decimal_R_J"] = dec["R_J"]
            rec["decimal_R_full"] = dec["R_full"]
            rec["decimal_prec"] = dec["prec"]
            rec["decimal_delta_vs_baseline"] = L.dec_to_str(dd - base_dec)
            tol = Decimal(10) ** (-100 if dec["prec"] >= 120 else -60)
            if dd < base_dec - tol:
                rec["decimal_relation"] = "STRICTLY_LOWER"
            elif dd > base_dec + tol:
                rec["decimal_relation"] = "higher"
            else:
                rec["decimal_relation"] = "exact_tie_baseline"
        else:
            rec["decimal_relation"] = None
            if tf["R_phi"] < base_float - 1e-9 and not interesting:
                rec["decimal_relation"] = "STRICTLY_LOWER_FLOAT_unconfirmed"
            elif tf["R_phi"] > base_float + 1e-9:
                rec["decimal_relation"] = "higher_float"
            else:
                rec["decimal_relation"] = "within_float_noise_unconfirmed"
        order_results.append(rec)
    order_results.sort(key=lambda e: (e.get("decimal_Rphi") is not None,
                                      e.get("decimal_Rphi") or "",
                                      e["float_Rphi"]))
    # better sorting: relation priority then decimal
    rel_prio = {"STRICTLY_LOWER": 0, "STRICTLY_LOWER_FLOAT_unconfirmed": 1,
                "exact_tie_baseline": 2, "within_float_noise_unconfirmed": 3,
                "higher": 4, "higher_float": 5, None: 6}
    order_results.sort(key=lambda e: (rel_prio.get(e.get("decimal_relation"), 6),
                                      e["float_Rphi"]))

    # ---- matrices ----
    matrix_results = {}
    n_mat_audited = 0
    for key, g in mgroups.items():
        R = g["K_rref"]
        if key == base_key:
            matrix_results[key] = {
                "matrix_sha16_rref": key, "same_as_baseline_RREF": True,
                "rank": g["rank"], "pivots": g["pivots"], "D": 7721,
                "float": {"R_phi": base_float},
                "provenance_count": len(g["provenance"]),
            }
            continue
        if g["rank"] != 7:
            matrix_results[key] = {
                "matrix_sha16_rref": key, "same_as_baseline_RREF": False,
                "candidate_eligible": False, "rank": g["rank"],
                "pivots": g["pivots"], "error": f"rank_not_7 ({g['rank']})",
                "provenance_count": len(g["provenance"]),
            }
            continue
        # interest based on reported values
        rvals = []
        for pv in g["provenance"]:
            for kk, vv in pv.get("reported", {}).items():
                if is_rphi_key(kk):
                    fv = as_float(vv)
                    if fv is not None:
                        rvals.append(fv)
        min_rep = min(rvals) if rvals else None
        if args.skip_matrix_audit:
            matrix_results[key] = {"matrix_sha16_rref": key, "rank": 7,
                                   "pivots": g["pivots"],
                                   "skipped_reason": "skip_matrix_audit",
                                   "provenance_count": len(g["provenance"])}
            continue
        n_mat_audited += 1
        print(f"[matrix audit {n_mat_audited}] {key} piv={g['pivots']} "
              f"min_rep={min_rep} prov={len(g['provenance'])}", flush=True)
        try:
            aud = audit_matrix(R, base_key, do_full_hit=True)
        except Exception as e:
            aud = {"matrix_sha16_rref": key, "error": repr(e)[:200]}
        aud["matrix_sha16_rref"] = key
        aud["same_as_baseline_RREF"] = False
        aud["min_reported_Rphi"] = min_rep
        # Decimal for near-band/lower candidate
        Dcand = aud.pop("_D", None)
        tfc = aud.pop("_float", None)
        if Dcand is not None and tfc is not None:
            rp = float(tfc["R_phi"])
            aud["float"] = {k: float(v) for k, v in tfc.items()}
            aud["float_delta_vs_baseline"] = rp - base_float
            if rp <= base_float + 1e-5 or (min_rep is not None and min_rep < base_float):
                # try cached decimal for this RREF (keyed by RREF hash + order)
                ck = f"MATRIX:{key}@prec120"
                dec = cache.get(ck)
                if dec is None:
                    t = time.time()
                    td = IC.trie_decimal_fast(Dcand, order=None, prec=120)
                    dec = {k: (L.dec_to_str(td[k]) if isinstance(td[k], Decimal) else td[k])
                           for k in ("R_phi", "R2", "R_J", "R_full",
                                     "Ea", "target", "Z", "C_full")}
                    dec["prec"] = 120
                    dec["wall_seconds"] = round(time.time() - t, 2)
                    cache[ck] = dec
                    cache_path.write_text(json.dumps(cache, indent=1))
                    print(f"   matrix Decimal120 Rphi={dec['R_phi'][:90]} "
                          f"({dec['wall_seconds']}s)", flush=True)
                dd = Decimal(dec["R_phi"])
                aud["decimal120"] = dec
                aud["decimal_delta_vs_baseline"] = L.dec_to_str(dd - base_dec)
                if dd < base_dec - Decimal(10) ** (-100):
                    aud["decimal_relation"] = "STRICTLY_LOWER"
                elif dd > base_dec + Decimal(10) ** (-100):
                    aud["decimal_relation"] = "higher"
                else:
                    aud["decimal_relation"] = "exact_tie_baseline"
        aud["D_digest_lex"] = aud.get("D_digest_lex")
        matrix_results[key] = aud
        print(f"   -> D={aud.get('D')} float_Rphi={aud.get('float', {}).get('R_phi')!r} "
              f"rel={aud.get('decimal_relation')}", flush=True)

    # ---- summary ----
    lower_orders = [r for r in order_results
                    if r.get("decimal_relation") == "STRICTLY_LOWER"]
    tie_orders = [r for r in order_results
                  if r.get("decimal_relation") == "exact_tie_baseline"]
    lower_mats = [v for v in matrix_results.values()
                  if v.get("decimal_relation") == "STRICTLY_LOWER"]
    claim_vals = sorted(CLAIMS, key=lambda c: c["value"])
    summary = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "tag": tag,
        "baseline_rref_key": base_key,
        "baseline_float_Rphi": base_float,
        "baseline_decimal_Rphi_160": str(base_dec),
        "peer_files": files,
        "n_peer_files": len(files),
        "raw_order_occurrences": len(raw_orders),
        "n_distinct_orders": len(ogroups),
        "raw_matrix_occurrences": len(raw_mats),
        "n_distinct_rref": len(mgroups),
        "n_rank7_distinct": sum(1 for g in mgroups.values() if g["rank"] == 7),
        "n_orders_decimal_evaluated": n_dec,
        "n_near_band_orders": sum(1 for r in order_results if r["near_band"]),
        "n_decimal_exact_ties_orders": len(tie_orders),
        "n_strictly_lower_orders": len(lower_orders),
        "strictly_lower_orders": [r["order"] for r in lower_orders],
        "n_matrices_audited": n_mat_audited,
        "n_strictly_lower_matrices": len(lower_mats),
        "strictly_lower_matrices": [v["matrix_sha16_rref"] for v in lower_mats],
        "any_new_best": bool(lower_orders or lower_mats),
        "numeric_claim_scan": {
            "n_claims": len(CLAIMS),
            "min_claim": claim_vals[0] if claim_vals else None,
            "min_claim_value": claim_vals[0]["value"] if claim_vals else None,
            "lowest_claims": claim_vals[:20],
            "n_claims_below_baseline_minus_1e-9": sum(
                1 for c in CLAIMS if c["value"] < base_float - 1e-9),
            "n_claims_nonpositive": sum(1 for c in CLAIMS if c["value"] <= 0),
        },
        "order_inventory_sorted": order_results,
        "matrix_inventory": matrix_results,
    }
    text = json.dumps(L.strip_private(summary), indent=1)
    (OUT / "ptc_phase92_candidates_audit.json").write_text(text)
    (OUT / f"ptc_phase92_poll_{tag}.json").write_text(text)
    inv = {k: v for k, v in summary.items() if k not in ("matrix_inventory",)}
    inv["matrix_inventory_summary"] = {
        k: {kk: vv for kk, vv in v.items()
            if kk in ("matrix_sha16_rref", "same_as_baseline_RREF", "rank",
                      "pivots", "D", "float", "decimal_relation",
                      "float_delta_vs_baseline", "D_digest_lex",
                      "min_reported_Rphi", "provenance_count", "candidate_eligible")}
        for k, v in matrix_results.items()}
    (OUT / "ptc_phase92_candidate_inventory.json").write_text(
        json.dumps(L.strip_private(inv), indent=1))
    print(f"\nDISTINCT orders={len(ogroups)} near={summary['n_near_band_orders']} "
          f"decimal_eval={n_dec} ties={len(tie_orders)} lower={len(lower_orders)} "
          f"| matrices={len(mgroups)} audited={n_mat_audited} lower_mats={len(lower_mats)} "
          f"| claims={len(CLAIMS)} min={claim_vals[0]['value'] if claim_vals else None}",
          flush=True)
    for r in order_results[:15]:
        print("  order", r["order"], "float", r["float_Rphi"],
              "rel", r["decimal_relation"], "minRep", r["min_reported_Rphi"],
              "nprov", r["provenance_count"], flush=True)
    for k, v in matrix_results.items():
        if not v.get("same_as_baseline_RREF"):
            print("  matrix", k, "rank", v.get("rank"), "D", v.get("D"),
                  "float", (v.get("float") or {}).get("R_phi"),
                  "rel", v.get("decimal_relation"), flush=True)
    print(f"wall {time.time()-t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
