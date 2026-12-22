#!/usr/bin/env python3
"""c7-e-w5 Phase 71 independent PTC audit: generic candidate/new-best auditor.

Usage:
  python -B -W error scripts/02_audit_candidate.py --json <file> --locator a.b.c --label name

The locator is a dot-separated path inside the JSON to a matrix (list of row
lists of ints mod 7).  With --auto, recursively searches for 2-D integer arrays
and audits each distinct matrix whose shape has n>=3, rank>=1 and rows<=8.

Independently computes rank/RREF/pivots, exhaustive hitting, exact D by MITM
(several splits), independent exact weight-histogram DP (rank<=6), validity,
digest, float64 + Decimal70 trie metrics.  Compares any co-located reported
metric values found at the parent record path.

Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import crosscheck as xcheck  # noqa: E402
import importlib.util

_spec = importlib.util.spec_from_file_location("dpmod", str(HERE / "01_audit_baseline.py"))
_dp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_dp)
weight_hist_dp = _dp.weight_hist_dp

DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H", "lnZ"]


def is_matrix(x):
    return (isinstance(x, list) and len(x) > 0 and
            all(isinstance(r, list) and len(r) == len(x[0]) and len(r) > 0 and
                all(isinstance(v, int) and not isinstance(v, bool) for v in r) for r in x))


def get_path(obj, loc):
    cur = obj
    for part in loc.split("."):
        if isinstance(cur, list):
            cur = cur[int(part)]
        else:
            cur = cur[part]
    return cur


def find_matrices(obj, path=""):
    out = []
    if is_matrix(obj):
        out.append((path, obj))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            out.extend(find_matrices(v, f"{path}.{k}" if path else str(k)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out.extend(find_matrices(v, f"{path}.{i}" if path else str(i)))
    return out


def extract_reported(obj, loc):
    """Walk up from matrix locator and collect scalar metric claims."""
    parts = loc.split(".")
    keys = ["R_phi", "R2", "R_J", "R_full", "D", "Z", "E_a", "Ea", "target",
            "C_full", "HminusL", "hit_bad", "bad", "rank", "pivots", "n"]
    # candidate objects: successive ancestors, then whole JSON fallback shallow search
    cands = []
    cur = obj
    try:
        for i, p in enumerate(parts):
            cur = cur[int(p)] if isinstance(cur, list) else cur[p]
            if i < len(parts) - 1 and isinstance(cur, dict):
                cands.append(cur)
    except Exception:
        pass
    # also scan recursively for dicts that contain R_phi and a K-like matrix
    def walk(x):
        if isinstance(x, dict):
            if "R_phi" in x:
                cands.append(x)
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x[:200]:
                walk(v)
    walk(obj)
    rep = {}
    for k in keys:
        for c in reversed(cands):
            if isinstance(c, dict) and k in c and not isinstance(c[k], (list, dict)):
                rep[k] = c[k]
                break
    return rep


def audit(K, label="", do_dp=True, do_decimal=True):
    t0 = time.time()
    Kmod = [[int(v) % al.P for v in row] for row in K]
    n = len(Kmod[0])
    rref, piv = al.rref_mod7(Kmod)
    r = len(rref)
    rec = {
        "label": label, "n": n, "K_input": Kmod, "K_rref": rref,
        "rank": r, "pivots": piv, "K_is_RREF": rref == Kmod,
        "input_rows_rank_preserved": bool(r == len(Kmod)),
    }
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    splits = sorted(set([n // 2, max(1, n // 2 - 1), min(n - 1, n // 2 + 1),
                         max(1, (2 * n) // 3 - 1)]))
    Ds = {}
    for sp in splits:
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    base = Ds[n // 2]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(rref, base)
    wh = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    rec["D_weight_histogram"] = wh
    if do_dp and r <= 6:
        dp_hist = weight_hist_dp(rref)
        rec["D_weight_histogram_dp"] = {str(k): v for k, v in dp_hist.items()}
        rec["D_weight_histogram_dp_matches_mitm"] = (
            {str(k): v for k, v in dp_hist.items()} == wh)
        rec["D_size_dp"] = int(sum(dp_hist.values()))
        rec["D_size_dp_matches_mitm"] = rec["D_size_dp"] == rec["D"]
    else:
        rec["D_dp_skipped"] = True
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels
    if do_decimal:
        td = al.trie_decimal(base, prec=70)
        rec["stats_decimal70"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}
    xl = xcheck.recursive_eval_levels(base)
    xd = {
        "R_phi": abs(xl["R_phi"] - st["R_phi"]),
        "R2": abs(xl["R2"] - st["R2"]),
        "R_J": abs(xl["R_J"] - st["R_J"]),
        "R_full": abs(xl["R_full"] - st["R_full"]),
        "sum_EH_vs_H": abs(xl["sum_EH"] - xl["H"]),
        "max_level_EC_diff_vs_trie": float(np.max(np.abs(np.array(xl["EC"]) - np.array(levels["EC"])))),
        "max_level_EH_diff_vs_trie": float(np.max(np.abs(np.array(xl["EH"]) - np.array(levels["EH"])))),
    }
    rec["crosscheck_recursive"] = {
        "R_phi": xl["R_phi"], "R2": xl["R2"], "R_J": xl["R_J"],
        "abs_diffs_vs_trie_float": xd,
        "all_agree_1e-11": bool(all(v <= 1e-11 for v in xd.values())),
    }
    rec["wall_seconds"] = round(time.time() - t0, 3)
    return rec


def compare(rec, reported):
    out = {}
    ok = True
    st = rec["stats_float"]
    for k, v in reported.items():
        if k in ("D", "rank", "n"):
            okk = rec[k] == v
            out[k] = {"reported": v, "computed": rec[k], "agree": bool(okk)}
            ok = ok and okk
        elif k == "pivots":
            out[k] = {"reported": v, "computed": rec["pivots"], "agree": v == rec["pivots"]}
            ok = ok and v == rec["pivots"]
        elif k in ("hit_bad", "bad"):
            okk = rec["hitting"]["bad_nonzero"] == v
            out[k] = {"reported": v, "computed": rec["hitting"]["bad_nonzero"], "agree": bool(okk)}
            ok = ok and okk
        else:
            our = st.get(k, st.get({"E_a": "Ea", "HminusL": "HminusL"}.get(k, k)))
            # normalise key names
            alt = {"E_a": "Ea", "Z": "Z", "target": "target", "C_full": "C_full",
                   "HminusL": "HminusL", "R_phi": "R_phi", "R2": "R2",
                   "R_J": "R_J", "R_full": "R_full"}.get(k, k)
            our = st.get(alt)
            if our is None or not isinstance(v, (int, float)):
                continue
            diff = abs(float(our) - float(v))
            okk = diff <= 1e-9 * max(1.0, abs(float(v)))
            out[k] = {"reported": v, "computed_float": float(our), "abs_diff": diff, "agree": bool(okk)}
            ok = ok and okk
    out["_all_agree"] = bool(ok)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", required=True)
    ap.add_argument("--locator", default=None)
    ap.add_argument("--auto", action="store_true")
    ap.add_argument("--label", default="candidate")
    ap.add_argument("--out", default=None)
    ap.add_argument("--no-decimal", action="store_true")
    ap.add_argument("--no-dp", action="store_true")
    ap.add_argument("--all-matrices", action="store_true")
    args = ap.parse_args()
    path = Path(args.json)
    src = json.loads(path.read_text())
    if args.auto:
        mats = find_matrices(src)
        # de-duplicate matrices while keeping first locator
        seen = {}
        for loc, m in mats:
            key = json.dumps(m)
            if key not in seen:
                seen[key] = (loc, m)
        mats = [v for v in seen.values() if len(v[1]) <= 8 and len(v[1][0]) >= 3]
        if not args.all_matrices:
            # keep only plausible rank-6/n18-like or best candidates: audit all small dims
            pass
        results = []
        for i, (loc, m) in enumerate(mats):
            label = f"{args.label}::{loc}"
            try:
                rec = audit(m, label=label, do_dp=not args.no_dp,
                            do_decimal=not args.no_decimal)
            except Exception as e:
                rec = {"label": label, "locator": loc, "error": str(e)}
                results.append(rec)
                continue
            rec["locator"] = loc
            rep = extract_reported(src, loc)
            rec["reported_claims"] = rep
            rec["comparison"] = compare(rec, rep)
            results.append(rec)
        outp = OUT / (args.out or f"ptc_phase84_candidate_{args.label}.json")
        outp.write_text(json.dumps({"source_json": str(path), "results": results}, indent=1))
        print("audited", len(results), "matrices ->", outp)
        for rec in results:
            if "error" in rec:
                print("ERROR", rec["label"], rec["error"]); continue
            print(rec["label"], "n=%d rank=%d piv=%s D=%d hit_bad=%d/%d Rphi=%s" % (
                rec["n"], rec["rank"], rec["pivots"], rec["D"],
                rec["hitting"]["bad_nonzero"], rec["hitting"]["nonzero_words"],
                rec["stats_decimal70"]["R_phi"] if "stats_decimal70" in rec else rec["stats_float"]["R_phi"]))
        return
    obj = get_path(src, args.locator) if args.locator else src
    rec = audit(obj, label=args.label, do_dp=not args.no_dp, do_decimal=not args.no_decimal)
    rec["source_json"] = str(path)
    rec["locator"] = args.locator
    rec["reported_claims"] = extract_reported(src, args.locator or "")
    rec["comparison"] = compare(rec, rec["reported_claims"])
    outp = OUT / (args.out or f"ptc_phase84_candidate_{args.label}.json")
    outp.write_text(json.dumps(rec, indent=1))
    print("VERDICT:", "PASS" if rec["D_validity"]["all_valid"] and
          rec["hitting"]["bad_nonzero"] == 0 and rec["D_splits_all_equal_lex"] else "FAIL")
    print("label=%s n=%d rank=%d pivots=%s K_is_RREF=%s" % (
        args.label, rec["n"], rec["rank"], rec["pivots"], rec["K_is_RREF"]))
    print("hitting bad=%d/%d" % (rec["hitting"]["bad_nonzero"], rec["hitting"]["nonzero_words"]))
    print("D=%d splits=%s equal=%s valid=%s" % (
        rec["D"], rec["D_splits"], rec["D_splits_all_equal_lex"], rec["D_validity"]["all_valid"]))
    if "D_size_dp" in rec:
        print("DP histogram matches:", rec.get("D_weight_histogram_dp_matches_mitm"), "size_dp:", rec["D_size_dp"])
    print("R_phi float=%.16f dec70=%s" % (rec["stats_float"]["R_phi"],
          rec["stats_decimal70"]["R_phi"] if "stats_decimal70" in rec else "(skipped)"))
    print("R2 float=%.16f dec70=%s" % (rec["stats_float"]["R2"],
          rec["stats_decimal70"]["R2"] if "stats_decimal70" in rec else "(skipped)"))
    print("R_J/R_full float:", rec["stats_float"]["R_J"], rec["stats_float"]["R_full"])
    print("reported:", json.dumps(rec["reported_claims"]))
    print("comparison all agree:", rec["comparison"].get("_all_agree"))
    print("out:", outp)


if __name__ == "__main__":
    main()
