#!/usr/bin/env python3
"""Phase 86 w1: exhaustive local neighborhoods of n12 D153 baseline.

(A) Exhaustive single-column replacement: for each of 12 columns j, every
    vector v in F7^4 (including 0) is tested with exact 2400-bit hitting masks;
    every rank-4 hitting replacement subspace is evaluated exactly and cached.
(B) Exhaustive single-entry edits of canonical RREF K12: 4*12*6 = 288.
(C) Exhaustive coordinate swaps (66) / column permutations of order 2.
Any float candidate below baseline-1e-12 or in the top list is re-evaluated
with Decimal130 and compared against the converged exact baseline.
"""
from __future__ import annotations
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n12_lib86 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def vec_digits(v):
    out = []
    for _ in range(4):
        out.append(v % 7)
        v //= 7
    return out


def eval_decimal_K(K, prec=130):
    key, piv = L.rref_key(K)
    ds = L.decimal_stats(key, prec=prec)
    return {k: L.dec_to_str(ds[k]) for k in ("R_phi", "R2", "R_J", "R_full")}


def main():
    t0 = time.time()
    ev = L.Eval86()
    K = L.K12
    base_rec = ev.eval_K(K)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL130)
    cm = L.col_masks(ev.hm, K)
    ALL = ev.hm.ALL
    top = []  # (R_phi, D, key, meta)

    def add_top(rec, meta):
        top.append((rec["R_phi"], rec["D"], rec["K"], rec, meta))
        if len(top) > 400:
            top.sort(key=lambda x: x[0])
            del top[300:]

    per_col = {}
    strict_lower_float = []
    print("BASE", base_rec["R_phi"], "D", base_rec["D"], flush=True)
    # (A) exhaustive single-column replacement
    for j in range(12):
        tc = time.time()
        u = 0
        for k in range(12):
            if k != j:
                u |= cm[k]
        U = ALL ^ u
        unc = U.bit_count()
        tested = 0
        feasible = 0
        bestj = None
        belowj = 0
        for v in range(0, 7 ** 4):
            if (ev.hm.masks[v] & U) != U:
                continue
            tested += 1
            K2 = [row[:] for row in K]
            digs = vec_digits(v)
            for i in range(4):
                K2[i][j] = digs[i]
            rec, info = ev.eval_K(K2)
            if rec is None:
                continue
            feasible += 1
            add_top(rec, {"kind": "colrepl", "col": j, "v": v})
            if bestj is None or rec["R_phi"] < bestj["R_phi"]:
                bestj = rec
            if rec["R_phi"] < base_rec["R_phi"] - 1e-12:
                strict_lower_float.append((rec, {"kind": "colrepl", "col": j, "v": v}))
                belowj += 1
        per_col[str(j)] = {
            "uncovered_before_replacement": int(unc),
            "mask_covering_vectors": int(tested),
            "exact_feasible_rank4_hitting": int(feasible),
            "float_below_baseline_by_1e-12": int(belowj),
            "best_float_Rphi_this_col": (bestj["R_phi"] if bestj else None),
            "best_D_this_col": (bestj["D"] if bestj else None),
            "seconds": round(time.time() - tc, 2),
        }
        print("COL", j, per_col[str(j)], flush=True)
    print("(A) done", round(time.time() - t0, 2), "counts", ev.counts, flush=True)
    evA = dict(ev.counts)

    # (B) exhaustive single-entry edits of canonical RREF
    t1 = time.time()
    nB = 0
    feasB = 0
    for i in range(4):
        for j in range(12):
            for d in range(1, 7):
                K2 = [row[:] for row in K]
                K2[i][j] = (K2[i][j] + d) % 7
                nB += 1
                rec, info = ev.eval_K(K2)
                if rec is None:
                    continue
                feasB += 1
                add_top(rec, {"kind": "entry", "row": i, "col": j, "delta": d})
                if rec["R_phi"] < base_rec["R_phi"] - 1e-12:
                    strict_lower_float.append((rec, {"kind": "entry", "row": i, "col": j, "delta": d}))
    print("(B) edits", nB, "feasible", feasB, "sec", round(time.time() - t1, 2), flush=True)
    evB = dict(ev.counts)

    # (C) exhaustive coordinate swaps (66)
    t2 = time.time()
    nC = 0
    feasC = 0
    bestC = None
    for a in range(12):
        for b in range(a + 1, 12):
            K2 = [row[:] for row in K]
            for i in range(4):
                K2[i][a], K2[i][b] = K2[i][b], K2[i][a]
            nC += 1
            rec, info = ev.eval_K(K2)
            if rec is None:
                continue
            feasC += 1
            add_top(rec, {"kind": "swap", "a": a, "b": b})
            if bestC is None or rec["R_phi"] < bestC["R_phi"]:
                bestC = rec
            if rec["R_phi"] < base_rec["R_phi"] - 1e-12:
                strict_lower_float.append((rec, {"kind": "swap", "a": a, "b": b}))
    print("(C) swaps", nC, "feasible", feasC, "best", bestC["R_phi"] if bestC else None,
          "sec", round(time.time() - t2, 2), flush=True)
    evC = dict(ev.counts)

    # decimal audit of top distinct candidates
    top.sort(key=lambda x: x[0])
    seen = set()
    checks = []
    for rf, D, key, rec, meta in top:
        if key in seen:
            continue
        seen.add(key)
        if len(checks) >= 20:
            break
        ds = L.decimal_stats(key, prec=130)
        delta = ds["R_phi"] - base_dec
        checks.append({
            "kind": meta.get("kind"), "meta": meta,
            "R_phi_float": rf, "D": D,
            "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
            "delta_vs_baseline_decimal": L.dec_to_str(delta),
            "strictly_lower_than_baseline": bool(delta < 0),
            "strictly_lower_delta_gt_1e-60": bool(delta < Decimal("-1e-60")),
            "K": [[int(x) for x in row] for row in key],
        })
        print("CHECK", len(checks), meta, "float", rf, "D", D,
              "delta_str", L.dec_to_str(delta)[:60], flush=True)

    new_best_checks = []
    for rec, meta in strict_lower_float:
        ds = L.decimal_stats(rec["K"], prec=130)
        delta = ds["R_phi"] - base_dec
        new_best_checks.append({
            "kind": meta.get("kind"), "meta": meta, "R_phi_float": rec["R_phi"],
            "D": rec["D"], "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
            "delta_vs_baseline_decimal": L.dec_to_str(delta),
            "strictly_lower_than_baseline": bool(delta < 0),
            "K": [[int(x) for x in row] for row in rec["K"]],
        })
        print("LOWERFLOAT", meta, rec["R_phi"], "delta", L.dec_to_str(delta)[:60], flush=True)

    best_dec = min([base_dec] + [Decimal(c["R_phi_decimal"]) for c in checks]
                   + [Decimal(c["R_phi_decimal"]) for c in new_best_checks])
    res = {
        "phase": 86, "worker": "c7-pod-e/p86-w1",
        "K_baseline": K,
        "baseline": L.sanitize(base_rec),
        "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL130,
        "per_col": per_col,
        "A_counts": evA, "B_counts": evB, "C_counts": evC,
        "B_summary": {"edits": nB, "feasible": feasB},
        "C_summary": {"swaps": nC, "feasible": feasC,
                      "best_float_R_phi": (bestC["R_phi"] if bestC else None),
                      "best_D": (bestC["D"] if bestC else None)},
        "strict_lower_float_count": len(strict_lower_float),
        "top_decimal_checks": checks,
        "lower_float_decimal_checks": new_best_checks,
        "any_strict_decimal_lower": bool(any(c["strictly_lower_than_baseline"] for c in checks + new_best_checks)),
        "any_float_below_baseline_1e-12": bool(strict_lower_float),
        "best_decimal_R_phi": L.dec_to_str(best_dec),
        "best_decimal_R_phi_is_baseline": bool(best_dec == base_dec),
        "seconds": round(time.time() - t0, 2),
    }
    (OUT / "02_colrepl.json").write_text(json.dumps(res, indent=1))
    print("DONE", json.dumps({k: res[k] for k in [
        "A_counts", "B_summary", "C_summary", "strict_lower_float_count",
        "any_strict_decimal_lower", "any_float_below_baseline_1e-12",
        "best_decimal_R_phi_is_baseline", "seconds"]}, indent=1), flush=True)


if __name__ == "__main__":
    main()
