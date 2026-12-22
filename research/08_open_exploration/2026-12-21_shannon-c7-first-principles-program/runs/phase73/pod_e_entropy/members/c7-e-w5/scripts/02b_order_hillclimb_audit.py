#!/usr/bin/env python3
"""c7-e-w5 Phase 73: independent order hillclimb + audit of best order candidate.

Motivation: w3 03_order_search log reports natural -> adj .9677050396321745
(wide unchanged).  We reproduce the same deterministic steepest-descent
(adjacent swaps then all transpositions + all single-element insertions) with
our own evaluator (vectorised prefix-trie R_phi) and then audit the resulting
permuted generator K' = K[:,best_order] from scratch with 05 audit_candidate
(rank/hitting/D MITM+enum+DP/Decimal70/recursive).

If c7-e-w3/outputs/03_order_search.json exists, compare its best order and
K_permuted_RREF to ours.

Writes outputs/ptc_phase73_hillclimb_audit.json.
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
MEMBERS = ROOT.parent
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "p73_cand_audit", str(HERE / "05_audit_candidates.py"))
pa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pa)

U = al.U
LN1U = al.LN1U
INV7 = al.INV7
LN7 = math.log(7.0)
DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def phi_vec(C):
    """Vectorised phi(C): min entropy over <=7 atoms with collision prob C."""
    C = np.asarray(C, dtype=np.float64)
    best = np.full(C.shape, math.log(7.0))
    for m in range(2, 8):
        V = C - 1.0 / m
        for k in range(1, m):
            l = m - k
            bb = 1.0 / m + np.sqrt(np.maximum(V, 0.0) * l / (k * m))
            aa = 1.0 / m - np.sqrt(np.maximum(V, 0.0) * k / (l * m))
            valid = (V >= -1e-15) & (aa >= -1e-13) & (bb > 0.0)
            aa2 = np.maximum(aa, 0.0)
            H = np.zeros(C.shape)
            with np.errstate(divide="ignore", invalid="ignore"):
                H = H - np.where(bb > 0, k * bb * np.log(bb), 0.0)
                H = H - np.where(aa2 > 0, l * aa2 * np.log(aa2), 0.0)
            best = np.where(valid & (H < best), H, best)
    return best


def weight_cache(D):
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    return p, target


def rphi_fast(D, p, target, order=None):
    """Prefix-trie R_phi only (float64), vectorised phi over parent nodes."""
    if order is not None:
        D = D[:, order]
    N, n = D.shape
    gidx = np.zeros(N, dtype=np.int64)
    mass = np.array([1.0], dtype=np.float64)
    ep = 0.0
    for lev in range(n):
        cat = D[:, lev].astype(np.int64) + 1
        key = gidx * 3 + cat
        uniq, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uniq)).astype(np.float64)
        parent = (uniq // 3).astype(np.int64)
        mp = mass[parent]
        ratio = mc / mp
        Cp = np.bincount(parent, weights=ratio * ratio, minlength=len(mass)).astype(np.float64)
        C = np.clip(Cp, INV7, 1.0)
        ep += float(np.dot(mass, phi_vec(C)))
        gidx = inv.astype(np.int64)
        mass = mc
    return ep - target


def main():
    t0 = time.time()
    K = np.array(al.K21_D7317, dtype=np.int64)
    R0, piv0 = al.rref_mod7(K.tolist())
    D = al.build_D_mitm(R0, split_left=10)
    p, target = weight_cache(D)
    base_fast = rphi_fast(D, p, target)
    base_ref = al.trie_float(D)["R_phi"]
    print(f"D={len(D)} pivots={piv0} fast={base_fast:.16f} ref={base_ref:.16f} "
          f"diff={abs(base_fast-base_ref):.2e}", flush=True)

    cache = {}

    def rphi(order):
        key = tuple(int(x) for x in order)
        v = cache.get(key)
        if v is None:
            v = rphi_fast(D, p, target, order=list(key))
            cache[key] = v
        return v

    def adjacent_neighbors(order):
        for i in range(len(order) - 1):
            o = list(order)
            o[i], o[i + 1] = o[i + 1], o[i]
            yield o

    def wide_neighbors(order):
        o0 = list(order)
        n = len(o0)
        for i in range(n - 1):
            for j in range(i + 1, n):
                o = list(o0)
                o[i], o[j] = o[j], o[i]
                yield o
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                o = list(o0)
                x = o.pop(i)
                o.insert(j, x)
                if o != o0:
                    yield o

    def descend(order, nbfn, max_steps=100, tol=1e-11):
        order = list(order)
        trace = [{"order": order, "R_phi": rphi(order)}]
        steps = 0
        while steps < max_steps:
            cur = rphi(order)
            best = None
            for nb in nbfn(order):
                v = rphi(nb)
                if v < (best[0] if best else cur - tol):
                    best = (v, nb)
            if best is None:
                break
            order = best[1]
            steps += 1
            trace.append({"order": list(order), "R_phi": best[0]})
        return order, trace

    natural = list(range(21))
    t1 = time.time()
    adj_order, adj_trace = descend(natural, adjacent_neighbors)
    t_adj = time.time() - t1
    t2 = time.time()
    wide_order, wide_trace = descend(adj_order, wide_neighbors)
    t_wide = time.time() - t2
    best_order = list(wide_order)
    best_val = rphi(best_order)
    print(f"adj-> {rphi(adj_order):.16f} ({len(adj_trace)-1} steps {t_adj:.2f}s) "
          f"wide-> {best_val:.16f} ({len(wide_trace)-1} steps {t_wide:.2f}s); "
          f"evals={len(cache)}", flush=True)
    print("best_order:", best_order, flush=True)

    # optional comparison with w3 JSON if it exists
    w3_cmp = {"available": False}
    w3p = MEMBERS / "c7-e-w3" / "outputs" / "03_order_search.json"
    if w3p.exists():
        try:
            g = json.loads(w3p.read_text())
            c = g["permuted_code_candidate"]
            w3_order = [int(x) for x in c["order"]]
            Kr = al.rref_mod7(K[:, w3_order].tolist())[0]
            w3_cmp = {
                "available": True,
                "w3_best_order": w3_order,
                "orders_equal": w3_order == best_order,
                "w3_best_R_phi_float": g["hillclimb"]["best_R_phi_float"],
                "float_agrees": abs(g["hillclimb"]["best_R_phi_float"] - best_val) <= 1e-11,
                "K_rref_matches": Kr == c["K_permuted_RREF"],
                "w3_best_R_phi_decimal80": g["hillclimb"]["best_R_phi_decimal80"],
            }
        except Exception as e:
            w3_cmp = {"available": True, "error": str(e)}

    # full independent audit of K' = RREF(K[:, best_order])
    Kp_raw = K[:, best_order].tolist()
    rec, td = pa.audit_candidate(Kp_raw, "hillclimb_best_order", do_dp=True)
    # D relationship check
    Dp = al.build_D_mitm(rec["K_rref"], split_left=10)
    d_relabel_ok = al.D_sets_equal_lex(Dp, D[:, best_order])
    print(f"audit: pivots={rec['pivots']} rank={rec['rank']} D={rec['D']} "
          f"hit={rec['hitting']['bad_nonzero']}/{rec['hitting']['nonzero_words']} "
          f"splits_eq={rec['D_splits_all_equal_lex']} enum_eq={rec['D_nullspace_enum_equals_mitm_lex']} "
          f"dp_match={rec['D_weight_histogram_dp_matches_mitm']} relabel={d_relabel_ok}", flush=True)
    BASE = al.PHASE73_BASELINE_INFO["n21"]
    delta = Decimal(BASE["R_phi_decimal70"]) - td["R_phi"]
    structural = {
        "rank7": rec["rank"] == 7,
        "hitting_bad0_of_823542": bool(rec["hitting"]["bad_nonzero"] == 0 and
                                       rec["hitting"]["nonzero_words"] == 823542),
        "D_7317": rec["D"] == 7317,
        "D_splits_all_equal_lex": rec["D_splits_all_equal_lex"],
        "D_nullspace_enum_equals_mitm": rec["D_nullspace_enum_equals_mitm_lex"],
        "D_dp_histogram_matches_mitm": rec["D_weight_histogram_dp_matches_mitm"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_equals_baseline_relabel_by_order": bool(d_relabel_ok),
        "recursive_eval_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
        "fast_R_phi_agrees_trie_float": bool(abs(best_val - rec["stats_float"]["R_phi"]) <= 1e-11),
    }
    out = {
        "auditor": "c7-e-w5 (p73-w5)", "phase": 73,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "method": ("own vectorised R_phi order hillclimb (adjacent swaps then all "
                   "transpositions + all single-element insertions, deterministic "
                   "steepest descent, tol 1e-11), then full audit of RREF(K[:,order])"),
        "best_order": best_order,
        "hillclimb": {
            "natural_R_phi_fast": rphi(natural),
            "adjacent_steps": len(adj_trace) - 1,
            "adjacent_R_phi": rphi(adj_order),
            "wide_steps": len(wide_trace) - 1,
            "wide_R_phi": best_val,
            "n_unique_orders_evaluated": len(cache),
            "adjacent_trace": adj_trace,
            "wide_trace": wide_trace,
            "t_adj_sec": round(t_adj, 3), "t_wide_sec": round(t_wide, 3),
        },
        "w3_03_order_search_comparison": w3_cmp,
        "rank": rec["rank"], "pivots": rec["pivots"], "K_is_RREF": rec["K_is_RREF"],
        "K_rref": rec["K_rref"],
        "hitting": rec["hitting"],
        "D": rec["D"], "D_splits": rec["D_splits"],
        "D_splits_all_equal_lex": rec["D_splits_all_equal_lex"],
        "D_nullspace_enum_equals_mitm_lex": rec["D_nullspace_enum_equals_mitm_lex"],
        "D_weight_histogram_dp_matches_mitm": rec["D_weight_histogram_dp_matches_mitm"],
        "D_weight_histogram": rec["D_weight_histogram"],
        "D_validity": rec["D_validity"],
        "D_equals_baseline_relabel_by_order": bool(d_relabel_ok),
        "stats_float": rec["stats_float"],
        "stats_decimal70": rec["stats_decimal70"],
        "recursive_crosscheck_all_agree": rec["crosscheck_recursive"]["all_agree_1e-11"],
        "vs_baseline": {
            "baseline_R_phi_decimal70": BASE["R_phi_decimal70"],
            "candidate_R_phi_decimal70": al.dec_to_str(td["R_phi"]),
            "improvement_baseline_minus_candidate": al.dec_to_str(delta),
            "strictly_better": bool(delta > Decimal("1e-50")),
            "candidate_R_phi_le_0": bool(td["R_phi"] <= 0),
        },
        "checks_structural": structural,
        "verdict": "PASS" if all(structural.values()) else "FAIL",
        "wall_seconds": round(time.time() - t0, 3),
    }
    outp = OUT / "ptc_phase73_hillclimb_audit.json"
    outp.write_text(json.dumps(out, indent=1,
                               default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print("w3 comparison:", json.dumps(w3_cmp), flush=True)
    print("-- Decimal70 --", flush=True)
    for k in DEC_KEYS:
        print(f"  {k} = {out['stats_decimal70'][k]}", flush=True)
    print("-- float --", flush=True)
    for k in DEC_KEYS:
        print(f"  {k} = {rec['stats_float'][k]!r}", flush=True)
    print("-- structural --", json.dumps(structural), flush=True)
    print("delta vs baseline:", al.dec_to_str(delta), flush=True)
    print("VERDICT:", out["verdict"], "wall", out["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if out["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
