#!/usr/bin/env python3
"""Phase 88 w1: full independent validation of a candidate n9 rank3 K.

Checks (no trust in the search worker):
  * canonical RREF, rank 3, pivots, rank-3 raw basis
  * hitting bad 0/342 via 342-bit masks, vectorized scan, pure-Python scalar
    scan, and standalone own9_eval row-space scan
  * D via fast RREF free-column enumeration vs independent direct 3^9 signed
    scan; every row solves K d^T = 0 mod 7; weight histogram
  * float metrics fast9 vs own9_eval agreement
  * Decimal 50/80/120/160/200 convergence and exact R_phi/R2/R_J/R_full
  * exact global order DP over all 9! coordinate orders (partial-subsets DP)
  * exhaustive local probes around the candidate: all single-column
    replacements, single-entry edits, column shears, column sign flips,
    coordinate swaps, sparse row additions/replacements support <= 3
  * propagation: n30 candidate = n21 D7721 (+) n9 candidate additive R_phi
    and D product, improvement vs current n30 record
Writes outputs/06_validate_<tag>.json.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
import itertools
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib88 as L
import fast9 as F
import own9_eval as O

getcontext().prec = 300
OUT = HERE.parent / "outputs"
TOL = Decimal("1e-60")
N21_DEC = Decimal(
    "0.946897810168119208484079903856647386892399686778280027321620223752"
    "462405520897363758903867502413872233624681668580279713890326101415"
    "57753502405732584")
OLD_N9_DEC = Decimal(L.BASELINE_RPHI_DECIMAL_STR)


def scalar_bad(K):
    bad = 0
    for c in itertools.product(range(7), repeat=3):
        if c == (0, 0, 0):
            continue
        hit = False
        for j in range(9):
            v = sum(c[i] * K[i][j] for i in range(3)) % 7
            if v in (3, 4):
                hit = True
                break
        if not hit:
            bad += 1
    return bad


def vectorized_bad(K):
    A = np.asarray(K, dtype=np.int64) % 7
    V = (F.COEFF3.astype(np.int64) @ A) % 7
    return int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))


def vec_digits(v):
    return [v % 7, (v // 7) % 7, (v // 49) % 7]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, Decimal):
        return L.dec_to_str(o)
    return o


def local_probes(K):
    ev = L.Eval88()
    hm = ev.hm
    ALL = hm.ALL
    trans = L.transpose_masks(hm)
    base = ev.eval_K(K)[0]
    bf = base["R_phi"]
    cm = L.col_masks(hm, K)
    below = []
    res = {}

    # single-column replacements: all columns x all 343 vectors
    per_col = {}
    for j in range(9):
        u = 0
        for k in range(9):
            if k != j:
                u |= cm[k]
        U = ALL ^ u
        allowed = L.allowed_bits(trans, U)
        vs = L.bits_to_list(allowed)
        # also count vectors 0..342 explicitly tested via mask screen
        tested = 0
        feas = 0
        bestj = None
        for v in range(343):
            tested += 1
            if not ((allowed >> v) & 1):
                continue
            K2 = [row[:] for row in K]
            dig = vec_digits(v)
            for i in range(3):
                K2[i][j] = dig[i]
            rec, info = ev.eval_K(K2, check_hit=False)
            if rec is None:
                continue
            feas += 1
            if bestj is None or rec["R_phi"] < bestj:
                bestj = rec["R_phi"]
            if rec["R_phi"] < bf - 1e-12:
                below.append({"kind": "colrepl", "col": j, "v": v,
                              "R_phi": rec["R_phi"], "D": rec["D"],
                              "K": [[int(x) for x in r] for r in rec["K"]]})
        per_col[str(j)] = {"tested_vectors": tested,
                           "mark_covering_vectors": len(vs),
                           "feasible_rank3_hitting": feas,
                           "best_float": bestj}
    res["single_column_replacements"] = per_col

    # single-entry edits
    cnt = {"tested": 0, "feasible": 0}
    for i in range(3):
        for j in range(9):
            for d in range(1, 7):
                K2 = [row[:] for row in K]
                K2[i][j] = (K2[i][j] + d) % 7
                cnt["tested"] += 1
                rec, info = ev.eval_K(K2)
                if rec is not None:
                    cnt["feasible"] += 1
                    if rec["R_phi"] < bf - 1e-12:
                        below.append({"kind": "entry", "i": i, "j": j, "d": d,
                                      "R_phi": rec["R_phi"], "D": rec["D"]})
    res["single_entry_edits"] = cnt

    # column shears
    sh = {"tested": 0, "feasible": 0}
    for j in range(9):
        for k in range(9):
            if j == k:
                continue
            for a in range(1, 7):
                K2 = [row[:] for row in K]
                for i in range(3):
                    K2[i][j] = (K2[i][j] + a * K2[i][k]) % 7
                sh["tested"] += 1
                rec, info = ev.eval_K(K2)
                if rec is not None:
                    sh["feasible"] += 1
                    if rec["R_phi"] < bf - 1e-12:
                        below.append({"kind": "shear", "j": j, "k": k, "a": a,
                                      "R_phi": rec["R_phi"], "D": rec["D"]})
    res["column_shears"] = sh

    # column scalings
    sc = {"tested": 0, "feasible": 0}
    for j in range(9):
        for a in range(2, 7):
            K2 = [row[:] for row in K]
            for i in range(3):
                K2[i][j] = (K2[i][j] * a) % 7
            sc["tested"] += 1
            rec, info = ev.eval_K(K2)
            if rec is not None:
                sc["feasible"] += 1
                if rec["R_phi"] < bf - 1e-12:
                    below.append({"kind": "colscale", "j": j, "a": a,
                                  "R_phi": rec["R_phi"], "D": rec["D"]})
    res["column_scalings"] = sc

    # coordinate swaps
    sw = {"tested": 0, "feasible": 0}
    for a in range(9):
        for b in range(a + 1, 9):
            K2 = [row[:] for row in K]
            for i in range(3):
                K2[i][a], K2[i][b] = K2[i][b], K2[i][a]
            sw["tested"] += 1
            rec, info = ev.eval_K(K2)
            if rec is not None:
                sw["feasible"] += 1
                if rec["R_phi"] < bf - 1e-12:
                    below.append({"kind": "swap", "a": a, "b": b,
                                  "R_phi": rec["R_phi"], "D": rec["D"]})
    res["coordinate_swaps"] = sw

    # column sign flips
    sg = {"tested": 0, "feasible": 0, "max_abs_float_delta": 0.0}
    for mask in range(512):
        K2 = [row[:] for row in K]
        for j in range(9):
            if (mask >> j) & 1:
                for i in range(3):
                    K2[i][j] = (-K2[i][j]) % 7
        sg["tested"] += 1
        rec, info = ev.eval_K(K2)
        if rec is not None:
            sg["feasible"] += 1
            sg["max_abs_float_delta"] = max(sg["max_abs_float_delta"],
                                             abs(rec["R_phi"] - bf))
            if rec["R_phi"] < bf - 1e-12:
                below.append({"kind": "signflip", "mask": mask,
                              "R_phi": rec["R_phi"], "D": rec["D"]})
    res["column_sign_flips"] = sg

    # sparse row additions / replacements support <= 3
    supports = []
    for w in (1, 2, 3):
        for S in itertools.combinations(range(9), w):
            for vals in itertools.product(range(1, 7), repeat=w):
                supports.append((S, vals))
    sparse = {}
    for mode in ("add", "replace"):
        tested = hitting = feas = 0
        bestf = None
        for i in range(3):
            for S, vals in supports:
                K2 = [row[:] for row in K]
                if mode == "replace":
                    K2[i] = [0] * 9
                for c, val in zip(S, vals):
                    K2[i][c] = (K2[i][c] + val) % 7
                tested += 1
                union = 0
                for j in range(9):
                    v = K2[0][j] + 7 * K2[1][j] + 49 * K2[2][j]
                    union |= hm.masks[v]
                if union != ALL:
                    continue
                hitting += 1
                rec, info = ev.eval_K(K2, check_hit=False)
                if rec is None:
                    continue
                feas += 1
                if bestf is None or rec["R_phi"] < bestf:
                    bestf = rec["R_phi"]
                if rec["R_phi"] < bf - 1e-12:
                    below.append({"kind": "sparse_row_" + mode, "row": i,
                                  "support": list(S), "vals": list(vals),
                                  "R_phi": rec["R_phi"], "D": rec["D"]})
        sparse[mode] = {"tested": tested, "hitting": hitting,
                        "feasible": feas, "best_float": bestf}
    sparse["supports_per_row"] = len(supports)
    res["sparse_row_add_replace"] = sparse
    res["counts"] = dict(ev.counts)
    res["below_float_count"] = len(below)
    res["below_float"] = below[:50]
    return res, bf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--worker-file", default=None)
    ap.add_argument("--K", default=None, help="JSON matrix string")
    ap.add_argument("--skip-order", action="store_true")
    ap.add_argument("--skip-probes", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    if args.worker_file:
        with open(args.worker_file) as fh:
            d = json.load(fh)
        if "best" in d and isinstance(d["best"], dict):
            K = d["best"]["K"]
        elif "K" in d:
            K = d["K"]
        else:
            K = d["new_best"]["K"]
    elif args.K:
        K = json.loads(args.K)
    else:
        K = L.K9
    K = [[int(x) % 7 for x in r] for r in K]
    key, piv = L.rref_key(K)
    assert key is not None, "rank < 3"
    K = [[int(x) for x in r] for r in key]
    print("TAG", args.tag, "K", K, "pivots", list(piv), flush=True)

    hm = F.HittingMasks()
    bad_mask = int(hm.bad_count(K))
    bad_vec = int(vectorized_bad(K))
    bad_scalar = int(scalar_bad(K))
    bad_own, total_own, wit = O.hitting(K)
    assert bad_mask == bad_vec == bad_scalar == bad_own == 0
    assert total_own == 342
    print("hitting bad 0/342 all 4 methods", flush=True)

    Dfast, wtfast = F.build_D_rref(key, 9)
    Ddirect, wtdirect = L.direct_signed_kernel(K)
    rs_fast = sorted((tuple(int(x) for x in r), int(w))
                     for r, w in zip(Dfast, wtfast))
    rs_direct = sorted((tuple(int(x) for x in r), int(w))
                       for r, w in zip(Ddirect, wtdirect))
    assert rs_fast == rs_direct
    A = np.asarray(K, dtype=np.int16) % 7
    assert np.all((Ddirect.astype(np.int16) @ A.T) % 7 == 0)
    hist = {}
    for w in wtdirect:
        hist[str(int(w))] = hist.get(str(int(w)), 0) + 1
    D = int(len(Dfast))
    Dsha = hashlib.sha256(
        repr(sorted(tuple(int(x) for x in r) for r in Ddirect)).encode()
    ).hexdigest()
    print("D", D, "hist", hist, "sha", Dsha[:16], flush=True)

    fe = F.FastEval()
    rf = fe.eval_key(key, want_levels=True)
    ro = O.evalk(K)
    for k, kf in (("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "RJ"),
                  ("R_full", "Rfull")):
        assert abs(rf[k] - ro[kf]) < 1e-12, (k, rf[k], ro[kf])
    print("float fast", rf["R_phi"], "own", ro["R_phi"], flush=True)

    decs = {}
    for prec in (50, 80, 120, 160, 200):
        ds = L.decimal_stats(K, prec=prec)
        decs[prec] = {k: L.dec_to_str(ds[k]) for k in
                      ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z",
                       "C_full")}
    for k in ("R_phi", "R2", "R_J", "R_full"):
        a = decs[80][k]
        b = decs[200][k]
        common = 0
        for x, y in zip(a, b):
            if x != y:
                break
            common += 1
        assert common >= 75, (k, common)
    Rphi_dec = Decimal(decs[200]["R_phi"])
    delta_base = Rphi_dec - OLD_N9_DEC
    strict_lower = bool(delta_base < -TOL)
    print("Decimal200 R_phi", decs[200]["R_phi"], flush=True)
    print("delta vs phase87 n9 record", L.dec_to_str(delta_base), flush=True)

    order = None
    order_K = None
    if not args.skip_order:
        spec = importlib.util.spec_from_file_location(
            "odp88", HERE / "02c_order_dp.py")
        odp = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(odp)
        order = odp.order_dp(K, prec=80)
        opt = order["decimal_optimal_order"]
        order_K = [[row[c] for c in opt] for row in K]
        print("order DP min", order["decimal_dp_min_R_phi"][:70],
              "identity", order["identity_order_R_phi_decimal"][:70],
              "delta", order["delta_optimal_vs_identity"],
              "optimal_paths", order["optimal_count_paths"],
              "better", order["order_opt_strictly_better_than_identity"],
              flush=True)

    probes = None
    if not args.skip_probes:
        probes, _ = local_probes(K)
        print("local probes below_float", probes["below_float_count"],
              "single-col feas",
              sum(v["feasible_rank3_hitting"]
                  for v in probes["single_column_replacements"].values()),
              "sparse", probes["sparse_row_add_replace"], flush=True)

    # propagation: n30 = n21 D7721 (+) n9 candidate (block additive R_phi)
    n30_old = N21_DEC + OLD_N9_DEC
    n30_new = N21_DEC + Rphi_dec
    propagation = {
        "n30_candidate": "n21 D7721 (+) n9_candidate",
        "rank": 10,
        "D": 7721 * D,
        "n21_D7721_Decimal_R_phi": L.dec_to_str(N21_DEC),
        "n9_candidate_Decimal_R_phi": L.dec_to_str(Rphi_dec),
        "n30_additive_Decimal_R_phi": L.dec_to_str(n30_new),
        "n30_previous_record": L.dec_to_str(n30_old),
        "n30_improvement_over_previous": L.dec_to_str(n30_old - n30_new),
        "n9_improvement_over_phase87_record": L.dec_to_str(-delta_base),
        "n30_improved_vs_previous": bool(n30_new < n30_old - TOL),
        "note": ("Additive block-order formula R_phi(n21 D7721 (+) n9) = "
                 "R_phi(n21) + R_phi(n9) verified in prior phases "
                 "(phase87 w5 propagation audit 43/43 PASS)."),
    }
    out = {
        "phase": 88, "worker": "c7-pod-e/p88-w1", "tag": args.tag,
        "K_rref": K, "rank": 3, "pivots": list(piv), "n": 9,
        "hitting": {"bad_mask": bad_mask, "bad_vectorized": bad_vec,
                    "bad_scalar_pure_python": bad_scalar,
                    "bad_own_rowspace_scan": int(bad_own),
                    "total_nonzero_words": 342},
        "D": D, "D_weight_histogram": hist,
        "D_fast_vs_direct_equal": True,
        "D_sha256_sorted": Dsha,
        "float_fast": {k: rf[k] for k in
                       ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                        "target", "Z", "C_full")},
        "float_own": {k: ro[k] for k in
                      ("R_phi", "R2", "RJ", "Rfull", "Ea", "target", "Z",
                       "Cfull")},
        "trie_nodes": rf["nodes"],
        "trie_EP": rf["EP"],
        "decimal_by_prec": decs,
        "decimal200_R_phi": decs[200]["R_phi"],
        "decimal200_R2": decs[200]["R2"],
        "decimal200_R_J": decs[200]["R_J"],
        "decimal200_R_full": decs[200]["R_full"],
        "phase87_n9_record_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        "delta_vs_phase87_n9_record": L.dec_to_str(delta_base),
        "strictly_lower_than_phase87_record": strict_lower,
        "order_dp": order,
        "order_optimized_K": order_K,
        "local_probes": probes,
        "propagation_n30": propagation,
        "seconds": round(time.time() - t0, 2),
        "checks_passed": True,
    }
    path = OUT / f"06_validate_{args.tag}.json"
    path.write_text(json.dumps(clean(out), indent=1))
    print("DONE", args.tag, "strict_lower", strict_lower,
          "sec", round(time.time() - t0, 2), "->", path.name, flush=True)


if __name__ == '__main__':
    main()
