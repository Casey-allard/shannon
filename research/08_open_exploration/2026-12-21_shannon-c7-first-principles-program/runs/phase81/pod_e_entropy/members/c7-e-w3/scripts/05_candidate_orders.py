#!/usr/bin/env python3
"""c7-e-w3 Phase81: candidate coordinate orders for the full products

  n33 = n21(D7721) (+) n12(D153),  |D33| = 1,181,313
  n36 = n21(D7721) (+) n15(D563),  |D36| = 4,346,923

For each candidate order we evaluate the FULL materialized product D in that
order (independent float64 trie) and compare with the factor-sum prediction
R21(order_A) + R12/15(order_B) from the product-order theorem.  Candidate
families: identity, block swap, alternating/chunk interleavings, random
interleavings, internal factor alternatives (exact DP ties, transpositions,
including the n21 positions 9<->11 R2-tradeoff tie).
"""
from __future__ import annotations
import gc
import importlib
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
sys.path.insert(0, HERE)
L = importlib.import_module("00_lib")


def interleave_random(piA, piB, offsetB, seed):
    rng = np.random.default_rng(seed)
    nA, nB = len(piA), len(piB)
    posA = np.sort(rng.choice(nA + nB, nA, replace=False))
    posB = np.array([i for i in range(nA + nB) if i not in set(posA.tolist())])
    pi = [0] * (nA + nB)
    for k, p in enumerate(posA):
        pi[int(p)] = piA[k]
    for k, p in enumerate(posB):
        pi[int(p)] = offsetB + piB[k]
    return pi


def interleave_chunks(nA, nB, ca, cb, offsetB=0):
    """Alternate chunks of ca A-coords and cb B-coords (identity internal)."""
    pi = []
    a = b = 0
    while a < nA or b < nB:
        if a < nA:
            pi.extend(range(a, min(nA, a + ca)))
            a += ca
        if b < nB:
            pi.extend(range(offsetB + b, offsetB + min(nB, b + cb)))
            b += cb
    return pi


def interleave_alt(nA, nB, offsetB=0):
    pi = []
    for k in range(max(nA, nB)):
        if k < nA:
            pi.append(k)
        if k < nB:
            pi.append(offsetB + k)
    return pi


DP_ALT = {
    12: [0, 1, 8, 3, 4, 11, 10, 9, 7, 6, 5, 2],
    15: [0, 1, 2, 3, 4, 5, 6, 14, 13, 12, 11, 10, 9, 8, 7],
}


def swap(order, i, j):
    o = list(order)
    o[i], o[j] = o[j], o[i]
    return o


def run_product(name, DA, wtA, DB, wtB, candidate_orders, nB_alt):
    """candidate_orders: list of (label, piA, piB, extra note)."""
    nA, nB = DA.shape[1], DB.shape[1]
    wA = L.weights_from_wt(wtA, nA)
    wB = L.weights_from_wt(wtB, nB)
    D, wt = L.cartesian_product(DA, DB)
    w = L.weights_from_wt(wt, nA + nB)
    m = len(D)
    print(name, "D", m, "shape", D.shape, flush=True)
    # factor-level reference cache for internal orders used
    cache = {}

    def factor_pred(piA, piB):
        ka = tuple(piA)
        kb = tuple(piB)
        if ka not in cache:
            cache[ka] = L.trie_stats(DA, wtA, order=np.array(piA, dtype=int), weights=wA)
        if kb not in cache:
            cache[kb] = L.trie_stats(DB, wtB, order=np.array(piB, dtype=int), weights=wB)
        a, b = cache[ka], cache[kb]
        return {"R_phi": a["R_phi"] + b["R_phi"], "R2": a["R2"] + b["R2"],
                "R_J": a["R_J"] + b["R_J"], "R_full": a["R_full"] + b["R_full"]}

    rows = []
    # identity reference from factor additive values
    idA = list(range(nA))
    idB = list(range(nB))
    id_pred = factor_pred(idA, idB)
    id_full = None
    for label, piA, piB, note in candidate_orders:
        pi = None
        # caller may pass a full explicit order via note tuple
        if isinstance(note, dict) and "full_order" in note:
            pi = note["full_order"]
        else:
            pi = list(piA) + [nA + x for x in piB]
        if len(pi) != nA + nB or sorted(pi) != list(range(nA + nB)):
            raise ValueError("bad order " + label + ": " + str(pi))
        t = time.time()
        st = L.trie_stats(D, wt, order=np.array(pi, dtype=int), weights=w)
        dt = round(time.time() - t, 2)
        pred = factor_pred(piA, piB)
        row = {
            "label": label, "order": [int(x) for x in pi],
            "pi_A": [int(x) for x in piA], "pi_B": [int(x) for x in piB],
            "note": (note if isinstance(note, str) else ""),
            "full_direct": {k: st[k] for k in ("R_phi", "R2", "R_J", "R_full")},
            "factor_additive": pred,
            "diff_direct_minus_add": {k: st[k] - pred[k] for k in ("R_phi", "R2", "R_J", "R_full")},
            "delta_Rphi_vs_identity_factor": pred["R_phi"] - id_pred["R_phi"],
            "delta_R2_vs_identity_factor": pred["R2"] - id_pred["R2"],
            "delta_RJ_vs_identity_factor": pred["R_J"] - id_pred["R_J"],
            "seconds": dt,
        }
        if label == "identity":
            id_full = st
        rows.append(row)
        print("  %-24s Rphi direct %.15f additive %.15f dRphi %+.3e R2add %.15f RJadd %.15f (%.2fs)" %
              (label, st["R_phi"], pred["R_phi"], row["delta_Rphi_vs_identity_factor"],
               pred["R2"], pred["R_J"], dt), flush=True)
        del st
        gc.collect()
    out = {
        "name": name, "nA": nA, "nB": nB, "D": int(m),
        "identity_factor_additive": id_pred,
        "identity_full_direct": {k: id_full[k] for k in ("R_phi", "R2", "R_J", "R_full")} if id_full else None,
        "identity_full_minus_additive": {k: id_full[k] - id_pred[k] for k in ("R_phi", "R2", "R_J", "R_full")} if id_full else None,
        "candidates": rows,
    }
    # strict improvements in additive R_phi beyond 1e-9
    imps = [r for r in rows if r["delta_Rphi_vs_identity_factor"] < -1e-9]
    ties = [r for r in rows if abs(r["delta_Rphi_vs_identity_factor"]) <= 1e-9]
    out["strict_Rphi_improvements"] = [r["label"] for r in imps]
    out["Rphi_ties_within_1e-9"] = [r["label"] for r in ties]
    out["best_Rphi_order"] = min(rows, key=lambda r: r["factor_additive"]["R_phi"])["label"]
    out["best_Rphi_factor_additive"] = min(r["factor_additive"]["R_phi"] for r in rows)
    out["max_abs_direct_minus_additive_Rphi"] = max(abs(r["diff_direct_minus_add"]["R_phi"]) for r in rows)
    del D, wt, w
    gc.collect()
    return out


def main():
    t0 = time.time()
    res = {}
    D21, _ = L.D_mitm(L.K21, split=10)
    wt21 = L.signed_weight(D21)
    D12 = L.D_brute(L.K12)
    wt12 = L.signed_weight(D12)
    D15 = L.D_brute(L.K15)
    wt15 = L.signed_weight(D15)
    nA = 21
    idA = list(range(nA))
    idB12 = list(range(12))
    idB15 = list(range(15))

    # ---------- n33 candidates
    cand33 = [("identity", idA, idB12, "identity block order")]
    cand33.append(("block_swap_B_then_A", idA, idB12, {"full_order": list(range(21, 33)) + idA}))
    cand33.append(("alternating_A_B", idA, idB12, {"full_order": interleave_alt(21, 12, 21)}))
    cand33.append(("chunks_4", idA, idB12, {"full_order": interleave_chunks(21, 12, 4, 4, 21)}))
    cand33.append(("random_interleave_seed1", idA, idB12,
                   {"full_order": interleave_random(idA, idB12, 21, 810331)}))
    cand33.append(("random_interleave_seed2", idA, idB12,
                   {"full_order": interleave_random(idA, idB12, 21, 810332)}))
    cand33.append(("B_DP_alt_order", idA, DP_ALT[12], "n12 internal exact-Rphi-tie order (RJ worse)"))
    cand33.append(("B_swap_0_1", idA, swap(idB12, 0, 1), "n12 internal transposition"))
    cand33.append(("A_swap_0_1", swap(idA, 0, 1), idB12, "n21 internal transposition"))
    cand33.append(("A_swap_9_11", swap(idA, 9, 11), idB12, "n21 internal Rphi-tie / R2-lower tradeoff"))
    cand33.append(("A_swap_3_14", swap(idA, 3, 14), idB12, "n21 internal transposition"))
    res["n33"] = run_product("n33_n21_x_n12", D21, wt21, D12, wt12, cand33, 12)

    # ---------- n36 candidates
    cand36 = [("identity", idA, idB15, "identity block order")]
    cand36.append(("block_swap_B_then_A", idA, idB15, {"full_order": list(range(21, 36)) + idA}))
    cand36.append(("alternating_A_B", idA, idB15, {"full_order": interleave_alt(21, 15, 21)}))
    cand36.append(("chunks_5", idA, idB15, {"full_order": interleave_chunks(21, 15, 5, 5, 21)}))
    cand36.append(("random_interleave_seed1", idA, idB15,
                   {"full_order": interleave_random(idA, idB15, 21, 810361)}))
    cand36.append(("B_DP_alt_order", idA, DP_ALT[15], "n15 internal exact-Rphi-tie order"))
    cand36.append(("B_swap_0_1", idA, swap(idB15, 0, 1), "n15 internal transposition"))
    cand36.append(("A_swap_0_1", swap(idA, 0, 1), idB15, "n21 internal transposition"))
    cand36.append(("A_swap_9_11", swap(idA, 9, 11), idB15, "n21 internal Rphi-tie / R2-lower tradeoff"))
    res["n36"] = run_product("n36_n21_x_n15", D21, wt21, D15, wt15, cand36, 15)

    res["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "05_candidate_orders.json"), "w") as f:
        json.dump(res, f, indent=1)
    print("WROTE 05_candidate_orders.json", flush=True)


if __name__ == "__main__":
    main()
