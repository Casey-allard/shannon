#!/usr/bin/env python3
"""c7-e-w3 Phase81: exact subset DP over all n! coordinate orders for the
factors n6 (D11), n12 (D153), n15 (D563).

Key observation (order theory): for a fixed signed kernel D with probability
law p, the expected level contribution of reading coordinate j immediately
after the coordinate set S (in any order) depends only on the *set* S:
  cost_phi(S,j) = sum_blocks mass(block) * phi( sum_c (mass(block_c)/mass(block))^2 )
where blocks are the atoms of the projection on S.  Hence R_phi(order) =
sum_i cost_phi(S_i, j_i) - target, and min over all n! orders is a shortest
path on the Boolean lattice (2^n states, n 2^(n-1) transitions).

We run this independently for n6, n12, n15 and report the global optimum
order(s) and exact values, plus DP for R2 and R_J.
"""
from __future__ import annotations
import argparse
import importlib.util
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
sys.path.insert(0, HERE)
import importlib
L = importlib.import_module("00_lib")


def subset_dp(D, wt, weights=None, want=("phi", "neg", "J"), order_name="identity"):
    D = np.asarray(D)
    m, n = D.shape
    wt = np.asarray(wt, dtype=np.int64)
    if weights is None:
        weights = L.weights_from_wt(wt, n)
    p = np.asarray(weights, dtype=np.float64)
    p = p / p.sum()
    dig = (D != 0).astype(np.int32) + (D == 6).astype(np.int32)
    nmask = 1 << n
    # keys per mask, built incrementally (group identity only needs the set)
    keys = np.zeros((nmask, m), dtype=np.int32)
    for mask in range(1, nmask):
        lb = mask & (-mask)
        b = lb.bit_length() - 1
        par = mask ^ lb
        keys[mask] = keys[par] * 3 + dig[:, b]
    costs = {k: np.full((nmask, n), np.nan) for k in want}
    t0 = time.time()
    for mask in range(nmask):
        if mask == nmask - 1:
            continue
        uq, inv = np.unique(keys[mask], return_inverse=True)
        inv = inv.astype(np.int32)
        ng = len(uq)
        gm = np.bincount(inv, weights=p, minlength=ng).astype(np.float64)
        for j in range(n):
            if (mask >> j) & 1:
                continue
            ck = inv * 3 + dig[:, j]
            cm = np.bincount(ck, weights=p, minlength=ng * 3).reshape(ng, 3)
            ratio = cm / gm[:, None]
            C = np.sum(ratio * ratio, axis=1)
            Cc = np.clip(C, 1.0 / 3.0, 1.0)
            if "phi" in costs:
                costs["phi"][mask, j] = float(np.dot(gm, L.phi_float(Cc)))
            if "neg" in costs:
                costs["neg"][mask, j] = float(np.dot(gm, -np.log(Cc)))
            if "J" in costs:
                costs["J"][mask, j] = float(-math.log(float(np.dot(gm, Cc))))
    out = {"n": n, "D": int(m), "n_states": int(nmask),
           "cost_seconds": round(time.time() - t0, 3)}
    full = nmask - 1
    INF = 1e100
    for key, cost in costs.items():
        dp = np.full(nmask, INF)
        par = np.full((nmask, n), -1, dtype=np.int8)
        dp[0] = 0.0
        for mask in range(nmask):
            if not np.isfinite(dp[mask]):
                continue
            base = dp[mask]
            row = cost[mask]
            for j in range(n):
                if (mask >> j) & 1:
                    continue
                nv = mask | (1 << j)
                v = base + row[j]
                if v < dp[nv] - 1e-15:
                    dp[nv] = v
                    par[nv, j] = 1
        # reconstruct one optimal path (last coordinate j where parent + cost == dp)
        perm = []
        mask = full
        while mask:
            cand = []
            for j in range(n):
                if (mask >> j) & 1:
                    pm = mask ^ (1 << j)
                    if abs(dp[pm] + cost[pm, j] - dp[mask]) < 1e-9:
                        cand.append((j, pm))
            j, pm = sorted(cand)[0]
            perm.append(j)
            mask = pm
        perm = perm[::-1]
        out["opt_" + key] = {"order": perm, "sum_cost": float(dp[full])}
    out["cost_seconds_total"] = round(time.time() - t0, 3)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--factors", default="n6,n12,n15")
    args = ap.parse_args()
    res = {}
    facs = {
        "n6": (L.K6, "D6"),
        "n12": (L.K12, "D12"),
        "n15": (L.K15, "D15"),
    }
    for name in args.factors.split(","):
        K, _ = facs[name]
        n = np.asarray(K).shape[1]
        t = time.time()
        D = L.D_brute(K) if n <= 12 else L.D_brute(K)
        wt = L.signed_weight(D)
        w = L.weights_from_wt(wt, n)
        st_id = L.trie_stats(D, wt, order=np.arange(n), weights=w)
        print(name, "D", len(D), "identity R_phi", st_id["R_phi"], flush=True)
        dp = subset_dp(D, wt, weights=w)
        # evaluate reconstructed orders with the independent trie
        for key in (k for k in dp if k.startswith("opt_")):
            perm = dp[key]["order"]
            st = L.trie_stats(D, wt, order=np.array(perm), weights=w)
            dp[key]["trie_R_phi"] = st["R_phi"]
            dp[key]["trie_R2"] = st["R2"]
            dp[key]["trie_R_J"] = st["R_J"]
            dp[key]["trie_R_full"] = st["R_full"]
        # identity value expressed per DP metric
        target = st_id["target"]
        dp["identity_trie"] = st_id
        dp["identity_order"] = list(range(n))
        dp["seconds"] = round(time.time() - t, 2)
        res[name] = dp
        print(name, json.dumps({k: dp[k] for k in dp if k.startswith("opt_")}),
              "sec", dp["seconds"], flush=True)
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "02_order_dp.json")
    old = {}
    if os.path.exists(path):
        try:
            old = json.load(open(path))
        except Exception:
            old = {}
    old.update(res)
    with open(path, "w") as f:
        json.dump(old, f, indent=1)
    print("WROTE", path, flush=True)


if __name__ == "__main__":
    main()
