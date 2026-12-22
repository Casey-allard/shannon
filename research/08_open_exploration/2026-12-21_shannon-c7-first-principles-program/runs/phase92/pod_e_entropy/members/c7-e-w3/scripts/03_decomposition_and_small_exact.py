#!/usr/bin/env python3
"""03: prefix-set cost decomposition: formal test on full n21 D7721 sample
permutations, and exact small-n tests (n6 exhaustive 720 orders; n9, n12
independent subset DP).

Definitions.  D subset {-1,0,1}^n, p(d)=u^{wt(d)}/Z, u=1/(2cos(pi/7)).
For an order pi=(j_1,...,j_n) and prefix S_{i-1}={j_1,...,j_{i-1}}, the
atoms of S_{i-1} are the blocks B of rows equal on S_{i-1}; gm=mass(B),
cm_c=mass{d in B: d_{j_i}=c}, q_c=cm_c/gm, C_B=sum_c q_c^2.  Then
  cost_phi(S,j)=sum_B gm phi(C_B)
  cost_R2(S,j) =sum_B gm (-ln C_B)
  cost_RJ(S,j) =-ln( sum_B gm C_B )
and R_phi(pi)=sum_i cost_phi(S_{i-1},j_i)-target, similarly R2, RJ.
Proof: the prefix state is exactly the partition into S_{i-1}-atoms; the
conditional law of d_{j_i} given the block depends only on the block (hence
only on S_{i-1}, j_i); masses are sums of p; expectation of the level
functional is linear in the block masses.  The target E[wt]ln(1/u) and
R_full=-ln(sum p^2)-target depend only on p, not on orders.  Valid because
the coordinate alphabets are ternary (C_B in [1/3,1]); phi is evaluated on
[1/3,1] (phi(C)=minimum Shannon entropy of a distribution on 7 symbols with
collision C, its extremiser is two-valued with support m<=3).
"""
import itertools, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib92 as L
OUT = os.path.join(os.path.dirname(HERE), "outputs")
CHECKS = []

def chk(name, ok, detail=None):
    CHECKS.append({"check": name, "ok": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name + ("" if detail is None else " " + str(detail)), flush=True)
    return bool(ok)

K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
K9 = [[1, 0, 0, 5, 5, 4, 4, 0, 4], [0, 1, 0, 0, 0, 2, 0, 0, 3], [0, 0, 1, 0, 4, 4, 0, 5, 2]]
K12 = [[1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
       [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
       [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
       [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]]

def build(K):
    D, wt = L.mitm_D(np.array(K, dtype=np.int64), split=len(K[0]) // 2)
    w = L.weights_from_wt(wt); Z = float(w.sum()); p = w / Z
    return D, wt, p, float(np.dot(p, wt) * math.log(1.0 / L.U1))

def cost_fn(D, p, mask, j, n, phi_cache):
    """(cost_phi,cost_R2,cost_RJ) for appending j after prefix set mask."""
    D = np.asarray(D)
    m = len(D)
    if mask:
        key = np.zeros(m, dtype=np.int64)
        for b in range(n):
            if (mask >> b) & 1:
                key = key * 3 + (D[:, b].astype(np.int64) + 1)
        uk, inv = np.unique(key, return_inverse=True)
        ng = len(uk)
    else:
        inv = np.zeros(m, dtype=np.int64); ng = 1
    gm = np.bincount(inv, weights=p, minlength=ng).astype(np.float64)
    ck = inv * 3 + (D[:, j].astype(np.int64) + 1)
    cm = np.bincount(ck, weights=p, minlength=3 * ng).reshape(ng, 3).astype(np.float64)
    ratio = cm / gm[:, None]
    C = np.sum(ratio * ratio, axis=1)
    assert np.all(C >= 1.0 / 3.0 - 1e-12) and np.all(C <= 1.0 + 1e-12)
    phis = np.empty(ng)
    for ii, c in enumerate(np.clip(C, 1.0 / 3.0, 1.0).tolist()):
        v = phi_cache.get(c)
        if v is None:
            v = L.phi_float(c); phi_cache[c] = v
        phis[ii] = v
    return (float(np.dot(gm, phis)), float(np.dot(gm, -np.log(C))),
            float(-math.log(float(np.dot(gm, C)))))

def evaluate_order(D, wt, p, target, order, phi_cache):
    """Return per-level costs and totals purely from the prefix cost table."""
    n = D.shape[1]
    mask = 0
    cp = c2 = cj = 0.0
    levels = []
    for j in order:
        a, b, c = cost_fn(D, p, mask, j, n, phi_cache)
        levels.append((a, b, c)); cp += a; c2 += b; cj += c
        mask |= 1 << j
    return {"R_phi": cp - target, "R2": c2 - target, "R_J": cj - target,
            "levels": levels}

def subset_dp(D, wt, p, target, collect_orders=False):
    n = D.shape[1]
    nmask = 1 << n
    digs = (D.astype(np.int64) + 1).astype(np.int32)
    phi_cache = {}
    # keys per mask built incrementally (int64 since 3^12 fits easily; n<=12 here)
    keys = np.zeros((nmask, len(D)), dtype=np.int64)
    for mask in range(1, nmask):
        lb = mask & (-mask); b = lb.bit_length() - 1
        keys[mask] = keys[mask ^ lb] * 3 + digs[:, b]
    costs = {k: np.full((nmask, n), np.nan) for k in ("phi", "r2", "rj")}
    for mask in range(nmask):
        if mask == nmask - 1:
            continue
        uk, inv = np.unique(keys[mask], return_inverse=True)
        ng = len(uk)
        gm = np.bincount(inv, weights=p, minlength=ng).astype(np.float64)
        for j in range(n):
            if (mask >> j) & 1:
                continue
            ck = inv * 3 + digs[:, j]
            cm = np.bincount(ck, weights=p, minlength=3 * ng).reshape(ng, 3).astype(np.float64)
            ratio = cm / gm[:, None]
            C = np.sum(ratio * ratio, axis=1)
            Cc = np.clip(C, 1.0 / 3.0, 1.0)
            phis = np.array([phi_cache.setdefault(float(c), L.phi_float(float(c))) for c in Cc.tolist()])
            costs["phi"][mask, j] = float(np.dot(gm, phis))
            costs["r2"][mask, j] = float(np.dot(gm, -np.log(Cc)))
            costs["rj"][mask, j] = float(-math.log(float(np.dot(gm, Cc))))
    res = {}
    full = nmask - 1
    for key in ("phi", "r2", "rj"):
        cost = costs[key]
        dp = np.full(nmask, np.inf); dp[0] = 0.0
        for mask in range(nmask):
            base = dp[mask]
            if not np.isfinite(base):
                continue
            for j in range(n):
                if (mask >> j) & 1:
                    continue
                nv = mask | (1 << j)
                v = base + cost[mask, j]
                if v < dp[nv]:
                    dp[nv] = v
        # count optimal paths (tolerance 1e-11; verified stable vs 1e-10)
        tol = 1e-11
        cnt = np.zeros(nmask, dtype=object); cnt[0] = 1
        for mask in range(nmask):
            if cnt[mask] == 0:
                continue
            for j in range(n):
                if (mask >> j) & 1:
                    continue
                nv = mask | (1 << j)
                if dp[mask] + cost[mask, j] <= dp[nv] + tol:
                    cnt[nv] += cnt[mask]
        # lexicographically smallest optimal path via backward dp
        F = np.full(nmask, np.inf); F[full] = 0.0
        for mask in range(full - 1, -1, -1):
            best = np.inf
            for j in range(n):
                if (mask >> j) & 1:
                    continue
                v = cost[mask, j] + F[mask | (1 << j)]
                if v < best:
                    best = v
            F[mask] = best
        order = []; mask = 0
        if collect_orders:
            while mask != full:
                for j in range(n):
                    if (mask >> j) & 1:
                        continue
                    nv = mask | (1 << j)
                    if abs(dp[mask] + cost[mask, j] + F[nv] - dp[full]) <= 1e-9:
                        order.append(j); mask = nv; break
                else:
                    raise RuntimeError("no tight edge")
        res[key] = {"opt_cost": float(dp[full]), "R": float(dp[full] - target),
                    "n_optimal_orders": int(cnt[full]),
                    "lex_optimal_order": order if collect_orders else None}
    return res, costs

def main():
    t0 = time.time()
    out = {"phase": 92, "member": "c7-e-w3",
           "script": "03_decomposition_and_small_exact.py"}

    # ---------------- full n21 D7721 decomposition on sample orders ---------
    K = np.array(L.K21, dtype=np.int64)
    D, wt = L.mitm_D(K, split=10)
    w = L.weights_from_wt(wt); Z = float(w.sum()); p = w / Z
    target = float(np.dot(p, wt) * math.log(1.0 / L.U1))
    rng = np.random.default_rng(9203)
    orders = {"identity": list(range(21)),
              "reverse": list(range(20, -1, -1)),
              "tail_swap": [0,1,2,3,4,5,6,7,8,9,10,11,13,12,19,20,14,15,16,17,18],
              "prefix_swap": [0,1,2,3,4,5,6,7,8,9,10,12,11,13,14,15,16,17,18,19,20],
              "rotate": [7,8,9,10,11,12,13,14,15,16,17,18,19,20,0,1,2,3,4,5,6]}
    for t in range(6):
        orders["random_%d" % t] = [int(x) for x in rng.permutation(21)]
    phi_cache = {}
    rows = []
    maxdiff = 0.0
    for name, order in orders.items():
        tr = L.trie_direct(D, p, order=np.array(order))
        ev = evaluate_order(D, wt, p, target, order, phi_cache)
        d = {k: abs(ev[k] - float(tr[k])) for k in ("R_phi", "R2", "R_J")}
        maxdiff = max(maxdiff, max(d.values()))
        # per-level check
        lv = max(max(abs(ev["levels"][i][0] - tr["Ephi_levels"][i]),
                     abs(ev["levels"][i][1] - tr["EL_levels"][i]),
                     abs(ev["levels"][i][2] - (-math.log(tr["EC"][i])))) for i in range(21))
        rows.append({"name": name, "order": order,
                     "table": {k: ev[k] for k in ("R_phi", "R2", "R_J")},
                     "trie": {k: float(tr[k]) for k in ("R_phi", "R2", "R_J", "R_full")},
                     "absdiff": d, "max_level_absdiff": lv})
        print(name, "Rphi", ev["R_phi"], "absdiff", d, "leveldiff", lv, flush=True)
    chk("n21_decomposition_11_orders_max_absdiff_lt_1e-11", maxdiff < 1e-11,
        {"max_absdiff": maxdiff, "n_orders": len(orders)})
    chk("n21_per_level_table_equals_direct_level_lt_1e-12",
        max(r["max_level_absdiff"] for r in rows) < 1e-12,
        {"max_level_absdiff": max(r["max_level_absdiff"] for r in rows)})
    rfs = {r["trie"]["R_full"] for r in rows}
    chk("n21_Rfull_order_invariant", len(rfs) == 1, {"values": list(rfs)[:2]})
    out["n21_sample_orders"] = rows

    # prefix-set identity: two different internal orders of the same set S
    # followed by same j produce identical level cost
    S = [0, 1, 2, 3, 4]
    j = 5
    mask = sum(1 << x for x in S)
    c0 = cost_fn(D, p, mask, j, 21, phi_cache)
    c1 = cost_fn(D, p, mask, j, 21, phi_cache)
    # direct: evaluate tries for two orders sharing prefix set, and read level 5
    trA = L.trie_direct(D, p, order=np.array([0,1,2,3,4,5] + [6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]))
    trB = L.trie_direct(D, p, order=np.array([4,3,2,1,0,5] + [6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]))
    same = (abs(trA["Ephi_levels"][5] - trB["Ephi_levels"][5]) < 1e-12 and
            abs(trA["EL_levels"][5] - trB["EL_levels"][5]) < 1e-12 and
            abs(trA["EC"][5] - trB["EC"][5]) < 1e-12)
    chk("same_prefix_set_same_level_costs", same and c0[0] == c1[0],
        {"Ephi_level5": trA["Ephi_levels"][5], "table": c0[0]})

    # ---------------- small-n exact tests -------------------------------------
    small = {}
    # n6 exhaustive all 720 orders
    D6, wt6, p6, target6 = build(K6)
    n6 = 6
    phi6 = {}
    all_orders = list(itertools.permutations(range(n6)))
    vals = []
    tot6 = {"phi": 0.0, "r2": 0.0, "rj": 0.0}
    best = {k: (1e9, None) for k in tot6}
    cnt_best = {k: 0 for k in tot6}
    for perm in all_orders:
        ev = evaluate_order(D6, wt6, p6, target6, perm, phi6)
        for k, kk in (("phi", "R_phi"), ("r2", "R2"), ("rj", "R_J")):
            v = ev[kk]
            if v < best[k][0] - 1e-12:
                best[k] = (v, list(perm)); cnt_best[k] = 1
            elif abs(v - best[k][0]) <= 1e-12:
                cnt_best[k] += 1
    dp6, _ = subset_dp(D6, wt6, p6, target6, collect_orders=True)
    chk("n6_720_orders_exhaustive_match_DP_phi",
        abs(best["phi"][0] - dp6["phi"]["R"]) < 1e-10 and
        cnt_best["phi"] == dp6["phi"]["n_optimal_orders"],
        {"brute_opt": best["phi"][0], "dp_opt": dp6["phi"]["R"],
         "brute_n_opt": cnt_best["phi"], "dp_n_opt": dp6["phi"]["n_optimal_orders"]})
    chk("n6_720_orders_exhaustive_match_DP_R2_RJ",
        abs(best["r2"][0] - dp6["r2"]["R"]) < 1e-10 and
        abs(best["rj"][0] - dp6["rj"]["R"]) < 1e-10,
        {"R2": [best["r2"][0], dp6["r2"]["R"]], "RJ": [best["rj"][0], dp6["rj"]["R"]]})
    small["n6"] = {"D": int(len(D6)), "n_orders_exhaustive": len(all_orders),
                   "brute_opt": {k: best[k][0] for k in best},
                   "brute_n_opt": cnt_best, "dp": dp6,
                   "identity": {k: evaluate_order(D6, wt6, p6, target6, tuple(range(6)), phi6)[k]
                                for k in ("R_phi", "R2", "R_J")},
                   "opt_orders": {k: best[k][1] for k in best}}
    print("n6 done", small["n6"]["dp"]["phi"], flush=True)

    # n9 DP
    D9, wt9, p9, target9 = build(K9)
    dp9, _ = subset_dp(D9, wt9, p9, target9, collect_orders=True)
    id9 = evaluate_order(D9, wt9, p9, target9, tuple(range(9)), {})
    chk("n9_DP_identity_is_Rphi_optimum",
        abs(dp9["phi"]["R"] - id9["R_phi"]) < 1e-10,
        {"dp": dp9["phi"]["R"], "identity": id9["R_phi"],
         "n_opt": dp9["phi"]["n_optimal_orders"]})
    small["n9"] = {"D": int(len(D9)), "n_states": 512, "dp": dp9,
                   "identity": {k: id9[k] for k in ("R_phi", "R2", "R_J")}}
    print("n9 done", dp9["phi"], flush=True)

    # n12 DP (must reproduce independent Phase86 optimum .5590882802896152...)
    D12, wt12, p12, target12 = build(K12)
    dp12, _ = subset_dp(D12, wt12, p12, target12, collect_orders=True)
    id12 = evaluate_order(D12, wt12, p12, target12, tuple(range(12)), {})
    chk("n12_DP_reproduces_optimum_0.5590882802896152",
        abs(dp12["phi"]["R"] - 0.559088280289615205663) < 1e-10 and
        abs(id12["R_phi"] - dp12["phi"]["R"]) < 1e-10,
        {"dp": dp12["phi"]["R"], "identity": id12["R_phi"],
         "n_opt_orders": dp12["phi"]["n_optimal_orders"]})
    chk("n12_DP_opt_order_count_matches_25920",
        dp12["phi"]["n_optimal_orders"] == 25920,
        {"n_opt": dp12["phi"]["n_optimal_orders"]})
    small["n12"] = {"D": int(len(D12)), "n_states": 4096, "dp": dp12,
                    "identity": {k: id12[k] for k in ("R_phi", "R2", "R_J")}}
    print("n12 done", dp12["phi"], dp12["r2"], dp12["rj"], flush=True)
    chk("n12_identity_not_R2_or_RJ_optimal",
        dp12["r2"]["R"] < id12["R2"] - 1e-3 and dp12["rj"]["R"] < id12["R_J"] - 1e-3,
        {"R2dp": dp12["r2"]["R"], "R2id": id12["R2"],
         "RJdp": dp12["rj"]["R"], "RJid": id12["R_J"]})
    out["small_n"] = small
    out["checks_total"] = len(CHECKS)
    out["checks_passed"] = sum(1 for c in CHECKS if c["ok"])
    out["all_checks_ok"] = all(c["ok"] for c in CHECKS)
    out["checks"] = CHECKS
    out["seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "03_decomposition_and_small_exact.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("CHECKS %d/%d all_ok=%s seconds=%.1f" % (out["checks_passed"], len(CHECKS),
          out["all_checks_ok"], time.time() - t0))
    if not out["all_checks_ok"]:
        raise SystemExit(1)

if __name__ == "__main__":
    main()
