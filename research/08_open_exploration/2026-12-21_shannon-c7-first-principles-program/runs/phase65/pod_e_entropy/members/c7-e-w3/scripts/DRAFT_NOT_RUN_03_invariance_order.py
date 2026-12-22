#!/usr/bin/env python3
"""Phase-65 c7-e-w3: symmetry / invariance / D-determination experiments and
independent order search for K15_0 = D153 (+) line.

  A. GL(5,7) row changes: same row space, same D, same metrics
  B. sign flips of columns (sigma in {+-1}^15): D relabels sign-equivariantly;
     all metrics (incl. sequential) invariant
  C. non-sign column scalings: hitting/D not invariant (symmetry group is
     monomial with signs only)
  D. coordinate permutations: D relabels, Z/Ea/target/Cfull/Rfull/H-L invariant,
     R2/Rphi/RJ order-dependent; product-measure interleaving invariance:
     R(K15, pi) = R(D153, pi|_D12) + R(line) for every pi in S_15
  E. D determines K: span(D)=K^perp (dim 10), (span D)^perp = K (RREF equal)
  F. order search on D153 block (S_12): all 66 transpositions, 5000 random
     permutations, multi-start hill climbing, SA; compare with baseline.

Outputs: outputs/03_invariance_order.json, outputs/03_run.log
"""
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from w3_lib import (  # noqa: E402
    P, U1, LN1U, mitm_D, trie_metrics, trie_metrics_dec, make_order_evaluator,
    rref_gf7, rank_gf7, nullspace_gf7, rowspace_basis,
)

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
L3 = [1, 2, 3]
K15 = [r + [0, 0, 0] for r in K12] + [[0] * 12 + L3]
N = 15


def all_codeword_values(K):
    K = np.array(K, dtype=np.int64) % P
    r = len(K)
    idx = np.arange(P ** r, dtype=np.int64)
    coeff = np.zeros((len(idx), r), dtype=np.int64)
    z = idx.copy()
    for j in range(r - 1, -1, -1):
        coeff[:, j] = z % P
        z //= P
    nz = np.any(coeff != 0, axis=1)
    V = (coeff[nz] @ K) % P
    return V


def hitting_bad(K):
    V = all_codeword_values(K)
    return int(np.sum(~np.any((V == 3) | (V == 4), axis=1))), len(V)


def permute_K(K, perm):
    return [[row[perm[j]] for j in range(len(perm))] for row in K]


def unpermute_D(Dp, perm):
    """Map d' in D(K[:,perm]) back to the original coordinate labelling:
    d_orig[perm[j]] = d'[j]."""
    out = np.zeros_like(Dp)
    for j, pj in enumerate(perm):
        out[:, pj] = Dp[:, j]
    return out


def set_of_rows(A):
    return set(map(tuple, np.asarray(A).tolist()))


def metric_deltas(a, b):
    return {k: a[k] - b[k] for k in ["R2", "R_phi", "R_J", "R_full", "HminusL", "Z", "Ea", "target", "C_full"]}


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261221)
    out = {"member": "c7-e-w3", "phase": 65, "K": K15, "K12": K12, "line": L3}
    D = mitm_D(K15)
    Dset = set_of_rows(D)
    D12 = mitm_D(K12)
    D3 = mitm_D([L3])
    base = trie_metrics(D)
    base_D12 = trie_metrics(D12)
    base_D3 = trie_metrics(D3)
    out["baseline"] = {k: base[k] for k in ["R2", "R_phi", "R_J", "R_full", "HminusL", "Z", "Ea", "target", "C_full"]}
    out["baseline"]["D_size"] = int(len(D))
    out["factor_D12"] = {k: base_D12[k] for k in ["R2", "R_phi", "R_J", "R_full", "HminusL", "Z", "Ea", "target", "C_full"]}
    out["factor_D3"] = {k: base_D3[k] for k in ["R2", "R_phi", "R_J", "R_full", "HminusL", "Z", "Ea", "target", "C_full"]}
    log("baseline K15 Rphi", repr(base["R_phi"]), "R2", repr(base["R2"]))
    log("baseline D12 Rphi", repr(base_D12["R_phi"]), "D3 Rphi", repr(base_D3["R_phi"]))

    # =====================================================================
    # A. GL(5,7) row operations
    # =====================================================================
    A_res = []
    r15, _ = rref_gf7(K15, N)
    for t in range(5):
        while True:
            U = rng.integers(0, P, size=(5, 5))
            if rank_gf7(U.tolist(), 5) == 5:
                break
        Kp = (U @ np.array(K15, dtype=np.int64)) % P
        Rp, pivp = rref_gf7(Kp.tolist(), N)
        bad, tot = hitting_bad(Kp.tolist())
        Dp = mitm_D(Kp.tolist())
        A_res.append({
            "U": U.tolist(), "rref_equals_K_rref": bool(Rp == r15), "rank": len(pivp),
            "hitting_bad": bad, "D_equals_D_K15": bool(set_of_rows(Dp) == Dset),
            "D_size": int(len(Dp)),
        })
    out["A_row_GL"] = {"samples": A_res, "all_pass": all(
        x["rref_equals_K_rref"] and x["rank"] == 5 and x["hitting_bad"] == 0 and x["D_equals_D_K15"] for x in A_res)}
    log("A GL row invariance all_pass", out["A_row_GL"]["all_pass"])

    # =====================================================================
    # B. sign flips of columns
    # =====================================================================
    B_res = []
    Karr = np.array(K15, dtype=np.int64)
    for t in range(5):
        sigma = rng.choice([1, -1], size=N).astype(np.int64)
        Ks = (Karr * sigma[None, :]) % P
        Rs, pivs = rref_gf7(Ks.tolist(), N)
        bad, tot = hitting_bad(Ks.tolist())
        Ds = mitm_D(Ks.tolist())
        expected = np.array(sorted(set_of_rows(sigma[None, :] * D)))
        got = np.array(sorted(set_of_rows(Ds)))
        D_ok = expected.shape == got.shape and bool(np.array_equal(expected, got))
        ms = trie_metrics(Ds)
        deltas = metric_deltas(ms, base)
        B_res.append({
            "sigma": sigma.tolist(), "rank": len(pivs), "hitting_bad": bad,
            "D_sign_relabel_verified": D_ok, "D_size": int(len(Ds)),
            "metric_deltas_signflip_minus_base": deltas,
            "max_abs_metric_delta": max(abs(v) for v in deltas.values()),
        })
    out["B_sign_flips"] = {"samples": B_res,
                           "all_pass": all(x["rank"] == 5 and x["hitting_bad"] == 0 and x["D_sign_relabel_verified"]
                                           and x["max_abs_metric_delta"] < 1e-12 for x in B_res)}
    log("B sign flips all_pass", out["B_sign_flips"]["all_pass"],
        "max delta", max(x["max_abs_metric_delta"] for x in B_res))

    # =====================================================================
    # C. non-sign column scalings: not a symmetry of the box / hitting target
    # =====================================================================
    C_res = []
    for (j, lam) in [(0, 2), (1, 2), (2, 2), (4, 2), (5, 2), (12, 2), (0, 3), (11, 3), (13, 5)]:
        Ks = Karr.copy()
        Ks[:, j] = (lam * Ks[:, j]) % P
        rk = rank_gf7(Ks.tolist(), N)
        bad, tot = hitting_bad(Ks.tolist())
        Ds = mitm_D(Ks.tolist())
        C_res.append({"column": j, "scalar": lam, "rank": rk, "hitting_bad": bad,
                      "D_size": int(len(Ds))})
    out["C_non_sign_scalings"] = {
        "samples": C_res,
        "all_hit_invariant": all(x["hitting_bad"] == 0 for x in C_res),
        "all_D_size_preserved": all(x["D_size"] == 459 for x in C_res),
        "note": "column scaling by lambda not in {+1,-1} maps {3,4} and the box {0,+-1} to other sets; sampled scalings change bad/D",
    }
    log("C non-sign scalings:", [(x["column"], x["scalar"], x["hitting_bad"], x["D_size"]) for x in C_res])

    # =====================================================================
    # D. coordinate permutations
    # =====================================================================
    structured = {
        "identity": list(range(N)),
        "reverse": list(range(N - 1, -1, -1)),
        "line_block_first": list(range(12, 15)) + list(range(12)),
        "line_block_interleave_preserve_order": [0, 1, 2, 3, 4, 12, 5, 6, 7, 8, 9, 13, 10, 11, 14],
        "line_coords_swapped_only": list(range(12)) + [13, 12, 14],
        "swap_D12_coords_0_1": [1, 0] + list(range(2, 15)),
        "cyclic_shift_D12_by_1": list(range(1, 12)) + [0] + list(range(12, 15)),
        "reverse_D12_only": list(range(11, -1, -1)) + list(range(12, 15)),
        "swap_0_6": [6, 1, 2, 3, 4, 5, 0, 7, 8, 9, 10, 11, 12, 13, 14],
    }
    D_res = []
    for name, perm in structured.items():
        Kp = permute_K(K15, perm)
        rk = rank_gf7(Kp, N)
        bad, tot = hitting_bad(Kp)
        Dp = mitm_D(Kp)
        back = unpermute_D(Dp, perm)
        D_relabel_ok = bool(set_of_rows(back) == Dset)
        mm = trie_metrics(D, order=perm)
        # direct evaluation from the permuted code
        mm2 = trie_metrics(Dp)
        same_direct = max(abs(mm[k] - mm2[k]) for k in ["R2", "R_phi", "R_J", "R_full", "HminusL"])
        D_res.append({
            "name": name, "perm": perm, "rank": rk, "hitting_bad": bad,
            "D_relabel_verified": D_relabel_ok, "D_size": int(len(Dp)),
            "weight_hist_preserved": bool(np.array_equal(np.sort(np.sum(Dp != 0, axis=1)), np.sort(np.sum(D != 0, axis=1)))),
            "metrics": {k: mm[k] for k in ["R2", "R_phi", "R_J", "R_full", "HminusL", "Z", "Ea", "target", "C_full"]},
            "deltas_vs_baseline": metric_deltas(mm, base),
            "direct_permuted_trie_vs_order_arg_maxdiff": same_direct,
        })
    out["D_coordinate_permutations"] = {"structured": D_res}
    log("D structured perms:")
    for r in D_res:
        log("  ", r["name"], "bad", r["hitting_bad"], "relabel", r["D_relabel_verified"],
            "dRphi", "%.3e" % r["deltas_vs_baseline"]["R_phi"],
            "dR2", "%.3e" % r["deltas_vs_baseline"]["R2"],
            "dRJ", "%.3e" % r["deltas_vs_baseline"]["R_J"],
            "dRfull", "%.3e" % r["deltas_vs_baseline"]["R_full"],
            "dHL", "%.3e" % r["deltas_vs_baseline"]["HminusL"])

    # random permutations: distribution of sequential metrics; invariance of order-free ones
    rngp = np.random.default_rng(555)
    RP = []
    for _ in range(200):
        perm = rngp.permutation(N).tolist()
        mm = trie_metrics(D, order=perm)
        RP.append({k: mm[k] for k in ["R2", "R_phi", "R_J", "R_full", "HminusL", "Z", "Ea", "target"]})
    def stats(key):
        v = np.array([r[key] for r in RP])
        return {"min": float(v.min()), "max": float(v.max()), "mean": float(v.mean()), "std": float(v.std())}
    out["D_coordinate_permutations"]["random_200"] = {
        "R2": stats("R2"), "R_phi": stats("R_phi"), "R_J": stats("R_J"),
        "max_abs_delta_invariant_Rfull": float(max(abs(r["R_full"] - base["R_full"]) for r in RP)),
        "max_abs_delta_invariant_HminusL": float(max(abs(r["HminusL"] - base["HminusL"]) for r in RP)),
        "max_abs_delta_invariant_Z": float(max(abs(r["Z"] - base["Z"]) for r in RP)),
        "max_abs_delta_invariant_target": float(max(abs(r["target"] - base["target"]) for r in RP)),
        "num_Rphi_below_baseline": int(sum(r["R_phi"] < base["R_phi"] - 1e-13 for r in RP)),
    }
    log("D random 200 perms: Rphi range", out["D_coordinate_permutations"]["random_200"]["R_phi"]["min"],
        out["D_coordinate_permutations"]["random_200"]["R_phi"]["max"],
        "R2 range", out["D_coordinate_permutations"]["random_200"]["R2"]["min"],
        out["D_coordinate_permutations"]["random_200"]["R2"]["max"],
        "invariant maxdel Rfull/HL/Z/target",
        out["D_coordinate_permutations"]["random_200"]["max_abs_delta_invariant_Rfull"],
        out["D_coordinate_permutations"]["random_200"]["max_abs_delta_invariant_HminusL"],
        out["D_coordinate_permutations"]["random_200"]["max_abs_delta_invariant_Z"],
        out["D_coordinate_permutations"]["random_200"]["max_abs_delta_invariant_target"])

    # ---- product interleaving theorem: R(K15, pi) = R(D153, pi|D12) + R(line)
    # test all C(15,3)=455 interleavings preserving relative orders
    from itertools import combinations
    inter_res = []
    interleavings = []
    for pos in combinations(range(15), 3):
        rest = [i for i in range(15) if i not in pos]
        perm = [None] * 15
        for k, pp in enumerate(pos):
            perm[pp] = 12 + k
        for k, rr in enumerate(rest):
            perm[rr] = k
        interleavings.append(perm)
    t1 = time.time()
    ev15 = make_order_evaluator(D)
    maxdev = 0.0
    for perm in interleavings:
        mm = ev15(perm)
        exp_Rphi = base_D12["R_phi"] + base_D3["R_phi"]
        exp_R2 = base_D12["R2"] + base_D3["R2"]
        exp_RJ = base_D12["R_J"] + base_D3["R_J"]
        maxdev = max(maxdev, abs(mm["R_phi"] - exp_Rphi), abs(mm["R2"] - exp_R2), abs(mm["R_J"] - exp_RJ))
    out["D_coordinate_permutations"]["product_interleaving_455"] = {
        "count": len(interleavings), "max_abs_deviation_from_additive_Rphi_R2_RJ": maxdev,
        "wall": round(time.time() - t1, 2),
        "statement": "every interleaving preserving the relative order inside D153 block and inside line block gives exactly R(D153)+R(line)",
    }
    log("455 order-preserving interleavings: max deviation from additive", maxdev, "wall", out["D_coordinate_permutations"]["product_interleaving_455"]["wall"])

    # random permutations: verify reduction formula with restricted orders
    red = []
    for _ in range(100):
        perm = rngp.permutation(N).tolist()
        ord12 = [x for x in perm if x < 12]
        ord3 = [x - 12 for x in perm if x >= 12]
        m12 = trie_metrics(D12, order=ord12)
        m3 = trie_metrics(D3, order=ord3)
        mfull = trie_metrics(D, order=perm)
        red.append({"perm": perm,
                    "delta_Rphi": mfull["R_phi"] - (m12["R_phi"] + m3["R_phi"]),
                    "delta_R2": mfull["R2"] - (m12["R2"] + m3["R2"]),
                    "delta_RJ": mfull["R_J"] - (m12["R_J"] + m3["R_J"]),
                    "delta_Rfull": mfull["R_full"] - (m12["R_full"] + m3["R_full"]),
                    "delta_HminusL": mfull["HminusL"] - (m12["HminusL"] + m3["HminusL"]),
                    "line_order_Rphi_spread": m3["R_phi"]})
    maxred = max(max(abs(r[k]) for k in ["delta_Rphi", "delta_R2", "delta_RJ", "delta_Rfull", "delta_HminusL"]) for r in red)
    out["D_coordinate_permutations"]["reduction_random_100"] = {
        "max_abs_additivity_delta_over_Rphi_R2_RJ_Rfull_HL": maxred,
        "samples_min_delta_Rphi": float(min(r["delta_Rphi"] for r in red)),
        "samples_max_delta_Rphi": float(max(r["delta_Rphi"] for r in red)),
        "line_Rphi_spread_max": float(max(r["line_order_Rphi_spread"] for r in red) - min(r["line_order_Rphi_spread"] for r in red)),
    }
    log("reduction formula random 100: max abs delta", maxred, "line order spread", out["D_coordinate_permutations"]["reduction_random_100"]["line_Rphi_spread_max"])

    # line block all 6 internal orders give identical metrics
    line_orders = []
    import itertools as _it
    for lo in _it.permutations(range(3)):
        perm = list(range(12)) + [12 + x for x in lo]
        mm = trie_metrics(D, order=perm)
        line_orders.append({"line_order": list(lo), **{k: mm[k] for k in ["R2", "R_phi", "R_J", "R_full", "HminusL"]}})
    spread = {k: max(x[k] for x in line_orders) - min(x[k] for x in line_orders) for k in ["R2", "R_phi", "R_J", "R_full", "HminusL"]}
    out["D_coordinate_permutations"]["line_block_all_6_orders"] = {"rows": line_orders, "spread": spread}
    log("line block 6 order spread", spread)

    # =====================================================================
    # E. D determines K
    # =====================================================================
    Rk, pivk = rref_gf7(K15, N)
    rd, pivd = rref_gf7(D.tolist(), N)
    span_rank = len(pivd)
    # nullspace of D (459 x 15) -> should be K (dim 5)
    nullD, RD, pivD, freeD = nullspace_gf7(D.tolist(), N)
    rref_nullD, piv_nullD = rref_gf7(nullD, N)
    out["E_D_determines_K"] = {
        "rank_of_D_rows_over_F7": span_rank,
        "dim_span_D": len(pivd),
        "dual_dim": 10,
        "span_D_equals_Kperp": bool(span_rank == 10 and all(
            (np.array(v) @ np.array(K15, dtype=np.int64).T % P == 0).all() for v in rref_gf7(D.tolist(), N)[0])),
        "nullspace_of_D_dim": len(nullD),
        "nullspace_of_D_rref_equals_K_rref": bool(rref_nullD == Rk),
        "conclusion": "span(D)=K^perp (dim 10); K = (span D)^perp uniquely; basis/row changes fix D; metrics depend only on D and coordinate order",
    }
    log("E rank(D)", span_rank, "nullspace(D) dim", len(nullD), "RREF(D nullspace)==RREF(K)?", rref_nullD == Rk)

    # =====================================================================
    # F. order search on D153 block (S_12), independent
    # =====================================================================
    t1 = time.time()
    ev = make_order_evaluator(D12)
    base_Rphi = ev(list(range(12)))["R_phi"]
    base_R2 = ev(list(range(12)))["R2"]
    out["F_order_search"] = {"baseline_D12_Rphi_fast": base_Rphi, "baseline_D12_R2_fast": base_R2,
                             "baseline_D12_Rphi_exact": base_D12["R_phi"], "baseline_D12_R2_exact": base_D12["R2"]}

    # all 66 transpositions
    trans = []
    for i in range(12):
        for j in range(i + 1, 12):
            p = list(range(12))
            p[i], p[j] = p[j], p[i]
            r = ev(p)
            trans.append({"swap": [i, j], "R_phi": r["R_phi"], "R2": r["R2"]})
    tr_sorted = sorted(trans, key=lambda x: x["R_phi"])
    out["F_order_search"]["all_66_transpositions"] = {
        "count": len(trans),
        "min_Rphi": tr_sorted[0], "max_Rphi": tr_sorted[-1],
        "num_below_baseline_minus_1e-13": int(sum(x["R_phi"] < base_Rphi - 1e-13 for x in trans)),
        "num_ties_abs_le_1e-12": int(sum(abs(x["R_phi"] - base_Rphi) <= 1e-12 for x in trans)),
        "num_above": int(sum(x["R_phi"] > base_Rphi + 1e-13 for x in trans)),
        "best_five": tr_sorted[:5], "worst_three": tr_sorted[-3:],
    }
    log("F all 66 transpositions: min", tr_sorted[0], "below", out["F_order_search"]["all_66_transpositions"]["num_below_baseline_minus_1e-13"],
        "ties", out["F_order_search"]["all_66_transpositions"]["num_ties_abs_le_1e-12"])

    # random permutations
    rngs = np.random.default_rng(65065)
    vals = []
    nr = 5000
    for _ in range(nr):
        p = rngs.permutation(12).tolist()
        vals.append(ev(p)["R_phi"])
    va = np.array(vals)
    out["F_order_search"]["random_5000"] = {
        "count": nr, "min": float(va.min()), "max": float(va.max()),
        "mean": float(va.mean()), "median": float(np.median(va)), "std": float(va.std()),
        "num_below_baseline_minus_1e-13": int(np.sum(va < base_Rphi - 1e-13)),
        "wall": round(time.time() - t1, 2),
    }
    log("F random 5000: min", va.min(), "max", va.max(), "mean", va.mean(), "below", int(np.sum(va < base_Rphi - 1e-13)), "wall", round(time.time() - t1, 2))

    # hill climbing (best improvement over all 66 transpositions) from random starts
    def all_swaps(order):
        res = []
        for i in range(12):
            for j in range(i + 1, 12):
                p = order.copy()
                p[i], p[j] = p[j], p[i]
                res.append(p)
        return res

    def hill(order, max_steps=20):
        o = list(order)
        cur = ev(o)["R_phi"]
        checks = 0
        for _ in range(max_steps):
            bestv = cur
            besto = None
            for p in all_swaps(o):
                v = ev(p)["R_phi"]
                checks += 1
                if v < bestv - 1e-14:
                    bestv = v
                    besto = p
            if besto is None:
                break
            o = besto
            cur = bestv
        return cur, o, checks

    t2 = time.time()
    hills = []
    best_h = (base_Rphi, list(range(12)))
    for st in range(25):
        o0 = list(range(12)) if st == 0 else rngs.permutation(12).tolist()
        v, o, checks = hill(o0)
        hills.append({"start": st, "R_phi": v, "order": o, "checks": checks})
        if v < best_h[0] - 1e-14:
            best_h = (v, o)
    out["F_order_search"]["hill_climb_25_starts"] = {
        "best_Rphi": best_h[0], "best_order": best_h[1],
        "num_starts_reaching_baseline_within_1e-12": int(sum(abs(h["R_phi"] - base_Rphi) <= 1e-12 for h in hills)),
        "num_below_baseline_minus_1e-13": int(sum(h["R_phi"] < base_Rphi - 1e-13 for h in hills)),
        "min_start_Rphi": min(h["R_phi"] for h in hills),
        "wall": round(time.time() - t2, 2),
        "all_starts": hills,
    }
    log("F hill climb 25 starts: best", best_h[0], "order", best_h[1], "reaching baseline", out["F_order_search"]["hill_climb_25_starts"]["num_starts_reaching_baseline_within_1e-12"], "wall", out["F_order_search"]["hill_climb_25_starts"]["wall"])

    # simulated annealing with swap/insertion/reversal moves
    t2 = time.time()
    best_sa = (base_Rphi, list(range(12)))
    sa_rows = []
    nchains = 8
    L = 1200
    for ch in range(nchains):
        o = list(range(12)) if ch == 0 else rngs.permutation(12).tolist()
        cur = ev(o)["R_phi"]
        T0 = [0.02, 0.01, 0.005, 0.002][ch % 4]
        for st in range(L):
            T = T0 * (1 - st / L) + 1e-6
            typ = rngs.random()
            p = o.copy()
            if typ < 0.55:
                i, j = rngs.choice(12, size=2, replace=False)
                p[i], p[j] = p[j], p[i]
            elif typ < 0.8:
                i, j = rngs.choice(12, size=2, replace=False)
                x = p.pop(i)
                p.insert(j, x)
            else:
                i, j = sorted(rngs.choice(12, size=2, replace=False))
                p[i:j + 1] = p[i:j + 1][::-1]
            v = ev(p)["R_phi"]
            if v < cur or rngs.random() < math.exp(-(v - cur) / T):
                o = p
                cur = v
            if v < best_sa[0] - 1e-14:
                best_sa = (v, p)
        sa_rows.append({"chain": ch, "final_Rphi": cur, "best_global": best_sa[0]})
    out["F_order_search"]["simulated_annealing"] = {
        "chains": nchains, "steps_per_chain": L, "best_Rphi": best_sa[0], "best_order": best_sa[1],
        "num_below_baseline_minus_1e-13": int(sum(h["final_Rphi"] < base_Rphi - 1e-13 for h in sa_rows)),
        "wall": round(time.time() - t2, 2), "chains_summary": sa_rows,
    }
    log("F SA: best", best_sa[0], "order", best_sa[1], "wall", out["F_order_search"]["simulated_annealing"]["wall"])

    # overall best order for D12; compare to baseline; if improved, lift to K15
    best_overall = min([(base_Rphi, list(range(12))), best_h, best_sa,
                        (tr_sorted[0]["R_phi"], None) if False else (base_Rphi, list(range(12)))],
                       key=lambda x: x[0])
    # include transposition best if it is best
    if tr_sorted[0]["R_phi"] < best_overall[0]:
        # reconstruct order from swap
        p = list(range(12))
        i, j = tr_sorted[0]["swap"]
        p[i], p[j] = p[j], p[i]
        best_overall = (tr_sorted[0]["R_phi"], p)
    improved = bool(best_overall[0] < base_Rphi - 1e-12)
    out["F_order_search"]["overall"] = {
        "best_D12_Rphi_found": best_overall[0], "best_D12_order": best_overall[1],
        "improved_over_baseline": improved,
        "improvement": base_Rphi - best_overall[0],
        "note": "search budget: all 66 transpositions, 5000 random permutations, 25 hill-climb starts x <=20 steps, 8 SA chains x 1200 steps (each eval exact double trie/phi); NOT a proof of global order optimality (12! = 479001600).",
    }
    if improved:
        ord15 = list(best_overall[1]) + [12, 13, 14]
        mm15 = trie_metrics(D, order=ord15)
        md12 = trie_metrics_dec(D12, order=best_overall[1])
        md15 = trie_metrics_dec(D, order=ord15)
        out["F_order_search"]["improved_candidate_K15"] = {
            "order15": ord15,
            "double_metrics_K15": {k: mm15[k] for k in ["R2", "R_phi", "R_J", "R_full", "HminusL"]},
            "decimal_D12_Rphi": str(md12["R_phi"]), "decimal_K15_Rphi": str(md15["R_phi"]),
            "decimal_K15_R2": str(md15["R2"]), "decimal_K15_RJ": str(md15["R_J"]),
            "decimal_K15_Rfull": str(md15["R_full"]),
        }
        log("*** ORDER IMPROVEMENT ***", best_overall[0], "order", best_overall[1], "K15 Rphi", mm15["R_phi"])
    else:
        out["F_order_search"]["improved_candidate_K15"] = None
        log("F no order better than baseline found")

    out["wall"] = round(time.time() - t0, 2)
    with open(OUT / "03_invariance_order.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    with open(OUT / "03_run.log", "w") as f:
        f.write("\n".join(LOG) + "\n")
    log("wrote", OUT / "03_invariance_order.json", "wall", out["wall"])


if __name__ == "__main__":
    main()
