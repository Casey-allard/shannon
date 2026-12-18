#!/usr/bin/env python3
"""
Stage 11 Tier 2 Rank #4 (LB Rank #1B CPU Exact Refinement):
Loads top 100 distinct F=0 masks (I0, I1, X) from exp4_top100.json.
For each mask (I0, I1), forms the exact free universe U_X = Z_7^5 \\ (N[H] cap N[V]),
builds the exact {0,1}^5 32-vertex box-clique cover of C_7^{boxtimes 5}|_{U_X},
solves 2 Frank-Wolfe CP-SAT passes maximizing exact Wave25/26 S3b->C2 rate over (N, A, D),
performs standalone zero-float pairwise verification + arbitrary-precision integer rate comparison,
and exports exp4_rank1b.json.
"""
import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

getcontext().prec = 100

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage11/stage3")
NV = 7**5
W26_NUM = 3258840066218353
W26_DEN = 10**15
M340_W26 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441

C2_PAIRS = [(0,0),(1,5),(2,4),(3,5),(4,3),(5,1),(5,2)]
S3B = {
    0: [(0,0,0),(0,4,2),(1,2,5),(1,3,4),(1,5,3),(2,0,4),(2,4,1),(2,4,3),(3,0,5),(3,5,1),(3,5,3),(4,1,3),(4,3,1),(4,3,3),(5,1,2),(5,2,0),(5,3,2)],
    1: [(0,5,3),(1,1,1),(1,5,2),(2,1,4),(2,3,4),(2,4,1),(3,1,5),(3,3,4),(3,4,1),(4,5,3)],
    2: [(1,0,2),(1,2,1),(2,0,0),(2,2,5),(2,4,2)],
    3: [(1,0,3),(1,3,1),(3,0,0),(3,2,5),(3,4,2)],
    4: [(1,1,4),(1,4,1),(4,1,1),(4,5,5)],
    5: [(1,1,5),(1,5,1),(5,1,1),(5,5,5)],
}


def int_rate_floor(val: int, d: int, digits: int = 15) -> str:
    den = 10**digits
    lo, hi = 0, 4 * den
    target = val * (den**d)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**d <= target:
            lo = mid
        else:
            hi = mid
    s = f"{lo:0{digits+1}d}"
    return s[:-digits] + "." + s[-digits:]


def sigma_6(w):
    return (w[0], w[1], w[3], w[2], w[5], w[4])


def s2a_6(a, b):
    return (
        a[0]*b[0] + a[4]*b[3] + a[5]*b[2] + a[3]*b[5] + a[2]*b[4],
        a[1]*b[1] + (a[2]+a[3])*(b[2]+b[3]),
        a[2]*b[1] + a[1]*b[3],
        a[3]*b[1] + a[1]*b[2],
        a[4]*b[1] + a[1]*b[5],
        a[5]*b[1] + a[1]*b[4],
    )


def hetgao_ofself_6(a, b):
    return (
        a[0]*b[0] + a[4]*b[3] + a[5]*b[2] + a[3]*b[5] + a[2]*b[4],
        a[1]*b[1] + a[3]*b[3] + a[2]*b[2],
        a[2]*b[1] + (a[2]+a[1])*b[3],
        a[3]*b[1] + (a[3]+a[1])*b[2],
        a[4]*b[1] + a[1]*b[5],
        a[5]*b[1] + a[1]*b[4],
    )


def apply_s3b_6(x, y, z):
    return tuple(sum(x[a]*y[b]*z[c] for a, b, c in S3B[k]) for k in range(6))


def eval_exact_best(w6):
    """Exact arbitrary-precision integer evaluation across provably valid s2a & ofSelf towers."""
    best = (0, 1, "none", Decimal(-1))
    for ori, r5 in [("id", tuple(w6)), ("sig", sigma_6(tuple(w6)))]:
        sr5 = sigma_6(r5)
        r10 = s2a_6(sr5, r5)
        r15 = s2a_6(r10, r5)
        sr15 = sigma_6(r15)
        r20 = s2a_6(r15, sr5)
        r30 = s2a_6(r10, r20)
        r35 = s2a_6(r20, r15)
        r45 = s2a_6(r30, sr15)
        r60 = s2a_6(r30, r30)
        r70 = s2a_6(r35, r35)
        r30h = hetgao_ofself_6(r20, r10)
        r40h = hetgao_ofself_6(r30h, r10)
        r55h = hetgao_ofself_6(r45, r10)
        r75h = hetgao_ofself_6(r45, r30)
        for nm, tup, d in [
            ("C2_30_60_45", (r30, r60, r45), 270),
            ("C2_30_70_45", (r30, r70, r45), 290),
            ("C2_35_70_45", (r35, r70, r45), 300),
            ("ofSelf_40_75_55", (r40h, r75h, r55h), 340),
            ("ofSelf_40_75s_55", (r40h, sigma_6(r75h), r55h), 340),
        ]:
            out = apply_s3b_6(*tup)
            val = sum(out[a]*out[b] for a, b in C2_PAIRS)
            lr = Decimal(val).ln() / Decimal(d) if val > 0 else Decimal(-1)
            if lr > best[3]:
                best = (val, d, f"{ori}:{nm}", lr)
    return best[0], best[1], best[2], int_rate_floor(best[0], best[1], 15)


def compute_nad_grad_float(w6):
    """Finite-difference gradient d(rate)/d(N, A, D) around w6 under smooth float s2a_30_60_45 + ofSelf."""
    def score_f(v):
        best_l = -1e9
        for r5 in [list(v), [v[0], v[1], v[3], v[2], v[5], v[4]]]:
            sr5 = [r5[0], r5[1], r5[3], r5[2], r5[5], r5[4]]
            r10 = s2a_6(sr5, r5)
            r15 = s2a_6(r10, r5)
            sr15 = [r15[0], r15[1], r15[3], r15[2], r15[5], r15[4]]
            r20 = s2a_6(r15, sr5)
            r30 = s2a_6(r10, r20)
            r45 = s2a_6(r30, sr15)
            r60 = s2a_6(r30, r30)
            out = apply_s3b_6(r30, r60, r45)
            val = sum(out[a]*out[b] for a, b in C2_PAIRS)
            if val > 0:
                best_l = max(best_l, math.log(val) / 270.0)
        return best_l
    f0 = score_f(w6)
    grads = []
    for idx in (1, 2, 3):  # N, A, D
        w2 = list(w6)
        w2[idx] += 1.0
        grads.append(max(0.0, (score_f(w2) - f0) * 1e9))
    return grads


def main():
    t0 = time.time()
    print("=== STAGE 11 TIER 2 RANK #4 (LB): 9950X EXACT CP-SAT REFINEMENT ON TOP GPU F=0 MASKS ===", flush=True)
    data = json.loads((OUT_DIR / "exp4_top100.json").read_text())
    cands = data["top_candidates"]
    print(f"Loaded {len(cands)} distinct GPU F=0 masks (gpu moves={data['total_moves']:.3e})", flush=True)

    # Precompute 5D coordinates, closed neighbors, and 16,807 {0,1}^5 32-vertex box cliques
    coords = np.zeros((NV, 5), dtype=np.int32)
    tmp = np.arange(NV, dtype=np.int32)
    for k in range(4, -1, -1):
        coords[:, k] = tmp % 7
        tmp //= 7

    pow7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    box_offs = np.array(list(itertools.product((0, 1), repeat=5)), dtype=np.int32)  # (32, 5)
    nbr_offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)  # (243, 5)
    box_cliques = ((coords[:, None, :] + box_offs[None, :, :]) % 7) @ pow7  # (NV, 32)
    nbrs = ((coords[:, None, :] + nbr_offs[None, :, :]) % 7) @ pow7  # (NV, 243)

    def verify_zero_float_indep(verts):
        pts = coords[verts]
        for i in range(len(verts)):
            d = np.abs(pts[i + 1:] - pts[i])
            d = np.minimum(d, 7 - d)
            if len(d) > 0 and np.any(np.all(d <= 1, axis=1)):
                return False
        return True

    # Process up to top 40 diverse masks (ranked top 30 by rate + 10 most asymmetric |H-V| or |D-A|)
    chosen_idxs = list(range(min(30, len(cands))))
    asym_order = sorted(range(len(cands)), key=lambda i: (abs(cands[i]["counts"][4] - cands[i]["counts"][5]) + abs(cands[i]["counts"][2] - cands[i]["counts"][3]), cands[i]["gpu_rate"]), reverse=True)
    for i in asym_order:
        if len(chosen_idxs) >= 40:
            break
        if i not in chosen_idxs:
            chosen_idxs.append(i)

    best_overall = {"rate": "0.000000000000000", "beats_w26": False}
    best_r_dec = Decimal(0)
    results = []

    for seq_i, ci in enumerate(chosen_idxs):
        if time.time() - t0 > 240.0:
            print("Reached 240s budget; stopping remaining masks cleanly.", flush=True)
            break
        c = cands[ci]
        I0 = set(c["I0"])
        I1 = set(c["I1"])
        X_init = set(c["X"])
        assert verify_zero_float_indep(sorted(I0)) and verify_zero_float_indep(sorted(I1))

        B = I0 & I1
        H = I0 - I1
        V = I1 - I0
        nH = set(nbrs[list(H)].ravel().tolist()) if H else set()
        nV = set(nbrs[list(V)].ravel().tolist()) if V else set()
        forbid = nH & nV
        ux = [v for v in range(NV) if v not in forbid]
        ux_map = {v: i for i, v in enumerate(ux)}

        # Role of each u in ux: 0=N, 1=A (hits V only), 2=D (hits H only)
        role = np.zeros(len(ux), dtype=np.int32)
        for i, u in enumerate(ux):
            if u in nV:
                role[i] = 1
            elif u in nH:
                role[i] = 2

        # Map 16,807 32-cliques onto ux variables (dedup subsets size >= 2)
        cl_list = []
        seen_cl = set()
        for r in range(NV):
            vs = [ux_map[int(v)] for v in box_cliques[r] if int(v) in ux_map]
            if len(vs) >= 2:
                vs_t = tuple(sorted(vs))
                if vs_t not in seen_cl:
                    seen_cl.add(vs_t)
                    cl_list.append(vs_t)

        # Two Frank-Wolfe iterations starting from GPU's X
        cur_X = X_init & set(ux)
        cur_c = [len(B), sum(1 for v in cur_X if role[ux_map[v]] == 0), sum(1 for v in cur_X if role[ux_map[v]] == 1), sum(1 for v in cur_X if role[ux_map[v]] == 2), len(H), len(V)]

        for fw in range(2):
            gN, gA, gD = compute_nad_grad_float(cur_c)
            mmax = max(gN, gA, gD, 1.0)
            w_arr = [int(round(gN * 1e6 / mmax)), int(round(gA * 1e6 / mmax)), int(round(gD * 1e6 / mmax))]

            m = cp_model.CpModel()
            xv = [m.NewBoolVar(f"x_{i}") for i in range(len(ux))]
            for i in range(len(ux)):
                if ux[i] in cur_X:
                    m.AddHint(xv[i], 1)
            for vs_t in cl_list:
                m.AddAtMostOne([xv[k] for k in vs_t])
            m.Maximize(sum(w_arr[role[i]] * xv[i] for i in range(len(ux)) if w_arr[role[i]] > 0))

            sv = cp_model.CpSolver()
            sv.parameters.num_search_workers = 16
            sv.parameters.max_time_in_seconds = 6.0
            st = sv.Solve(m)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                new_X = [ux[i] for i in range(len(ux)) if sv.Value(xv[i]) == 1]
                assert verify_zero_float_indep(new_X), "CP-SAT X failed pairwise independence!"
                new_c = [len(B), sum(1 for v in new_X if role[ux_map[v]] == 0), sum(1 for v in new_X if role[ux_map[v]] == 1), sum(1 for v in new_X if role[ux_map[v]] == 2), len(H), len(V)]
                cur_X = set(new_X)
                cur_c = new_c

        val_i, D_i, tower_nm, rate_str = eval_exact_best(cur_c)
        beats = (val_i ** 340) > (M340_W26 ** D_i)
        r_dec = Decimal(rate_str)
        print(f"  [{seq_i+1}/{len(chosen_idxs)}] gpu_rank={ci} (|U_X|={len(ux)}) B={cur_c[0]} N={cur_c[1]} A={cur_c[2]} D={cur_c[3]} H={cur_c[4]} V={cur_c[5]} | {tower_nm} rate={rate_str} beats_W26={beats}", flush=True)
        rec = {"gpu_rank": ci, "counts_6": cur_c, "tower": tower_nm, "D": D_i, "rate": rate_str, "beats_w26": beats}
        results.append(rec)
        if r_dec > best_r_dec:
            best_r_dec = r_dec
            best_overall = dict(rec)
            best_overall["I0"] = sorted(I0)
            best_overall["I1"] = sorted(I1)
            best_overall["X"] = sorted(cur_X)

    out = {
        "gpu_moves": data["total_moves"],
        "gpu_elapsed_s": data["elapsed_s"],
        "distinct_f0_masks": data["distinct_f0_masks"],
        "cpsat_evaluated": len(results),
        "best": best_overall,
        "all_evaluated": results,
    }
    with open(OUT_DIR / "exp4_rank1b.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[EXP4 DONE] best_rate={best_overall['rate']} beats_w26={best_overall['beats_w26']} -> exp4_rank1b.json", flush=True)


if __name__ == "__main__":
    main()
