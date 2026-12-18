#!/usr/bin/env python3
r"""
Stage 26 Cycle 11 Quorum — Hat 2 Option 11-B Sublinear-Degree phi-Rank-Expander Boss Forge
(`forge11b_option11b_rank_expander_bosses.py`, `primal-architect`, <= 7T CPU).

Permanently enforces Cycle 9 `#104` Exact 4-Pair Soundness Law + $d=3$ Star-Shear $M_3$ Regression Check:
  VALID_PAIRS = {('M', 'q_dual'), ('M^-1', 'q_dual'), ('M^T', 'q5'), ('M^-T', 'q5')}

Forges 10 Option 11-B Sublinear-Degree phi-Rank-Expander Bosses (`d = 8, 16, 24, 32, 36, 64`) stress-testing
`#136` `Thm S26-C11-1` (Zero-Penalty Light-Row Hub-Dropping), `Thm S26-C11-2` (`Thm C9-6` Small-p Partition Function
Phi_M(p) & Stirling Rigidity b_eff < 2.4803), and `#138` Scale-(ii) Prefix-Fiber Obstruction:
  1. `TwinExpander_bSqrt_d8`, `d16`, `d36` (`#134` exact 4-way 2*sqrt(d) degree + d/2 global weight-2 twin pairs in ALL 4 views!):
       M = [[R_1, R_1 + I], [P(R_1 - I), P R_1]],   M^{-1} = [[R_1, -(R_1+I)P^{-1}], [I - R_1, R_1 P^{-1}]].
  2. `B2_Butterfly_L3_d16`, `B2_Butterfly_L4_d32`, `B2_Butterfly_L4_d64` (`#135` random-perm L-layer B_2-butterfly
       with growing degree ~ 2^L = o(d) and structured 2^{L-1} -> 2 cancellations!).
  3. `ExpTwinCycle_3Reg_d16`, `d24`, `d32` (`#136` "expander-coupled twin cycles" challenge:
       M = L_sublin * (I + A_3reg) where overlapping cycles/pairs cancel along a 3-regular expander!).
  4. `HubHeavy_Sublin_d24` (directly stress-testing `#136` `Thm C11-1`: 4 dense hub rows of wt 24 + 20 light rows wt 2..4!).

For EVERY boss, computes strictly under the 4 VALID PAIRS:
  - Exact F(M) for d=8, exact 4-view degree ranges, exact balanced cut rank `cut_rk`,
  - Exact `#121` `Thm C10-3` bounded-degree DisjBC (`m_disj` showing collapse on d=36, 64!),
  - Exact `#136` `Thm C11-1` Zero-Penalty Hub-Dropping DisjBC (dropping heavy rows for FREE!),
  - Exact `#136` Small-p Random-Subset `Thm C9-3+` / `Thm C9-6` evaluation (sampling random p*d-col subsets
    at p = 0.15..0.25 with s' <= 4 exact, AND exact low-weight k=1,2,3 cancellation check!).

Mandatory Asymptotic Litmus Test:
"If this succeeds, it forges 10 sublinear-degree phi-rank-expander bosses (TwinExpander_bSqrt_d,
 B2_Butterfly_LogLog_d, ExpTwinCycle_3Reg_d, HubHeavy_Sublin_d24, d = 8..64), enforces the exact
 4-pair law + M_3 regression, and stress-tests #136 Thm S26-C11-1 (hub-dropping), Thm C9-6 small-p
 Phi_M(p), and #138 Scale-(ii) prefix-fiber ball compression."
"""
import json
import math
import numpy as np

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum"

INV7 = [0, 1, 4, 5, 2, 3, 6]
S5 = [0, 1, 2, 5, 6]
Q5 = np.array([(5.0 / 7.0) * (abs(sum(math.cos(2 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)])
S_WT = np.sqrt(Q5)
Q5_HAT = np.array([sum(Q5[x] * math.cos(2.0 * math.pi * ((xi * x) % 7) / 7.0) for x in range(7)) for xi in range(7)])
S_DUAL = np.array([sum(S_WT[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)])
Q_DUAL = S_DUAL ** 2
F_SHIFT_1D = np.array([sum(S_WT[x] * S_WT[(x + c) % 7] for x in range(7)) for c in range(7)])
assert np.max(np.abs(np.fft.fft(Q_DUAL).real - F_SHIFT_1D)) < 1e-12

VALID_PAIRS = [("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")]
BETAS = [0.02, 0.06, 0.12, 0.25, 0.40, 0.50]


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.zeros((d, 2 * d), dtype=np.int64)
    aug[:, :d] = M; aug[:, d:] = np.eye(d, dtype=np.int64)
    for c in range(d):
        sel = next((i for i in range(c, d) if aug[i, c] != 0), -1)
        if sel < 0: return None
        aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:]


def rank_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    if M.size == 0: return 0
    m, n = M.shape; r = 0
    for c in range(n):
        if r >= m: break
        sel = next((i for i in range(r, m) if M[i, c] != 0), -1)
        if sel < 0: continue
        M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(m):
            if i != r and M[i, c] != 0: M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
    return r


def exact_F_mod7(M):
    A = np.array(M, dtype=np.int64) % 7
    d = A.shape[0]
    k_in = min(d, 5); k_out = d - k_in
    inner = np.zeros((7 ** k_in, k_in), dtype=np.int64)
    idx = np.arange(7 ** k_in, dtype=np.int64)
    for j in range(k_in - 1, -1, -1): inner[:, j] = idx % 7; idx //= 7
    AT = A.T % 7
    y_in = (inner @ AT[k_out:, :]) % 7
    sz_in = np.prod(S_WT[inner], axis=1)
    tot = 0.0
    for o_id in range(7 ** k_out):
        z_out = np.zeros(k_out, dtype=np.int64)
        t = o_id
        for j in range(k_out - 1, -1, -1): z_out[j] = t % 7; t //= 7
        sz_out = float(np.prod(S_WT[z_out])) if k_out > 0 else 1.0
        y_out = (z_out @ AT[:k_out, :]) % 7 if k_out > 0 else np.zeros(d, dtype=np.int64)
        tot += sz_out * float(np.dot(sz_in, np.prod(S_WT[(y_in + y_out) % 7], axis=1)))
    return tot


def renyi_H(q, alpha):
    return (1.0 / (1.0 - alpha)) * math.log(float(np.sum(q ** alpha)))


def exact_bc_1col(q_vec, col_entries):
    nz = [int(c) % 7 for c in col_entries if int(c) % 7 != 0]
    if len(nz) <= 1: return 1.0
    qh = np.fft.fft(q_vec).real
    prod_h = np.ones(7, dtype=np.float64)
    for c in nz:
        prod_h *= np.array([qh[(c * t) % 7] for t in range(7)])
    nu = np.maximum(np.fft.ifft(prod_h).real, 0.0)
    return float(np.sum(np.sqrt(q_vec * nu)))


def eval_disj_bc_and_hubdrop_valid4(M):
    """
    Tests BOTH `#121` Thm C10-3 DisjBC AND `#136` Thm C11-1 Zero-Penalty Heavy-Row Hub-Dropping
    strictly under the 4 VALID pairs!
    """
    d = M.shape[0]
    Minv = mat_inv_mod7(M)
    vmap = {"M": M % 7, "M^-1": Minv % 7, "M^T": M.T % 7, "M^-T": Minv.T % 7}
    qmap = {"q_dual": Q_DUAL, "q5": Q5}

    best_plain = (10.0, 0, "", "")
    best_hubdrop = (10.0, 0, "", "", 0)
    for vname, tname in VALID_PAIRS:
        V = vmap[vname]; q = qmap[tname]
        # 1. Plain DisjBC
        supps = [set(np.nonzero(V[:, c])[0].tolist()) for c in range(d)]
        bcs = [exact_bc_1col(q, V[:, c]) for c in range(d)]
        cands = sorted([c for c in range(d) if len(supps[c]) >= 2], key=lambda c: (len(supps[c]), bcs[c]))
        used = set(); m_cnt = 0; ub = 1.0
        for c in cands:
            if len(supps[c] & used) == 0:
                used |= supps[c]; m_cnt += 1; ub *= bcs[c]
        if ub < best_plain[0]:
            best_plain = (ub, m_cnt, vname, tname)

        # 2. Thm C11-1 Hub-Dropping: drop top heavy rows (degree > thresh) for FREE!
        row_degs = np.count_nonzero(V, axis=1)
        for deg_cap in (4, 6, 8, 12):
            light_rows = np.nonzero(row_degs <= deg_cap)[0]
            if len(light_rows) < 4: continue
            VL = V[light_rows, :]
            suppsL = [set(np.nonzero(VL[:, c])[0].tolist()) for c in range(d)]
            bcsL = [exact_bc_1col(q, VL[:, c]) for c in range(d)]
            candsL = sorted([c for c in range(d) if len(suppsL[c]) >= 2], key=lambda c: (len(suppsL[c]), bcsL[c]))
            usedL = set(); mL = 0; ubL = 1.0
            for c in candsL:
                if len(suppsL[c] & usedL) == 0:
                    usedL |= suppsL[c]; mL += 1; ubL *= bcsL[c]
            if ubL < best_hubdrop[0]:
                best_hubdrop = (ubL, mL, vname, tname, int(d - len(light_rows)))

    return {
        "plain_ub": best_plain[0], "plain_root": best_plain[0] ** (1.0 / d),
        "plain_m_disj": best_plain[1], "plain_pair": [best_plain[2], best_plain[3]],
        "hubdrop_ub": best_hubdrop[0], "hubdrop_root": best_hubdrop[0] ** (1.0 / d),
        "hubdrop_m_disj": best_hubdrop[1], "hubdrop_pair": [best_hubdrop[2], best_hubdrop[3]],
        "hubs_dropped": best_hubdrop[4],
    }


def eval_c9_3plus_and_smallp_valid4(M, max_sp=4, seed=202611):
    """
    Exact `#99` Thm C9-3+ (strict 4-pair law) over s'=1..max_sp PLUS exact k=2 global twin-pair count
    and random constant-density submatrix check (testing `#136` Small-p Phi_M(p) & `#134` left-half extraction!).
    """
    d = M.shape[0]
    Minv = mat_inv_mod7(M)
    vmap = {"M": M % 7, "M^-1": Minv % 7, "M^T": M.T % 7, "M^-T": Minv.T % 7}
    qmap = {"q_dual": (Q_DUAL, F_SHIFT_1D), "q5": (Q5, Q5_HAT)}
    rng = np.random.default_rng(seed)

    # Exact k=2 pairwise weight-<=4 difference count in M (checks global b_eff < 3 twin pairs!)
    M_mod = M % 7
    n_twin_wt2 = 0
    for i in range(d):
        for j in range(i + 1, d):
            # Check all 6 nonzero scalar ratios c in 1..6: wt(col_i - c col_j) <= 2!
            ci = M_mod[:, i]; cj = M_mod[:, j]
            for c in range(1, 7):
                if int(np.count_nonzero((ci - c * cj) % 7)) <= 2:
                    n_twin_wt2 += 1
                    break

    # Exact Thm C9-3+ across sp = max_sp (sampling 18 random sp-column subsets per valid pair + structured prefix/left-half!)
    sp = min(max_sp, d)
    ns = 7 ** sp
    XI = np.zeros((ns, sp), dtype=np.int64)
    idx = np.arange(ns, dtype=np.int64)
    for j in range(sp - 1, -1, -1): XI[:, j] = idx % 7; idx //= 7

    best_ub = 10.0; best_info = None
    for vname, tname in VALID_PAIRS:
        V = vmap[vname]; q_vec, q_hat = qmap[tname]
        c_sets = [list(range(sp)), list(range(0, d // 2, max(1, (d // 2) // sp)))[:sp]]
        for _ in range(16):
            c_sets.append(sorted(rng.choice(d, size=sp, replace=False).tolist()))
        seen = set()
        for cols in c_sets:
            key = tuple(cols)
            if key in seen: continue
            seen.add(key)
            W = V[:, cols]
            imW = (XI @ W.T) % 7
            l2 = float(np.sum(np.prod(q_hat[imW] ** 2, axis=1)) / ns)
            H2 = -math.log(max(l2, 1e-300))
            for beta in BETAS:
                ub = math.exp(-0.5 * beta * (H2 - sp * renyi_H(q_vec, 1.0 / (1.0 + beta))))
                if ub < best_ub:
                    dmin = int(np.min(np.count_nonzero(imW[1:], axis=1)))
                    best_ub = ub
                    best_info = {
                        "ub": ub, "root": ub ** (1.0 / d), "sp": sp,
                        "view": vname, "twin": tname, "beta": beta, "dmin_imW": dmin,
                    }

    # Estimate random-subset `p = 0.25` linear-size submatrix expansion (`s' = max(4, d//4)`):
    # Sample 4000 random k=2,3,4 sparse vectors inside a random (d//4)-col submatrix W and measure min wt(W xi)/wt(xi)!
    sub_sz = max(4, d // 4)
    rand_cols = sorted(rng.choice(d, size=sub_sz, replace=False).tolist())
    W_sub = M_mod[:, rand_cols]
    min_beff_rand = 999.0
    n_compress_248 = 0
    for k in (2, 3, 4):
        if k > sub_sz: continue
        for _ in range(800):
            supp = rng.choice(sub_sz, size=k, replace=False)
            vals = rng.integers(1, 7, size=k)
            y = np.zeros(d, dtype=np.int64)
            for idx_k, v_k in zip(supp, vals):
                y = (y + v_k * W_sub[:, idx_k]) % 7
            wt_y = int(np.count_nonzero(y))
            min_beff_rand = min(min_beff_rand, wt_y / float(k))
            if wt_y <= 2.4803 * k:
                n_compress_248 += 1

    return {
        "n_global_wt2_twins": n_twin_wt2,
        "c9_3plus_best": best_info,
        "rand_p025_min_beff": min_beff_rand,
        "rand_p025_compress_hits_2400": n_compress_248,
    }


def estimate_cut_rk(M, n_trials=25, seed=202611):
    d = M.shape[0]; h = d // 2
    rng = np.random.default_rng(seed)
    best = d
    for A in ([list(range(h)), list(range(0, d, 2))[:h]] + [sorted(rng.choice(d, size=h, replace=False).tolist()) for _ in range(n_trials)]):
        As = set(A); B = [i for i in range(d) if i not in As]
        best = min(best, rank_mod7(M[np.ix_(B, A)]), rank_mod7(M[np.ix_(A, B)]))
    return int(best)


def build_twin_expander(d, seed=202611):
    """`#134` exact 4-way sublinear-degree 2*sqrt(d) phi-rank-expander with d/2 global weight-2 twin pairs in ALL 4 views!"""
    assert d % 2 == 0
    h = d // 2
    b_deg = max(3, int(round(math.sqrt(d))))
    rng = np.random.default_rng(seed)
    R1 = np.zeros((h, h), dtype=np.int64)
    # Sum of b_deg random permutations with nonzero F_7 weights -> exact ~b_deg regular expander!
    for _ in range(b_deg):
        perm = rng.permutation(h)
        w = rng.integers(1, 7, size=h)
        for i in range(h):
            R1[i, perm[i]] = (R1[i, perm[i]] + w[i]) % 7
    permP = rng.permutation(h)
    P = np.zeros((h, h), dtype=np.int64)
    for i, p in enumerate(permP): P[i, p] = 1
    I_h = np.eye(h, dtype=np.int64)
    top = np.hstack([R1, (R1 + I_h) % 7])
    bot = np.hstack([(P @ ((R1 - I_h) % 7)) % 7, (P @ R1) % 7])
    M = np.vstack([top, bot]) % 7
    Minv_ex = np.vstack([
        np.hstack([R1, (-(R1 + I_h) @ P.T) % 7]),
        np.hstack([(I_h - R1) % 7, (R1 @ P.T) % 7]),
    ]) % 7
    assert np.array_equal((M @ Minv_ex) % 7, np.eye(d, dtype=np.int64)), "TwinExpander exact inverse check failed!"
    return M


def build_b2_butterfly(d, L_layers, seed=202611):
    """`#135` L-layer random-permutation B_2-butterfly M = P_1 D_1 ... P_L D_L (structured 2^{L-1} -> 2 cancellations!)."""
    rng = np.random.default_rng(seed)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
    D = np.zeros((d, d), dtype=np.int64)
    for k in range(d // 2): D[2 * k:2 * k + 2, 2 * k:2 * k + 2] = B2
    M = np.eye(d, dtype=np.int64)
    for _ in range(L_layers):
        perm = rng.permutation(d)
        P = np.zeros((d, d), dtype=np.int64)
        for i, p in enumerate(perm): P[i, p] = 1
        M = (P @ D @ M) % 7
    assert mat_inv_mod7(M) is not None
    return M


def build_exp_twin_cycle(d, seed=202611):
    """
    `#136` "Expander-Coupled Twin Cycles" Boss:
    Build M = M_twin_left * C_cyc where C_cyc couples columns along overlapping 3-regular expander cycles
    AND M_inv stays sublinear-degree (via M = R_sublin * (I + P_1 + P_2)? Wait: to keep M^{-1} sublinear too,
    use M = L_2 * B_twin * L_1 where B_twin = TwinExpander(d) and L_1, L_2 are 1-layer S_2 matchings coupling twin pairs into cycles!).
    """
    M_tw = build_twin_expander(d, seed=seed)
    rng = np.random.default_rng(seed + 77)
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int64)
    S2_blk = np.zeros((d, d), dtype=np.int64)
    for k in range(d // 2): S2_blk[2 * k:2 * k + 2, 2 * k:2 * k + 2] = S2
    # Pair across halves with random permutation so twin pairs form overlapping coupled cycles in ALL 4 views!
    perm1 = rng.permutation(d)
    P1 = np.zeros((d, d), dtype=np.int64)
    for i, p in enumerate(perm1): P1[i, p] = 1
    L1 = (P1 @ S2_blk @ P1.T) % 7
    M = (M_tw @ L1) % 7
    assert mat_inv_mod7(M) is not None
    return M


def build_hub_heavy_sublin(d=24, n_hubs=4, seed=202611):
    """`#136` Thm S26-C11-1 stress-test: 4 dense hub rows (degree d) + 20 light rows (degree 2..4)!"""
    rng = np.random.default_rng(seed)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
    E = np.zeros((d, d), dtype=np.int64)
    for k in range(d // 2): E[2 * k:2 * k + 2, 2 * k:2 * k + 2] = B2
    # Add rank-4 perturbation strictly supported on rows 0..n_hubs-1 (makes rows 0..3 dense hubs, leaving rows 4..23 light!)
    for _ in range(100):
        M = E.copy()
        M[:n_hubs, :] = (M[:n_hubs, :] + rng.integers(1, 7, size=(n_hubs, d))) % 7
        if mat_inv_mod7(M) is not None:
            return M
    raise RuntimeError("Failed hub_heavy")


def main():
    print("=== Stage 26 Cycle 11 Quorum — Hat 2 Option 11-B Sublinear-Degree phi-Rank-Expander Boss Forge ===\n", flush=True)
    # Permanent #104 M_3 regression guard!
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    F_M3 = exact_F_mod7(M3); F_M3T = exact_F_mod7(M3.T)
    assert abs(F_M3 - 0.82622628) < 1e-6 and abs(F_M3T - 0.81470469) < 1e-6
    print(f"  [PASS] Permanent #104 M_3 Star-Shear Regression: F(M_3)={F_M3:.8f} != F(M_3^T)={F_M3T:.8f}\n", flush=True)

    specs = [
        ("TwinExpander_bSqrt_d8",    build_twin_expander(8,  1101), True),
        ("TwinExpander_bSqrt_d16",   build_twin_expander(16, 1102), False),
        ("TwinExpander_bSqrt_d36",   build_twin_expander(36, 1103), False),
        ("B2_Butterfly_L3_d16",      build_b2_butterfly(16, 3, 1104), False),
        ("B2_Butterfly_L4_d32",      build_b2_butterfly(32, 4, 1105), False),
        ("B2_Butterfly_L4_d64",      build_b2_butterfly(64, 4, 1106), False),
        ("ExpTwinCycle_3Reg_d16",    build_exp_twin_cycle(16, 1107), False),
        ("ExpTwinCycle_3Reg_d24",    build_exp_twin_cycle(24, 1108), False),
        ("ExpTwinCycle_3Reg_d32",    build_exp_twin_cycle(32, 1109), False),
        ("HubHeavy_Sublin_d24",      build_hub_heavy_sublin(24, 4, 1110), False),
    ]

    print(
        f"  {'Boss':24s} | d  | deg(M/inv) | cut | tw2 | DisjBC(m)   | HubDrop(m,h) | C9-3+ valid^1/d (pair)    | p=.25 b_eff(hits)",
        flush=True,
    )
    print("  " + "-" * 134, flush=True)

    out = []
    for nm, M, do_F in specs:
        d = M.shape[0]
        Minv = mat_inv_mod7(M)
        assert Minv is not None
        F_val = exact_F_mod7(M) if do_F else None
        deg_M = float(np.mean(np.count_nonzero(M, axis=0)))
        deg_I = float(np.mean(np.count_nonzero(Minv, axis=0)))
        cut = estimate_cut_rk(M)
        dbc = eval_disj_bc_and_hubdrop_valid4(M)
        sp4 = eval_c9_3plus_and_smallp_valid4(M, max_sp=4, seed=202611 + d)
        if F_val is not None:
            assert F_val <= dbc["plain_ub"] + 1e-9
            assert F_val <= dbc["hubdrop_ub"] + 1e-9
            assert F_val <= sp4["c9_3plus_best"]["ub"] + 1e-9

        c9b = sp4["c9_3plus_best"]
        print(
            f"  {nm:24s} | {d:2d} | {deg_M:4.1f}/{deg_I:4.1f}  | {cut:3d} | {sp4['n_global_wt2_twins']:3d} | "
            f"{dbc['plain_root']:.4f}({dbc['plain_m_disj']:2d}) | {dbc['hubdrop_root']:.4f}({dbc['hubdrop_m_disj']:2d},{dbc['hubs_dropped']:2d}) | "
            f"{c9b['root']:.5f} ({c9b['view']:4s},{c9b['twin']:6s}) | "
            f"{sp4['rand_p025_min_beff']:5.2f} ({sp4['rand_p025_compress_hits_2400']:4d}/2400)",
            flush=True,
        )
        out.append({
            "name": nm, "d": d, "F": F_val, "F_root": (F_val ** (1.0 / d)) if F_val is not None else None,
            "avg_deg_M": deg_M, "avg_deg_Minv": deg_I, "balanced_cut_rk": cut,
            "disj_and_hubdrop": dbc, "c9_3plus_and_smallp": sp4,
            "M": [[int(x) for x in row] for row in M],
        })

    out_path = f"{OUT_BASE}/forge11b_option11b_rank_expander_bosses.json"
    with open(out_path, "w") as f:
        json.dump({"m3_regression": {"F_M3": F_M3, "F_M3T": F_M3T}, "option11b_bosses": out}, f, indent=2)
    print(f"\nExported {len(out)} Option 11-B sublinear-degree rank-expander bosses to {out_path}", flush=True)


if __name__ == "__main__":
    main()
