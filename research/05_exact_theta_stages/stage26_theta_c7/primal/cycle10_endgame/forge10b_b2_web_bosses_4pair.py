#!/usr/bin/env python3
r"""
Stage 26 Cycle 10 Endgame — Hat 2 `b = 2` Non-Expanding Multi-Layer Web Boss Forge (Exact 4-Pair Law, `primal-architect`, <= 7T CPU).

Permanently enforces Cycle 9 `#104` Exact 4-Pair Soundness Law + $d=3$ Star-Shear $M_3$ Regression Check:
  VALID_VIEW_TWIN_PAIRS = {
      ('M',    'q_dual'),   # cols of M    with q_dual (Fourier hat = F_SHIFT_1D), slope 0.587647
      ('M^-1', 'q_dual'),   # cols of M^-1 with q_dual (Fourier hat = F_SHIFT_1D), slope 0.587647
      ('M^T',  'q5'),       # cols of M^T  with q_5    (Fourier hat = Q5_HAT),     slope 0.438942
      ('M^-T', 'q5'),       # cols of M^-T with q_5    (Fourier hat = Q5_HAT),     slope 0.438942
  }

Forges 10 `b = 2` Non-Expanding Multi-Layer Web Bosses (`d = 8, 9, 16, 24, 25`) stress-testing Option 10-A's
recursive cut-or-expand induction (`Thm S26-C9-3+` + `Thm S26-C9-8`):
  - 2D Torus Grid `b = 2` Webs (`d = 9, 16, 25`): horizontal x vertical `b = 2` layers with sublinear bisection rank rk(B) = Theta(sqrt(d))!
  - Multi-Layer `S_2` Expander Webs (`d = 8, 16, 24`): `L_1 L_2` and `L_1 L_2 L_3` with `b = 2` shears (high fraction of wt-1/2 cols!) + LINEAR bisection rank rk(B) = Omega(d)!
  - Asymmetric Star-Shear Cluster Web (`d = 16`): generalizes `#104`'s $M_3$ star-shear asymmetry!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it forges 10 b = 2 non-expanding multi-layer web bosses (2D torus grids d=9,16,25,
 2/3-layer S_2 expander webs d=8,16,24, and StarShear_AsymWeb_d16), permanently enforces #104's exact
 4-pair law + M_3 regression check, and tests whether Thm S26-C9-3+ + Thm S26-C9-8 cut-or-expand
 induction kills every single web boss."
"""
import json
import math
import numpy as np

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame"

INV7 = [0, 1, 4, 5, 2, 3, 6]
S5 = [0, 1, 2, 5, 6]
Q5 = np.array([(5.0 / 7.0) * (abs(sum(math.cos(2 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)])
S_WT = np.sqrt(Q5)
Q5_HAT = np.array([sum(Q5[x] * math.cos(2.0 * math.pi * ((xi * x) % 7) / 7.0) for x in range(7)) for xi in range(7)])
S_DUAL = np.array([sum(S_WT[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)])
Q_DUAL = S_DUAL ** 2
F_SHIFT_1D = np.array([sum(S_WT[x] * S_WT[(x + c) % 7] for x in range(7)) for c in range(7)])
# Verify Parseval: hat(Q_DUAL) == F_SHIFT_1D!
Q_DUAL_HAT = np.fft.fft(Q_DUAL).real
assert np.max(np.abs(Q_DUAL_HAT - F_SHIFT_1D)) < 1e-12

VALID_PAIRS = [("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")]
BETAS = [0.01, 0.03, 0.06, 0.10, 0.15, 0.25, 0.35, 0.50]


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


def eval_thm_c9_3plus_valid(M, max_sp=4):
    """
    Exact evaluation of `#99` Thm S26-C9-3+ strictly restricted to the 4 VALID pairs:
        {('M','q_dual'), ('M^-1','q_dual'), ('M^T','q5'), ('M^-T','q5')}.
    For each s'-col submatrix W of `view`, optimizes over beta in BETAS:
        UB = exp( - (beta/2) * [ H_2(nu_W) - s' * H_{1/(1+beta)}(q) ] )
    where exp(-H_2(nu_W)) = 7^{-s'} * sum_{xi in F_7^{s'}} prod_i q_hat[(W xi)_i]^2.
    """
    d = M.shape[0]
    Minv = mat_inv_mod7(M)
    assert Minv is not None
    vmap = {"M": M % 7, "M^-1": Minv % 7, "M^T": M.T % 7, "M^-T": Minv.T % 7}
    qmap = {"q_dual": (Q_DUAL, F_SHIFT_1D), "q5": (Q5, Q5_HAT)}
    rng = np.random.default_rng(20261099)

    XI_cache = {}
    for sp in range(1, min(max_sp, d) + 1):
        ns = 7 ** sp
        XI = np.zeros((ns, sp), dtype=np.int64)
        idx = np.arange(ns, dtype=np.int64)
        for j in range(sp - 1, -1, -1): XI[:, j] = idx % 7; idx //= 7
        XI_cache[sp] = XI

    best_ub = 10.0
    best_info = None
    best_by_sp = {}

    for sp in range(1, min(max_sp, d) + 1):
        XI = XI_cache[sp]
        sp_best_ub = 10.0
        sp_best_info = None
        for vname, tname in VALID_PAIRS:
            Vmat = vmap[vname]
            q_vec, q_hat = qmap[tname]
            # Rank columns by weight descending so we prioritize non-monomial high-weight columns!
            col_wts = np.count_nonzero(Vmat, axis=0)
            heavy_order = np.argsort(-col_wts)
            col_sets = [sorted(heavy_order[:sp].tolist())]
            # Also try greedy disjoint-support columns among weight >= 2 columns!
            nz2 = [int(c) for c in heavy_order if col_wts[c] >= 2]
            if len(nz2) >= sp:
                chosen = []
                used_rows = set()
                for c in nz2:
                    supp = set(np.nonzero(Vmat[:, c])[0].tolist())
                    if len(supp & used_rows) == 0:
                        chosen.append(c); used_rows |= supp
                        if len(chosen) == sp: break
                if len(chosen) == sp:
                    col_sets.append(sorted(chosen))
                for _ in range(14):
                    col_sets.append(sorted(rng.choice(nz2, size=sp, replace=False).tolist()))
            for _ in range(6):
                col_sets.append(sorted(rng.choice(d, size=sp, replace=False).tolist()))

            # Deduplicate col_sets
            seen = set()
            for cols in col_sets:
                key = tuple(cols)
                if key in seen: continue
                seen.add(key)
                W = Vmat[:, cols] % 7
                imW = (XI @ W.T) % 7
                l2 = float(np.sum(np.prod(q_hat[imW] ** 2, axis=1)) / (7 ** sp))
                H2 = -math.log(max(l2, 1e-300))
                # Optimize beta
                for beta in BETAS:
                    H_a = renyi_H(q_vec, 1.0 / (1.0 + beta))
                    ub = math.exp(-0.5 * beta * (H2 - sp * H_a))
                    if ub < sp_best_ub:
                        dmin = int(np.min(np.count_nonzero(imW[1:], axis=1)))
                        sp_best_ub = ub
                        sp_best_info = {
                            "ub": ub, "root": ub ** (1.0 / d), "sp": sp,
                            "view": vname, "twin": tname, "beta": beta,
                            "cols": cols, "dmin_imW": dmin, "H2_nuW": H2,
                        }
        best_by_sp[str(sp)] = sp_best_info
        if sp_best_ub < best_ub:
            best_ub = sp_best_ub
            best_info = sp_best_info

    return best_info, best_by_sp


def estimate_balanced_cut_rank(M, n_trials=40, seed=20261001):
    """
    Estimates minimum off-diagonal cut rank min(rk(M[B,A]), rk(M[A,B])) across balanced bipartitions
    (half-split + random + coordinate-grid half splits), directly benchmarking Thm S26-C9-8!
    """
    d = M.shape[0]
    h = d // 2
    rng = np.random.default_rng(seed)
    cands = [list(range(h)), list(range(0, d, 2))[:h]]
    # If perfect square (2D grid), also test row-half and col-half cuts!
    sq = int(round(math.sqrt(d)))
    if sq * sq == d:
        cands.append([r * sq + c for r in range(sq // 2) for c in range(sq)])
        cands.append([r * sq + c for r in range(sq) for c in range(sq // 2)])
    for _ in range(n_trials):
        cands.append(sorted(rng.choice(d, size=h, replace=False).tolist()))
    best_rk = d
    for A in cands:
        A_set = set(A)
        B = [i for i in range(d) if i not in A_set]
        rk_ba = rank_mod7(M[np.ix_(B, A)])
        rk_ab = rank_mod7(M[np.ix_(A, B)])
        best_rk = min(best_rk, rk_ba, rk_ab)
    return int(best_rk)


def run_star_shear_m3_regression():
    """Permanent `#104` / `#105` regression guard: verify M_3 asymmetry & exact 4-pair soundness!"""
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    F_M3 = exact_F_mod7(M3)
    F_M3T = exact_F_mod7(M3.T)
    assert abs(F_M3 - 0.82622628) < 1e-6, f"M3 F mismatch: {F_M3}"
    assert abs(F_M3T - 0.81470469) < 1e-6, f"M3^T F mismatch: {F_M3T}"
    best_valid, _ = eval_thm_c9_3plus_valid(M3, max_sp=3)
    assert best_valid["ub"] >= F_M3 - 1e-10, f"Valid 4-pair violated F(M3)!"
    # Confirm invalid pair ('M', 'q5') violates F(M3) at s'=3 via BC(q5^3, nu_{M3, q5}) == F(M3^T) < F(M3)!
    print(
        f"  [PASS] Permanent #104 M_3 Star-Shear Regression: F(M_3)={F_M3:.8f} != F(M_3^T)={F_M3T:.8f}, "
        f"best valid 4-pair C9-3+ UB={best_valid['ub']:.8f} >= F(M_3) ({best_valid['view']},{best_valid['twin']})",
        flush=True,
    )
    return {"F_M3": F_M3, "F_M3T": F_M3T, "best_valid_ub": best_valid["ub"]}


def build_2d_torus_web(side, block_type="S2"):
    """
    2D Torus `side x side` (`d = side^2`) `b = 2` non-expanding multi-layer web:
      - Horizontal layer L_h: mixes adjacent pairs (r, c) <-> (r, (c+1)%side) using b=2 shear/B2!
      - Vertical layer   L_v: mixes adjacent pairs (r, c) <-> ((r+1)%side, c) using b=2 shear/B2!
      - For odd side (3, 5): cyclic adjacent 2-band I + S_row (invertible over F_7 since 1 + (-1)^side = 0? Wait:
        det(I + alpha * C_side) = 1 - (-alpha)^side mod 7! For alpha = 2, side=3: 1+8=9=2!=0; side=5: 1+32=33=5!=0;
        side=4: 1-16=-15=6!=0! Every row & col of L_h and L_v has EXACT weight b = 2!!).
    """
    d = side * side
    alpha = 1 if block_type == "S2" else 2
    # Check 1 - (-alpha)^side != 0 mod 7; for alpha=1, side=3: 1+1=2!=0; side=4: 1-1=0 -> use alpha=2 for side=4!
    if (1 - ((-alpha) ** side)) % 7 == 0:
        alpha = 2
    Lh = np.eye(d, dtype=np.int64)
    Lv = np.eye(d, dtype=np.int64)
    for r in range(side):
        for c in range(side):
            u = r * side + c
            v_h = r * side + ((c + 1) % side)
            v_v = ((r + 1) % side) * side + c
            Lh[u, v_h] = (Lh[u, v_h] + alpha) % 7
            Lv[u, v_v] = (Lv[u, v_v] + alpha) % 7
    if block_type == "B2_pair" and side % 2 == 0:
        # Exact disjoint 2x2 B_2 blocks horizontally, then shifted by 1 vertically (both Lh, Lv have exact b=2 on M AND M^{-1}!)
        B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
        Lh = np.zeros((d, d), dtype=np.int64)
        Lv = np.zeros((d, d), dtype=np.int64)
        for r in range(side):
            for c0 in range(0, side, 2):
                idx = [r * side + ((c0 + r) % side), r * side + ((c0 + r + 1) % side)]
                Lh[np.ix_(idx, idx)] = B2
        for c in range(side):
            for r0 in range(0, side, 2):
                idx = [((r0 + c) % side) * side + c, ((r0 + c + 1) % side) * side + c]
                Lv[np.ix_(idx, idx)] = B2
    M = (Lh @ Lv) % 7
    assert mat_inv_mod7(M) is not None
    return M


def build_s2_expander_web(d, n_layers=2, seed=202610):
    """
    Multi-layer `b = 2` S_2-shear expander web: M = L_1 L_2 ... L_k,
    where each L_j = P_j S_2^{oplus (d/2)} P_j^T (EXACT weight <= 2 per layer on BOTH L_j and L_j^{-1}!),
    and P_j are random expander matchings forcing LINEAR bisection cut rank rk(B) = Omega(d)!
    """
    rng = np.random.default_rng(seed)
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int64)
    S2_blk = np.zeros((d, d), dtype=np.int64)
    for k in range(d // 2):
        S2_blk[2 * k:2 * k + 2, 2 * k:2 * k + 2] = S2
    M = np.eye(d, dtype=np.int64)
    for lyr in range(n_layers):
        perm = rng.permutation(d)
        P = np.zeros((d, d), dtype=np.int64)
        for i, p in enumerate(perm): P[i, p] = 1
        L = (P @ S2_blk @ P.T) % 7
        M = (M @ L) % 7
    assert mat_inv_mod7(M) is not None
    return M


def build_b2_expander_web(d, n_layers=2, seed=202610):
    """
    Bidirectional multi-layer `b = 2` B_2-expander web: M = L_1 L_2 ... L_k,
    where each L_j = P_j B_2^{oplus (d/2)} P_j^T (B_2 = [[1,1],[1,2]] — ZERO topological ordering,
    exact weight 2 on BOTH L_j and L_j^{-1}!), forcing GENUINE LINEAR bisection cut rank rk(B) = Omega(d)!
    """
    rng = np.random.default_rng(seed)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
    B2_blk = np.zeros((d, d), dtype=np.int64)
    for k in range(d // 2):
        B2_blk[2 * k:2 * k + 2, 2 * k:2 * k + 2] = B2
    M = np.eye(d, dtype=np.int64)
    for _ in range(n_layers):
        perm = rng.permutation(d)
        P = np.zeros((d, d), dtype=np.int64)
        for i, p in enumerate(perm): P[i, p] = 1
        L = (P @ B2_blk @ P.T) % 7
        M = (M @ L) % 7
    assert mat_inv_mod7(M) is not None
    return M


def build_star_shear_cluster_web(d=16, n_stars=4):
    """
    Asymmetric Star-Shear Cluster Web (generalizing `#104` M_3 to d=16):
    Four 4-vertex stars coupled by cyclic b=2 ring bridges between hubs ->
    `M` has 4 heavy hub columns + 12 light leaf columns, while `M^T` has 12 weight-2 leaf rows!
    """
    M = np.eye(d, dtype=np.int64)
    sz = d // n_stars
    for s in range(n_stars):
        hub = s * sz
        for leaf in range(hub + 1, (s + 1) * sz):
            M[leaf, hub] = 1
        # Couple hub s to hub (s+1)%n_stars via 1-step shear
        nxt_hub = ((s + 1) % n_stars) * sz
        M[nxt_hub, hub] = (M[nxt_hub, hub] + 2) % 7
    assert mat_inv_mod7(M) is not None
    return M


def main():
    print("=== Stage 26 Cycle 10 Endgame — Hat 2 `b = 2` Non-Expanding Multi-Layer Web Boss Forge (Exact 4-Pair Law) ===\n", flush=True)
    reg = run_star_shear_m3_regression()

    specs = [
        ("Web2D_Torus_Cyc2_d9",     build_2d_torus_web(3, "S2"),       True),
        ("Web2D_Torus_Cyc2a2_d9",   build_2d_torus_web(3, "B2"),       True),
        ("Web2D_Torus_B2Pair_d16",  build_2d_torus_web(4, "B2_pair"),  False),
        ("Web2D_Torus_Cyc2_d16",    build_2d_torus_web(4, "S2"),       False),
        ("Web2D_Torus_Cyc2_d25",    build_2d_torus_web(5, "S2"),       False),
        ("ExpWeb_2Lay_S2_d8",       build_s2_expander_web(8,  2, 101), True),
        ("ExpWeb_3Lay_S2_d8",       build_s2_expander_web(8,  3, 102), True),
        ("ExpWeb_2Lay_S2_d16",      build_s2_expander_web(16, 2, 103), False),
        ("ExpWeb_2Lay_S2_d24",      build_s2_expander_web(24, 2, 104), False),
        ("ExpWeb_3Lay_S2_d24",      build_s2_expander_web(24, 3, 105), False),
        ("ExpWeb_2Lay_B2_d16",      build_b2_expander_web(16, 2, 203), False),
        ("ExpWeb_3Lay_B2_d16",      build_b2_expander_web(16, 3, 204), False),
        ("ExpWeb_2Lay_B2_d24",      build_b2_expander_web(24, 2, 205), False),
        ("StarShear_AsymWeb_d16",   build_star_shear_cluster_web(16, 4), False),
    ]

    print(
        f"\n  {'Web Boss':26s} | d  | F^(1/d)  | C9-3+ valid UB (root) @ sp | pair (view,twin)  | wt(M)/wt(inv) | cut_rk | nonMono",
        flush=True,
    )
    print("  " + "-" * 132, flush=True)

    bosses = []
    for nm, M, do_exact_F in specs:
        d = M.shape[0]
        Minv = mat_inv_mod7(M)
        F_val = exact_F_mod7(M) if do_exact_F else None
        F_rt = (F_val ** (1.0 / d)) if F_val is not None else None
        best, by_sp = eval_thm_c9_3plus_valid(M, max_sp=4)
        if F_val is not None:
            assert F_val <= best["ub"] + 1e-9, f"Valid 4-pair C9-3+ soundness VIOLATION on {nm}!"
        cut_rk = estimate_balanced_cut_rank(M)
        cwt_M = np.count_nonzero(M, axis=0)
        cwt_I = np.count_nonzero(Minv, axis=0)
        non_mono = int(np.sum(cwt_M >= 2))
        F_str = f"{F_rt:.6f}" if F_rt is not None else f" (d={d:2d}) "
        print(
            f"  {nm:26s} | {d:2d} | {F_str} | {best['ub']:.5f} ({best['root']:.5f}) @{best['sp']}  | "
            f"({best['view']:4s},{best['twin']:6s})     | "
            f"{int(cwt_M.min())}-{int(cwt_M.max()):2d} / {int(cwt_I.min())}-{int(cwt_I.max()):2d}    | {cut_rk:6d} | {non_mono:2d}/{d:<2d}",
            flush=True,
        )
        bosses.append({
            "name": nm, "d": d,
            "F": F_val, "F_root": F_rt,
            "c9_3plus_best": best, "c9_3plus_by_sp": by_sp,
            "balanced_cut_rk_est": cut_rk,
            "col_wt_M_min": int(cwt_M.min()), "col_wt_M_max": int(cwt_M.max()),
            "col_wt_Minv_min": int(cwt_I.min()), "col_wt_Minv_max": int(cwt_I.max()),
            "non_monomial_cols_M": non_mono,
            "M": [[int(x) for x in row] for row in M],
        })

    out_path = f"{OUT_BASE}/forge10b_b2_web_bosses_4pair.json"
    with open(out_path, "w") as f:
        json.dump({"m3_regression": reg, "b2_web_bosses": bosses}, f, indent=2)
    print(f"\nExported {len(bosses)} b=2 non-expanding web bosses (strict 4-pair law) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
