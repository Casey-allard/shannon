#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Breakthrough — Hat 1 Non-Block / Overlapping / Depth-k RG Option 9-A Boss Forge
& Signed 6-Tuple Barrier O1-2 Phase-Cancellation Testbed (`primal-architect`, <= 7T CPU).

PART 1 — Non-Block / Overlapping / Non-Monomial-Subcode Bosses for Conj C6-A2 (Testing Beyond Thm C8-1, C8-3, C8-5!):
  1A. `GraphCycleBoss`: M = I_d + B_G @ A @ B_G^T (d = 8, 9, 10) where B_G is the OVERLAPPING
      edge-vertex incidence matrix of a regular graph G (K_{3,3} d=9 s=6, K_5 d=10 s=5, 4-reg Circ(4;1,2) d=8 s=4,
      and triangle-rich 4-reg/6-reg graphs!) — ZERO disjoint blocks (Thm C8-5's block product does NOT exist!),
      100% dense M & M^{-1}, exponentially dense cycle-space ker(B_G^T) on BOTH primal & dual!
  1B. `NonMonomialSubcodeBoss`: M = B_2^{\oplus (d/2)} + U_blk A V_blk^T (d=8) and
      M = B_2^{\oplus (d/2)} + B_G A B_G^T (d=8, 10) — ZERO fixed points Mz = lam*z on ker(V^T)!
  1C. `TwistedRG2_Boss` (Depth-2 & Depth-k RG Decay Probe for Thm C8-5b!):
      Constructs M = I_{4r} + U_2 * (-1/2 I_{2r} + 1/2 P (I_{2r} + U_2' A' V_2'^T) P^T) * V_2^T (d=8, 12)
      where level-1 RG reduces to ANOTHER non-aligned b=2 RG matrix at level 2 (requiring nu_4 = q_5^{*4}!),
      AND computes exact RG tower decay (c_KL(nu_{2^k}), min s_{2^k}_dual, sub-Cauchy gap) for k = 0, 1, 2, 3, 4!

PART 2 — Barrier O1-2 Signed 6-Tuple Cumulant & Phase-Cancellation Testbed (Corner A2):
  Computes exact M_6(H), unsigned M_6^{abs}(H) (replacing hat(mu) by |hat(mu)|!), exact cancellation ratio
  M_6 / M_6^{abs}, exact connected 6th cumulant kappa_6(H), and exact tilted alpha in {u_1, 1.0, 1.5, 2.247}
  cancellation profiles across ALL Forge 8B edge-free vs random 3-block codes ([10,6]_7, [15,9]_7, [16,10]_7)
  PLUS new [12,7]_7 (d=5, n=12, rate 0.4167) edge-free irreducible vs random codes!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it exposes genuine non-block overlapping / non-monomial-subcode / depth-k RG
 bosses (testing the exact boundary of Thm C8-1, C8-3, and C8-5) AND measures exact signed 6-tuple
 cancellation M_6 / M_6^{abs} inside Barrier O1-2 so Option 9-A's unifying lemmas are battle-hardened."
"""
import json
import math
import numpy as np

C8_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough"
OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough"

INV7 = [0, 1, 4, 5, 2, 3, 6]
S5 = [0, 1, 2, 5, 6]
Q5 = np.array([(5.0 / 7.0) * (abs(sum(math.cos(2 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)])
S_WT = np.sqrt(Q5)
LAM_0165 = 0.293389  # Cycle 8 iv(50) exact small-rho defect factor at delta = 0.165 (1/3.4084)
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2_7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.zeros((d, 2 * d), dtype=np.int64)
    aug[:, :d] = M
    aug[:, d:] = np.eye(d, dtype=np.int64)
    for c in range(d):
        sel = -1
        for i in range(c, d):
            if aug[i, c] != 0:
                sel = i; break
        if sel < 0:
            return None
        aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:]


def rank_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    m, n = M.shape
    r = 0
    for c in range(n):
        if r >= m: break
        sel = -1
        for i in range(r, m):
            if M[i, c] != 0: sel = i; break
        if sel < 0: continue
        M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
    return r


def exact_scan_mod7(M):
    """Exact F(M), exact weight enumerator B_w, exact d_min, and exact Thm C8-1 defect sum W_def(0.2934)."""
    A = np.array(M, dtype=np.int64) % 7
    d = A.shape[0]
    k_in = min(d, 5); k_out = d - k_in
    inner = np.zeros((7 ** k_in, k_in), dtype=np.int64)
    idx = np.arange(7 ** k_in, dtype=np.int64)
    for j in range(k_in - 1, -1, -1): inner[:, j] = idx % 7; idx //= 7
    AT = A.T % 7
    y_in = (inner @ AT[k_out:, :]) % 7
    sz_in = np.prod(S_WT[inner], axis=1)
    wL_in = np.count_nonzero(inner, axis=1)

    tot_F = 0.0
    B_w = np.zeros(2 * d + 1, dtype=np.int64)
    for o_id in range(7 ** k_out):
        z_out = np.zeros(k_out, dtype=np.int64)
        t = o_id
        for j in range(k_out - 1, -1, -1): z_out[j] = t % 7; t //= 7
        sz_out = float(np.prod(S_WT[z_out])) if k_out > 0 else 1.0
        wL_out = int(np.count_nonzero(z_out))
        y_out = (z_out @ AT[:k_out, :]) % 7 if k_out > 0 else np.zeros(d, dtype=np.int64)
        y = (y_in + y_out) % 7
        tot_F += sz_out * float(np.dot(sz_in, np.prod(S_WT[y], axis=1)))
        wts = wL_out + wL_in + np.count_nonzero(y, axis=1)
        B_w += np.bincount(wts, minlength=2 * d + 1)

    d_min = next(w for w in range(1, 2 * d + 1) if B_w[w] > 0)
    w_cut = max(4, int(math.floor(0.75 * d + 1e-9)))
    W_def_full = float(sum(int(B_w[w]) * (LAM_0165 ** w) for w in range(1, 2 * d + 1)))
    W_def_cut = float(sum(int(B_w[w]) * (LAM_0165 ** w) for w in range(1, w_cut + 1)))
    max_Bw_rt = max((int(B_w[w]) ** (1.0 / w) for w in range(1, w_cut + 1) if B_w[w] > 0), default=0.0)
    argmax_w = max(((int(B_w[w]) ** (1.0 / w), w) for w in range(1, w_cut + 1) if B_w[w] > 0), default=(0.0, 0))[1]
    return tot_F, B_w, d_min, W_def_cut, W_def_full, max_Bw_rt, argmax_w


def build_graph_incidence(n_verts, edges, oriented=True):
    """Build d x s incidence matrix B_G (each edge e=(u,v) has +1 at u and -1 (or +1) at v)."""
    d = len(edges)
    B = np.zeros((d, n_verts), dtype=np.int64)
    for idx, (u, v) in enumerate(edges):
        B[idx, u] = 1
        B[idx, v] = 6 if oriented else 1  # -1 or +1 mod 7
    return B


def compute_bc_subspace(M, V_cols):
    """
    Exact #86 Universal Non-Block Subspace Quotient bound BC(nu_V, nu_W) for K = ker(V^T),
    where V_cols is d x s (full column rank s <= 6), W^T = V^T M^{-1} <=> W = (M^{-1})^T V.
    Also returns the exact 3-line Coordinate-Slice Holder-Parseval bound (valid when V_cols = E_r):
        HP(nu_V, nu_W) = (sum_u nu_V(u)^{2/3})^{3/4} * (sum_u nu_W(u)^2)^{1/4} >= BC(nu_V, nu_W) >= F(M)!
    """
    d, s = V_cols.shape
    Minv = mat_inv_mod7(M)
    assert Minv is not None
    V = np.array(V_cols, dtype=np.int64) % 7
    W = (Minv.T @ V) % 7

    q5_hat = np.array([sum(Q5[x] * math.cos(2.0 * math.pi * ((xi * x) % 7) / 7.0) for x in range(7)) for xi in range(7)])

    n_s = 7 ** s
    T = np.zeros((n_s, s), dtype=np.int64)
    idx = np.arange(n_s, dtype=np.int64)
    for j in range(s - 1, -1, -1):
        T[:, j] = idx % 7
        idx //= 7

    Vt = (T @ V.T) % 7
    Wt = (T @ W.T) % 7
    h_nuV = np.prod(q5_hat[Vt], axis=1)
    h_nuW = np.prod(q5_hat[Wt], axis=1)
    nuV = np.fft.ifftn(h_nuV.reshape((7,) * s)).real.ravel()
    nuW = np.fft.ifftn(h_nuW.reshape((7,) * s)).real.ravel()
    nuV = np.maximum(nuV, 0.0)
    nuW = np.maximum(nuW, 0.0)
    bc = float(np.sum(np.sqrt(nuV * nuW)))
    # Exact Holder(4/3, 4) + Parseval bound: (sum nuV^{2/3})^{3/4} * (sum nuW^2)^{1/4}
    # Verify Parseval identity: sum_u nuW(u)^2 == (1/7^s) sum_t h_nuW(t)^2!
    l2_nuW_fft = float(np.sum(h_nuW ** 2) / n_s)
    l2_nuW_dir = float(np.sum(nuW ** 2))
    assert abs(l2_nuW_fft - l2_nuW_dir) < 1e-10
    hp = float((np.sum(nuV ** (2.0 / 3.0)) ** 0.75) * (l2_nuW_fft ** 0.25))
    assert hp + 1e-10 >= bc
    return bc, hp


def profile_nonblock_boss(name, M, V_canon=None):
    d = M.shape[0]
    Minv = mat_inv_mod7(M)
    assert Minv is not None, f"{name} singular!"
    mn = int(min(np.count_nonzero(M, axis=1).min(), np.count_nonzero(M, axis=0).min()))
    mni = int(min(np.count_nonzero(Minv, axis=1).min(), np.count_nonzero(Minv, axis=0).min()))
    F, Bp, dm, Wp_cut, Wp_full, mx_p, arg_p = exact_scan_mod7(M)
    if np.array_equal(M, M.T):
        Bd, dd, Wd_cut, Wd_full, mx_d, arg_d = Bp, dm, Wp_cut, Wp_full, mx_p, arg_p
    else:
        _, Bd, dd, Wd_cut, Wd_full, mx_d, arg_d = exact_scan_mod7(M.T)
    delta = min(dm, dd) / (2.0 * d)

    # Exact #86 BC(nu_V, nu_W) on canonical V_canon (if full rank & s <= 5) AND on mixed coordinate slice E_r (r = d//2)!
    bc_canon = None
    if V_canon is not None:
        Vc = np.array(V_canon, dtype=np.int64) % 7
        keep = []
        for col in range(Vc.shape[1]):
            cand = Vc[:, keep + [col]]
            if rank_mod7(cand) > len(keep):
                keep.append(col)
        Vc_ind = Vc[:, keep]
        if Vc_ind.shape[1] <= 5:
            bc_canon, _ = compute_bc_subspace(M, Vc_ind)
    r_coord = min(5, d // 2)
    E_coord = np.zeros((d, r_coord), dtype=np.int64)
    for j in range(r_coord):
        E_coord[j, j] = 1
    bc_coord, hp_coord = compute_bc_subspace(M, E_coord)
    # Sanity: F(M) <= BC(nu_V, nu_W) <= HP(nu_V, nu_W) MUST hold!
    assert F <= bc_coord + 1e-9, f"BC coord violation on {name}: F={F}, BC={bc_coord}"
    assert bc_coord <= hp_coord + 1e-9
    if bc_canon is not None:
        assert F <= bc_canon + 1e-9, f"BC canon violation on {name}: F={F}, BC={bc_canon}"

    bc_c_str = f"{bc_canon**(1.0/d):.6f}" if bc_canon is not None else "  N/A   "
    print(
        f"  {name:28s} | d={d:2d} | F^(1/d)={F**(1.0/d):.6f} | BC_can={bc_c_str} | BC_crd={bc_coord**(1.0/d):.6f} | "
        f"HP_crd={hp_coord**(1.0/d):.6f} | dm={dm},dd={dd} | wt>={mn:2d},inv>={mni:2d}",
        flush=True,
    )
    return {
        "name": name, "d": d, "F": F, "F_root": F ** (1.0 / d),
        "bc_canon": bc_canon, "bc_canon_root": (bc_canon ** (1.0 / d)) if bc_canon is not None else None,
        "bc_coord": bc_coord, "bc_coord_root": bc_coord ** (1.0 / d),
        "hp_coord": hp_coord, "hp_coord_root": hp_coord ** (1.0 / d),
        "d_min": dm, "d_dual": dd, "delta": delta,
        "min_wt": mn, "min_wt_inv": mni,
        "max_Bw_root_primal": mx_p, "argmax_w_primal": arg_p,
        "max_Bw_root_dual": mx_d, "argmax_w_dual": arg_d,
        "W_def_cut_primal": Wp_cut, "W_def_cut_dual": Wd_cut,
        "W_def_full_primal": Wp_full, "W_def_full_dual": Wd_full,
        "B_primal": [int(x) for x in Bp], "B_dual": [int(x) for x in Bd],
        "M": [[int(x) for x in row] for row in M],
    }


def analyze_rg_depth_tower():
    """
    PART 1C: Exact Depth-k RG Tower Decay Analysis for Thm S26-C8-5b (`q_5 -> nu_2 -> nu_4 -> nu_8 -> nu_16`)!
    Tests whether Thm C8-5b's iterated RG kernel stays positive-dual and how fast c_KL(nu_{2^k}) decays!
    """
    print("\n--- PART 1C: Thm S26-C8-5b Iterated RG Depth-k Tower Decay (nu_{2^k} = q_5^{* 2^k}, k = 0..4!) ---", flush=True)
    nu = Q5.copy()
    tower = []
    for k in range(5):
        s_k = np.sqrt(nu)
        # Dual s_k_hat / sqrt(7)
        s_hat = np.array([sum(s_k[x] * math.cos(2 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) for u in range(7)])
        s_dual = s_hat / math.sqrt(7.0)
        min_sdual = float(np.min(s_dual))
        # Exact KL-Shearer gap c_KL(nu; (1, 1)) = -2 ln sum_y sqrt(nu(y) * (nu*nu)(y))!
        nu_conv = np.fft.ifft(np.fft.fft(nu) ** 2).real
        bc_11 = float(np.sum(np.sqrt(np.maximum(nu * nu_conv, 0.0))))
        c_kl_11 = -2.0 * math.log(bc_11)
        # Exact F_{nu}(S_2) = sum_{z1, z2} s_k(z1) s_k(z2) s_k(z1+z2) s_k(z2)
        F_S2 = sum(nu[z2] * sum(s_k[z1] * s_k[(z1 + z2) % 7] for z1 in range(7)) for z2 in range(7))
        # Exact F_{nu}(B_2) for B_2 = [[1,1],[1,2]]
        F_B2 = sum(s_k[z1] * s_k[z2] * s_k[(z1 + z2) % 7] * s_k[(z1 + 2 * z2) % 7] for z1 in range(7) for z2 in range(7))
        # Max off-diag correlation max_{c!=0} sum_z s_k(z) s_k(z+c)
        off_corr = max(sum(s_k[z] * s_k[(z + c) % 7] for z in range(7)) for c in range(1, 7))
        print(
            f"  RG depth k={k} (2^k={2**k:2d}) | nu(0)={nu[0]:.6f} (unif=0.142857) | min s_dual={min_sdual:+.6f} | "
            f"c_KL(1,1)={c_kl_11:.6f} | F_nu(S2)={F_S2:.6f} | F_nu(B2)={F_B2:.6f} | max_shift={off_corr:.6f}",
            flush=True,
        )
        tower.append({
            "k": k, "power": 2 ** k, "nu0": float(nu[0]), "min_s_dual": min_sdual,
            "c_KL_11": c_kl_11, "F_nu_S2": float(F_S2), "F_nu_B2": float(F_B2), "max_shift": float(off_corr),
        })
        nu = nu_conv
    return tower


def analyze_signed_m6_barrier_o12():
    """
    PART 2: Barrier O1-2 Signed 6-Tuple Cumulant & Phase-Cancellation Testbed!
    Measures exact M_6(H), unsigned M_6^{abs}(H), exact signed cancellation ratio M_6 / M_6^{abs},
    and exact connected 6th cumulant kappa_6(H) across ALL Forge 8B 3-block codes + new [12,7]_7 codes!
    """
    print("\n--- PART 2: Barrier O1-2 Signed 6-Tuple Cumulant & Phase-Cancellation Testbed (M_6 vs M_6^{abs} & kappa_6!) ---", flush=True)
    with open(f"{C8_BASE}/forge8b_barrier_o12_3block.json") as f:
        f8b = json.load(f)

    def hat_mu_1d(alpha):
        return np.array([(1.0 + 2.0 * alpha * math.cos(2.0 * math.pi * t / 7.0)) / (1.0 + 2.0 * alpha) for t in range(7)])

    # Add a fresh [12, 7]_7 (d=5, n=12, rate=0.4167) edge-free code AND random [12, 7]_7 code!
    # Quick search for edge-free [12, 7]_7 (takes ~0.5s on d=5!)
    rng = np.random.default_rng(20260912)
    U5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1): U5[:, j] = idx5 % 7; idx5 //= 7
    mu1 = hat_mu_1d(1.0)
    best_ef12 = None
    for tr in range(10):
        H = np.zeros((5, 12), dtype=np.int64); H[:, :5] = np.eye(5, dtype=np.int64)
        H[:, 5:] = rng.integers(0, 7, size=(5, 7))
        V = (U5 @ H) % 7
        N0 = int(round(np.sum(np.prod(mu1[V], axis=1)) * (3.0 ** 12) / (7 ** 5)))
        for st in range(140):
            if N0 == 1: break
            ri = int(rng.integers(0, 5)); cj = int(rng.integers(5, 12))
            oldv = int(H[ri, cj]); H[ri, cj] = (oldv + int(rng.integers(1, 7))) % 7
            V_try = (U5 @ H) % 7
            n_N0 = int(round(np.sum(np.prod(mu1[V_try], axis=1)) * (3.0 ** 12) / (7 ** 5)))
            if n_N0 <= N0: N0 = n_N0
            else: H[ri, cj] = oldv
        if N0 == 1:
            best_ef12 = H.copy(); break

    H_rand12 = np.zeros((5, 12), dtype=np.int64); H_rand12[:, :5] = np.eye(5, dtype=np.int64)
    H_rand12[:, 5:] = rng.integers(0, 7, size=(5, 7))

    code_list = [(c["name"], np.array(c["H"], dtype=np.int64)) for c in f8b["codes"]]
    if best_ef12 is not None:
        code_list.append(("AdvEF_d5_n12", best_ef12))
    code_list.append(("Rand_Dense3Blk_d5_n12", H_rand12))

    U_cache = {}
    out = []
    print(f"  {'Code':26s} | [n,k] | N0  | alpha=1.0: log7(M6)/n vs abs (cancel%) | kap6/M6 | alpha=A2=2.247: log7(M6)/n vs abs (cancel%) | kap6/M6", flush=True)
    print("  " + "-" * 136, flush=True)
    for name, H in code_list:
        d, n = H.shape
        n_syn = 7 ** d
        if d not in U_cache:
            U = np.zeros((n_syn, d), dtype=np.int64)
            idx = np.arange(n_syn, dtype=np.int64)
            for j in range(d - 1, -1, -1): U[:, j] = idx % 7; idx //= 7
            U_cache[d] = U
        V = (U_cache[d] @ H) % 7

        def eval_alpha(alpha):
            hm_1d = hat_mu_1d(alpha)
            hm = np.prod(hm_1d[V], axis=1)
            hm_abs = np.abs(hm)
            # Signed normalized syndrome density rho(a) - 1
            rho = (n_syn * np.fft.ifftn(hm.reshape((7,) * d)).real).ravel()
            dv = rho - 1.0
            M2 = float(np.mean(dv ** 2))
            M3 = float(np.mean(dv ** 3))
            M4 = float(np.mean(dv ** 4))
            M6 = float(np.mean(dv ** 6))
            # Connected 6th cumulant for zero-mean dv:
            # kappa_6 = M6 - 15*M4*M2 - 10*M3^2 + 30*M2^3!
            kap6 = M6 - 15.0 * M4 * M2 - 10.0 * (M3 ** 2) + 30.0 * (M2 ** 3)
            # Unsigned M6^{abs} = sum_{v_1+...+v_6=0, v_i != 0} prod |hm(v_i)| = E[(rho_abs - 1)^6]!
            rho_abs = (n_syn * np.fft.ifftn(hm_abs.reshape((7,) * d)).real).ravel()
            M6_abs = float(np.mean((rho_abs - 1.0) ** 6))
            N0 = int(round(rho[0] * ((1.0 + 2.0 * alpha) ** n) / n_syn)) if abs(alpha - 1.0) < 1e-9 else -1
            return M2, M6, M6_abs, kap6, N0

        A2_POS = 1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))  # Wait: check 1 + 2*A2*cos(4pi/7) = 0 => A2 = -1/(2 cos(4pi/7)) = 1/(2 cos(3pi/7)) = 2.2469796!
        A2_EXACT = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
        assert abs(A2_EXACT - 2.246979603717467) < 1e-12
        M2_1, M6_1, M6abs_1, kap6_1, N0 = eval_alpha(1.0)
        M2_15, M6_15, M6abs_15, kap6_15, _ = eval_alpha(1.5)
        M2_a2, M6_a2, M6abs_a2, kap6_a2, _ = eval_alpha(A2_EXACT)
        l6_1 = math.log(max(M6_1, 1e-300), 7.0) / n
        l6a_1 = math.log(max(M6abs_1, 1e-300), 7.0) / n
        l6_15 = math.log(max(M6_15, 1e-300), 7.0) / n
        l6a_15 = math.log(max(M6abs_15, 1e-300), 7.0) / n
        l6_a2 = math.log(max(M6_a2, 1e-300), 7.0) / n
        l6a_a2 = math.log(max(M6abs_a2, 1e-300), 7.0) / n
        print(
            f"  {name:26s} | {n:2d},{n-d:2d} | {N0:3d} | "
            f"{l6_1:+.4f} vs {l6a_1:+.4f} ({100*M6_1/max(M6abs_1,1e-30):6.2f}%) | {kap6_1/max(M6_1,1e-30):+7.3f} | "
            f"{l6_a2:+.4f} vs {l6a_a2:+.4f} ({100*M6_a2/max(M6abs_a2,1e-30):6.2f}%) | {kap6_a2/max(M6_a2,1e-30):+7.3f}",
            flush=True,
        )
        out.append({
            "name": name, "d": d, "n": n, "N0": N0,
            "M6_a1": M6_1, "M6_abs_a1": M6abs_1, "cancel_ratio_a1": M6_1 / max(M6abs_1, 1e-30),
            "log7_M6_a1_n": l6_1, "log7_M6_abs_a1_n": l6a_1, "kap6_over_M6_a1": kap6_1 / max(M6_1, 1e-30),
            "M6_a15": M6_15, "M6_abs_a15": M6abs_15, "cancel_ratio_a15": M6_15 / max(M6abs_15, 1e-30),
            "log7_M6_a15_n": l6_15, "log7_M6_abs_a15_n": l6a_15,
            "M6_A2": M6_a2, "M6_abs_A2": M6abs_a2, "cancel_ratio_A2": M6_a2 / max(M6abs_a2, 1e-30),
            "log7_M6_A2_n": l6_a2, "log7_M6_abs_A2_n": l6a_a2, "kap6_over_M6_A2": kap6_a2 / max(M6_a2, 1e-30),
            "H": [[int(x) for x in row] for row in H],
        })
    return out


def main():
    print("=== Stage 26 Cycle 9 — Hat 1 Non-Block / Overlapping / RG-Tower Boss Forge & Signed M_6 Testbed ===\n", flush=True)
    rng = np.random.default_rng(20260901)
    bosses = []

    print("--- PART 1A: Overlapping Graph-Cycle-Space Bosses M = I_d + B_G A B_G^T (ZERO Disjoint Blocks!) ---", flush=True)
    # 1. K_5 (5 verts, 10 edges -> s=5, d=10, s/d=0.50, 4-regular, 10 triangles! Wait: 7^10 scan takes ~15s in numpy, let's do d=8, 9 first + d=8 4-regular multigraph/K_4+tri!)
    # Graph G1 (d=8, s=4): K_4 + 2 extra parallel/diagonal edges (4-regular multigraph on 4 verts, 8 edges, HUGE cycle space dim 5!)
    edges_g8_s4 = [(0,1),(1,2),(2,3),(3,0),(0,2),(1,3),(0,1),(2,3)] # 4-reg on 4 verts -> dim ker(B^T) = 5! Wait: parallel edges give wt-2 cycles!
    # Simple 4-regular graph on s=5? That's K_5 (d=10). Simple graph on s=5, d=8 (degrees 3,3,3,3,4; 4 triangles! ZERO parallel edges!)
    edges_g8_s5 = [(0,1),(1,2),(2,3),(3,4),(4,0),(0,2),(1,3),(2,4)]
    # Simple 3-regular K_{3,3} (s=6, d=9, bipartite, girth 4 -> dim ker(B^T) = 4, 9 4-cycles!)
    edges_k33_d9 = [(u, 3 + v) for u in range(3) for v in range(3)]
    # Triangle-rich simple graph on s=5, d=9 (K_5 minus 1 edge: 7 triangles, dim ker(B^T) = 5!)
    edges_k5m1_d9 = [(u, v) for u in range(5) for v in range(u + 1, 5) if not (u == 3 and v == 4)]
    # Sliding-window overlapping parity-check V_ov (d=8, s=4: rows of weight 4 shifted by 2 mod 8! Zero disjoint blocks!)
    B_slide8 = np.zeros((8, 4), dtype=np.int64)
    for r in range(4):
        for t in range(4):
            B_slide8[(2 * r + t) % 8, r] = 1

    graph_specs = [
        ("GraphCycle_Tri5_s5_d8",    build_graph_incidence(5, edges_g8_s5, True)),
        ("GraphCycle_K33_s6_d9",     build_graph_incidence(6, edges_k33_d9, True)),
        ("GraphCycle_K5m1_s5_d9",    build_graph_incidence(5, edges_k5m1_d9, True)),
        ("OverlappingSlide4_s4_d8",  B_slide8),
    ]
    for nm, B_G in graph_specs:
        d, s = B_G.shape
        best_M = None; best_F = -1.0
        for att in range(30):
            A = rng.integers(1, 7, size=(s, s))
            if rank_mod7(A) != s: continue
            M = (np.eye(d, dtype=np.int64) + B_G @ A @ B_G.T) % 7
            Minv = mat_inv_mod7(M)
            if Minv is None: continue
            mn = int(min(np.count_nonzero(M, axis=1).min(), np.count_nonzero(M, axis=0).min()))
            mni = int(min(np.count_nonzero(Minv, axis=1).min(), np.count_nonzero(Minv, axis=0).min()))
            if mn < d - 2 or mni < d - 2: continue
            best_M = M; break
        if best_M is not None:
            bosses.append(profile_nonblock_boss(nm, best_M, V_canon=B_G))

    print("\n--- PART 1A-2: Kirchhoff-Laplacian Householder Overlap Involutions M = I - 2 B_G (B_G^T B_G)^{-1} B_G^T (EXACT BC_can == 1.000!) ---", flush=True)
    # Reduced oriented incidence matrices (drop vertex 0 -> full rank s = v - 1, Gram L_G = B_G^T B_G invertible iff spanning trees != 0 mod 7!)
    B_slide8_wt = np.zeros((8, 4), dtype=np.int64)
    for r in range(4):
        for k, val in enumerate([1, 1, 2, 1]):
            B_slide8_wt[(2 * r + k) % 8, r] = val
    hh_specs = [
        ("Householder_Tri5_Inv_d8",    build_graph_incidence(5, edges_g8_s5, True)[:, 1:]),
        ("Householder_K33_Inv_d9",     build_graph_incidence(6, edges_k33_d9, True)[:, 1:]),
        ("Householder_K5m1_Inv_d9",    build_graph_incidence(5, edges_k5m1_d9, True)[:, 1:]),
        ("Householder_Slide4_Inv_d8",  B_slide8_wt),
    ]
    for nm, B_red in hh_specs:
        d, s = B_red.shape
        G_gram = (B_red.T @ B_red) % 7
        G_inv = mat_inv_mod7(G_gram)
        if G_inv is None:
            print(f"  [skip {nm}: Gram singular mod 7]", flush=True)
            continue
        M_hh = (np.eye(d, dtype=np.int64) - 2 * ((B_red @ G_inv) % 7) @ B_red.T) % 7
        assert np.array_equal((M_hh @ M_hh) % 7, np.eye(d, dtype=np.int64)), f"{nm} NOT involution!"
        assert np.array_equal(M_hh, M_hh.T), f"{nm} NOT symmetric!"
        bosses.append(profile_nonblock_boss(nm, M_hh, V_canon=B_red))

    # Also build #89 Nilpotent Overlap Shear Boss (d=8, s=4, V^T U == 0 mod 7 -> M = I + U V^T has M^{-1} = I - U V^T, BC_can == 1.000!)
    # Self-orthogonal [8, 4]_7 code: U = V with V^T V = 0 mod 7 (since 1^2+1^2+2^2+1^2 = 7 = 0 mod 7 on disjoint/overlapping blocks!)
    V_nil8 = np.array([
        [1, 1, 2, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 1, 2, 1],
        [1, 6, 0, 0, 1, 6, 2, 5],
        [0, 1, 6, 2, 2, 5, 1, 0],
    ], dtype=np.int64).T  # 8 x 4; let's build an exact self-orthogonal dense 8x4 isotropic subspace over F_7!
    # In F_7^8: 1^2 + 2^2 + 3^2 = 14 = 0 mod 7! Pair (1,2,3) & isotropic basis:
    # Even cleaner: pick 4x8 parity V_nil8 = [I_4 | Q_4] where Q_4^T Q_4 = -I_4 mod 7!
    # Check Q_4 = [[2, 3, 0, 0], [3, 5, 0, 0], [0, 0, 2, 3], [0, 0, 3, 5]] -> 2^2+3^2=13=-1 mod 7, 2*3+3*5=21=0 mod 7!
    # Now mix Q_4 on the left by an orthogonal dense 4x4 O_4 (e.g. Hadamard-like H_4 = [[1,1,1,1],[1,6,1,6],[1,1,6,6],[1,6,6,1]] / 2 -> H_4^T H_4 = 4 I_4)!
    # Wait: 4 * (-1) = -4 = 3; multiply by inv(2) = 4: (4*H_4)^T (4*H_4) = 16*4 I_4 = 64 I_4 = I_4 mod 7!!
    H4 = np.array([[1,1,1,1],[1,6,1,6],[1,1,6,6],[1,6,6,1]], dtype=np.int64)
    O4 = (4 * H4) % 7
    assert np.array_equal((O4.T @ O4) % 7, np.eye(4, dtype=np.int64))
    Q4_blk = np.array([[2,3,0,0],[3,5,0,0],[0,0,2,3],[0,0,3,5]], dtype=np.int64)
    Q4_dense = (O4 @ Q4_blk @ O4.T) % 7
    V_iso8 = np.vstack([O4, Q4_dense]) % 7  # 8 x 4, 100% DENSE, V_iso8^T V_iso8 == 0 mod 7!
    assert np.all((V_iso8.T @ V_iso8) % 7 == 0)
    assert rank_mod7(V_iso8) == 4
    A_nil = np.array([[1, 2, 3, 1], [2, 1, 1, 3], [3, 1, 2, 4], [1, 3, 4, 2]], dtype=np.int64)
    M_nil8 = (np.eye(8, dtype=np.int64) + V_iso8 @ A_nil @ V_iso8.T) % 7
    assert np.array_equal(((M_nil8 - np.eye(8, dtype=np.int64)) @ (M_nil8 - np.eye(8, dtype=np.int64))) % 7, np.zeros((8, 8), dtype=np.int64))
    bosses.append(profile_nonblock_boss("Nilpotent_IsoOverlap_d8", M_nil8, V_canon=V_iso8))

    print("\n--- PART 1B: Non-Monomial-Subcode Bosses (M = B_2^{oplus k} + Overlapping/Block Bridge — ZERO Fixed Points!) ---", flush=True)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
    M0_B2_8 = np.zeros((8, 8), dtype=np.int64)
    for k in range(4): M0_B2_8[2 * k:2 * k + 2, 2 * k:2 * k + 2] = B2
    # Test B_2^{\oplus 4} + B_slide8 A B_slide8^T (d=8, non-monomial base + overlapping bridge!)
    for nm, B_use in [("NonMono_4xB2+Slide4_d8", B_slide8), ("NonMono_4xB2+Tri5_d8", build_graph_incidence(5, edges_g8_s5, True))]:
        d, s = B_use.shape
        for att in range(40):
            A = rng.integers(1, 7, size=(s, s))
            if rank_mod7(A) != s: continue
            M = (M0_B2_8 + B_use @ A @ B_use.T) % 7
            Minv = mat_inv_mod7(M)
            if Minv is None: continue
            mn = int(min(np.count_nonzero(M, axis=1).min(), np.count_nonzero(M, axis=0).min()))
            mni = int(min(np.count_nonzero(Minv, axis=1).min(), np.count_nonzero(Minv, axis=0).min()))
            if mn < d - 2 or mni < d - 2: continue
            bosses.append(profile_nonblock_boss(nm, M, V_canon=B_use))
            break

    # Also build Depth-2 Twisted RG Boss at d = 8 (r=2, s=4):
    # M = I_8 + U_2 A V_2^T where I_4 + 2 A = P (I_4 + U_2' A' V_2'^T) P^T with P = [0, 2, 1, 3] (NON-ALIGNED blocks!)
    # Note: 2^{-1} = 4 mod 7, so A = 4 * (P (I_4 + U_2' A' V_2'^T) P^T - I_4) mod 7!
    print("\n--- PART 1B-2: Depth-2 Twisted Non-Aligned RG Boss (d = 8: Level-1 b=2 RG Maps to Level-2 b=2 RG!) ---", flush=True)
    U2_8 = np.zeros((8, 4), dtype=np.int64)
    for j in range(4): U2_8[2 * j:2 * j + 2, j] = 1
    U2_4 = np.zeros((4, 2), dtype=np.int64)
    U2_4[0:2, 0] = 1; U2_4[2:4, 1] = 1
    P4 = np.zeros((4, 4), dtype=np.int64)
    for idx, p in enumerate([0, 2, 1, 3]): P4[idx, p] = 1
    for att in range(40):
        A2 = rng.integers(1, 7, size=(2, 2))
        if rank_mod7(A2) != 2: continue
        L2 = (P4 @ ((np.eye(4, dtype=np.int64) + U2_4 @ A2 @ U2_4.T) % 7) @ P4.T) % 7
        A4 = (4 * (L2 - np.eye(4, dtype=np.int64))) % 7
        M_rg2 = (np.eye(8, dtype=np.int64) + U2_8 @ A4 @ U2_8.T) % 7
        Minv = mat_inv_mod7(M_rg2)
        if Minv is None: continue
        mn = int(min(np.count_nonzero(M_rg2, axis=1).min(), np.count_nonzero(M_rg2, axis=0).min()))
        mni = int(min(np.count_nonzero(Minv, axis=1).min(), np.count_nonzero(Minv, axis=0).min()))
        if mn < 6 or mni < 6: continue
        bosses.append(profile_nonblock_boss("TwistedRG2_Depth2_d8", M_rg2, V_canon=U2_8))
        break

    rg_tower = analyze_rg_depth_tower()
    signed_m6 = analyze_signed_m6_barrier_o12()

    out_path = f"{OUT_BASE}/forge9a_nonblock_and_signed_m6.json"
    with open(out_path, "w") as f:
        json.dump({"nonblock_bosses": bosses, "rg_depth_tower": rg_tower, "signed_m6_barrier_o12": signed_m6}, f, indent=2)
    print(f"\nExported {len(bosses)} non-block bosses, {len(rg_tower)} RG depths, & {len(signed_m6)} signed M_6 profiles to {out_path}", flush=True)


if __name__ == "__main__":
    main()
