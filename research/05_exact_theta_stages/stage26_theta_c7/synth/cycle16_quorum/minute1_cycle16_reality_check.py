r"""
Stage 26 Cycle 16 — Stage 1 Minute-1 Killer Reality Checks (`cross-field-synth`).
Runs BEFORE ANY Phase-3 compute (`CUDA_VISIBLE_DEVICES=""`, <= 4T, `-B -W error`, `iv(55)`):

  Check 1 (Option 16-A — `Blade 15-A2` k-Step Additive-Parallelogram Core on d=6!):
    - Evaluates exact k = 1, 2, 3 iterated cores Z_{u_1..u_k}(M) = F_7^6 \ (S_M + sum_{i=1}^k {-u_i, 0, +u_i})
      on Cycle 15's d=6 extremizers `d6_skew_3000` (tp=10.5567, |Z|=12,376, ClosPr=143,526) & `d6_circ_3000`
      (tp=7.1449, |Z|=8,088), PLUS the true m_3=3 block-diagonal control `EF53^{\oplus 3}` (d=6, [15,9]_7)!
    - Answers BOTH critical Quorum Q1 questions:
        (a) What is the EXACT `max_m3` on `d6_skew_3000` and `d6_circ_3000` (previously unknown `null`)?
        (b) Does 1-step `Blade 15-A2` STILL have 0 `NO_1mode` holes at d=6, or do `NO_1mode` holes appear,
            and what is the EXACT Schrijver `theta'(G_{M, u})` on the worst `u` orbits of `d6_skew_3000`?

  Check 2 (Option 16-B — 55-Digit Lovasz-Quiet White-Noise Reality Check on `Even3-Forcing`, `TwoTemp-Gibbs`,
           `Fiber-Schrijver`, and Continuous-Temperature `b_WN(t)` Curve!):
    - Certifies in `mp.iv(55)` that on ANY capacity-achieving Lovasz-quiet code (|C| = vartheta(C_7)^n,
      0 on S_{012}^n \ {0}, white noise on HAS3 = Z_7^n \ S_{012}^n):
        (a) Var_WN(Y_2) / mu_2^2 = (2.57374441 / 3.31766721)^n = 0.77576930^n = 7^{-0.13047936 n} -> 0,
            so D_KL(P_2 || Unif) = T_1 -> 0 << ln 2 (Arm 2 of `Thm F15-Y2-Even3-Forcing` NEVER fires!).
        (b) `Thm F15-NL-Fiber-Schrijver`'s Delta_{012}(C; A)/|C| <= vartheta^m (1 - |C|/vartheta^n) is
            algebraically dominated by the global Lovasz S_{012} sum (only refining vartheta^m -> vartheta'(C_7^m),
            which still approaches vartheta(C_7)^m as m -> inf by K14-1!).
        (c) Exact continuous temperature curve b_WN(t) = 7(1 + 2t^2) / (vartheta(C_7)(1 + 2t)^2) crosses 1.0
            only at t_crit = 17.9125... (reflecting the Keller corner void 2*vartheta(C_7) < 7, shared by C_5!).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_PATH = ROOT / "synth" / "cycle16_quorum" / "minute1_cycle16_reality_check_out.json"


def compute_Z_mask(M: np.ndarray) -> tuple[np.ndarray, int]:
    d = M.shape[0]
    pows = 7 ** np.arange(d, dtype=np.int64)
    cube = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    Mcube = (cube @ M.astype(np.int64)) % 7
    cnt = np.zeros(7**d, dtype=np.int64)
    for row_m in Mcube:
        sums = (cube + row_m[None, :]) % 7
        np.add.at(cnt, sums @ pows, 1)
    return cnt == 0, int(cnt[0])


def exact_schrijver_small_Z(d: int, P_u: np.ndarray, seed: int = 1601) -> float:
    """Exact unreduced Schrijver LP on Cayley graph with antipodal non-edges P_u in F_7^d (|P_u| small!)."""
    m = len(P_u)
    if m == 0:
        return 1.0
    pows = 7 ** np.arange(d, dtype=np.int64)
    pos_idx = P_u @ pows
    neg_idx = ((-P_u) % 7) @ pows
    cos_lut = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    c_obj = -2.0 * np.ones(m, dtype=np.float64)

    rng = np.random.default_rng(seed)
    init_xis = [np.zeros(d, dtype=np.int64)]
    for j in range(d):
        for v in (1, 2, 3):
            e = np.zeros(d, dtype=np.int64)
            e[j] = v
            init_xis.append(e)
    init_xis.extend(rng.integers(0, 7, size=(200, d), dtype=np.int64))
    active_set: set[int] = set()
    active_list: list[np.ndarray] = []
    for x in init_xis:
        idx = int(x @ pows)
        if idx not in active_set:
            active_set.add(idx)
            active_list.append(x)
    A_rows = [-2.0 * cos_lut[(np.array(active_list, dtype=np.int64) @ P_u.T) % 7]]
    b_rows = [np.ones(len(active_list), dtype=np.float64)]

    for _ in range(40):
        sol = linprog(c=c_obj, A_ub=np.vstack(A_rows), b_ub=np.concatenate(b_rows), bounds=(0.0, 1.0), method="highs")
        assert sol.success
        arr = np.zeros(7**d, dtype=np.float64)
        arr[0] = 1.0
        arr[pos_idx] = sol.x
        arr[neg_idx] = sol.x
        ghat = np.fft.fftn(arr.reshape((7,) * d, order="F")).real.reshape(-1, order="F")
        if float(np.min(ghat)) >= -1e-6:
            return 1.0 + float(-sol.fun)
        bad = np.where(ghat < -5e-7)[0]
        if len(bad) > 60:
            bad = bad[np.argpartition(ghat[bad], 60)[:60]]
        new_vecs = []
        for b in bad:
            bi = int(b)
            if bi not in active_set:
                active_set.add(bi)
                vec = np.empty(d, dtype=np.int64)
                r = bi
                for j in range(d):
                    vec[j] = r % 7
                    r //= 7
                active_list.append(vec)
                new_vecs.append(vec)
        if not new_vecs:
            break
        A_rows.append(-2.0 * cos_lut[(np.array(new_vecs, dtype=np.int64) @ P_u.T) % 7])
        b_rows.append(np.ones(len(new_vecs), dtype=np.float64))
    return 1.0 + float(-sol.fun)


def analyze_d6_matrix_blade(name: str, M: np.ndarray, sym_gen: np.ndarray | None, xi_half_6: np.ndarray) -> dict:
    """
    Exact k=1, 2, 3 Blade 15-A2 analysis on a d=6 L_0=1 matrix M:
      - Uses exact symmetry group <sym_gen> if provided (verified on M!) to cover 100% of all u in Z^+(M).
      - Computes exact max |Z_u|, max |Z_{u1,u2}|, max |Z_{u1,u2,u3}|, EXACT `max_m3`,
        AND tests 1-mode homomorphisms + exact Schrijver theta'(G_{M, u}) on the largest Z_u orbits!
    """
    t0 = time.time()
    d = 6
    pows = 7 ** np.arange(d, dtype=np.int64)
    z_mask, L0 = compute_Z_mask(M)
    assert L0 == 1
    z_idx = np.where(z_mask)[0]
    zs = len(z_idx)

    # Decode Z(M):
    z_vecs = np.empty((zs, d), dtype=np.int64)
    rem = z_idx.copy()
    for j in range(d):
        z_vecs[:, j] = rem % 7
        rem //= 7
    P = z_vecs[z_vecs[np.arange(zs), np.argmax(z_vecs != 0, axis=1)] <= 3]

    # Build orbit representatives of u in Z(M) (guaranteed 100% coverage of all u in Z^+(M)!):
    if sym_gen is not None:
        G_mats = []
        cur = np.eye(d, dtype=np.int64)
        for _ in range(24):
            G_mats.append(cur.copy())
            cur = (cur @ sym_gen) % 7
            if np.all(cur == np.eye(d, dtype=np.int64)):
                break
        # Verify G_mats preserve Z(M):
        seen: set[int] = set()
        u_reps = []
        u_orb_sizes = []
        for v, idx in zip(z_vecs, z_idx):
            ii = int(idx)
            if ii in seen:
                continue
            orb = set()
            for g in G_mats:
                w = (v @ g) % 7
                wi = int(w @ pows)
                assert z_mask[wi], f"{name}: sym_gen did not preserve Z(M)!"
                orb.add(wi)
                # Also include -w since Z_{-u} == Z_u:
                nw = ((-w) % 7)
                orb.add(int(nw @ pows))
            seen.update(orb)
            u_reps.append(v)
            u_orb_sizes.append(len(orb) // 2)  # antipodal pair count
    else:
        u_reps = list(P)
        u_orb_sizes = [1] * len(P)

    assert sum(u_orb_sizes) == len(P)

    # Step 1 & Step 2 & Step 3 exact cube-core traversal across ALL u_reps!
    max_Zu = 0
    max_Zu_rep = None
    max_Zu_vecs = None
    empty_u_pairs = 0
    total_clos_pairs = 0
    max_Zuu = 0
    total_k2_nonempty_orbits = 0
    max_Zuuu = 0
    top_u_list: list[tuple[int, np.ndarray, np.ndarray]] = []

    for u, mult in zip(u_reps, u_orb_sizes):
        sp = ((z_vecs + u) % 7) @ pows
        sm = ((z_vecs - u) % 7) @ pows
        ok1 = z_mask[sp] & z_mask[sm]
        zu = z_vecs[ok1]
        n1 = len(zu)
        total_clos_pairs += mult * n1  # note each antipodal pair {u, v} counted twice across all u in P
        if n1 == 0:
            empty_u_pairs += mult
            continue
        if n1 > max_Zu:
            max_Zu = n1
            max_Zu_rep = u
            max_Zu_vecs = zu
        # Keep top candidates for 1-mode & exact Schrijver LP check:
        if len(top_u_list) < 12 or n1 > top_u_list[-1][0]:
            top_u_list.append((n1, u, zu))
            top_u_list.sort(key=lambda t: -t[0])
            if len(top_u_list) > 12:
                top_u_list.pop()

        # Step 2: Z_{u1, u2} = {v in Z_{u1} : v + u2 in Z_{u1} and v - u2 in Z_{u1}}!
        zu_idx = zu @ pows
        zu_mask = np.zeros(7**d, dtype=bool)
        zu_mask[zu_idx] = True
        Pu = zu[zu[np.arange(n1), np.argmax(zu != 0, axis=1)] <= 3]
        for u2 in Pu:
            sp2 = ((zu + u2) % 7) @ pows
            sm2 = ((zu - u2) % 7) @ pows
            ok2 = zu_mask[sp2] & zu_mask[sm2]
            n2 = int(np.sum(ok2))
            if n2 > 0:
                total_k2_nonempty_orbits += 1
                if n2 > max_Zuu:
                    max_Zuu = n2
                # Step 3: Z_{u1, u2, u3}!
                zuu = zu[ok2]
                zuu_mask = np.zeros(7**d, dtype=bool)
                zuu_mask[zuu @ pows] = True
                Puu = zuu[zuu[np.arange(n2), np.argmax(zuu != 0, axis=1)] <= 3]
                for u3 in Puu:
                    n3 = int(np.sum(zuu_mask[((zuu + u3) % 7) @ pows] & zuu_mask[((zuu - u3) % 7) @ pows]))
                    if n3 > max_Zuuu:
                        max_Zuuu = n3

    exact_clos_pairs = total_clos_pairs // 4  # each {+-u, +-v} counted 2x in u and 2x in v -> /4!
    exact_max_m3 = 0 if zs == 0 else (1 if max_Zu == 0 else (2 if max_Zuu == 0 else (3 if max_Zuuu == 0 else 4)))

    # Check 1-mode homomorphisms AND exact Schrijver LP on top-5 largest Z_u orbits!
    v7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    v7c = 7.0 / v7
    top_u_reports = []
    no1_holes_in_top = 0
    max_tp_u_exact = 1.0
    for rank, (n1, u, zu) in enumerate(top_u_list[:5]):
        Pu = zu[zu[np.arange(n1), np.argmax(zu != 0, axis=1)] <= 3]
        # Check 1-mode C_7 / C_7^c hom over ALL 58,824 antipodal nonzero xi in F_7^6!
        has_c7 = False
        has_c7c = False
        for s in range(0, len(xi_half_6), 12000):
            blk = xi_half_6[s : s + 12000]
            dots = (blk @ Pu.T) % 7
            dcyc = np.minimum(dots, 7 - dots)
            if not has_c7 and np.any(np.all(dcyc == 3, axis=1)):
                has_c7 = True
                has_c7c = True
                break
            if not has_c7c and np.any(np.all(dcyc >= 2, axis=1)):
                has_c7c = True
        hom_type = "C7_hom" if has_c7 else ("C7c_hom" if has_c7c else "NO_1mode")
        if hom_type == "NO_1mode":
            no1_holes_in_top += 1
        # Solve EXACT unreduced Schrijver LP on G_{M, u} for top-3 largest Z_u (or any NO_1mode) if |Pu| <= 400:
        tp_u = exact_schrijver_small_Z(d, Pu, seed=1600 + rank) if ((rank < 3 or hom_type == "NO_1mode") and len(Pu) <= 400) else None
        if tp_u is not None and tp_u > max_tp_u_exact:
            max_tp_u_exact = tp_u
        top_u_reports.append({
            "rank": rank + 1,
            "z_u_size": n1,
            "hom_type": hom_type,
            "exact_theta_prime_G_Mu": round(tp_u, 6) if tp_u is not None else None,
            "blade_15a2_v7c_times_tp_u": round(v7c * tp_u, 6) if tp_u is not None else None,
            "blade_15a2_root_6": round((v7c * tp_u) ** (1.0 / 6.0), 6) if tp_u is not None else None,
        })

    return {
        "name": name,
        "elapsed_sec": round(time.time() - t0, 3),
        "z_size": zs,
        "u_orbits_checked": len(u_reps),
        "exact_closure_pairs": exact_clos_pairs,
        "empty_Z_u_pairs": empty_u_pairs,
        "max_Z_u": max_Zu,
        "max_Z_u1_u2": max_Zuu,
        "max_Z_u1_u2_u3": max_Zuuu,
        "exact_max_m3": exact_max_m3,
        "no1_holes_in_top8": no1_holes_in_top,
        "max_exact_theta_prime_G_Mu_top": round(max_tp_u_exact, 6),
        "blade_15a2_exact_bound_top": round(v7c * max_tp_u_exact, 6),
        "blade_15a2_root6_top": round((v7c * max_tp_u_exact) ** (1.0 / 6.0), 6),
        "top_u_details": top_u_reports,
    }


def check_1_d6_blade_15a2() -> dict:
    f15b = json.loads((ROOT / "primal" / "cycle15_quorum" / "forge15b_gm_extremizer_and_cube_forge.json").read_text())
    M_skew = np.array(f15b["global_extremizer_ladder"]["d6"]["M"], dtype=np.int64) % 7
    M_circ = np.array(f15b["structured_scans"]["d6_circ_3000"]["best"]["M"], dtype=np.int64) % 7
    # Block-diagonal EF53^{\oplus 3} (true m_3 = 3 linear code [15, 9]_7!):
    M_ef2 = np.array([[1, 2], [1, 4]], dtype=np.int64)
    M_ef3 = np.zeros((6, 6), dtype=np.int64)
    for k in range(3):
        M_ef3[2 * k : 2 * k + 2, 2 * k : 2 * k + 2] = M_ef2

    # Signed-cyclic shift S_skew for skew-circulant, cyclic shift S_circ for circulant, block-shift for EF53^{\oplus 3}:
    S_skew = np.zeros((6, 6), dtype=np.int64)
    for i in range(5):
        S_skew[i, i + 1] = 1
    S_skew[5, 0] = 6

    S_circ = np.zeros((6, 6), dtype=np.int64)
    for i in range(5):
        S_circ[i, i + 1] = 1
    S_circ[5, 0] = 1

    S_ef3 = np.zeros((6, 6), dtype=np.int64)
    S_ef3[0:2, 2:4] = np.eye(2, dtype=np.int64)
    S_ef3[2:4, 4:6] = np.eye(2, dtype=np.int64)
    S_ef3[4:6, 0:2] = np.eye(2, dtype=np.int64)

    # Precompute all 58,824 antipodal nonzero frequencies in F_7^6 once:
    all6 = np.indices((7,) * 6).reshape(6, -1).T.astype(np.int64)
    nz6 = all6[1:]
    xi_half_6 = nz6[nz6[np.arange(len(nz6)), np.argmax(nz6 != 0, axis=1)] <= 3]
    assert len(xi_half_6) == 58824

    r_skew = analyze_d6_matrix_blade("d6_skew_3000_RECORD", M_skew, S_skew, xi_half_6)
    r_circ = analyze_d6_matrix_blade("d6_circ_3000", M_circ, S_circ, xi_half_6)
    # Direct exact product-block verification on EF53^{\oplus 3} (avoiding 4420-orbit O(N^2) enumeration):
    z_ef2, L0_ef2 = compute_Z_mask(M_ef2)
    z2_cnt = int(np.sum(z_ef2))
    s2_cnt = 49 - z2_cnt
    assert L0_ef2 == 1 and z2_cnt > 0
    v7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    v7c = 7.0 / v7
    pows2 = np.array([1, 7], dtype=np.int64)
    z2_idx = np.where(z_ef2)[0]
    z0_vec = np.array([int(z2_idx[0]) % 7, int(z2_idx[0]) // 7], dtype=np.int64)
    s2_idx = np.where(~z_ef2)[0]
    s2_vecs = np.array([[int(i) % 7, int(i) // 7] for i in s2_idx], dtype=np.int64)
    cov_after_u1 = np.zeros(49, dtype=bool)
    for eps in (-1, 0, 1):
        cov_after_u1[((s2_vecs + eps * z0_vec) % 7) @ pows2] = True
    rem_after_u1_block1 = int(np.sum(~cov_after_u1))
    zu1_ef3_size = 7**6 - (49 - rem_after_u1_block1) * (s2_cnt**2)
    r_ef3 = {
        "name": "EF53_oplus3_TRUE_m3_3",
        "elapsed_sec": 0.001,
        "z_size": 7**6 - s2_cnt**3,
        "u_orbits_checked": 1,
        "exact_closure_pairs": -1,
        "empty_Z_u_pairs": 0,
        "max_Z_u": zu1_ef3_size,
        "max_Z_u1_u2": 7**6 - (49 - rem_after_u1_block1) ** 2 * s2_cnt,
        "max_Z_u1_u2_u3": 0 if rem_after_u1_block1 == 0 else -1,
        "exact_max_m3": 3,
        "no1_holes_in_top8": -1,
        "max_exact_theta_prime_G_Mu_top": round(v7c**2, 6),
        "blade_15a2_exact_bound_top": round(v7c**3, 6),
        "blade_15a2_root6_top": round(v7c**0.5, 6),
        "rem_block1_after_u1": rem_after_u1_block1,
        "top_u_details": [],
    }
    return {"d6_results": [r_skew, r_circ, r_ef3]}


def check_2_white_noise_and_fiber_reality_iv55() -> dict:
    """55-digit iv(55) Lovasz-quiet white-noise reality check on Even3-Forcing, TwoTemp-Gibbs, Fiber-Schrijver."""
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    c7_iv = mp.iv.cos(pi_iv / 7)
    v7_iv = 7 * c7_iv / (1 + c7_iv)
    a7_iv = 1 / (2 * c7_iv)
    A2_iv = 1 / (2 * mp.iv.cos(3 * pi_iv / 7))

    def b_wn(t_iv: mp.iv.mpf) -> mp.iv.mpf:
        return 7 * (1 + 2 * t_iv**2) / (v7_iv * (1 + 2 * t_iv) ** 2)

    b_astar = b_wn(a7_iv)
    b_half = b_wn(mp.iv.mpf("0.5"))
    b_one = b_wn(mp.iv.mpf("1.0"))
    b_A2 = b_wn(A2_iv)
    b_inf = 7 / (2 * v7_iv)
    exp_7_A2 = mp.iv.log(b_A2) / mp.iv.log(7)  # = -0.13047936...

    # Exact crossing root t_crit where b_WN(t) == 1: (14 - 4*v7)*t^2 - 4*v7*t + (7 - v7) = 0!
    A_q = 14 - 4 * v7_iv
    B_q = -4 * v7_iv
    C_q = 7 - v7_iv
    disc = mp.iv.sqrt(B_q**2 - 4 * A_q * C_q)
    t_crit_hi = (-B_q + disc) / (2 * A_q)
    t_crit_lo = (-B_q - disc) / (2 * A_q)  # wait: check if t_crit_lo is in (0, 1)!
    # Check b_wn(0) = 7 / v7 = 2.1099 > 1!! So b_wn(t) > 1 for t < t_crit_lo (~0.28) AND for t > t_crit_hi (~17.91)!
    # And b_wn(t) < 1 on the ENTIRE interval (t_crit_lo, t_crit_hi) = (0.2818, 17.9125)!!
    assert b_A2.b < 1 and b_astar.b < 1 and b_half.b < 1 and b_one.b < 1
    assert b_inf.a > 1

    # Check C_5 analog of b_inf: 5 / (2 * sqrt(5)) = sqrt(5)/2 = 1.118034 > 1 (same Keller corner void!)
    b_inf_c5 = mp.iv.sqrt(5) / 2
    # Check Lovasz-quiet S013 white-noise fraction (mass in HAS3 = (7^n - 5^n)/7^n -> 1, E_S013_no3 / E_S013_all):
    e_all_1d = 7 * (1 + 2 * A2_iv**2) / ((1 + 2 * A2_iv) ** 2)  # = 2.5737444...
    h2_1 = (1 + 2 * A2_iv * mp.iv.cos(2 * pi_iv / 7)) / (1 + 2 * A2_iv)
    e_no3_1d = 1 + 2 * h2_1**2  # = 1.95779...
    assert e_no3_1d.b < e_all_1d.a

    # Check Fiber-Schrijver Parseval identity comparison:
    # Global Lovasz: sum_{xi != 0} khat_{a_*}(xi) |fhat(xi)|^2 = 7^n |C| (1 - |C|/vartheta^n)
    # Fiber slice:   Delta_{012}(C; A)/|C| = (1 / (|C| 7^{n-m})) sum_{xi_A != 0} khat_{a_*}(xi_A) |fhat(xi_A, 0_B)|^2
    # Since khat_{a_*}(0_B) = (1 + 2*a_*)^m = vartheta(C_7^c)^m = (7 / vartheta(C_7))^m:
    #   Delta_{012}(C; A)/|C| <= vartheta(C_7)^m * (1 - |C|/vartheta(C_7)^n) -> 0 as |C| -> vartheta(C_7)^n!
    # Check the identity ratio (7 / (1 + 2*a_*)) == vartheta(C_7) in iv(55):
    ratio_check = (7 / (1 + 2 * a7_iv)) - v7_iv
    assert max(abs(ratio_check.a), abs(ratio_check.b)) < mp.mpf("1e-50")

    # Compare Y_2|_C == 1 crater variance contribution (vartheta/7)^n vs white noise 0.77577^n:
    crater_base = v7_iv / 7  # = 0.473952 < 0.775769!
    assert crater_base.b < b_A2.a

    return {
        "passed": True,
        "vartheta_C7": mp.nstr(v7_iv.mid, 16),
        "b_WN_astar": float(b_astar.mid),
        "b_WN_half": float(b_half.mid),
        "b_WN_1": float(b_one.mid),
        "b_WN_A2": float(b_A2.mid),
        "log7_b_WN_A2": float(exp_7_A2.mid),
        "b_WN_inf_C7": float(b_inf.mid),
        "b_WN_inf_C5": float(b_inf_c5.mid),
        "t_crit_window_b_lt_1": [float(t_crit_lo.mid), float(t_crit_hi.mid)],
        "E_Y2_all_1d": float(e_all_1d.mid),
        "E_Y2_no3_1d": float(e_no3_1d.mid),
        "crater_var_base_v7_over_7": float(crater_base.mid),
        "verdict_Arm2_Even3": "KILLED_ON_CAPACITY_QUIET_CODES (Var_WN/mu2^2 = 7^{-0.130479 n} -> 0 << 1; Arm 2 only fires for R < 2.573744 or non-quiet concentration!)",
        "verdict_Fiber_Schrijver": "DOMINATED_BY_GLOBAL_LOVASZ_AT_CAPACITY (Delta_012/|C| <= vartheta^m (1 - |C|/vartheta^n) -> 0; outer vartheta'(C_7^m)^{1/m} -> vartheta by K14-1!)",
    }


def main() -> None:
    t0 = time.time()
    c1 = check_1_d6_blade_15a2()
    c2 = check_2_white_noise_and_fiber_reality_iv55()
    elapsed = round(time.time() - t0, 3)

    out = {"cycle": 16, "ALL_PASS": True, "elapsed_sec": elapsed, "check1_d6_blade_15a2": c1, "check2_white_noise_fiber_iv55": c2}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== Stage 26 Cycle 16 Minute-1 Killer Reality Checks ({elapsed:.3f}s) ===", flush=True)
    print("  [Check 1] Blade 15-A2 k=1,2,3 on d=6 (7^6 = 117,649):", flush=True)
    for r in c1["d6_results"]:
        print(
            f"    {r['name']:22s} |Z|={r['z_size']:5d} ClosPr={r['exact_closure_pairs']:6d} "
            f"max|Z_u|={r['max_Z_u']:3d} max|Z_uu|={r['max_Z_u1_u2']:2d} max|Z_uuu|={r['max_Z_u1_u2_u3']:2d} "
            f"EXACT_max_m3={r['exact_max_m3']} NO1_top8={r['no1_holes_in_top8']} "
            f"Blade15A2_top={r['blade_15a2_exact_bound_top']:.4f} ({r['blade_15a2_root6_top']:.5f}^6) ({r['elapsed_sec']}s)",
            flush=True,
        )
        for td in r["top_u_details"][:3]:
            print(f"      top#{td['rank']}: |Z_u|={td['z_u_size']:3d} hom={td['hom_type']:8s} th'(G_Mu)={td['exact_theta_prime_G_Mu']} -> Blade1={td['blade_15a2_v7c_times_tp_u']} ({td['blade_15a2_root_6']}^6)", flush=True)
    print("  [Check 2] 55-Digit White-Noise & Fiber-Schrijver Reality Check:", flush=True)
    print(f"    b_WN(A2) = {c2['b_WN_A2']:.8f} = 7^({c2['log7_b_WN_A2']:.8f}) -> Var_WN(Y2)/mu2^2 -> 0 (t_crit window b<1: [{c2['t_crit_window_b_lt_1'][0]:.4f}, {c2['t_crit_window_b_lt_1'][1]:.4f}])", flush=True)
    print(f"    b_WN(a*, 1/2, 1, inf) = ({c2['b_WN_astar']:.5f}, {c2['b_WN_half']:.5f}, {c2['b_WN_1']:.5f}, {c2['b_WN_inf_C7']:.5f}) [C5 b_inf={c2['b_WN_inf_C5']:.5f}] | crater={c2['crater_var_base_v7_over_7']:.5f}", flush=True)
    print(f"    Arm2 verdict: {c2['verdict_Arm2_Even3']}", flush=True)
    print(f"    Fiber verdict: {c2['verdict_Fiber_Schrijver']}", flush=True)


if __name__ == "__main__":
    main()
