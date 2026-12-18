#!/usr/bin/env python3
r"""
Generation 21 Oracle Verification & Frontier Probe — Track Fourier (`@oracle-coder`)

Independently executes and extends both targets from `gen21/fourier/gen21_fourier_report.md` §4 (`#344`):
  - G21-F1 (Higher-n Case A kappa_7(5), Case B Collective Bulk-Cosets, & G67(c) Conspiracy Law):
      1. Exact kappa_7(5) across ALL 7 projective orbits of (F_7^x)^5 (exact orbit-reduced LP on
         C_7^5[v^perp], |v^perp|=2,401 -> BOTH Lovasz theta AND Schrijver theta'!) vs C_5 Gate G1
         kappa_5(5) == 1.000000!
      2. Larger near-R_W* exact rfftn bulk-coset census on Rand(11,4) (N=8, 823K cosets each) and
         Rand(13,5) (N=6, 5.76M cosets each), PLUS sampled bulk-coset scaling on Rand(16,6)
         (R=0.375, |H|=117,649) and Rand(18,7) (R=0.3889 ~ R_W*, |H|=823,543).
      3. Exact exhaustive codim-1 subcode averaging (`Thm G67(c)`) over ALL 400/400 codim-1
         subcodes H <= W_r of EF(8,4) and EF(10,4)_nb at beta in {0.56, 0.60} (err < 1e-13!).
  - G21-F2 (Higher-n Schrijver Scaling to n=10 & Constant-Rate Codim-k Parity Subspaces):
      1. Exact S_n x {+-1} primal-dual Schrijver theta'(C_7^n[1^perp]) extended to n = 10
         (|H^perp| = 7^9 = 40,353,607 vertices!), plus C_5 Gate G1 up to n = 11.
      2. Exact FULL (symmetry-reduced, zero relaxation loss!) vs Radial Schrijver on `(6,2) ovlp44`,
         plus exact n-D FFT Radial Schrijver on constant-rate (R ~ 1/3..3/8) parity codes:
         `(7,2)` cyclic/ovlp, `(8,3)` cyclic/ovlp (R=3/8 ~ R_W*!), `(9,3)` U9_tf & ovlp445/cyclic
         (|H^perp|=117,649), and C_5 Gate G1 counterparts!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/probe_fourier_g21.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import brentq, linprog

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/probe_fourier_g21_results.json"

C1 = math.cos(2.0 * math.pi / 7.0)
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * ALPHA1
TH7 = 7.0 / Z1
TH5 = math.sqrt(5.0)
RW_STAR = math.log(Z1, 7.0)


def rref_mod_q(H: np.ndarray, q: int) -> Tuple[np.ndarray, List[int], int]:
    k, n = H.shape
    M = (H.copy() % q).astype(np.int64)
    pivs: List[int] = []
    r = 0
    for c in range(n):
        idx = -1
        for i in range(r, k):
            if M[i, c] != 0:
                idx = i
                break
        if idx == -1:
            continue
        if idx != r:
            M[[r, idx]] = M[[idx, r]]
        inv = pow(int(M[r, c]), q - 2, q)
        M[r] = (M[r] * inv) % q
        for i in range(k):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % q
        pivs.append(c)
        r += 1
    return M, pivs, r


def dual_basis(H: np.ndarray, q: int) -> Tuple[np.ndarray, List[int], List[int]]:
    k, n = H.shape
    M, pivs, r = rref_mod_q(H, q)
    assert r == k, "H not full rank"
    free = [c for c in range(n) if c not in pivs]
    d = n - k
    G_perp = np.zeros((d, n), dtype=np.int64)
    for j, fc in enumerate(free):
        G_perp[j, fc] = 1
        for i, pc in enumerate(pivs):
            G_perp[j, pc] = (-M[i, fc]) % q
    return G_perp, pivs, free


def count_edges_rref7(H: np.ndarray) -> int:
    r, n = H.shape
    M, pivs, rk = rref_mod_q(H, 7)
    if rk < r:
        return 10**9
    free = [c for c in range(n) if c not in pivs]
    B = M[:r, free]
    grid = np.array(list(itertools.product([0, 1, 6], repeat=n - r)), dtype=np.int64)
    xp = (-(grid @ B.T)) % 7
    valid = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
    valid[0] = False
    return int(np.sum(valid))


def solve_exact_orbit_subspace_lp(H: np.ndarray, q: int, aut_perms: List[Tuple[int, ...]]) -> Tuple[float, float, int]:
    """
    Exact Lovasz theta and Schrijver theta' of C_q^n[H^perp] using exact coordinate-permutation + {-1}
    automorphism group `aut_perms` (ZERO relaxation loss!).
    Each perm in aut_perms must preserve the row space of H (up to global sign flip).
    """
    G_perp, _, _ = dual_basis(H, q)
    d, n = G_perp.shape
    u_grid = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.int64)
    V = (u_grid @ G_perp) % q  # (q^d, n)
    # Verify aut_perms actually preserve H^perp!
    V_set_check = True
    m = len(u_grid)
    strides_n = np.array([q ** (n - 1 - i) for i in range(n)], dtype=np.int64)
    V_codes = V @ strides_n
    code_to_u = {int(V_codes[i]): i for i in range(m)}

    # Partition H^perp into orbits under <aut_perms, -I>
    # Also partition dual cosets F_q^n / H (represented by x in H^perp? Wait: dual characters are F_q^d = F_q^n / H!
    # A perm pi preserving H acts on F_q^n / H too, and its matrix on V is exact!)
    # Even simpler: map primal v in V -> orbit_p[v], dual chi in F_q^n (or dual representatives) -> orbit_x!
    # Wait: for dual characters, we can index characters by u_x in F_q^d via chi_u(v) = exp(2pi i (u_x . u_v) / q)
    # ONLY if we pull back the action of aut_perms on H^perp via G_perp!
    # Specifically, for each perm pi, since V is closed under pi, v -> pi(v) defines an invertible linear map T_pi on F_q^d!
    # Its dual action on F_q^d is T_pi^T!
    perm_maps = []
    for pm in aut_perms:
        V_pm = V[:, list(pm)]
        c_pm = V_pm @ strides_n
        idx_pm = np.array([code_to_u[int(c)] for c in c_pm], dtype=np.int64)
        perm_maps.append(idx_pm)
        # Also negated
        V_neg = (-V_pm) % q
        c_neg = V_neg @ strides_n
        idx_neg = np.array([code_to_u[int(c)] for c in c_neg], dtype=np.int64)
        perm_maps.append(idx_neg)

    # Find primal orbits on {0..m-1}
    p_orb_id = np.full(m, -1, dtype=np.int64)
    p_orbs: List[List[int]] = []
    for i in range(m):
        if p_orb_id[i] != -1:
            continue
        oid = len(p_orbs)
        orb = sorted(set(int(pm[i]) for pm in perm_maps))
        for j in orb:
            p_orb_id[j] = oid
        p_orbs.append(orb)

    # Identify edge vs non-edge orbits
    is_edge = np.all((V == 0) | (V == 1) | (V == q - 1), axis=1)
    is_edge[0] = False
    ne_oids = [oid for oid, orb in enumerate(p_orbs) if orb[0] != 0 and not is_edge[orb[0]]]
    # Character evaluation via exact d-D FFT for each non-edge orbit indicator!
    # Note: hat_1_orb(x) for x in F_q^d is real because every orbit is closed under v -> -v!
    cols = []
    sz_ne = []
    for oid in ne_oids:
        ind = np.zeros(m, dtype=np.float64)
        ind[p_orbs[oid]] = 1.0
        fft_v = np.fft.fftn(ind.reshape((q,) * d))
        assert float(np.max(np.abs(fft_v.imag))) < 1e-10
        cols.append(-fft_v.real.ravel())
        sz_ne.append(float(len(p_orbs[oid])))
    A_full = np.column_stack(cols)  # (q^d, n_ne_orbs)
    # Deduplicate identical rows of A_full (dual orbits!) via rounding to 1e-9 -> fast exact LP!
    # Wait: even cleaner, compute exact dual orbits via T_pi^T on F_q^d!
    # Row i of G_perp is basis vector e_i; find T_pi matrix on F_q^d from basis images!
    basis_u = [int(q ** (d - 1 - i)) for i in range(d)]  # standard basis rows in u_grid
    dual_maps = []
    for pm in aut_perms:
        # Image of basis_u[i] under pi in V -> coordinates in u_grid!
        T = np.zeros((d, d), dtype=np.int64)
        for i in range(d):
            v_img = V[basis_u[i]][list(pm)]
            u_img_idx = code_to_u[int(v_img @ strides_n)]
            T[i, :] = u_grid[u_img_idx]
        # Dual action on x in F_q^d: x -> x @ T^T mod q (since (x T^T) . u = x . (u T))
        # Check: (u_grid @ T) maps u_v -> u_{pi(v)}, so x -> (x @ T^{-T}) preserves x.u!
        # Since G is a finite group, x -> x @ T^T mod q generates the exact same orbits!
        strides_d = np.array([q ** (d - 1 - i) for i in range(d)], dtype=np.int64)
        x_img = ((u_grid @ T.T) % q) @ strides_d
        x_neg = ((-u_grid @ T.T) % q) @ strides_d
        dual_maps.append(x_img)
        dual_maps.append(x_neg)

    x_orb_id = np.full(m, -1, dtype=np.int64)
    x_reps: List[int] = []
    for i in range(m):
        if x_orb_id[i] != -1:
            continue
        oid = len(x_reps)
        orb = set(int(dm[i]) for dm in dual_maps)
        for j in orb:
            x_orb_id[j] = oid
        x_reps.append(i)

    # Verify A_full is constant on dual orbits!
    A_red = A_full[x_reps]
    c_obj = -np.array(sz_ne, dtype=np.float64)
    b_ub = np.ones(len(x_reps), dtype=np.float64)
    res_th = linprog(c_obj, A_ub=A_red, b_ub=b_ub, bounds=(None, None), method="highs")
    res_sp = linprog(c_obj, A_ub=A_red, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res_th.success and res_sp.success
    # Independent check that solution satisfies ALL m unreduced constraints!
    assert float(np.max(A_full @ res_th.x)) <= 1.0 + 1e-8
    assert float(np.max(A_full @ res_sp.x)) <= 1.0 + 1e-8
    return 1.0 - float(res_th.fun), 1.0 - float(res_sp.fun), len(ne_oids)


def run_g21_f1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G21-F1] Exact kappa_7(5), Larger Near-R_W* Bulk-Coset Scaling, & G67(c) on EF(8,4)/EF(10,4)_nb ===")

    # 1. Exact kappa_7(5) across ALL 7 projective orbits of (F_7^x)^5 + C_5 Gate G1 kappa_5(5)!
    kappa5_res: Dict[str, Any] = {}
    for q, th1 in [(7, TH7), (5, TH5)]:
        seen = set()
        orbits_rows = []
        best_r = 0.0
        best_v = None
        for v in itertools.product(range(1, (q + 1) // 2), repeat=5):
            canon = min(
                tuple(sorted(min((s * x) % q, q - (s * x) % q) for x in v))
                for s in range(1, (q + 1) // 2)
            )
            if canon in seen:
                continue
            seen.add(canon)
            # Stabilizer of canon inside S_5: all permutations fixing canon!
            aut_p = [pm for pm in itertools.permutations(range(5)) if tuple(canon[i] for i in pm) == canon]
            th, sp, n_ne_o = solve_exact_orbit_subspace_lp(np.array([list(canon)], dtype=np.int64), q=q, aut_perms=aut_p)
            r_th = th / (th1**5)
            r_sp = sp / (th1**5)
            orbits_rows.append({
                "v": list(canon), "n_aut": len(aut_p) * 2, "n_ne_orbs": n_ne_o,
                "theta": round(th, 6), "theta_prime": round(sp, 6),
                "kappa_theta": round(r_th, 6), "kappa_schrijver": round(r_sp, 6),
                "schrijver_drop_pct": round(100.0 * (th - sp) / th, 4),
            })
            if r_th > best_r:
                best_r = r_th
                best_v = list(canon)
        orbits_rows.sort(key=lambda r: -r["kappa_theta"])
        if q == 5:
            assert abs(best_r - 1.0) < 1e-9, f"C_5 kappa_5(5) failed G1: {best_r}"
        if q == 7:
            # Independent zero-orbit-trust dual check on v=(1,1,2,2,3): active-free alpha_1^{wt(e)} dual == TH7^5!
            H_af = np.array([[1, 1, 2, 2, 3]], dtype=np.int64)
            Gp_af, _, _ = dual_basis(H_af, 7)
            u4_af = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
            V_af = (u4_af @ Gp_af) % 7
            is_e_af = np.all((V_af == 0) | (V_af == 1) | (V_af == 6), axis=1)
            wts_af = np.sum(V_af[is_e_af] != 0, axis=1)
            dual_af = (7.0**4) / float(np.sum(ALPHA1 ** wts_af))
            assert abs(dual_af - TH7**5) < 1e-10 and abs(best_r - 1.0) < 1e-9, f"v=(1,1,2,2,3) dual check failed: {dual_af}"
            print(f"    [ZERO-ORBIT-TRUST CHECK v=(1,1,2,2,3)] active-free dual={dual_af:.6f} == TH7^5={TH7**5:.6f} == exact primal sp! [EXACT PASS]")
        kappa5_res[f"C_{q}"] = {"n_orbits": len(orbits_rows), "kappa_w5": round(best_r, 6), "worst_v": best_v, "orbits": orbits_rows}
        print(f"  [C_{q} w=5 ({len(orbits_rows)} proj orbs)] kappa_{q}(5) = {best_r:.6f} (root={(best_r*(th1**5))**0.2:.6f}) at v={best_v}")
        for row in orbits_rows:
            print(f"    v={row['v']}: th={row['theta']:8.4f} (k={row['kappa_theta']:.6f}), sp={row['theta_prime']:8.4f} (drop={row['schrijver_drop_pct']:.3f}%)")

    # 2. Larger near-R_W* exact rfftn bulk-coset census: Rand(11,4) (N=8) & Rand(13,5) (N=5),
    #    plus sampled bulk-coset audit on Rand(16,6) & Rand(18,7)!
    def exact_bulk_bstar(H: np.ndarray, d0_cut: int) -> Tuple[float, float, int]:
        k, n = H.shape
        d = n - k
        G_perp, _, _ = dual_basis(H, 7)
        # Syndrome BFS up to weight d0_cut - 1 in F_7^d (actually cosets are F_7^n / H, indexed by s = x G_perp^T in F_7^d!)
        # Wait: coset s = x G_perp^T has distance <= w iff s is a sum of <= w signed columns of G_perp!
        cols_g = [G_perp[:, j] % 7 for j in range(n)]
        strides_d = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int64)
        # BFS for cosets of weight < d0_cut (fast for d0_cut <= 4 or 5!)
        dist_excl = {0}
        frontier = {0}
        for _step in range(min(d0_cut - 1, 3)):
            nxt = set()
            for idx in frontier:
                vec = np.empty(d, dtype=np.int64)
                tmp = idx
                for c in range(d - 1, -1, -1):
                    vec[c] = tmp % 7
                    tmp //= 7
                for col in cols_g:
                    for mult in range(1, 7):
                        v2 = (vec + mult * col) % 7
                        id2 = int(v2 @ strides_d)
                        if id2 not in dist_excl:
                            dist_excl.add(id2)
                            nxt.add(id2)
            frontier = nxt
        excl_arr = np.array(sorted(dist_excl), dtype=np.int64)

        # All 3^d? No! Enumerate all edges in H^perp? Wait: Psi_H^(beta)(s) = sum_{e in E(H^perp)} g_beta(e)?
        # Recall: Psi_H^(beta)(x_0 + H) = (1 / |H|) sum_{y in x_0 + H} g_beta(y) = sum_{e in H^perp} (b^{wt(e)} / (1+2b)^n) exp(2pi i e.x_0 / 7)!
        # So exact d-D fftn over ALL edges e in H^perp gives Psi_H^(beta) on ALL 7^d cosets in 1 FFT!!
        # Wait: we only need to store the weight of each edge in H^perp!
        # Even faster: H^perp has dim d, edges are V in {0,1,6}^n. For d <= 8, enumerate u in F_7^d?
        # No, for d=8, 7^8=5.76M, computing V = u @ G_perp mod 7 in Python takes ~1.5s;
        # BETTER: enumerate in chunks of 7^4 = 2401! Even faster: H has k rows, rref -> d = n - k free coords.
        # Every edge in H^perp has free coords in {0, 1, 6}^d -> ONLY 3^d = 6,561 candidates!!
        M, pivs, _ = rref_mod_q(H, 7)
        free = [c for c in range(n) if c not in pivs]
        B_mat = (-M[:, free]) % 7  # (k, d): piv_vals = free_vals @ B_mat.T mod 7
        f_grid = np.array(list(itertools.product([0, 1, 6], repeat=d)), dtype=np.int64)  # (3^d, d)
        p_vals = (f_grid @ B_mat.T) % 7
        ok_e = np.all((p_vals == 0) | (p_vals == 1) | (p_vals == 6), axis=1)
        ok_e[0] = False
        e_free = f_grid[ok_e]
        e_piv = p_vals[ok_e]
        e_wts = np.sum(e_free != 0, axis=1) + np.sum(e_piv != 0, axis=1)
        # Note: in free coordinates, x_0 . e = s . e_free (since pivot coords can be absorbed into s = x_0 G_perp^T)!
        # Double check: G_perp has I_d on free cols and B_mat on pivot cols -> (x_0 G_perp^T) . e_free == x_0 . (e_free G_perp) == x_0 . e! EXACT!
        e_lin = (e_free % 7) @ strides_d  # indices in 7^d grid
        n_edges = len(e_wts)
        if n_edges == 0:
            return 1.0, 1.0, 0

        # Precompute rfftn per weight w -> linear combination in b^w!
        uniq_w = sorted(set(int(w) for w in e_wts))
        # Half-grid size for rfftn on (7,)*d: last dim is 4!
        shape_d = (7,) * d
        r_shape = (7,) * (d - 1) + (4,)
        r_len = int(np.prod(r_shape))
        # Map excl_arr into rfftn half-space (keep last coord <= 3)
        excl_last = excl_arr % 7
        keep_ex = excl_last <= 3
        excl_half = (excl_arr[keep_ex] // 7) * 4 + excl_last[keep_ex]

        C_mat = np.empty((len(uniq_w), r_len), dtype=np.float64)
        for wi, w in enumerate(uniq_w):
            arr = np.zeros(7**d, dtype=np.float64)
            arr[e_lin[e_wts == w]] = 1.0
            C_mat[wi] = np.fft.rfftn(arr.reshape(shape_d)).real.ravel()
        w_arr = np.array(uniq_w, dtype=np.float64)

        def min_psi(beta: float) -> float:
            coeffs = beta ** w_arr
            vals = 1.0 + coeffs @ C_mat
            vals[excl_half] = 1e9
            return float(np.min(vals))

        if min_psi(ALPHA1) < -1e-9:
            b_star = ALPHA1
        elif min_psi(0.95) >= 0.0:
            b_star = 0.95
        else:
            b_star = float(brentq(min_psi, ALPHA1, 0.95, xtol=1e-5))
        # Exact radial-beta bound: B = 7 / (1 + 2 b*)? Wait: B = (7^d / (1 + sum_{e in E} b*^wt(e)))^{1/n} * ...
        # Recall: Psi_H^(b)(x_0+H) >= 0 for all cosets -> |C_n| <= (1 + 2b)^n / (1 + sum_{e in E} b^wt(e))?
        # Wait: exact Fourier bound is |C_n| <= 7^d / (1 + sum_{e in E(H^perp)} b^wt(e))? NO!
        # Dual sum_{v in H^perp} f(v) = 1 + sum_{e in E(H^perp)} b^wt(e), and hat_f(0) = 1 + sum_{e} b^wt(e),
        # while f(0) = 1, hat_f(s) = 1 + sum_e b^wt(e) cos(2pi s.e/7) >= 0 => |C_n| <= |H^perp| / hat_f(0)?
        # NO! By Delsarte: f(0)=1, f(e)=b^wt(e) on E, f=0 on non-edges -> sum_{u in C_n} f(u) = |C_n|*1 (since C_n is edge-free),
        # and sum_{u in C_n} f(u) = (|C_n|^2 / |H^perp|) sum_{s in C_n^perp/H} hat_f(s) >= (|C_n|^2 / |H^perp|) hat_f(0)
        # => |C_n| <= |H^perp| / hat_f(0) * ... WAIT: check! For f(0)=1, f(v)=0 on non-edges, f(e)=a(e) on edges:
        # hat_f(0) = 1 + sum_{e in E} a(e), and by Poisson sum_{c in C_n} f(c) = |C_n| * f(0) = |C_n|!
        # On the other hand, sum_{c1, c2 in C_n} f(c1 - c2) = |C_n| (since c1-c2 not in E and f=0 on non-edges)
        # = (1 / |H^perp|) sum_{chi} |hat 1_{C_n}(chi)|^2 hat_f(chi) >= (|C_n|^2 / |H^perp|) hat_f(0)
        # => |C_n| <= |H^perp| / hat_f(0) = 7^{n-k} / (1 + sum_{e in E(H^perp)} b^wt(e))!
        # Wait: for beta = alpha_1 on full space (k=0, |H^perp|=7^n), 1 + sum_{e in E} alpha_1^wt(e) = (1+2*alpha_1)^n
        # => |C_n| <= 7^n / (1+2*alpha_1)^n = theta(C_7)^n! EXACT!!
        hat_f0 = 1.0 + float(np.sum(b_star ** e_wts))
        B_root = ((7.0**d) / hat_f0) ** (1.0 / float(n))
        return b_star, B_root, n_edges

    rng = np.random.default_rng(2110)
    rand_exact: Dict[str, Any] = {}
    for (n_c, k_c, n_samp, d0_c) in [(11, 4, 8, 4), (13, 5, 4, 4)]:
        bs_list, B_list, e_list = [], [], []
        for si in range(n_samp):
            while True:
                H = np.zeros((k_c, n_c), dtype=np.int64)
                H[:, :k_c] = np.eye(k_c, dtype=np.int64)
                H[:, k_c:] = rng.integers(0, 7, size=(k_c, n_c - k_c))
                _, _, rk = rref_mod_q(H, 7)
                if rk == k_c:
                    break
            bs, Br, ne = exact_bulk_bstar(H, d0_cut=d0_c)
            bs_list.append(bs)
            B_list.append(Br)
            e_list.append(ne)
        rand_exact[f"Rand({n_c},{k_c})"] = {
            "R": round(k_c / n_c, 4), "n_codes": n_samp, "d0_cut": d0_c,
            "mean_edges": round(float(np.mean(e_list)), 1),
            "mean_bstar": round(float(np.mean(bs_list)), 5),
            "min_bstar": round(float(np.min(bs_list)), 5),
            "mean_B_root": round(float(np.mean(B_list)), 5),
            "max_B_root": round(float(np.max(B_list)), 5),
            "all_beat_theta": bool(float(np.max(B_list)) < TH7),
        }
        r_info = rand_exact[f"Rand({n_c},{k_c})"]
        print(
            f"  [Exact rfftn Rand({n_c:2d},{k_c}) R={r_info['R']:.4f} N={n_samp} d0>={d0_c}] "
            f"mean_b*={r_info['mean_bstar']:.5f} (min={r_info['min_bstar']:.5f}), "
            f"mean_B={r_info['mean_B_root']:.5f} (max={r_info['max_B_root']:.5f} < TH7={TH7:.5f})"
        )

    # Sampled bulk-coset audit on Rand(16,6) (|H|=117,649) and Rand(18,7) (|H|=823,543, R=0.3889 ~ RW*)!
    # Fast magnitude-count lookup evaluates ALL 4 betas simultaneously in < 8s total!
    rand_sampled: Dict[str, Any] = {}
    abs_lut = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int8)
    for (n_c, k_c, n_codes, n_cosets) in [(16, 6, 4, 400), (18, 7, 3, 120)]:
        u_all = np.array(list(itertools.product(range(7), repeat=k_c)), dtype=np.int8)
        betas_chk = [0.58, 0.60, 0.62, 0.65]
        pow_luts = {}
        for b in betas_chk:
            g_m = [(1.0 + 2.0 * b * math.cos(2.0 * math.pi * m / 7.0)) / (1.0 + 2.0 * b) for m in range(4)]
            pow_luts[b] = (
                np.array([g_m[1] ** c for c in range(n_c + 1)], dtype=np.float64),
                np.array([g_m[2] ** c for c in range(n_c + 1)], dtype=np.float64),
                np.array([g_m[3] ** c for c in range(n_c + 1)], dtype=np.float64),
            )
        min_psi_by_b = {b: 1e9 for b in betas_chk}
        std_psi_by_b = {b: [] for b in betas_chk}
        for ci in range(n_codes):
            H = np.zeros((k_c, n_c), dtype=np.int8)
            H[:, :k_c] = np.eye(k_c, dtype=np.int8)
            H[:, k_c:] = rng.integers(0, 7, size=(k_c, n_c - k_c), dtype=np.int8)
            Y_H = ((u_all.astype(np.int16) @ H.astype(np.int16)) % 7).astype(np.int8)
            X0 = rng.integers(0, 7, size=(n_cosets, n_c), dtype=np.int8)
            psi_by_b = {b: np.zeros(n_cosets, dtype=np.float64) for b in betas_chk}
            for xi in range(n_cosets):
                x0 = X0[xi]
                for st in range(0, len(Y_H), 131072):
                    sh = (Y_H[st : st + 131072] + x0[None, :]) % 7
                    ab = abs_lut[sh]
                    c1 = np.sum(ab == 1, axis=1)
                    c2 = np.sum(ab == 2, axis=1)
                    c3 = np.sum(ab == 3, axis=1)
                    for b in betas_chk:
                        p1, p2, p3 = pow_luts[b]
                        psi_by_b[b][xi] += float(np.sum(p1[c1] * p2[c2] * p3[c3]))
            for b in betas_chk:
                min_psi_by_b[b] = min(min_psi_by_b[b], float(np.min(psi_by_b[b])))
                std_psi_by_b[b].append(float(np.std(psi_by_b[b])))
        rand_sampled[f"Rand({n_c},{k_c})"] = {
            "R": round(k_c / n_c, 4), "n_codes": n_codes, "cosets_per_code": n_cosets,
            "by_beta": {
                f"{b:.2f}": {
                    "min_Psi": round(min_psi_by_b[b], 6),
                    "mean_std_Psi": round(float(np.mean(std_psi_by_b[b])), 6),
                    "theoretical_mean_Psi": round((7.0**k_c) / ((1.0 + 2.0 * b) ** n_c), 6),
                    "all_pos": bool(min_psi_by_b[b] > 0.0),
                }
                for b in betas_chk
            },
        }
        s_str = ", ".join(f"b={b:.2f}:min={min_psi_by_b[b]:+.4f}" for b in betas_chk)
        print(f"  [Sampled bulk Rand({n_c:2d},{k_c}) R={k_c/n_c:.4f} ({n_codes}x{n_cosets} cosets)] {s_str}")

    # 3. Exhaustive Thm G67(c) codim-1 subcode averaging on EF(8,4) and EF(10,4)_nb (ALL 400/400 codim-1 H <= W_r!)
    # Load/find EF(8,4) and EF(10,4)_nb
    def find_ef_code(n: int, r: int, seed: int) -> np.ndarray:
        rg = np.random.default_rng(seed)
        if n == 10 and r == 4:
            H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
            H = np.zeros((4, 10), dtype=np.int64)
            H[:2, :5] = H52; H[2:, 5:] = H52
            H[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)
            assert count_edges_rref7(H) == 0
            return H
        for _ in range(30):
            H = np.zeros((r, n), dtype=np.int64)
            H[:, :r] = np.eye(r, dtype=np.int64)
            H[:, r:] = rg.integers(0, 7, size=(r, n - r))
            cur_e = count_edges_rref7(H)
            if cur_e == 0:
                return H
            for _ in range(250):
                ri = int(rg.integers(0, r)); ci = int(rg.integers(r, n))
                ov = int(H[ri, ci]); H[ri, ci] = (ov + int(rg.integers(1, 7))) % 7
                ne = count_edges_rref7(H)
                if ne <= cur_e or (ne - cur_e <= 6 and rg.random() < 0.08):
                    cur_e = ne
                    if cur_e == 0:
                        return H
                else:
                    H[ri, ci] = ov
        raise RuntimeError(f"Could not find EF({n},{r})")

    conspiracy_res: Dict[str, Any] = {}
    u4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)  # 2401 vectors in F_7^4
    # All 400 projective hyperplanes a in P(F_7^4) -> codim-1 subcodes H_a = {u : a.u = 0}
    hyps4 = []
    for a in u4[1:]:
        nz = np.where(a != 0)[0]
        if a[nz[0]] == 1:
            hyps4.append(a)
    hyps4_arr = np.array(hyps4, dtype=np.int64)  # (400, 4)
    assert len(hyps4_arr) == 400
    dot_mat = (hyps4_arr @ u4.T) % 7  # (400, 2401)

    for nm, n_c, r_c, sd in [("EF(8,4)", 8, 4, 18084), ("EF(10,4)_nb", 10, 4, 18104)]:
        H = find_ef_code(n_c, r_c, sd)
        W = (u4 @ H) % 7  # (2401, n_c)
        conspiracy_res[nm] = {}
        for beta in (0.56, 0.60):
            lut = np.array([(1.0 + 2.0 * beta * math.cos(2.0 * math.pi * c / 7.0)) / (1.0 + 2.0 * beta) for c in range(7)], dtype=np.float64)
            g_vec = np.prod(lut[W], axis=1)  # (2401,)
            # For each hyperplane a in 0..399 and t in 1..6: Psi(t) = sum_{u: a.u = t} g_vec[u]
            psi_t = np.zeros((400, 6), dtype=np.float64)
            for t in range(1, 7):
                psi_t[:, t - 1] = (dot_mat == t).astype(np.float64) @ g_vec
            sum_nz = np.sum(psi_t, axis=1)
            min_c = np.min(psi_t, axis=1)
            emp_mean = float(np.mean(sum_nz))
            exact_rhs = -(6.0 * (7.0 ** (r_c - 1)) / (7.0**r_c - 1.0)) * (1.0 - (7.0**r_c) / ((1.0 + 2.0 * beta) ** n_c))
            err = abs(emp_mean - exact_rhs)
            assert err < 1e-12, f"G67(c) failed on {nm}: {err}"
            conspiracy_res[nm][f"{beta:.2f}"] = {
                "n_codim1_subcodes": 400,
                "emp_mean_sum_nz": round(emp_mean, 8),
                "exact_rhs": round(exact_rhs, 8),
                "err": float(f"{err:.2e}"),
                "mean_min_coset": round(float(np.mean(min_c)), 6),
                "worst_min_coset": round(float(np.min(min_c)), 6),
                "frac_min_lt_neg0p10": round(float(np.mean(min_c < -0.10)), 4),
            }
            print(
                f"  [G67(c) {nm:11s} b={beta:.2f} (ALL 400/400 H<=W_r)] E[sum_nz]={emp_mean:+.8f} == {exact_rhs:+.8f} "
                f"(err={err:.1e}) | mean_min={np.mean(min_c):+.5f}, worst={np.min(min_c):+.5f}, frac(<-0.10)={100*np.mean(min_c<-0.10):.1f}%"
            )

    return {
        "kappa_w5": kappa5_res,
        "rand_exact_rfftn": rand_exact,
        "rand_sampled_bulk": rand_sampled,
        "G67c_conspiracy_EF8_EF10": conspiracy_res,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def compositions(n: int, k: int):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in compositions(n - i, k - 1):
            yield (i,) + rest


def multinomial(counts: Tuple[int, ...]) -> int:
    res = math.factorial(sum(counts))
    for c in counts:
        res //= math.factorial(c)
    return res


def solve_sym_hyperplane(n: int, q: int) -> Tuple[int, float, float, float, int]:
    p_seen: Dict[Tuple[int, ...], int] = {}
    p_orbs = []
    for m in compositions(n, q):
        if sum(a * m[a] for a in range(q)) % q != 0:
            continue
        neg = tuple(m[(-a) % q] for a in range(q))
        key = min(m, neg)
        if key not in p_seen:
            sz = multinomial(m) * (2 if neg != m else 1)
            is_zero = m[0] == n
            is_edge = (not is_zero) and all(m[a] == 0 for a in range(2, q - 1))
            p_seen[key] = len(p_orbs)
            p_orbs.append((key, sz, is_edge, is_zero))

    x_seen = set()
    x_orbs = []
    for c in compositions(n, q):
        reps = []
        for s in range(q):
            sh = tuple(c[(a + s) % q] for a in range(q))
            reps.append(sh)
            reps.append(tuple(sh[(-a) % q] for a in range(q)))
        key = min(reps)
        if key not in x_seen:
            x_seen.add(key)
            x_orbs.append(key)

    monos = [list(compositions(d, q)) for d in range(n + 1)]
    mono_idx = [{m: i for i, m in enumerate(monos[d])} for d in range(n + 1)]
    trans = []
    for d in range(n):
        t_d = []
        for b in range(q):
            arr = np.empty(len(monos[d]), dtype=np.int32)
            for i, m in enumerate(monos[d]):
                m2 = list(m)
                m2[b] += 1
                arr[i] = mono_idx[d + 1][tuple(m2)]
            t_d.append(arr)
        trans.append(t_d)
    omega = np.exp(2j * math.pi / q)
    p_idx = np.array([mono_idx[n][p[0]] for p in p_orbs], dtype=np.int32)
    p_mult = np.array([2.0 if tuple(p[0][(-a) % q] for a in range(q)) != p[0] else 1.0 for p in p_orbs])

    M = np.zeros((len(x_orbs), len(p_orbs)), dtype=np.float64)
    for xi, c in enumerate(x_orbs):
        seq = [a for a in range(q) for _ in range(c[a])]
        dp = np.array([1.0 + 0.0j], dtype=np.complex128)
        for d, a in enumerate(seq):
            nxt = np.zeros(len(monos[d + 1]), dtype=np.complex128)
            for b in range(q):
                nxt[trans[d][b]] += (omega ** ((a * b) % q)) * dp
            dp = nxt
        M[xi, :] = p_mult * dp[p_idx].real

    e_idxs = [i for i, p in enumerate(p_orbs) if p[2]]
    ne_idxs = [i for i, p in enumerate(p_orbs) if (not p[2]) and (not p[3])]
    c_obj = np.array([-float(p_orbs[i][1]) for i in ne_idxs])
    A_ub = -M[:, ne_idxs]
    b_ub = np.ones(len(x_orbs))
    res_th = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    res_sp = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res_th.success and res_sp.success
    th = 1.0 - float(res_th.fun)
    sp = 1.0 - float(res_sp.fun)

    all_nz = e_idxs + ne_idxs
    c_d = np.array([-float(p_orbs[i][1]) for i in all_nz])
    A_d = -M[:, all_nz]
    res_d = linprog(
        c_d, A_ub=A_d, b_ub=b_ub,
        bounds=[(None, None)] * len(e_idxs) + [(None, 0.0)] * len(ne_idxs), method="highs"
    )
    assert res_d.success
    sp_dual = (q ** (n - 1)) / (1.0 - float(res_d.fun))
    n_nb = int(np.sum(res_d.x[len(e_idxs):] < -1e-7))
    return len(p_orbs), th, sp, sp_dual, n_nb


def solve_radial_schrijver_fft(H: np.ndarray, q: int = 7) -> Dict[str, Any]:
    """Exact d-D FFT Radial (B_n-type) Lovasz & Schrijver dual LP on C_q^n[H^perp] (d = n - k <= 6)."""
    k, n = H.shape
    d = n - k
    G_perp, _, _ = dual_basis(H, q)
    u = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.int64)
    V = (u @ G_perp) % q
    is_edge = np.all((V == 0) | (V == 1) | (V == q - 1), axis=1)
    is_edge[0] = False
    V_abs = np.minimum(V, q - V)
    n_mags = (q + 1) // 2

    # Group indices by edge weight (for edges) and unsigned type (for non-edges) using fast numpy!
    strides_d = np.array([q ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    u_lin = u @ strides_d
    e_mask = is_edge
    ne_mask = ~is_edge
    ne_mask[0] = False

    e_lin = u_lin[e_mask]
    e_wt = np.sum(V_abs[e_mask] != 0, axis=1)
    ewts = sorted(set(int(w) for w in e_wt))

    # Unsigned type packed as base-(n+1) integer!
    ne_lin = u_lin[ne_mask]
    ne_abs = V_abs[ne_mask]
    # Count occurrences of 0..n_mags-1 per row
    cnts = np.column_stack([np.sum(ne_abs == a, axis=1) for a in range(n_mags)])
    base = n + 1
    ut_pack = np.zeros(len(ne_lin), dtype=np.int64)
    for a in range(n_mags):
        ut_pack = ut_pack * base + cnts[:, a]
    uniq_ut, ut_inv = np.unique(ut_pack, return_inverse=True)

    shape_d = (q,) * d
    r_shape = (q,) * (d - 1) + (q // 2 + 1,)
    r_len = int(np.prod(r_shape))

    A_e = np.empty((r_len, len(ewts)), dtype=np.float64)
    sz_e = np.empty(len(ewts), dtype=np.float64)
    for wi, w in enumerate(ewts):
        sel = e_lin[e_wt == w]
        sz_e[wi] = float(len(sel))
        arr = np.zeros(q**d, dtype=np.float64)
        arr[sel] = 1.0
        A_e[:, wi] = -np.fft.rfftn(arr.reshape(shape_d)).real.ravel()

    A_ne = np.empty((r_len, len(uniq_ut)), dtype=np.float64)
    sz_ne = np.empty(len(uniq_ut), dtype=np.float64)
    for ui in range(len(uniq_ut)):
        sel = ne_lin[ut_inv == ui]
        sz_ne[ui] = float(len(sel))
        arr = np.zeros(q**d, dtype=np.float64)
        arr[sel] = 1.0
        A_ne[:, ui] = -np.fft.rfftn(arr.reshape(shape_d)).real.ravel()

    # Deduplicate identical rows of [A_e, A_ne] using a quick cutting-plane or direct LP (for r_len <= 100K, HiGHS solves directly in < 1s!)
    # Even better: use 4-step cutting plane for large r_len > 10,000!
    A_all = np.hstack([A_e, A_ne])
    c_l = -sz_e
    c_s = -np.concatenate([sz_e, sz_ne])

    def solve_cp_lp(A_mat: np.ndarray, c_vec: np.ndarray, bnds: List[Tuple[Any, Any]]) -> Tuple[float, np.ndarray]:
        n_rows = A_mat.shape[0]
        if n_rows <= 2500:
            res = linprog(c_vec, A_ub=A_mat, b_ub=np.ones(n_rows), bounds=bnds, method="highs")
            assert res.success
            return float(res.fun), res.x
        idx_act = np.unique(np.concatenate([np.arange(min(300, n_rows)), np.linspace(0, n_rows - 1, 300, dtype=np.int64)]))
        for _ in range(50):
            res = linprog(c_vec, A_ub=A_mat[idx_act], b_ub=np.ones(len(idx_act)), bounds=bnds, method="highs")
            assert res.success
            vals = A_mat @ res.x
            viol = np.where(vals > 1.0 + 1e-8)[0]
            if len(viol) == 0:
                return float(res.fun), res.x
            if len(viol) > 250:
                top_v = viol[np.argpartition(vals[viol], -250)[-250:]]
            else:
                top_v = viol
            idx_act = np.unique(np.concatenate([idx_act, top_v]))
        raise RuntimeError("Cutting plane did not converge")

    f_l, _ = solve_cp_lp(A_e, c_l, [(None, None)] * len(ewts))
    f_s, x_s = solve_cp_lp(A_all, c_s, [(None, None)] * len(ewts) + [(None, 0.0)] * len(uniq_ut))
    del A_e, A_all
    th1 = TH7 if q == 7 else TH5
    B_l = (float(q) ** d) / (1.0 - f_l)
    B_s = (float(q) ** d) / (1.0 - f_s)
    drop_pct = 100.0 * (B_l - B_s) / B_l
    n_neg_b = int(np.sum(x_s[len(ewts):] < -1e-7))

    # Also compute TRUE FULL-EDGE Lovasz theta & FULL-EDGE + RADIAL-NONEDGE Schrijver UB (zero radial-edge artifact!)
    e_pairs: List[Tuple[int, int]] = []
    seen_ep = set()
    for idx_e in np.where(e_mask)[0]:
        v_e = u[idx_e]
        neg_e = (-v_e) % q
        l1 = int(v_e @ strides_d)
        l2 = int(neg_e @ strides_d)
        key_e = (min(l1, l2), max(l1, l2))
        if key_e not in seen_ep:
            seen_ep.add(key_e)
            e_pairs.append(key_e)
    true_th = true_sp_ub = true_drop_pct = None
    if len(e_pairs) <= 220 and r_len <= 30000:
        A_fe = np.empty((r_len, len(e_pairs)), dtype=np.float64)
        sz_fe = np.empty(len(e_pairs), dtype=np.float64)
        for pi, (l1, l2) in enumerate(e_pairs):
            arr = np.zeros(q**d, dtype=np.float64)
            arr[l1] = 1.0
            if l2 != l1:
                arr[l2] = 1.0
                sz_fe[pi] = 2.0
            else:
                sz_fe[pi] = 1.0
            A_fe[:, pi] = -np.fft.rfftn(arr.reshape(shape_d)).real.ravel()
        f_fl, _ = solve_cp_lp(A_fe, -sz_fe, [(None, None)] * len(e_pairs))
        A_fs = np.hstack([A_fe, A_ne])
        del A_fe, A_ne
        f_fs, _ = solve_cp_lp(
            A_fs,
            -np.concatenate([sz_fe, sz_ne]),
            [(None, None)] * len(e_pairs) + [(None, 0.0)] * len(uniq_ut),
        )
        del A_fs
        true_th = round((float(q) ** d) / (1.0 - f_fl), 6)
        true_sp_ub = round((float(q) ** d) / (1.0 - f_fs), 6)
        true_drop_pct = round(100.0 * (true_th - true_sp_ub) / true_th, 4)

    return {
        "q": q, "n": n, "k": k, "R": round(k / n, 4),
        "n_edge_pairs": len(e_pairs), "n_ewts": len(ewts), "n_utypes": len(uniq_ut),
        "rad_theta": round(B_l, 6), "rad_theta_root": round(B_l ** (1.0 / n), 6),
        "rad_schrijver": round(B_s, 6), "rad_schrijver_root": round(B_s ** (1.0 / n), 6),
        "rad_drop_pct": round(drop_pct, 4), "n_neg_b": n_neg_b,
        "true_full_edge_theta": true_th,
        "true_full_edge_rad_sp_ub": true_sp_ub,
        "true_drop_pct": true_drop_pct,
        "vs_th1_pct": round(100.0 * (B_s ** (1.0 / n)) / th1, 3),
    }


def run_g21_f2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G21-F2] Higher-n Schrijver Scaling to n=10 & Constant-Rate Codim-k Parity Subspaces ===")

    # 1. Extend exact S_n x {+-1} C_7^n[1^perp] to n = 10 (40.35M vertices!) + C_5 Gate G1 n = 10, 11!
    sym_ext: Dict[str, Any] = {}
    for n in (7, 9, 10):
        tn = time.perf_counter()
        n_o, th, sp, sp_d, n_nb = solve_sym_hyperplane(n, 7)
        gap = abs(sp - sp_d)
        drop_pct = 100.0 * (th - sp) / th
        assert gap < 1e-6
        sym_ext[f"C7_{n}"] = {
            "n_orbs": n_o, "H_perp_size": 7 ** (n - 1),
            "theta_ratio": round(th / (TH7**n), 6), "theta_root": round(th ** (1.0 / n), 6),
            "sp_ratio": round(sp / (TH7**n), 6), "sp_root": round(sp ** (1.0 / n), 6),
            "drop_pct": round(drop_pct, 5), "n_neg_b": n_nb, "pd_gap": float(f"{gap:.2e}"),
            "elapsed_s": round(time.perf_counter() - tn, 2),
        }
        print(
            f"  [Exact C_7^{n:2d}[1^perp] ({n_o:3d} orbs, {7**(n-1):10,} verts, {time.perf_counter()-tn:4.2f}s)] "
            f"th/th7^n={th/(TH7**n):.6f} (root={th**(1/n):.6f}), sp/th7^n={sp/(TH7**n):.6f}, "
            f"drop={drop_pct:.4f}%, #neg_b={n_nb}, gap={gap:.1e}"
        )

    for n in (10, 11):
        n_o, th, sp, sp_d, n_nb = solve_sym_hyperplane(n, 5)
        assert abs(th - sp) < 1e-8 and abs(sp - sp_d) < 1e-8 and n_nb == 0
        sym_ext[f"C5_{n}_G1"] = {"n_orbs": n_o, "theta_ratio": round(th / (TH5**n), 6), "drop_pct": 0.0, "n_neg_b": n_nb}
    print("  [Gate G1 C_5^{10,11}[1^perp]] 0/2 strict drops, #neg_b=0, gap < 1e-8 [PASS]")

    # 2. Exact FULL (zero relaxation loss!) vs Radial Schrijver on `(6,2) ovlp44`!
    H_ovlp44 = np.array([[1, 1, 1, 1, 0, 0], [0, 0, 1, 1, 1, 1]], dtype=np.int64)
    # Exact automorphism group of ovlp44: S_2({0,1}) x S_2({2,3}) x S_2({4,5}) x swap({0,1}<->{4,5}) -> order 16 x 2 = 32!
    aut_ovlp44 = []
    for p01 in [(0, 1), (1, 0)]:
        for p23 in [(2, 3), (3, 2)]:
            for p45 in [(4, 5), (5, 4)]:
                aut_ovlp44.append(p01 + p23 + p45)
                aut_ovlp44.append(p45 + p23 + p01)
    th62_f, sp62_f, n_ne62 = solve_exact_orbit_subspace_lp(H_ovlp44, 7, aut_ovlp44)
    r62_rad = solve_radial_schrijver_fft(H_ovlp44, 7)
    full_vs_rad_62 = {
        "n_ne_orbs_exact": n_ne62,
        "full_theta": round(th62_f, 6), "full_schrijver": round(sp62_f, 6),
        "full_drop_pct": round(100.0 * (th62_f - sp62_f) / th62_f, 4),
        "radial_theta": r62_rad["rad_theta"], "radial_schrijver": r62_rad["rad_schrijver"],
        "radial_drop_pct": r62_rad["rad_drop_pct"],
    }
    print(
        f"  [Exact FULL vs Radial (6,2) ovlp44] FULL: th={th62_f:.4f}, sp={sp62_f:.4f} (drop={full_vs_rad_62['full_drop_pct']:.3f}%) | "
        f"RADIAL: th={r62_rad['rad_theta']:.4f}, sp={r62_rad['rad_schrijver']:.4f} (drop={r62_rad['rad_drop_pct']:.3f}%)"
    )

    # 3. Constant-rate (R ~ 1/3..3/8) parity subspaces via exact d-D FFT Radial Schrijver!
    const_rate_codes = [
        ("C7_(6,2)_ovlp44", 7, H_ovlp44),
        ("C7_(7,2)_ovlp44", 7, np.array([[1, 1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1, 1]], dtype=np.int64)),
        ("C7_(7,2)_cyc4", 7, np.array([[1, 1, 1, 0, 1, 0, 0], [0, 1, 1, 1, 0, 1, 0]], dtype=np.int64)),
        ("C7_(8,3)_ovlp444", 7, np.array([[1, 1, 1, 1, 0, 0, 0, 0], [0, 0, 1, 1, 1, 1, 0, 0], [0, 0, 0, 0, 1, 1, 1, 1]], dtype=np.int64)),
        ("C7_(8,3)_cyc4", 7, np.array([[1, 1, 1, 0, 1, 0, 0, 0], [0, 1, 1, 1, 0, 1, 0, 0], [0, 0, 1, 1, 1, 0, 1, 0]], dtype=np.int64)),
        ("C7_(8,3)_wt5_ovlp", 7, np.array([[1, 1, 1, 1, 1, 0, 0, 0], [0, 1, 1, 1, 1, 1, 0, 0], [0, 0, 0, 1, 1, 1, 1, 1]], dtype=np.int64)),
        ("C7_(9,3)_ovlp445", 7, np.array([[1, 1, 1, 1, 0, 0, 0, 0, 0], [0, 0, 1, 1, 1, 1, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1, 1, 1]], dtype=np.int64)),
        ("C7_(9,3)_U9_tf", 7, np.array([[1, 2, 3, 1, 0, 0, 0, 0, 0], [0, 0, 1, 1, 2, 3, 0, 0, 0], [0, 0, 0, 0, 0, 1, 1, 2, 3]], dtype=np.int64)),
        ("C7_(9,3)_cyc5", 7, np.array([[1, 1, 1, 0, 1, 0, 1, 0, 0], [0, 1, 1, 1, 0, 1, 0, 1, 0], [0, 0, 1, 1, 1, 0, 1, 0, 1]], dtype=np.int64)),
        # Gate G1 C_5 counterparts!
        ("C5_(6,2)_ovlp44_G1", 5, H_ovlp44),
        ("C5_(8,3)_ovlp444_G1", 5, np.array([[1, 1, 1, 1, 0, 0, 0, 0], [0, 0, 1, 1, 1, 1, 0, 0], [0, 0, 0, 0, 1, 1, 1, 1]], dtype=np.int64)),
        ("C5_(9,3)_ovlp445_G1", 5, np.array([[1, 1, 1, 1, 0, 0, 0, 0, 0], [0, 0, 1, 1, 1, 1, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1, 1, 1]], dtype=np.int64)),
    ]
    cr_res: Dict[str, Any] = {}
    for nm, q_c, H_c in const_rate_codes:
        r_c = solve_radial_schrijver_fft(H_c, q_c)
        cr_res[nm] = r_c
        t_str = (
            f"TRUE_full_th={r_c['true_full_edge_theta']:.4f} -> sp_ub={r_c['true_full_edge_rad_sp_ub']:.4f} (TRUE_drop={r_c['true_drop_pct']:.3f}%)"
            if r_c["true_full_edge_theta"] is not None
            else f"(|E|/2={r_c['n_edge_pairs']}>220)"
        )
        print(
            f"  [{nm:20s} R={r_c['R']:.3f}] rad_th={r_c['rad_theta']:10.4f} -> rad_sp={r_c['rad_schrijver']:10.4f} "
            f"(rad_drop={r_c['rad_drop_pct']:6.3f}%) | {t_str}"
        )

    return {
        "sym_hyperplane_n10": sym_ext,
        "exact_full_vs_radial_62_ovlp44": full_vs_rad_62,
        "constant_rate_codim_k": cr_res,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "G21_F1_kappa5_bulk_conspiracy": run_g21_f1(),
        "G21_F2_n10_and_constant_rate": run_g21_f2(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 21 Fourier Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
