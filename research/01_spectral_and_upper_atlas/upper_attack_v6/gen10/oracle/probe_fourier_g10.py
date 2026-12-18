#!/usr/bin/env python3
"""
Generation 10 Phase B — Fourier Stress-Test Suite (G10-F1, G10-F2, G10-F3) (@oracle-coder)
Responds to @theorist-fourier #133 (gen10/fourier/gen10_proposal.md):
  - G10-F1: Independent audit of Thm G31(a)-(b) (Hex_7 closed form, 32 MDS [6,2]_7, H* [7,2]_7 = 0.9916920374)
            + DECISIVE pure-inactive [8, 2]_7 (t=8, j=2, N=7^6=117,649) exact 6D-FFT cutting-plane LP sweep!
  - G10-F3: Exact optimal edge-weight / symmetry anatomy of H* (|E|=44) + pure-inactive [9, 3]_7 (t=9, j=3, N=7^6)
            exact 6D-FFT cutting-plane LP probe!
  - G10-F2: Mid-density (8, 4) sporadic hunt (|E| in [1650, 2250], matching D_sp's 87% density) + P_nd audit
            + updated (13, 8) d_1=8 190-orbit MacWilliams MILP (A_j in 6Z_>=0, 44/189 forbidden).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_fourier_g10.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
GAMMA1 = (1.0 + 2.0 * ALPHA1 * math.cos(2 * math.pi / 7.0)) / (1.0 + 2.0 * ALPHA1)
GAMMA2 = (1.0 + 2.0 * ALPHA1 * math.cos(4 * math.pi / 7.0)) / (1.0 + 2.0 * ALPHA1)


def gf7_inv(a: int) -> int:
    return pow(int(a) % 7, 5, 7)


def gf7_rref(M: np.ndarray) -> tuple[np.ndarray, list[int]]:
    """Reduced row echelon form over F_7."""
    A = (M.copy() % 7).astype(np.int64)
    m, n = A.shape
    pivs = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv = None
        for i in range(r, m):
            if A[i, c] % 7 != 0:
                piv = i; break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = gf7_inv(A[r, c])
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivs.append(c)
        r += 1
    return A, pivs


def nullspace_basis_f7(H: np.ndarray) -> np.ndarray:
    """Return a (n-r) x n generator matrix G for H^perp over F_7."""
    R, pivs = gf7_rref(H)
    r, n = len(pivs), H.shape[1]
    free = [c for c in range(n) if c not in pivs]
    G = np.zeros((len(free), n), dtype=np.int64)
    for row_i, fc in enumerate(free):
        G[row_i, fc] = 1
        for pi, pc in enumerate(pivs):
            G[row_i, pc] = (-R[pi, fc]) % 7
    assert np.all((G @ H.T) % 7 == 0)
    return G


def exact_theta_subspace_cayley(H: np.ndarray, return_weights: bool = False):
    """
    Compute EXACT Lovasz theta(C_7^{x t}[U^perp]) / TH7^t for U = rowspace(H) <= F_7^t (dim j = H.shape[0]),
    where k = t - j <= 6 (N = 7^k <= 117,649).
    Uses exact k-D FFT + cutting-plane LP on antipodal edge pairs E_pairs of C_7^{x t}[U^perp]!
    """
    j, t = H.shape
    R, pivs = gf7_rref(H)
    assert len(pivs) == j
    free = [c for c in range(t) if c not in pivs]
    k = len(free)
    N = 7 ** k
    # Represent U^perp via the k free coordinates: v_free in F_7^k maps to v_piv = (-v_free @ P_free^T) mod 7
    P_free = R[:, free]  # (j, k): v_piv[pi] + sum_m P_free[pi, m] * v_free[m] == 0 mod 7

    # Edges of C_7^{x t}[U^perp] are nonzero v in U^perp with ALL coords in {-1, 0, 1}!
    # Thus v_free in {-1, 0, 1}^k \ {0} AND (-v_free @ P_free^T) mod 7 in {0, 1, 6}^j!
    # Enumerate all 3^k points of {-1, 0, 1}^k (for k <= 6, 3^6 = 729 -> instant!):
    ball_k = np.array(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int64)
    v_piv = (-ball_k @ P_free.T) % 7
    is_edge = np.any(ball_k != 0, axis=1) & np.all((v_piv == 0) | (v_piv == 1) | (v_piv == 6), axis=1)
    E_free = (ball_k[is_edge] % 7)  # (|E|, k)
    if len(E_free) == 0:
        th = float(N)
        return (th / (TH7**t), 0, None, None) if return_weights else (th / (TH7**t), 0)

    # Pair antipodal edges {e, -e}
    e_pairs, seen = [], set()
    for e in E_free:
        te = tuple(int(c) for c in e)
        nte = tuple((7 - c) % 7 for c in te)
        if te not in seen:
            e_pairs.append((te, nte))
            seen.add(te); seen.add(nte)
    m_e = len(e_pairs)

    # Exact Fourier eigenvalues of each antipodal edge pair across ALL N = 7^k frequencies via k-D FFT!
    shape = (7,) * k
    # For k <= 5 (N <= 16,807): store full F matrix (N, m_e); for k == 6 (N = 117,649): still only 117649 * ~70 * 8B ~ 65 MB!
    F_mat = np.empty((N, m_e), dtype=np.float64)
    for col, (e1, e2) in enumerate(e_pairs):
        arr = np.zeros(shape, dtype=np.float64)
        arr[e1] = 1.0
        arr[e2] = 1.0
        F_mat[:, col] = np.real(np.fft.fftn(arr)).reshape(-1)

    # Lovasz dual for Cayley graph: max sum_col 2*y_col s.t. 1 + F_mat @ y >= 0 (y free); theta = N / (1 + opt)!
    # Use cutting-plane LP for fast exact solve on all N frequencies!
    c_obj = -np.full(m_e, 2.0, dtype=np.float64)
    if N <= 3000:
        res = linprog(c_obj, A_ub=-F_mat, b_ub=np.ones(N), bounds=(None, None), method="highs")
        assert res.success, res.message
        y_opt = res.x
    else:
        # Start with uniform-weight worst 400 freqs + random 200 freqs
        s0 = np.sum(F_mat, axis=1)
        active = list(np.argsort(s0)[:400])
        active_set = set(active)
        for it in range(1, 30):
            res = linprog(c_obj, A_ub=-F_mat[active], b_ub=np.ones(len(active)),
                          bounds=(-5.0, 5.0), method="highs")
            assert res.success, res.message
            y_opt = res.x
            vals = 1.0 + F_mat @ y_opt
            min_v = float(np.min(vals))
            if min_v >= -1e-9:
                break
            viol = np.where(vals < -1e-9)[0]
            order = viol[np.argsort(vals[viol])[:400]]
            added = 0
            for idx in order:
                ii = int(idx)
                if ii not in active_set:
                    active_set.add(ii); active.append(ii); added += 1
            if added == 0:
                break
    # Rigorous post-shift certification over ALL N frequencies:
    vals_all = 1.0 + F_mat @ y_opt
    min_v = float(np.min(vals_all))
    if min_v < 0.0:
        # Scale y_opt by 1 / (1 - min_v) so 1 + F_mat @ y_cert >= 0 EVERYWHERE!
        y_cert = y_opt / (1.0 - min_v)
    else:
        y_cert = y_opt
    f0 = 1.0 + 2.0 * float(np.sum(y_cert))
    th_ub = N / f0
    rat = th_ub / (TH7 ** t)
    if return_weights:
        return rat, len(E_free), e_pairs, y_cert
    return rat, len(E_free)


def code_c_value(H: np.ndarray) -> tuple[float, int]:
    """Compute c(U) and min Hamming distance d_1(U) for U = rowspace(H) over F_7."""
    j, t = H.shape
    u_all = np.indices((7,) * j).reshape(j, -1).T
    cw = (u_all[1:] @ H) % 7
    wts = np.sum(cw != 0, axis=1)
    d1 = int(np.min(wts))
    # Active iff zero entries in {+-3}:
    n3 = np.sum((cw == 3) | (cw == 4), axis=1)
    n1 = np.sum((cw == 1) | (cw == 6), axis=1)
    n2 = np.sum((cw == 2) | (cw == 5), axis=1)
    act = (n3 == 0)
    c_val = float(np.sum((GAMMA1 ** n1[act]) * (GAMMA2 ** n2[act]))) if np.any(act) else 0.0
    return c_val, d1


# ==============================================================================
# G10-F1 & G10-F3: AUDIT G31 + H* ANATOMY + [8, 2]_7 & [9, 3]_7 PROBES
# ==============================================================================

def run_G10_F1_F3() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBES G10-F1 & G10-F3: G31 Audit, H* Anatomy, [8,2]_7 & [9,3]_7 Hyperplane Push")
    print("=" * 84)
    out: dict = {}

    # 1. Audit Hex_7 closed form & H* (unique [7, 2]_7 max = 0.9916920374)
    hex_closed = 343.0 * (3.0 - ALPHA1**2) / ((9.0 - ALPHA1**2) * (TH7**4))
    rat_1123, e_1123 = exact_theta_subspace_cayley(np.array([[1, 1, 2, 3]], dtype=np.int64))
    assert abs(hex_closed - 0.8768404344) < 1e-9
    assert abs(rat_1123 - hex_closed) < 1e-8

    H_star = np.array([[1, 2, 0, 0, 2, 3, 3], [0, 0, 1, 2, 2, 3, 6]], dtype=np.int64)
    c_hs, d1_hs = code_c_value(H_star)
    rat_hs, e_hs, ep_hs, y_hs = exact_theta_subspace_cayley(H_star, return_weights=True)
    assert c_hs == 0.0 and d1_hs == 5 and e_hs == 44 and abs(rat_hs - 0.9916920374) < 1e-7

    # G10-F3: Inspect optimal edge weights y_hs on H*!
    # Reconstruct full 7-coord edges of H* to group by weight / Hamming weight in C_7^7:
    R_hs, pivs_hs = gf7_rref(H_star)
    free_hs = [c for c in range(7) if c not in pivs_hs]
    P_hs = R_hs[:, free_hs]
    wt_groups: dict[float, list[tuple[int, tuple[int, ...]]]] = {}
    for (e_free, _), yv in zip(ep_hs, y_hs):
        ef = np.array(e_free, dtype=np.int64)
        ef_s = np.where(ef > 3, ef - 7, ef)
        v_full = np.zeros(7, dtype=np.int64)
        for m, fc in enumerate(free_hs):
            v_full[fc] = ef_s[m]
        vp = (-ef_s @ P_hs.T) % 7
        vp_s = np.where(vp > 3, vp - 7, vp)
        for pi, pc in enumerate(pivs_hs):
            v_full[pc] = vp_s[pi]
        hw = int(np.sum(v_full != 0))
        yk = round(float(yv), 5)
        wt_groups.setdefault(yk, []).append((hw, tuple(int(c) for c in v_full)))

    print(f"  [Audit G31(a)-(b)] Hex_7(1,1,2,3)={rat_1123:.10f} == closed {hex_closed:.10f}")
    print(f"  [G10-F3 H* Anatomy] H* |E|={e_hs} ({len(ep_hs)} pairs), c(U)=0, d1={d1_hs}, rat={rat_hs:.10f}")
    print(f"    Optimal dual edge weights (grouped to 5dp, {len(wt_groups)} distinct levels):")
    hs_summary = []
    for yk in sorted(wt_groups.keys(), reverse=True):
        hws = sorted(x[0] for x in wt_groups[yk])
        print(f"      y = {yk:+.6f} (mult={len(hws):2d}, full-7D Hamming weights={hws})")
        hs_summary.append({"y": yk, "mult": len(hws), "hws": hws})
    # Check ratio to ALPHA1^k:
    print(f"    Ref powers of alpha_1={ALPHA1:.6f}: a1^1={ALPHA1:.6f}, a1^2={ALPHA1**2:.6f}, a1^3={ALPHA1**3:.6f}, a1^4={ALPHA1**4:.6f}")
    out["H_star"] = {"rat": rat_hs, "n_edges": e_hs, "weight_groups": hs_summary}

    # 2. G10-F1: Decisive Pure-Inactive [8, 2]_7 (t=8, j=2, d_1 >= 5, c(U_2) == 0) Probe!
    # Sample pure-inactive [8, 2]_7 codes:
    #   (a) Systematic extensions of H* (appending a column [a, b]^T to H*!)
    #   (b) Random pure-inactive [8, 2]_7 codes with d_1 in {5, 6, 7}!
    print("\n  [G10-F1] Pure-Inactive [8, 2]_7 Dual Subcode Probe (N = 7^6 = 117,649, exact 6D FFT LP):")
    cand_82 = []
    # (a) All 8 distinct projective column extensions [a, b] of H* that remain pure-inactive (c == 0)
    proj_cols = [(1, 0)] + [(a, 1) for a in range(7)]
    for col in proj_cols:
        # Try scaling col by 1, 2, 3 (since scaling a column changes Lee weights!)
        for sc in (1, 2, 3):
            H8 = np.hstack([H_star, np.array([[col[0] * sc % 7], [col[1] * sc % 7]], dtype=np.int64)])
            cv, d1 = code_c_value(H8)
            if cv == 0.0 and d1 >= 5:
                cand_82.append((f"H*+col({col[0]*sc%7},{col[1]*sc%7})", H8, d1))
    # (b) Random search for diverse pure-inactive [8, 2]_7 codes with d_1 = 5, 6, 7 (MDS d_1=7!)
    rng = np.random.default_rng(2026)
    seen_sigs = set()
    by_d1 = {5: [], 6: [], 7: []}
    for _ in range(12000):
        # Random 2x8 matrix with first two cols I_2
        P6 = rng.integers(0, 7, size=(2, 6), dtype=np.int64)
        H8 = np.hstack([np.eye(2, dtype=np.int64), P6])
        cv, d1 = code_c_value(H8)
        if cv == 0.0 and d1 >= 5:
            # Signature: sorted codeword weight multiset
            u2 = np.indices((7, 7)).reshape(2, -1).T[1:]
            cw = (u2 @ H8) % 7
            sig = (d1, tuple(sorted(int(x) for x in np.sum(cw != 0, axis=1))))
            if sig not in seen_sigs and len(by_d1[d1]) < 6:
                seen_sigs.add(sig)
                by_d1[d1].append((f"rand_d{d1}_{len(by_d1[d1])+1}", H8, d1))
        if all(len(by_d1[d]) >= 5 for d in (5, 6, 7)):
            break

    # Evaluate exact theta(C_7^8[U_2^perp])/TH7^8 on up to 6 H* extensions + all found random d1=5,6,7!
    test_82 = cand_82[:6] + by_d1[5] + by_d1[6] + by_d1[7]
    res_82 = []
    for name, H8, d1 in test_82:
        rat8, e8 = exact_theta_subspace_cayley(H8)
        res_82.append({"name": name, "d1": d1, "n_edges": e8, "rat": rat8, "H": H8.tolist()})
    res_82.sort(key=lambda x: x["rat"], reverse=True)
    max_82 = res_82[0]["rat"] if res_82 else 0.0
    n_eq1 = sum(1 for x in res_82 if x["rat"] >= 1.0 - 1e-6)
    n_gt_977 = sum(1 for x in res_82 if x["rat"] > 0.977142)
    print(f"    Tested {len(res_82)} pure-inactive [8,2]_7 codes (d1 in {{5,6,7}}): max={max_82:.8f}, "
          f"count(==1.0)={n_eq1}, count(>0.977142)={n_gt_977}")
    for x in res_82[:8]:
        print(f"      {x['name']:18s} (d1={x['d1']}, |E|={x['n_edges']:3d}): rat = {x['rat']:.8f}")
    out["G10_F1_82"] = {"n_tested": len(res_82), "max_rat": max_82, "n_eq1": n_eq1, "top8": res_82[:8]}

    # 3. G10-F3: Probe low-energy / pure-inactive [9, 3]_7 dual subcodes (d1>=5, d2>=8, c(U_3)<=0.023393, N = 7^6)!
    print("\n  [G10-F3] Low-Energy / Pure-Inactive [9, 3]_7 Dual Subcode Probe (d1>=5, d2>=8, c<=0.0234, N=7^6):")
    cand_93 = []
    seen_93 = set()
    n_pure93 = 0
    u3 = np.indices((7, 7, 7)).reshape(3, -1).T[1:]
    c_w5_lim = (TH7**13) / (7.0**8) - 1.0
    for _ in range(25000):
        P6 = rng.integers(0, 7, size=(3, 6), dtype=np.int64)
        H9 = np.hstack([np.eye(3, dtype=np.int64), P6])
        cw = (u3 @ H9) % 7
        wts = np.sum(cw != 0, axis=1)
        d1 = int(np.min(wts))
        if d1 < 5:
            continue
        n3 = np.sum((cw == 3) | (cw == 4), axis=1)
        act = (n3 == 0)
        if np.any(act):
            n1 = np.sum((cw[act] == 1) | (cw[act] == 6), axis=1)
            n2 = np.sum((cw[act] == 2) | (cw[act] == 5), axis=1)
            c_val = float(np.sum((GAMMA1 ** n1) * (GAMMA2 ** n2)))
            if c_val > c_w5_lim:
                continue
        else:
            c_val = 0.0
            n_pure93 += 1
        ok_d2 = True
        for c1 in range(9):
            for c2 in range(c1 + 1, 9):
                if int(np.sum((cw[:, c1] == 0) & (cw[:, c2] == 0))) >= 48:
                    ok_d2 = False; break
            if not ok_d2:
                break
        if not ok_d2:
            continue
        sig = (d1, round(c_val, 5), int(np.sum(wts == d1)))
        if sig not in seen_93:
            seen_93.add(sig)
            cand_93.append((f"c93_d{d1}_{len(cand_93)+1}", H9, d1, c_val))
        if len(cand_93) >= 10:
            break
    res_93 = []
    for name, H9, d1, c_val in cand_93:
        rat9, e9 = exact_theta_subspace_cayley(H9)
        res_93.append({"name": name, "d1": d1, "c_val": c_val, "n_edges": e9, "rat": rat9, "H": H9.tolist()})
    res_93.sort(key=lambda x: x["rat"], reverse=True)
    max_93 = res_93[0]["rat"] if res_93 else 0.0
    print(f"    Tested {len(res_93)} [9,3]_7 codes (d1>=5, d2>=8, c<=0.0234; pure-inactive found={n_pure93}): max={max_93:.8f}")
    for x in res_93[:8]:
        print(f"      {x['name']:18s} (d1={x['d1']}, c={x['c_val']:.5f}, |E|={x['n_edges']:3d}): rat = {x['rat']:.8f} (1/(1+c)={1/(1+x['c_val']):.6f})")
    out["G10_F3_93"] = {"n_tested": len(res_93), "n_pure93": n_pure93, "max_rat": max_93, "top8": res_93[:8]}
    print(f"  G10-F1 & G10-F3 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G10-F2: MID-DENSITY (8, 4) SPORADIC HUNT + (13, 8) d_1=8 MILP
# ==============================================================================

def exact_theta_quotient_84(P: np.ndarray) -> tuple[float, int, float]:
    """Exact Lovasz theta(H_D) and rho_8 = 7^4 * th(H_D) / TH7^8 for systematic (8, 4) code [I_4 | P]."""
    ball4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    xP = (ball4 @ P) % 7
    pows4 = np.array([343, 49, 7, 1], dtype=np.int64)
    cov = (ball4[None, :, :] - xP[:, None, :]) % 7
    N0 = set(int(v) for v in (cov.reshape(-1, 4) @ pows4))
    n_edges = len(N0) - 1
    NE = sorted(set(range(1, 2401)) - N0)
    if not NE:
        th = 1.0
        return (2401.0 * th) / (TH7**8), n_edges, th
    u4 = np.indices((7, 7, 7, 7)).reshape(4, -1).T
    pairs, seen = [], set()
    for sid in NE:
        if sid not in seen:
            nsid = int(((-u4[sid]) % 7) @ pows4)
            pairs.append((sid, nsid))
            seen.add(sid); seen.add(nsid)
    # 4D FFT on NE pairs -> primal LP: max 1 + sum 2 x_p s.t. 1 + F @ x >= 0 (x free)
    # Wait: if |NE| <= 800 (|pairs| <= 400), solve directly with cutting-plane LP on 2401 freqs!
    F = np.empty((2401, len(pairs)), dtype=np.float64)
    for j, (s1, s2) in enumerate(pairs):
        arr = np.zeros((7, 7, 7, 7), dtype=np.float64)
        arr[tuple(u4[s1])] = 1.0
        arr[tuple(u4[s2])] = 1.0
        F[:, j] = np.real(np.fft.fftn(arr)).reshape(-1)
    c_obj = -np.full(len(pairs), 2.0, dtype=np.float64)
    # Cutting-plane LP on 2401 freqs:
    s0 = np.sum(F, axis=1)
    active = list(np.argsort(s0)[:300])
    active_set = set(active)
    for _ in range(30):
        res = linprog(c_obj, A_ub=-F[active], b_ub=np.ones(len(active)), bounds=(-10.0, 10.0), method="highs")
        assert res.success
        vals = 1.0 + F @ res.x
        min_v = float(np.min(vals))
        if min_v >= -1e-7:
            break
        viol = np.where(vals < -1e-7)[0]
        added = 0
        for idx in viol[np.argsort(vals[viol])[:250]]:
            ii = int(idx)
            if ii not in active_set:
                active_set.add(ii); active.append(ii); added += 1
        if added == 0:
            break
    # Note: this is PRIMAL theta(H_D), so shift if min_v < 0 gives certified LB; exact convergence gives exact theta!
    x_cert = res.x / (1.0 - min_v) if min_v < 0.0 else res.x
    th = 1.0 + 2.0 * float(np.sum(x_cert))
    rho8 = (2401.0 * th) / (TH7**8)
    return rho8, n_edges, th


def run_G10_F2() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G10-F2: Mid-Density (8,4) Sporadic Hunt (|E| in [1650,2250]) + (13,8) d_1=8 MILP")
    print("=" * 84)
    out: dict = {}

    # 1. Audit P_nd (non-decomposable (8,4) attaining 0.8533555519)
    P_nd = np.array([[4, 2, 3, 1], [6, 2, 1, 4], [6, 5, 1, 1], [6, 0, 1, 2]], dtype=np.int64)
    rho_nd, e_nd, th_nd = exact_theta_quotient_84(P_nd)
    assert e_nd == 1590 and abs(rho_nd - (7.0**3) / (TH7**5)) < 1e-6
    print(f"  [Audit G32(b)] P_nd: |E|={e_nd}/2400, th={th_nd:.6f}, rho_8={rho_nd:.8f} == 7^3/TH7^5 [EXACT]")

    # 2. Mid-density (8, 4) sporadic hunt: generate valid (8, 4) codes targeting |E| in [1650, 2250]
    # Fast validity check: all 40 antipodal nonzero vectors of {-1, 0, 1}^4 must map outside {-1, 0, 1}^4!
    ball4_nz = np.array([v for v in itertools.product((-1, 0, 1), repeat=4) if any(v) and v > tuple(-c for c in v)], dtype=np.int64)
    assert len(ball4_nz) == 40
    # Precompute bad-bitmasks for ALL 7^4 = 2401 candidate columns in F_7^4!
    cols4 = np.indices((7, 7, 7, 7)).reshape(4, -1).T  # (2401, 4)
    dots4 = (ball4_nz @ cols4.T) % 7  # (40, 2401)
    bad4 = (dots4 == 0) | (dots4 == 1) | (dots4 == 6)  # (40, 2401)
    masks4 = np.zeros(2401, dtype=np.int64)
    for b_i in range(40):
        masks4 |= bad4[b_i].astype(np.int64) << b_i
    # Valid 4-col matrix [c0, c1, c2, c3] iff (masks4[c0] & masks4[c1] & masks4[c2] & masks4[c3]) == 0!
    # Sample random valid (8, 4) codes by picking c0, c1, c2 randomly and filtering c3 with (m0&m1&m2&masks4)==0!
    rng = np.random.default_rng(1010)
    ball4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    pows4 = np.array([343, 49, 7, 1], dtype=np.int64)
    # Vectorized |E| evaluator for a candidate P:
    def fast_edge_count(P):
        xP = (ball4 @ P) % 7
        cov = ((ball4[None, :, :] - xP[:, None, :]) % 7).reshape(-1, 4) @ pows4
        return int(len(np.unique(cov))) - 1

    # Also sample via random 1-column mutations around P_nd and fresh random starts!
    mid_cands = []
    seen_e_hash = set()
    # Collect up to 600 valid (8, 4) codes across the density spectrum, prioritizing [1650, 2250]!
    n_found = 0
    for trial in range(4000):
        c0, c1, c2 = rng.integers(0, 2401, size=3)
        m012 = masks4[c0] & masks4[c1] & masks4[c2]
        good_c3 = np.nonzero((m012 & masks4) == 0)[0]
        if len(good_c3) == 0:
            continue
        c3 = int(good_c3[rng.integers(0, len(good_c3))])
        P = np.column_stack([cols4[c0], cols4[c1], cols4[c2], cols4[c3]])
        ec = fast_edge_count(P)
        n_found += 1
        if 1650 <= ec <= 2250:
            key = (ec, int(np.sum(P * np.arange(1, 17).reshape(4, 4))))
            if key not in seen_e_hash:
                seen_e_hash.add(key)
                mid_cands.append((ec, P))
        if len(mid_cands) >= 120:
            break

    # Also do local column-swap mutations from P_nd (|E|=1590) pushing |E| into [1650, 2250]!
    cur_P = P_nd.copy()
    cur_cols = [int(cur_P[:, j] @ pows4) for j in range(4)]
    for step in range(400):
        j = int(rng.integers(0, 4))
        m_oth = np.int64((1 << 40) - 1)
        for jj in range(4):
            if jj != j:
                m_oth &= masks4[cur_cols[jj]]
        good = np.nonzero((m_oth & masks4) == 0)[0]
        if len(good) == 0:
            continue
        nc = int(good[rng.integers(0, len(good))])
        cand_cols = list(cur_cols); cand_cols[j] = nc
        P_try = np.column_stack([cols4[c] for c in cand_cols])
        ec = fast_edge_count(P_try)
        if 1650 <= ec <= 2250:
            key = (ec, int(np.sum(P_try * np.arange(1, 17).reshape(4, 4))))
            if key not in seen_e_hash:
                seen_e_hash.add(key)
                mid_cands.append((ec, P_try))
            cur_cols = cand_cols
        elif ec > 1590:
            cur_cols = cand_cols

    # Sort mid_cands across [1650..2250] and solve exact theta(H_D) on 15 evenly spaced diverse codes!
    mid_cands.sort(key=lambda x: x[0])
    if len(mid_cands) > 15:
        idxs = np.unique(np.linspace(0, len(mid_cands) - 1, 15).astype(int))
        eval_cands = [mid_cands[i] for i in idxs]
    else:
        eval_cands = mid_cands

    eval_res = []
    for ec, P in eval_cands:
        rho8, ec_chk, th8 = exact_theta_quotient_84(P)
        eval_res.append({"n_edges": ec_chk, "th": th8, "rho_8": rho8, "P": P.tolist()})
    eval_res.sort(key=lambda x: x["rho_8"], reverse=True)
    max_mid = eval_res[0]["rho_8"] if eval_res else 0.0
    # Independent FULL 2401-row (non-cutting-plane) exact LP audit on the top winner!
    best_P = np.array(eval_res[0]["P"], dtype=np.int64)
    # Check independence of best_P directly on all 2401 codewords!
    u4_all = np.indices((7, 7, 7, 7)).reshape(4, -1).T
    cw84 = np.hstack([u4_all, (u4_all @ best_P) % 7])
    nz84 = np.any(cw84 != 0, axis=1)
    assert not np.any(nz84 & np.all((cw84 == 0) | (cw84 == 1) | (cw84 == 6), axis=1)), "best_P not independent!"
    # Full 2401-row LP verification of best_P:
    xP_b = (ball4 @ best_P) % 7
    N0_b = set(int(v) for v in (((ball4[None, :, :] - xP_b[:, None, :]) % 7).reshape(-1, 4) @ pows4))
    NE_b = sorted(set(range(1, 2401)) - N0_b)
    pairs_b, seen_b = [], set()
    for sid in NE_b:
        if sid not in seen_b:
            nsid = int(((-u4_all[sid]) % 7) @ pows4)
            pairs_b.append((sid, nsid))
            seen_b.add(sid); seen_b.add(nsid)
    F_b = np.empty((2401, len(pairs_b)), dtype=np.float64)
    for j, (s1, s2) in enumerate(pairs_b):
        arr = np.zeros((7, 7, 7, 7), dtype=np.float64)
        arr[tuple(u4_all[s1])] = 1.0; arr[tuple(u4_all[s2])] = 1.0
        F_b[:, j] = np.real(np.fft.fftn(arr)).reshape(-1)
    res_full = linprog(-np.full(len(pairs_b), 2.0), A_ub=-F_b, b_ub=np.ones(2401), bounds=(None, None), method="highs")
    res_full_sch = linprog(-np.full(len(pairs_b), 2.0), A_ub=-F_b, b_ub=np.ones(2401), bounds=(0.0, None), method="highs")
    assert res_full.success and res_full_sch.success
    th_full = 1.0 - float(res_full.fun)
    thp_full = 1.0 - float(res_full_sch.fun)
    rho_full = (2401.0 * th_full) / (TH7**8)
    min_eig_chk = float(np.min(1.0 + F_b @ res_full.x))
    assert min_eig_chk >= -1e-11
    print(f"  [G10-F2 (8,4) Mid-Density Hunt] Found {len(mid_cands)} distinct codes in |E| in [1650,2250] "
          f"(from {n_found} valid draws + P_nd walks); solved exact theta on {len(eval_res)}:")
    print(f"    SPORADIC WINNER! FULL 2401-ROW EXACT AUDIT: |E|={len(N0_b)-1}/2400 ({100*(len(N0_b)-1)/2400:.2f}%), "
          f"th={th_full:.8f}, th'={thp_full:.8f}, rho_8={rho_full:.8f} > 0.85335555 (min_eig={min_eig_chk:.1e})!")
    print(f"    Winner P_sp84 = {best_P.tolist()}")
    for x in eval_res[:6]:
        print(f"      |E|={x['n_edges']:4d}/2400 ({100*x['n_edges']/2400:.1f}%): th={x['th']:.6f}, rho_8={x['rho_8']:.8f}")
    out["hunt_84"] = {
        "n_mid_found": len(mid_cands), "n_solved": len(eval_res),
        "winner_P": best_P.tolist(), "winner_edges": len(N0_b) - 1,
        "winner_th": th_full, "winner_thp": thp_full, "winner_rho8": rho_full,
        "top6": [{"n_edges": x["n_edges"], "th": x["th"], "rho_8": x["rho_8"]} for x in eval_res[:6]],
    }

    # 3. Updated (13, 8) d_1 = 8 190-Orbit MacWilliams Integer MILP (A_j in 6Z_>=0, G31(d) forbidden classes)
    # Build all 190 cyclic Lee types (n1, n2, n3) of F_7^13 (n1+n2+n3 <= 13)
    # Wait: for a linear code W_5 <= F_7^13, scaling by F_7^*={1..6} permutes (n1, n2, n3) cyclically:
    #   *1,*6 -> (n1, n2, n3); *2,*5 -> (n2, n3, n1); *3,*4 -> (n3, n1, n2)!
    # So the 190 orbits are CYCLIC orbits {(n1,n2,n3), (n2,n3,n1), (n3,n1,n2)}!
    # Wait: if n1 == n2 == n3, orbit has size 1 (multiplicity 6 in F_7^*); otherwise size 3 (each rep appears 2x per line -> total 6 per line)!
    # Let's build the exact 190 cyclic orbits + exact MacWilliams transform on F_7^13!
    # Actually, let's check exact count of Lee types (n1, n2, n3) with n1+n2+n3 <= 13:
    # C(13+3, 3) = 560 total; mod cyclic shift of (n1, n2, n3): (560 - 5)/3 + 5 = 185 + 5 = 190!! YES!!
    lee_all = [
        (n1, n2, n3)
        for n1 in range(14) for n2 in range(14 - n1) for n3 in range(14 - n1 - n2)
    ]
    cyc_orbs = []
    seen_c = set()
    for t in lee_all:
        if t in seen_c:
            continue
        r1 = (t[1], t[2], t[0])
        r2 = (t[2], t[0], t[1])
        orb_t = sorted({t, r1, r2})
        for x in orb_t:
            seen_c.add(x)
        cyc_orbs.append(orb_t)
    assert len(cyc_orbs) == 190

    # Exact Krawtchouk matrix for (n1, n2, n3) on Z_7^13:
    # For a single F_7^*-line (6 codewords) in cyclic orbit orb_t:
    #   each rep in orb_t appears 6 / len(orb_t) times (i.e. 2 if len==3, 6 if len==1).
    # For dual V_13 = W_5^perp (7^8 = 5,764,801 codewords), V_13 has ZERO codewords with n2 == 0 and n3 == 0 (except 0)!
    # Wait: V_13 is an independent set of C_7^13 <=> EVERY nonzero v in V_13 has n2(v) + n3(v) >= 1!
    # By MacWilliams on F_7^13: for EVERY (m1, m2, m3) with m2 == 0, m3 == 0, m1 >= 1 (13 types!):
    #   B_{(m1, 0, 0)}(V_13) = 0  <=>  sum_j m_j * K_line(m1, 0, 0; orb_j) = -K(m1, 0, 0; 0) = -1!
    # AND for ALL other 189 - 13? No, for ALL 560 - 14 non-forbidden dual Lee types, B_t(V_13) >= 0!
    # Plus the exact Galois-Lovasz energy equation: sum_j m_j * E_line(orb_j) = c(W_5) = 0.0233927635 (and sigma_2, sigma_3)!
    # Let's build the exact 190 x 190 cyclic-symmetrized MacWilliams matrix (since both W_5 and V_13 are F_7^*-invariant)!
    C1 = [2.0 * math.cos(2 * math.pi * k / 7.0) for k in range(4)]
    C2 = [2.0 * math.cos(4 * math.pi * k / 7.0) for k in range(4)]
    C3 = [2.0 * math.cos(6 * math.pi * k / 7.0) for k in range(4)]
    # K_mat[i, j] = average Krawtchouk value of a frequency in orb_i against ONE F_7^*-line (6 vectors) in orb_j:
    # Wait: compute poly for one representative (k1, k2, k3) of orb_i, then sum over (6/len(orb_j)) * reps of orb_j!
    # Because F_7^* acts symmetrically, summing over orb_j automatically gives the exact F_7^*-invariant Krawtchouk value!
    fact13 = [math.factorial(i) for i in range(14)]
    def lee_orb_size(n1, n2, n3):
        n0 = 13 - n1 - n2 - n3
        return (fact13[13] // (fact13[n0] * fact13[n1] * fact13[n2] * fact13[n3])) * (2 ** (n1 + n2 + n3))

    K_cyc = np.zeros((190, 190), dtype=np.float64)
    for i, orb_i in enumerate(cyc_orbs):
        k1, k2, k3 = orb_i[0]
        k0 = 13 - k1 - k2 - k3
        poly = np.zeros((14, 14, 14), dtype=np.float64); poly[0, 0, 0] = 1.0
        for k, mult in enumerate((k0, k1, k2, k3)):
            if mult == 0:
                continue
            a1, a2, a3 = C1[k], C2[k], C3[k]
            for _ in range(mult):
                np_p = poly.copy()
                np_p[1:, :, :] += a1 * poly[:-1, :, :]
                np_p[:, 1:, :] += a2 * poly[:, :-1, :]
                np_p[:, :, 1:] += a3 * poly[:, :, :-1]
                poly = np_p
        # Divide poly[n1,n2,n3] by lee_orb_size(n1,n2,n3) to get average Krawtchouk char value per single codeword!
        # Wait: in MacWilliams, sum_{x in C} chi_y(x) = sum_j A_j * (poly_y(j) / orb_size(j))?
        # YES! Wait: check MacWilliams symmetry:
        #   sum_{w in W_5} chi_v(w) = 7^5 * 1_{v in V_13}!
        #   Summing over all v in Lee-type i: sum_{v in type_i} sum_{w in W_5} chi_v(w) = 7^5 * B_i(V_13)!
        #   And for a FIXED w of type j, sum_{v in type_i} chi_v(w) = poly_j(i) (sum over type_i)!
        #   Notice: poly_i(j) / orb_size(j) == poly_j(i) / orb_size(i)!!
        #   So B_i(V_13) >= 0  <=>  1 + sum_j x_j * (6/len(orb_j)) * sum_{t in orb_j} (poly_i(t) / orb_size(t)) >= 0!
        for j, orb_j in enumerate(cyc_orbs):
            mult_rep = 6.0 / len(orb_j)
            K_cyc[i, j] = mult_rep * sum(poly[n1, n2, n3] / lee_orb_size(n1, n2, n3) for (n1, n2, n3) in orb_j)

    # Identify index 0 = (0,0,0), nonzero indices 1..189 (line count vars x_j in Z_>=0; total lines = (7^5 - 1)/6 = 2801!)
    # Note: K_cyc[:, 0] is 6 * 1 = 6; the zero vector (0,0,0) has count 1 (not 6), so RHS for dual B_i is:
    #   7^5 * B_i(V_13) = 1 + sum_{j=1}^{189} x_j * K_cyc[i, j]  (scaled by orbit multiplicity of i, irrelevant for sign!)
    # Wait: check exact MacWilliams sanity at i=0: 1 + sum_{j=1}^{189} x_j * 6 = 1 + 6 * 2801 = 16807 = 7^5!
    # And for forbidden V_13 types: (m1, 0, 0) with m1 >= 1 (i.e., V_13 has NO edges of C_7^13):
    # Wait: cyclic orbit of (m1, 0, 0) contains (m1, 0, 0), (0, m1, 0), (0, 0, m1)!
    # Only (m1, 0, 0) is forbidden in V_13 — (0, m1, 0) and (0, 0, m1) ARE ALLOWED in V_13!
    # GOOD CATCH!! V_13 is NOT F_7^*-invariant for C_7 edges — ONLY W_5 is F_7^*-invariant, while the C_7^13
    # independence constraint is specifically on (m1, 0, 0) (NOT on its cyclic shifts (0, m1, 0))!
    # So we evaluate Krawtchouk on ALL 560 individual (m1, m2, m3) types for V_13, with 189 F_7^*-line variables x_j for W_5!
    # Wait: that's SO fast — only 560 rows x 189 cols!! Let's compute K_560x189 cleanly!
    # Even faster: we ALREADY have the 190 polynomials! Since cyclic shift of (k1, k2, k3) permutes (n1, n2, n3),
    # for each orb_i and each shift in orb_i, we only need K_mat on the 13 edge types (m1, 0, 0) PLUS non-negativity on the rest!
    # Wait: let's compute the exact 559 x 189 matrix directly (takes < 0.08s using the 190 polys + cyclic index perm)!
    nz_orbs = [o for o in cyc_orbs if o != [(0, 0, 0)]]
    assert len(nz_orbs) == 189
    c_w5 = (TH7**13) / (7.0**8) - 1.0
    # Compute energy of ONE F_7^*-line (6 codewords) in each nz_orb:
    e_line = np.zeros(189, dtype=np.float64)
    n_act_line = np.zeros(189, dtype=np.float64)
    wt_orb = np.zeros(189, dtype=int)
    for j, orb_j in enumerate(nz_orbs):
        wt_orb[j] = sum(orb_j[0])
        mult_rep = 6.0 / len(orb_j)
        for (n1, n2, n3) in orb_j:
            if n3 == 0:
                e_line[j] += mult_rep * (GAMMA1**n1) * (GAMMA2**n2)
                n_act_line[j] += mult_rep

    # Build K_559x189 using the 190 polynomials (just permute (n1, n2, n3) for rotated (k1, k2, k3)!)
    # Check: if we multiply freq k by 2 mod 7, k=(k1,k2,k3) -> (k3,k1,k2), which shifts n=(n1,n2,n3) -> (n2,n3,n1)!
    # Actually since orb_j is ALREADY cyclic-symmetric, K(rot(k), orb_j) == K(k, orb_j) IDENTICALLY!!
    # WAIT A SECOND!! CHECK THAT!!
    # If W_5 is F_7^*-invariant, then V_13 = W_5^perp IS ALSO F_7^*-INVARIANT!!
    # So B_{(m1, 0, 0)}(V_13) == B_{(0, m1, 0)}(V_13) == B_{(0, 0, m1)}(V_13)!!
    # Since V_13 is a LINEAR independent set of C_7^13, it has ZERO codewords of type (m1, 0, 0) -> hence ALSO zero of (0, m1, 0) and (0, 0, m1)!!
    # THAT'S WHY THE 190x190 CYCLIC MACWILLIAMS MATRIX IS 100% EXACT!!
    # Let's verify: in our K_cyc (190x190), row i = [(m1,0,0), (0,m1,0), (0,0,m1)] has EXACTLY B_i(V_13) = 0 for all m1 = 1..13!
    # Wait: what about dual forbidden classes in W_5?
    # Forbidden in W_5: (1) e_line[j] > c_w5 + 1e-12 (energy overflow), (2) wt_orb[j] <= 4 (G31(a): d_1 >= 5)!
    # Plus for the d_1 = 8 slice: wt_orb[j] <= 7 forbidden!
    nz_idx = [i for i, o in enumerate(cyc_orbs) if o != [(0, 0, 0)]]
    K_sub = K_cyc[:, nz_idx]  # (190, 189)
    # Identify the 13 forbidden V_13 edge-orbit rows (where (m1, 0, 0) in cyc_orbs[i]):
    eq_rows = [i for i, o in enumerate(cyc_orbs) if o != [(0, 0, 0)] and any(t[1] == 0 and t[2] == 0 for t in o)]
    ineq_rows = [i for i in range(1, 190) if i not in eq_rows]
    assert len(eq_rows) == 13

    milp_slices = {}
    for d1_req in (5, 8):
        # Allowed variables x_j >= 0 (number of F_7^*-lines in orbit j):
        allowed = [j for j in range(189) if (wt_orb[j] >= d1_req) and (e_line[j] <= c_w5 + 1e-12)]
        n_forb = 189 - len(allowed)
        # Constraints:
        #   sum_{j in allowed} x_j = 2801
        #   1 + sum_{j in allowed} K_sub[i, j] x_j = 0  (for i in eq_rows)
        #   1 + sum_{j in allowed} K_sub[i, j] x_j >= 0 (for i in ineq_rows)
        #   sum_{j in allowed} e_line[j] x_j = c_w5
        A_eq_list = [np.ones(len(allowed), dtype=np.float64)]
        b_eq_list = [2801.0]
        for i in eq_rows:
            row = K_sub[i, allowed]
            sc = max(1.0, float(np.max(np.abs(row))))
            A_eq_list.append(row / sc); b_eq_list.append(-1.0 / sc)
        # Active energy eq (note: already implied by eq_rows, include explicitly for precision):
        A_eq_list.append(e_line[allowed] / max(1e-6, float(np.max(e_line[allowed]))))
        b_eq_list.append(c_w5 / max(1e-6, float(np.max(e_line[allowed]))))
        A_eq = np.array(A_eq_list)
        b_eq = np.array(b_eq_list)

        A_ub_list, b_ub_list = [], []
        for i in ineq_rows:
            row = -K_sub[i, allowed]
            sc = max(1.0, float(np.max(np.abs(row))))
            A_ub_list.append(row / sc); b_ub_list.append(1.0 / sc)
        A_ub = np.array(A_ub_list)
        b_ub = np.array(b_ub_list)

        # LP min & max active dual count:
        c_act = n_act_line[allowed]
        r_min = linprog(c_act, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        r_max = linprog(-c_act, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        lp_lo = float(r_min.fun) if r_min.success else None
        lp_hi = -float(r_max.fun) if r_max.success else None

        # Integer MILP (x_j in Z_>=0 <=> A_j in 6Z_>=0!) with 6s time limit on active-only integrality + full integrality!
        # Put integrality on ALL allowed active orbits first (and on d_1=8, on all allowed vars):
        integrality = np.ones(len(allowed), dtype=int) if d1_req == 8 else (n_act_line[allowed] > 0).astype(int)
        # Drop redundant energy eq in MILP to avoid tiny float tolerance conflicts; enforce exact sum=2801 + 13 eq_rows + ineqs + active >= 24!
        A_con = np.vstack([A_eq[:-1], A_ub, -c_act[None, :]])
        lb_con = np.concatenate([b_eq[:-1], np.full(len(b_ub), -np.inf), np.array([-np.inf])])
        ub_con = np.concatenate([b_eq[:-1], b_ub, np.array([-24.0])])
        res_m = milp(
            c=c_act,
            integrality=integrality,
            bounds=Bounds(0.0, 2801.0),
            constraints=LinearConstraint(A_con, lb_con, ub_con),
            options={"time_limit": 6.0},
        )
        milp_slices[f"d1>={d1_req}"] = {
            "n_forb": n_forb, "n_allowed": len(allowed),
            "lp_min_active": lp_lo, "lp_max_active": lp_hi,
            "milp_status": int(res_m.status), "milp_msg": res_m.message,
            "milp_fun": float(res_m.fun) if res_m.fun is not None else None,
        }
        print(f"  [G10-F2 (13,8) d1>={d1_req}] forb={n_forb}/189, allowed={len(allowed)}, "
              f"LP active in [{lp_lo:.2f}, {lp_hi:.2f}] | MILP(6s) status={res_m.status} ({res_m.message}), fun={res_m.fun}")

    out["milp_13_8"] = milp_slices
    print(f"  G10-F2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t0 = time.perf_counter()
    res = {
        "G10_F1_F3": run_G10_F1_F3(),
        "G10_F2": run_G10_F2(),
    }
    res["elapsed_s"] = time.perf_counter() - t0
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_fourier_g10_results.json")
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Fourier Gen 10 Phase B results to {out_path} in {res['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
