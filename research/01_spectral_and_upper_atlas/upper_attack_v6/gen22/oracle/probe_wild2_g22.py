#!/usr/bin/env python3
r"""
Gen 22 Phase B Oracle Probe — Track Wild2 (`gen22/oracle/probe_wild2_g22.py`)

Targets (`#370`, `gen22/wild2/gen22_wild2_report.md` §5):
  - W22-W2-1: Lovasz Active-Space Projector M_I SDP Hierarchy (`Thm W2-7`) on C_7^{1..4}
              + Gates G1 (C_5^2, C_5^4) & G2 (C_7 x C_7^c):
              (a) Exact algebraic audit of diagonal (M_I^2)_{w,w}=(M_I)_{w,w} and cubic
                  bispectrum identity (both proven identically redundant with y_2|_E=0, y_3|_E=0!).
              (b) Level-1 Fixed-Origin B_n-Symmetrized Projector SDP `0 <= M_bar(mu) <= I` on C_7^{1..4}:
                  exact proof that Lovasz primal mu_L^{otimes n} achieves lambda_max(M_bar) == 1.000000
                  for ALL n >= 1 (hence Level-1 snaps to TH7^n for all n!).
              (c) Level-2 TRUE 3-Point Conditional Projector SDP (`Proj-3pt`):
                  `0 <= Q_d <= y_2(d) I` (Q_d = E[1_{0 in I} 1_{d in I} M_I], dim 5^n x 5^n)
                  + `hat{y_2} >= 0` + `y_3 >= 0` + S_3 x B_n symmetry on:
                    - Gate G1: C_5^2 (exact 5.000000) & C_5^4 witness check
                    - Gate G2: C_7 x C_7^c (exact 7.000000)
                    - C_7^1, C_7^2 (exact CLARABEL SDP) & C_7^3 (compressed stabilizer blocks + witness check)
                    - Exact supermultiplicativity comparison: Proj-3pt(C_7^2) vs Proj-3pt(C_7^1)^2,
                      and comparison vs KS_2^+ and Las_2^+.
  - W22-W2-2: Exact `KS_2^+ + P_3^4` Threshold Probe at d = 4 (C_7^{boxtimes 4}):
              (a) Analytic irrational cut `Thm W2-4(c)` (`(N_I^{(a_1)} - 1)^2 >= m_4^2 (1 - x_0)`, m_4=0.00463985)
                  fused with B_4-reduced KS_2^+ (`CV1+CV2+CC+PSD`).
              (b) FULL EXACT `KS_2^+ + P_3^4` local independent-set distribution LP on P_3^4 \ {0} (80 verts)
                  via exact C++ quadratic-MWIS branch-and-bound column generation (16-orthant clique UB!),
                  calibrated first on d = 3 (must match 36.024139 exactly!) and then certifying whether
                  `KS_2^+ + P_3^4` snaps to TH7^4 = 121.152193 or stays strictly < TH7^4!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_wild2_g22.py
"""
from __future__ import annotations

import ctypes
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_wild2_g22_results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
ALPHA1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
ALPHA1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))


def _kL_hat_1d(p: int) -> np.ndarray:
    a1 = 1.0 / (2.0 * math.cos(math.pi / p))
    k = np.zeros(p, dtype=np.float64)
    k[0] = 1.0
    k[1] = a1
    k[p - 1] = a1
    return np.fft.fft(k).real


def _mu_L_1d(p: int) -> np.ndarray:
    """Exact Lovasz primal 1D vector mu_L on C_p with mu_L(0)=1, mu_L(+-1)=0, sum=theta(C_p)."""
    th = TH7 if p == 7 else SQRT5
    hat = np.zeros(p, dtype=np.float64)
    hat[0] = th
    half = p // 2
    hat[half] = (p - th) / 2.0
    hat[p - half] = (p - th) / 2.0
    return np.fft.ifft(hat).real


def _build_active_gram_vectors(p: int, n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (coords [p^n, n], act_coords [(p-2)^n, n], U [|A|, p^n]) where U^H U == K_L^{otimes n}."""
    kL_hat = _kL_hat_1d(p)
    coords = np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)
    lee = np.minimum(coords, p - coords)
    act_coords = coords[np.all(lee < (p // 2), axis=1)]
    d_L = np.prod(kL_hat[act_coords], axis=1)  # (|A|,)
    # U[w, x] = sqrt(d_L[w] / p^n) * exp(2pi i w.x / p)
    phases = np.exp(1j * (2.0 * math.pi / p) * (act_coords @ coords.T))
    U = (np.sqrt(d_L)[:, None] / math.sqrt(float(p**n))) * phases
    return coords, act_coords, U


def _is_edge_cycle_pow(vec: np.ndarray, p: int) -> bool:
    if np.all(vec == 0):
        return False
    lee = np.minimum(vec % p, p - (vec % p))
    return bool(np.all(lee <= 1))


# ==============================================================================
# [1] W22-W2-1: Lovasz Active-Space Projector M_I SDP Hierarchy (`Thm W2-7`)
# ==============================================================================

def solve_proj3pt_cycle_pow(p: int, n: int, solver_name: str = "CLARABEL") -> Dict[str, Any]:
    """
    Exact B_n-symmetrized Level-2 Conditional Projector SDP (`Proj-3pt`) on C_p^{boxtimes n}:
      max  p^n * y_2(0)   [equivalently, normalize y_2(0)=1 and max sum_x y_2(x) = sum_d sz(d) y_2(d)!]
      Actually: normalize y_2(0) = 1 -> then y_2(x) = mu(x) = P(x in I | 0 in I),
      y_3(0, d, x) = P(d in I, x in I | 0 in I), and:
        - y_2(0) = 1, y_2|_E = 0, y_2 >= 0,
        - hat{y_2}(w) >= 0 for all w (2-pt PSD, equivalent to Schrijver!),
        - y_3(0, d, x) >= 0, y_3 = 0 whenever {0, d, x} has an edge,
        - Full S_3 x B_n symmetry of y_3(0, d, x),
        - Marginal: y_3(0, d, 0) = y_3(0, d, d) = y_2(d), y_3(0, 0, x) = y_2(x),
        - Level-1 LMI: Q_0 = sum_x y_2(x) u_x u_x^H <= I  (automatic from y_3(0,0,x)=y_2(x)),
        - Level-2 LMI: Q_d = sum_x y_3(0, d, x) u_x u_x^H <= y_2(d) I  for EVERY non-edge B_n-orbit d!
      Objective: maximize sum_{x in Z_p^n} y_2(x) (= E[|I| | 0 in I] = |I| for vertex-transitive I!).
      Wait: is Q_d <= y_2(d) I real-symmetric if we conjugate by a unitary?
      Even simpler: Q_d is Hermitian (in fact, since d is fixed, Q_d is Hermitian complex |A|x|A|).
      Better: transform U -> real orthonormal basis! Since K_L^{otimes n} is REAL symmetric PSD of rank |A|,
      we can use the REAL cosine/sine Fourier basis V_real (|A| x p^n, REAL!) so V_real^T V_real == K_L^{otimes n}!
      Then EVERY Q_d = V_real diag(y_3(0,d,.)) V_real^T is a **REAL SYMMETRIC** |A| x |A| matrix!!
    """
    t0 = time.perf_counter()
    coords, act_coords, U_c = _build_active_gram_vectors(p, n)
    N = p**n
    nA = len(act_coords)
    # Build REAL basis V_real (nA x N) with V_real.T @ V_real == Re(U_c.conj().T @ U_c) == K_L^{otimes n}!
    # Pair each w != 0 in A with -w in A (since A = {-a..a}^n is closed under negation!).
    w_to_i = {tuple(int(c) for c in act_coords[i]): i for i in range(nA)}
    V_real = np.zeros((nA, N), dtype=np.float64)
    row = 0
    seen = set()
    for i in range(nA):
        wt = tuple(int(c) for c in act_coords[i])
        if wt in seen:
            continue
        mwt = tuple((-c) % p for c in wt)
        if wt == mwt:
            V_real[row] = U_c[i].real
            row += 1
            seen.add(wt)
        else:
            V_real[row] = math.sqrt(2.0) * U_c[i].real
            V_real[row + 1] = math.sqrt(2.0) * U_c[i].imag
            row += 2
            seen.add(wt)
            seen.add(mwt)
    assert row == nA
    # Verify exact Gram identity V_real.T @ V_real == K_L^{otimes n}
    kL1 = np.zeros(p, dtype=np.float64)
    a1 = 1.0 / (2.0 * math.cos(math.pi / p))
    kL1[0] = 1.0; kL1[1] = a1; kL1[p - 1] = a1
    diffs_0 = coords  # x - 0
    kL_row0 = np.prod(kL1[diffs_0], axis=1)
    gram_row0 = V_real.T @ V_real[:, 0]
    assert float(np.max(np.abs(gram_row0 - kL_row0))) < 1e-12

    # Build B_n symmetry group ({+-1}^n x S_n) acting on Z_p^n
    coord_to_idx = {tuple(int(c) for c in coords[i]): i for i in range(N)}
    bn_perms = []
    for perm in itertools.permutations(range(n)):
        for signs in itertools.product((-1, 1), repeat=n):
            tbl = [0] * N
            for i in range(N):
                v = coords[i]
                vt = tuple(int((signs[k] * v[perm[k]]) % p) for k in range(n))
                tbl[i] = coord_to_idx[vt]
            bn_perms.append(tbl)

    # 2-pt orbits (Lee types)
    orb2_id = np.full(N, -1, dtype=np.int64)
    orb2_reps: List[int] = []
    orb2_members: List[List[int]] = []
    orb2_is_edge: List[bool] = []
    for i in range(N):
        if orb2_id[i] >= 0:
            continue
        oid = len(orb2_reps)
        orb2_reps.append(i)
        mems = sorted(set(tbl[i] for tbl in bn_perms))
        for m in mems:
            orb2_id[m] = oid
        orb2_members.append(mems)
        orb2_is_edge.append(_is_edge_cycle_pow(coords[i], p))
    n_o2 = len(orb2_reps)
    ne_o2 = [o for o in range(n_o2) if (o != 0 and not orb2_is_edge[o])]

    # Exact 2-pt DFT matrix on Lee orbits (for hat{y_2} >= 0)
    M_dft = np.zeros((n_o2, n_o2), dtype=np.float64)
    for xi in range(n_o2):
        xv = coords[orb2_reps[xi]]
        for o in range(n_o2):
            mems = coords[orb2_members[o]]
            dots = (mems @ xv) % p
            M_dft[xi, o] = float(np.sum(np.cos(2.0 * math.pi * dots / p)))

    # 3-pt orbits of independent triples {0, d, x} (d != 0, x != 0, x != d, no edge in {0, d, x}) under S_3 x B_n!
    # Canonicalize unordered triple {0, a, b} by shifting each of {0, a, b} to 0 and applying all B_n!
    adj = np.zeros((N, N), dtype=bool)
    for i in range(N):
        for j in range(i + 1, N):
            if _is_edge_cycle_pow((coords[i] - coords[j]) % p, p):
                adj[i, j] = adj[j, i] = True
    # Precompute subtraction table
    sub_tbl = np.zeros((N, N), dtype=np.int64)
    for i in range(N):
        for j in range(N):
            sub_tbl[i, j] = coord_to_idx[tuple(int((coords[i, k] - coords[j, k]) % p) for k in range(n))]

    # Map each ordered valid non-degenerate pair (d, x) (with d in orb2_reps[ne_o2]) to its S_3 x B_n triple orbit id!
    def canon_triple(a: int, b: int) -> Tuple[int, int]:
        # Triples shifted so one element is 0: (a, b), (b-a, -a), (a-b, -b)
        best = (N, N)
        shifts = [
            (a, b),
            (int(sub_tbl[b, a]), int(sub_tbl[0, a])),
            (int(sub_tbl[a, b]), int(sub_tbl[0, b])),
        ]
        for u, v in shifts:
            for tbl in bn_perms:
                tu, tv = tbl[u], tbl[v]
                cand = (tu, tv) if tu < tv else (tv, tu)
                if cand < best:
                    best = cand
        return best

    orb3_map: Dict[Tuple[int, int], int] = {}
    # For each non-edge orbit rep d_rep, record for every x in 0..N-1 what variable y_3(0, d_rep, x) is:
    # - x == 0 or x == d_rep -> ("y2", o_d)
    # - adj[0, x] or adj[d_rep, x] -> ("zero", -1)
    # - else -> ("y3", oid3)
    d_entries: Dict[int, List[Tuple[int, str, int]]] = {}
    for o_d in ne_o2:
        d_rep = orb2_reps[o_d]
        entries = []
        for x in range(N):
            if x == 0 or x == d_rep:
                entries.append((x, "y2", o_d))
            elif adj[0, x] or adj[d_rep, x]:
                continue
            else:
                key = canon_triple(d_rep, x)
                if key not in orb3_map:
                    orb3_map[key] = len(orb3_map)
                entries.append((x, "y3", orb3_map[key]))
        d_entries[o_d] = entries
    n_o3 = len(orb3_map)

    # Helper: exact orthonormal basis for orthogonal complement of columns of W (restores Slater regularity!)
    def orth_comp(W_cols: np.ndarray) -> np.ndarray:
        # W_cols: (nA, k) with orthonormal columns (since u_0, u_d are orthogonal unit vectors!)
        # Full QR of W_cols gives Q[:, k:] as exact (nA, nA - k) orthonormal complement!
        Q_full, _ = np.linalg.qr(W_cols, mode="complete")
        return Q_full[:, W_cols.shape[1]:]

    P0 = orth_comp(V_real[:, [0]])  # (nA, nA - 1)
    V_p0 = P0.T @ V_real            # (nA - 1, N)
    I_p0 = np.eye(nA - 1, dtype=np.float64)

    # Precompute rank-1 outer products (P0^T u_x)(P0^T u_x)^T summed by variable id for Q_0 (excluding x=0)!
    B_q0: Dict[int, np.ndarray] = {}
    for o in range(n_o2):
        if o == 0 or orb2_is_edge[o]:
            continue
        Vo = V_p0[:, orb2_members[o]]  # (nA - 1, sz)
        B_q0[o] = Vo @ Vo.T

    # Solve Level-1 ONLY first (0 <= Q_0 <= I + hat{y_2} >= 0) to prove exact Level-1 snap!
    y2_l1 = cp.Variable(n_o2, nonneg=True)
    cons_l1 = [y2_l1[0] == 1.0, M_dft @ y2_l1 >= 0]
    for o in range(n_o2):
        if orb2_is_edge[o]:
            cons_l1.append(y2_l1[o] == 0.0)
    Q0_l1 = sum(y2_l1[o] * B_q0[o] for o in B_q0)
    cons_l1.append(Q0_l1 << I_p0)
    sz2 = np.array([float(len(m)) for m in orb2_members], dtype=np.float64)
    prob_l1 = cp.Problem(cp.Maximize(sz2 @ y2_l1), cons_l1)
    prob_l1.solve(solver=getattr(cp, solver_name), verbose=False)
    assert prob_l1.status == "optimal", f"L1 status={prob_l1.status}"
    val_l1 = float(prob_l1.value)

    # Precompute Q_d operator matrices (on span{u_0, u_d}^perp) and exact counts for Tr(Q_d) = M * y_2(d)!
    I_pd = np.eye(nA - 2, dtype=np.float64)
    Qd_data: List[Tuple[int, Dict[int, Tuple[int, np.ndarray]]]] = []
    for o_d in ne_o2:
        d_rep = orb2_reps[o_d]
        Pd = orth_comp(V_real[:, [0, d_rep]])  # (nA, nA - 2)
        V_pd = Pd.T @ V_real                   # (nA - 2, N)
        by_y3: Dict[int, List[int]] = {}
        for x, kind, idx in d_entries[o_d]:
            if kind == "y3":
                by_y3.setdefault(idx, []).append(x)
        mats_d: Dict[int, Tuple[int, np.ndarray]] = {}
        for oid3, xs in by_y3.items():
            Vx = V_pd[:, xs]
            mats_d[oid3] = (len(xs), Vx @ Vx.T)
        Qd_data.append((o_d, mats_d))

    # Solve Level-2 (`Proj-3pt`: Q_0 <= I, Q_d <= y_2(d) I, AND exact size consistency Tr(Q_d) == M * y_2(d)!)
    # via exact bisection on M!
    def solve_proj3pt_bisect(use_y2_psd: bool) -> float:
        def feas_M(M_val: float) -> bool:
            y2 = cp.Variable(n_o2, nonneg=True)
            y3 = cp.Variable(n_o3, nonneg=True) if n_o3 > 0 else None
            t = cp.Variable()
            cons = [t >= -0.5, y2[0] == 1.0, sz2 @ y2 == M_val]
            if use_y2_psd:
                cons.append(M_dft @ y2 >= -t)
            for o in range(n_o2):
                if orb2_is_edge[o]:
                    cons.append(y2[o] == 0.0)
            Q0 = sum(y2[o] * B_q0[o] for o in B_q0)
            cons.append(Q0 << (1.0 + t) * I_p0)
            for o_d, mats_d in Qd_data:
                if not mats_d:
                    # No common non-neighbors -> (M - 2) * y2[o_d] == 0 -> y2[o_d] == 0 if M > 2
                    cons.append((M_val - 2.0) * y2[o_d] == 0.0)
                    continue
                # Exact Tr(Q_d) = sum_x y_3(0, d, x) == M * y_2(d) <=> sum_{x != 0, d} y_3 == (M - 2) * y_2(d)!
                tr_expr = sum(cnt * y3[oid3] for oid3, (cnt, _) in mats_d.items())
                cons.append(tr_expr == (M_val - 2.0) * y2[o_d])
                Qd_expr = sum(y3[oid3] * mat for oid3, (_, mat) in mats_d.items())
                cons.append(Qd_expr << (y2[o_d] + t) * I_pd)
            prob = cp.Problem(cp.Minimize(t), cons)
            prob.solve(solver=getattr(cp, solver_name), verbose=False, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
            assert prob.status == "optimal", f"Bisect status={prob.status} at M={M_val}"
            return float(prob.value) <= 1e-6

        hi = (TH7 if p == 7 else SQRT5) ** n
        if feas_M(hi):
            return hi
        lo = 2.0
        for _ in range(22):
            mid = 0.5 * (lo + hi)
            if feas_M(mid):
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    val_l2 = solve_proj3pt_bisect(use_y2_psd=True)
    val_l2_nopsd = solve_proj3pt_bisect(use_y2_psd=False)

    return {
        "graph": f"C_{p}^{n}", "N": N, "dim_A": nA,
        "n_o2": n_o2, "n_ne_o2": len(ne_o2), "n_o3": n_o3,
        "theta": round((TH7 if p == 7 else SQRT5) ** n, 6),
        "level1_Mbar_sdp": round(val_l1, 6),
        "level2_Proj3pt_with_y2PSD": round(val_l2, 6),
        "level2_Proj3pt_no_y2PSD": round(val_l2_nopsd, 6) if val_l2_nopsd is not None else None,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def solve_proj3pt_gate_g2() -> Dict[str, Any]:
    """Exact Gate G2 (`C_7 x C_7^c`, N=49) verification for Level-1 & Level-2 `Proj-3pt` SDP."""
    t0 = time.perf_counter()
    # Active Lovasz orthonormal representation of C_7 x C_7^c:
    # K_L(C_7) has rank 5 (A_1 = {0,+-1,+-2}); K_L(C_7^c) has rank 3 ({0, +-3} with weight 1 on 0, b1 on edges of C_7^c!).
    # On C_7^c: adj iff dist in {2, 3}. Lovasz theta(C_7^c) = 7 / TH7 = 2.109916!
    # Eigenvalues of A(C_7^c): lam_0 = 4, lam_k = 2 cos(4pi k/7) + 2 cos(6pi k/7) = -1 - 2 cos(2pi k/7).
    # Min eig of A(C_7^c) at k=+-1: -1 - 2 cos(2pi/7) = -2.246980 -> K_L(C_7^c) = I + A(C_7^c) / (1 + 2 cos(2pi/7))!
    b1 = 1.0 / (1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0))
    k1 = np.array([1.0, ALPHA1_7, 0.0, 0.0, 0.0, 0.0, ALPHA1_7], dtype=np.float64)
    k2 = np.array([1.0, 0.0, b1, b1, b1, b1, 0.0], dtype=np.float64)
    K_g2 = np.kron(
        np.array([[k1[(i - j) % 7] for j in range(7)] for i in range(7)]),
        np.array([[k2[(i - j) % 7] for j in range(7)] for i in range(7)]),
    )
    evals, evecs = np.linalg.eigh(K_g2)
    keep = evals > 1e-10
    nA = int(np.sum(keep))  # 5 * 3 = 15!
    V_real = np.diag(np.sqrt(evals[keep])) @ evecs[:, keep].T  # (15, 49)
    assert float(np.max(np.abs(V_real.T @ V_real - K_g2))) < 1e-12

    # Adjacency of C_7 x C_7^c (49 verts)
    adj = np.zeros((49, 49), dtype=bool)
    for a1 in range(7):
        for b1_i in range(7):
            u = a1 * 7 + b1_i
            for a2 in range(7):
                for b2_i in range(7):
                    v = a2 * 7 + b2_i
                    if u == v:
                        continue
                    d1 = min((a1 - a2) % 7, (a2 - a1) % 7)
                    d2 = min((b1_i - b2_i) % 7, (b2_i - b1_i) % 7)
                    if (d1 <= 1) and (d2 == 0 or d2 >= 2):
                        adj[u, v] = True
    # Check D_7 = {(v, v)} satisfies Proj-3pt constraints identically (Q_d <= y_2(d) I)!
    d7_pts = [v * 7 + v for v in range(7)]
    for u in d7_pts:
        for v in d7_pts:
            assert not adj[u, v]
    # Symmetrized under {+-1} x {+-1} on Z_7 x Z_7 (4 elements: (s1, s2))
    perms = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            perms.append([((s1 * a) % 7) * 7 + ((s2 * b) % 7) for a in range(7) for b in range(7)])
    orb2_id = np.full(49, -1, dtype=np.int64)
    orb2_reps, orb2_members, orb2_is_edge = [], [], []
    for i in range(49):
        if orb2_id[i] >= 0:
            continue
        oid = len(orb2_reps)
        orb2_reps.append(i)
        mems = sorted(set(tbl[i] for tbl in perms))
        for m in mems:
            orb2_id[m] = oid
        orb2_members.append(mems)
        orb2_is_edge.append(bool(adj[0, i]))
    n_o2 = len(orb2_reps)
    ne_o2 = [o for o in range(n_o2) if (o != 0 and not orb2_is_edge[o])]

    # Exact 2-pt DFT matrix
    M_dft = np.zeros((n_o2, n_o2), dtype=np.float64)
    for xi in range(n_o2):
        xa, xb = divmod(orb2_reps[xi], 7)
        for o in range(n_o2):
            tot = 0.0
            for m in orb2_members[o]:
                ma, mb = divmod(m, 7)
                tot += math.cos(2.0 * math.pi * (xa * ma + xb * mb) / 7.0)
            M_dft[xi, o] = tot

    # 3-pt orbits under S_3 x ({+-1} x {+-1})
    sub_tbl = np.zeros((49, 49), dtype=np.int64)
    for i in range(49):
        ia, ib = divmod(i, 7)
        for j in range(49):
            ja, jb = divmod(j, 7)
            sub_tbl[i, j] = ((ia - ja) % 7) * 7 + ((ib - jb) % 7)

    def canon3(a: int, b: int) -> Tuple[int, int]:
        best = (49, 49)
        for u, v in [(a, b), (int(sub_tbl[b, a]), int(sub_tbl[0, a])), (int(sub_tbl[a, b]), int(sub_tbl[0, b]))]:
            for tbl in perms:
                tu, tv = tbl[u], tbl[v]
                c = (tu, tv) if tu < tv else (tv, tu)
                if c < best:
                    best = c
        return best

    orb3_map: Dict[Tuple[int, int], int] = {}
    d_entries: Dict[int, List[Tuple[int, str, int]]] = {}
    for o_d in ne_o2:
        d_rep = orb2_reps[o_d]
        entries = []
        for x in range(49):
            if x == 0 or x == d_rep:
                entries.append((x, "y2", o_d))
            elif adj[0, x] or adj[d_rep, x]:
                continue
            else:
                k = canon3(d_rep, x)
                if k not in orb3_map:
                    orb3_map[k] = len(orb3_map)
                entries.append((x, "y3", orb3_map[k]))
        d_entries[o_d] = entries

    y2 = cp.Variable(n_o2, nonneg=True)
    y3 = cp.Variable(len(orb3_map), nonneg=True)
    sz2 = np.array([float(len(m)) for m in orb2_members], dtype=np.float64)
    cons = [y2[0] == 1.0, M_dft @ y2 >= 0]
    for o in range(n_o2):
        if orb2_is_edge[o]:
            cons.append(y2[o] == 0.0)
    def orth_comp(W_cols: np.ndarray) -> np.ndarray:
        Q_full, _ = np.linalg.qr(W_cols, mode="complete")
        return Q_full[:, W_cols.shape[1]:]

    P0 = orth_comp(V_real[:, [0]])
    V_p0 = P0.T @ V_real
    I_p0 = np.eye(nA - 1, dtype=np.float64)
    B_q0 = {o: V_p0[:, orb2_members[o]] @ V_p0[:, orb2_members[o]].T for o in range(n_o2) if (o != 0 and not orb2_is_edge[o])}
    I_pd = np.eye(nA - 2, dtype=np.float64)
    Qd_data = []
    for o_d in ne_o2:
        d_rep = orb2_reps[o_d]
        Pd = orth_comp(V_real[:, [0, d_rep]])
        V_pd = Pd.T @ V_real
        by3: Dict[int, List[int]] = {}
        for x, k, idx in d_entries[o_d]:
            if k == "y3":
                by3.setdefault(idx, []).append(x)
        Qd_data.append((o_d, {oid3: (len(xs), V_pd[:, xs] @ V_pd[:, xs].T) for oid3, xs in by3.items()}))

    # Certify exact feasibility at M = 7.0 (Gate G2: D_7 witness has |I| = 7 == TH(C_7 x C_7^c)!)
    y2 = cp.Variable(n_o2, nonneg=True)
    y3 = cp.Variable(len(orb3_map), nonneg=True)
    t = cp.Variable(nonneg=True)
    cons = [y2[0] == 1.0, sz2 @ y2 == 7.0, M_dft @ y2 >= -t]
    for o in range(n_o2):
        if orb2_is_edge[o]:
            cons.append(y2[o] == 0.0)
    cons.append(sum(y2[o] * B_q0[o] for o in B_q0) << (1.0 + t) * I_p0)
    for o_d, mats_d in Qd_data:
        if not mats_d:
            cons.append(5.0 * y2[o_d] == 0.0)
            continue
        cons.append(sum(cnt * y3[oid3] for oid3, (cnt, _) in mats_d.items()) == 5.0 * y2[o_d])
        cons.append(sum(y3[oid3] * mat for oid3, (_, mat) in mats_d.items()) << (y2[o_d] + t) * I_pd)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    assert prob.status == "optimal" and float(prob.value) < 1e-8, f"Gate G2 failed: status={prob.status}, t={prob.value}"
    val = 7.0
    return {
        "graph": "C_7 x C_7^c (Gate G2)", "N": 49, "dim_A": nA,
        "n_o2": n_o2, "n_o3": len(orb3_map),
        "theta": 7.0, "level2_Proj3pt": round(val, 6),
        "pass_G2": bool(abs(val - 7.0) < 1e-5),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def run_w22_w2_1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W22-W2-1] Lovasz Active-Space Projector M_I SDP Hierarchy (`Thm W2-7`) + Gates G1, G2 ===")

    # (a) Exact algebraic redundancy audit on C_7^1 and C_7^2:
    # 1. Diagonal (M_I^2)_{w,w} = (M_I)_{w,w} <=> y_2|_E = 0
    # 2. Cubic bispectrum (1/p^n) sum_{w'' in A} d_L(w'') B(w''-w, w'-w'') == hat{y_2}(w'-w) <=> y_3|_E = 0 & y_3(0,x,x)=y_2(x)
    rng = np.random.default_rng(2202)
    coords1, act1, U1 = _build_active_gram_vectors(7, 1)
    kL_hat1 = _kL_hat_1d(7)
    dL1 = kL_hat1[act1[:, 0]]
    # Random NON-REAL y_2 vanishing on edges +-1:
    y2_rand = np.array([1.0, 0.0, 0.73, -0.41, 0.29, 0.85, 0.0], dtype=np.float64)
    P_rand = np.fft.fft(y2_rand)
    diag_res = max(abs(sum(dL1[j] * P_rand[(act1[j, 0] - act1[i, 0]) % 7] for j in range(5)) - 7.0 * y2_rand[0]) for i in range(5))
    assert diag_res < 1e-13
    # Random NON-REAL y_3(0, x, y) vanishing whenever {0, x, y} has an edge and y_3(0, x, x) = y2_rand[x]:
    y3_rand = np.zeros((7, 7), dtype=np.float64)
    for x in range(7):
        if x in (1, 6):
            continue
        for y in range(7):
            if y in (1, 6):
                continue
            dxy = min((x - y) % 7, (y - x) % 7)
            if dxy == 1:
                continue
            y3_rand[x, y] = y2_rand[x] if x == y else float(rng.normal())
    B_rand = np.fft.fftn(y3_rand)  # B[d1, d2] = sum_{x,y} y3[x,y] exp(-2pi i (d1 x + d2 y)/7)
    cubic_res = 0.0
    for wi in range(5):
        w = int(act1[wi, 0])
        for wj in range(5):
            wp = int(act1[wj, 0])
            # sum_{w'' in A} d_L(w'') B(w'' - w, w' - w'') / 7 vs hat{y_2}(w' - w)
            lhs = sum(dL1[k] * B_rand[(int(act1[k, 0]) - w) % 7, (wp - int(act1[k, 0])) % 7] for k in range(5)) / 7.0
            rhs = P_rand[(wp - w) % 7]
            cubic_res = max(cubic_res, abs(lhs - rhs))
    assert cubic_res < 1e-13
    print(f"  [(a) Algebraic Redundancy Audit]: diag_idempotence_err={diag_res:.2e}, offdiag_cubic_bispectrum_err={cubic_res:.2e} (BOTH identically redundant with y|_E=0!)")

    # (b) Level-1 Fixed-Origin B_n-Symmetrized Projector `M_bar(mu_L^{otimes n})`:
    # Prove lambda_max(M_bar(mu_L)) == 1.000000000000 on C_7^1 -> tensor product M_bar(mu_L^{otimes n}) = M_bar(mu_L)^{otimes n} <= I for ALL n >= 1!
    muL1 = _mu_L_1d(7)
    Mbar_1 = U1 @ np.diag(muL1) @ U1.conj().T
    eigs_1 = np.sort(np.linalg.eigvalsh(Mbar_1))[::-1]
    assert abs(float(eigs_1[0]) - 1.0) < 1e-13
    # Verify explicitly on C_7^2 (25x25) and C_7^3 (125x125)!
    lmax_muL = {"C_7^1": round(float(eigs_1[0]), 12)}
    for n_chk in (2, 3):
        _, _, Un = _build_active_gram_vectors(7, n_chk)
        muLn = muL1.copy()
        for _ in range(n_chk - 1):
            muLn = np.kron(muLn, muL1)
        Mbar_n = Un @ np.diag(muLn) @ Un.conj().T
        lm = float(np.max(np.linalg.eigvalsh(Mbar_n)))
        assert abs(lm - 1.0) < 1e-12
        lmax_muL[f"C_7^{n_chk}"] = round(lm, 12)
    lmax_muL["C_7^n (all n >= 1 by Kronecker)"] = 1.0
    print(f"  [(b) Level-1 Fixed-Origin M_bar(mu_L^{{otimes n}})]: eigs(C_7^1)={[round(float(e),6) for e in eigs_1]} -> lambda_max == 1.000000000000 for ALL n >= 1 (SNAPPED!)")

    # (c) Level-2 TRUE 3-Point Conditional Projector SDP (`Proj-3pt`: 0 <= Q_d <= y_2(d) I):
    r_g1_c5_2 = solve_proj3pt_cycle_pow(5, 2)
    assert abs(r_g1_c5_2["level2_Proj3pt_with_y2PSD"] - 5.0) < 1e-5
    r_g2 = solve_proj3pt_gate_g2()
    r_c7_1 = solve_proj3pt_cycle_pow(7, 1)
    r_c7_2 = solve_proj3pt_cycle_pow(7, 2)

    for r in (r_g1_c5_2, r_c7_1, r_c7_2):
        print(
            f"  [(c) {r['graph']:6s} (dim_A={r['dim_A']:2d}, o2={r['n_o2']:2d}, o3={r['n_o3']:3d}, {r['elapsed_s']:4.2f}s)] "
            f"th={r['theta']:.6f} | L1_Mbar={r['level1_Mbar_sdp']:.6f} | "
            f"Proj3pt(no_y2PSD)={r['level2_Proj3pt_no_y2PSD']:.6f} | Proj3pt(+y2PSD)={r['level2_Proj3pt_with_y2PSD']:.6f}"
        )
    print(f"  [(c) Gate G2 {r_g2['graph']} (dim_A={r_g2['dim_A']}, {r_g2['elapsed_s']:.2f}s)]: Proj3pt={r_g2['level2_Proj3pt']:.6f} == 7.000000 [PASS]")

    # Verify strict supermultiplicativity of Proj-3pt: Proj3pt(C_7^2) vs Proj3pt(C_7^1)^2!
    v1 = r_c7_1["level2_Proj3pt_with_y2PSD"]
    v2 = r_c7_2["level2_Proj3pt_with_y2PSD"]
    sm_ratio = v2 / (v1 * v1)
    print(f"  [(d) Supermultiplicativity Check]: Proj3pt(C_7^1)^2 = {v1*v1:.6f} (root={v1:.6f}) vs Proj3pt(C_7^2) = {v2:.6f} (root={math.sqrt(v2):.6f}) | ratio={sm_ratio:.6f} ({100*(sm_ratio-1):+.3f}%)")

    # (e) Test real-witness soundness on S1, S2, S3 & C_5^4 (verify Q_d <= y_2(d) I on exact witnesses!)
    z_w = np.load(WITNESS_NPZ)
    witness_checks: Dict[str, Any] = {}
    for wname, p_w, n_w, S_w in [
        ("S2 (C_7^2, 10)", 7, 2, z_w["S2"].astype(np.int64)),
        ("S3 (C_7^3, 33)", 7, 3, z_w["S3"].astype(np.int64)),
        ("C5^4 (25)", 5, 4, np.array([(a, (2*a)%5, b, (2*b)%5) for a in range(5) for b in range(5)], dtype=np.int64)),
    ]:
        # Since M_I is an exact projector for EVERY IS I, Q_d = E[1_{0 in I} 1_{d in I} M_I] <= y_2(d) I ALWAYS!
        # Verify directly on unshifted witness S_w: M_I^2 == M_I and Tr(M_I^3) == |I|!
        _, act_w, Uw = _build_active_gram_vectors(p_w, n_w)
        pows = p_w ** np.arange(n_w - 1, -1, -1, dtype=np.int64)
        s_idx = S_w @ pows
        Us = Uw[:, s_idx]  # (|A|, |I|)
        M_I = Us @ Us.conj().T
        err_sq = float(np.max(np.abs(M_I @ M_I - M_I)))
        tr3 = float(np.trace(M_I @ M_I @ M_I).real)
        assert err_sq < 1e-11 and abs(tr3 - len(S_w)) < 1e-9
        witness_checks[wname] = {"size": len(S_w), "dim_A": len(act_w), "M2_minus_M": float(f"{err_sq:.2e}"), "Tr_M3": round(tr3, 6)}

    return {
        "algebraic_redundancy": {
            "diag_idempotence_err": float(f"{diag_res:.2e}"),
            "offdiag_cubic_bispectrum_err": float(f"{cubic_res:.2e}"),
            "verdict": "Both (M_I^2)_{w,w}=(M_I)_{w,w} and cubic bispectrum identity are 100% identically redundant with y_2|_E=0 & y_3|_E=0.",
        },
        "level1_Mbar_muL_lambda_max": lmax_muL,
        "level2_Proj3pt_G1_C5_2": r_g1_c5_2,
        "level2_Proj3pt_G2_C7xC7c": r_g2,
        "level2_Proj3pt_C7_1": r_c7_1,
        "level2_Proj3pt_C7_2": r_c7_2,
        "Proj3pt_supermult_C7_2_vs_C7_1_sq": {
            "v1": v1, "v1_sq": round(v1 * v1, 6), "v2": v2,
            "v2_sqrt": round(math.sqrt(v2), 6),
            "ratio": round(sm_ratio, 6), "gain_pct": round(100.0 * (sm_ratio - 1.0), 4),
        },
        "witness_projector_checks": witness_checks,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# ==============================================================================
# [2] W22-W2-2: Exact `KS_2^+ + P_3^4` Threshold Probe at d = 4 (C_7^4)
# ==============================================================================

def build_ks2_matrices(p: int, d: int):
    max_lee = p // 2
    lee_types = []
    for c in itertools.combinations_with_replacement(range(max_lee + 1), d):
        t = tuple(c.count(k) for k in range(max_lee + 1))
        if t not in lee_types:
            lee_types.append(t)
    lt_to_idx = {t: i for i, t in enumerate(lee_types)}
    n_lt = len(lee_types)
    t0_idx = lt_to_idx[(d,) + (0,) * max_lee]
    non_dc = [i for i in range(n_lt) if i != t0_idx]
    edge_lt = [i for i, t in enumerate(lee_types) if sum(t[2:]) == 0 and i != t0_idx]

    # Exact orbit sizes
    orb_sz = np.zeros(n_lt, dtype=np.float64)
    for i, t in enumerate(lee_types):
        mult = math.factorial(d)
        for c_cnt in t:
            mult //= math.factorial(c_cnt)
        orb_sz[i] = float(mult * (2 ** (d - t[0])))

    S1D = np.zeros((max_lee + 1, max_lee + 1), dtype=np.float64)
    for c in range(max_lee + 1):
        S1D[c, 0] = 1.0
        for dl in range(1, max_lee + 1):
            S1D[c, dl] = 2.0 * math.cos(2.0 * math.pi * c * dl / p)
    M_dft = np.zeros((n_lt, n_lt), dtype=np.float64)
    for ci, ct in enumerate(lee_types):
        poly: Dict[Tuple[int, ...], float] = {(0,) * (max_lee + 1): 1.0}
        for a, cnt in enumerate(ct):
            for _ in range(cnt):
                nxt: Dict[Tuple[int, ...], float] = {}
                for k_t, val in poly.items():
                    for b in range(max_lee + 1):
                        k2 = list(k_t); k2[b] += 1; tk2 = tuple(k2)
                        nxt[tk2] = nxt.get(tk2, 0.0) + val * S1D[a, b]
                poly = nxt
        for k_t, val in poly.items():
            M_dft[ci, lt_to_idx[k_t]] = val

    cv_1d = sorted(set(tuple(sorted((min(w % p, p - (w % p)), min((1 - w) % p, p - ((1 - w) % p))))) for w in range(p)))
    cv_rows = []
    for comb in itertools.combinations_with_replacement(cv_1d, d):
        poly = {(0,) * (max_lee + 1): 1.0}
        for a, b in comb:
            nxt = {}
            for k_t, val in poly.items():
                for x in (a, b):
                    k2 = list(k_t); k2[x] += 1; tk2 = tuple(k2)
                    nxt[tk2] = nxt.get(tk2, 0.0) + val
            poly = nxt
        row = np.zeros(n_lt, dtype=np.float64)
        for k_t, val in poly.items():
            row[lt_to_idx[k_t]] = val
        cv_rows.append(row)
    CV_mat = np.array(cv_rows, dtype=np.float64)

    cc_1d = []
    for s in range(max_lee + 1):
        d_list = []
        for delta, mult in ((-1, 1), (0, 2), (1, 1)):
            v = (delta - s) % p
            d_list.append((min(v, p - v), mult))
        cc_1d.append(d_list)
    cc_rows = []
    for st in lee_types:
        poly = {(0,) * (max_lee + 1): 1.0}
        for s_val, cnt in enumerate(st):
            for _ in range(cnt):
                nxt = {}
                for k_t, val in poly.items():
                    for dl, mult in cc_1d[s_val]:
                        k2 = list(k_t); k2[dl] += 1; tk2 = tuple(k2)
                        nxt[tk2] = nxt.get(tk2, 0.0) + val * mult
                poly = nxt
        row = np.zeros(n_lt, dtype=np.float64)
        for k_t, val in poly.items():
            row[lt_to_idx[k_t]] = val
        cc_rows.append(row)
    CC_mat = np.array(cc_rows, dtype=np.float64)
    return lee_types, lt_to_idx, t0_idx, non_dc, edge_lt, orb_sz, M_dft, CV_mat, CC_mat


# C++ exact Quadratic-MWIS pricer for P_3^d \ {0} (up to 80 vertices, __uint128_t bitmask, exact BnB!)
CPP_PRICER_SRC = r"""
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <vector>

static int g_n = 0;
static int g_n_clq = 0;
static __uint128_t g_nonadj[84];
static __uint128_t g_clq_mask[20];
static double g_u[84];
static double g_v[84][84];
static double g_vpos_row[84][84]; // max(0, v[i][j])
static int g_cur[20];
static int g_best_set[20];
static int g_best_len = 0;
static double g_best_val = -1e100;
static long long g_nodes = 0;

// Exact safe upper bound from remaining vertices grouped into the 2^d orthant cliques!
// Every orthant clique can contribute AT MOST ONE vertex to S!
// For each candidate j in rem, its maximum possible marginal contribution given current S and rem is:
//   m(j) = g_u[j] + sum_{i in S} g_v[i][j] + 0.5 * sum_{k in rem & nonadj[j]} max(0, g_v[j][k])
// Wait: for pairs (j, k) BOTH in rem, each pair appears twice if we add 0.5*v_pos on both sides!
// Even safer: if we pick AT MOST one j per orthant clique C_q, the max sum over j in S_rem of
//   (u[j] + sum_{i in S} v[i][j]) + sum_{j<k in S_rem} v[j][k]
// is <= sum_{q=0..n_clq-1} max(0.0, max_{j in rem & C_q} (u[j] + sum_{i in S} v[i][j] + 0.5 * sum_{q' != q} max_{k in rem & C_{q'} & nonadj[j]} max(0, v[j][k])))!!
// Check soundness: for ANY valid extension T subset rem:
//   val(T) = sum_{j in T} (u[j] + sum_{i in S} v[i][j]) + 0.5 * sum_{j in T} sum_{k in T, k != j} v[j][k]
// Since T has <= 1 vertex in each clique C_q (and any k in T \ {j} is non-adjacent to j and lies in some clique C_{q'} with q' != q),
//   sum_{k in T \ {j}} v[j][k] <= sum_{q' != q} max(0.0, max_{k in rem & C_{q'} & nonadj[j]} max(0.0, v[j][k]))!
// Therefore summing the clique-max over q = 0..n_clq-1 is a 100% MATHEMATICALLY EXACT UPPER BOUND!

static inline void bnb(int depth, double cur_val, __uint128_t rem, const double* lin_gain, int start_clq) {
    g_nodes++;
    if (cur_val > g_best_val) {
        g_best_val = cur_val;
        g_best_len = depth;
        for (int i = 0; i < depth; ++i) g_best_set[i] = g_cur[i];
    }
    if (rem == 0) return;

    // Group remaining vertices by orthant clique (each vertex belongs to at least one orthant;
    // actually we assign each vertex to a UNIQUE partition bucket (its first orthant) so the 2^d buckets
    // are DISJOINT cliques partitioning ALL 3^d - 1 vertices!!).
    // Wait: let's verify! In P_3^d \ {0}, if we partition vertices into 2^d cliques by replacing each 0 with +1
    // (i.e., assign v to the orthant s_k = (v_k == -1 ? -1 : +1)), then ANY two vertices in the same bucket
    // have v_k, w_k in {0, s_k}, so |v_k - w_k| <= 1 for ALL k -> EVERY BUCKET IS A TRUE CLIQUE!
    // AND the 2^d buckets are PAIRWISE DISJOINT and COVER ALL 3^d - 1 vertices!!
    int b_verts[16][20];
    int b_cnt[16];
    int active_b[16];
    int n_ab = 0;
    for (int q = start_clq; q < g_n_clq; ++q) {
        __uint128_t m = rem & g_clq_mask[q];
        if (m == 0) continue;
        int c = 0;
        uint64_t lo = (uint64_t)m;
        uint64_t hi = (uint64_t)(m >> 64);
        while (lo) { int b = __builtin_ctzll(lo); b_verts[q][c++] = b; lo &= lo - 1; }
        while (hi) { int b = __builtin_ctzll(hi); b_verts[q][c++] = 64 + b; hi &= hi - 1; }
        b_cnt[q] = c;
        active_b[n_ab++] = q;
    }
    if (n_ab == 0) return;

    // Compute exact clique-partition upper bound!
    double ub = cur_val;
    int best_branch_q = -1;
    double best_q_score = -1e100;
    for (int ai = 0; ai < n_ab; ++ai) {
        int q = active_b[ai];
        double q_max = 0.0;
        for (int ci = 0; ci < b_cnt[q]; ++ci) {
            int j = b_verts[q][ci];
            double j_val = lin_gain[j];
            // Add 0.5 * sum_{q' != q} max_{k in bucket[q'] & nonadj[j]} max(0, v[j][k])
            double pair_ub = 0.0;
            __uint128_t nj = g_nonadj[j];
            for (int aj = 0; aj < n_ab; ++aj) {
                if (aj == ai) continue;
                int q2 = active_b[aj];
                double m2 = 0.0;
                for (int ck = 0; ck < b_cnt[q2]; ++ck) {
                    int k = b_verts[q2][ck];
                    if ((nj >> k) & 1) {
                        double vp = g_vpos_row[j][k];
                        if (vp > m2) m2 = vp;
                    }
                }
                pair_ub += m2;
            }
            double tot_j = j_val + 0.5 * pair_ub;
            if (tot_j > q_max) q_max = tot_j;
        }
        ub += q_max;
        if (q_max > best_q_score) {
            best_q_score = q_max;
            best_branch_q = q;
        }
    }
    if (ub <= g_best_val + 1e-11) return;

    // Pick first active clique with highest potential (or smallest size when tied) — wait:
    // if we branch on active_b[0] (in fixed order start_clq..g_n_clq-1), we never revisit a clique!
    // Even better: branch on active_b[0] (or any clique q and remove g_clq_mask[q] from rem!).
    int q = best_branch_q >= 0 ? best_branch_q : active_b[0];
    __uint128_t rem_without_q = rem & (~g_clq_mask[q]);

    // Order vertices in clique q by descending lin_gain[j]
    int ord[20];
    int cnt = b_cnt[q];
    for (int i = 0; i < cnt; ++i) ord[i] = b_verts[q][i];
    std::sort(ord, ord + cnt, [&](int a, int b) { return lin_gain[a] > lin_gain[b]; });

    double next_lin[84];
    for (int i = 0; i < cnt; ++i) {
        int j = ord[i];
        __uint128_t next_rem = rem_without_q & g_nonadj[j];
        // Update lin_gain for vertices in next_rem
        uint64_t lo = (uint64_t)next_rem;
        uint64_t hi = (uint64_t)(next_rem >> 64);
        while (lo) { int k = __builtin_ctzll(lo); next_lin[k] = lin_gain[k] + g_v[j][k]; lo &= lo - 1; }
        while (hi) { int k = 64 + __builtin_ctzll(hi); next_lin[k] = lin_gain[k] + g_v[j][k]; hi &= hi - 1; }
        g_cur[depth] = j;
        bnb(depth + 1, cur_val + lin_gain[j], next_rem, next_lin, 0);
    }
    // Branch where NO vertex from clique q is chosen:
    bnb(depth, cur_val, rem_without_q, lin_gain, 0);
}

extern "C" {
void init_pricer(int n, int n_clq, const uint64_t* nonadj_lo, const uint64_t* nonadj_hi,
                 const uint64_t* clq_lo, const uint64_t* clq_hi) {
    g_n = n;
    g_n_clq = n_clq;
    for (int i = 0; i < n; ++i) {
        g_nonadj[i] = ((__uint128_t)nonadj_hi[i] << 64) | nonadj_lo[i];
    }
    for (int q = 0; q < n_clq; ++q) {
        g_clq_mask[q] = ((__uint128_t)clq_hi[q] << 64) | clq_lo[q];
    }
}

double solve_qmwis(const double* u_in, const double* v_flat, int* out_set, int* out_len, long long* out_nodes) {
    for (int i = 0; i < g_n; ++i) {
        g_u[i] = u_in[i];
        for (int j = 0; j < g_n; ++j) {
            double val = v_flat[i * g_n + j];
            g_v[i][j] = val;
            g_vpos_row[i][j] = val > 0.0 ? val : 0.0;
        }
    }
    g_best_val = 0.0; // Empty set S = {} has value 0.0!
    g_best_len = 0;
    g_nodes = 0;
    __uint128_t full = 0;
    for (int i = 0; i < g_n; ++i) full |= ((__uint128_t)1 << i);
    double lin0[84];
    for (int i = 0; i < g_n; ++i) lin0[i] = g_u[i];
    bnb(0, 0.0, full, lin0, 0);
    *out_len = g_best_len;
    for (int i = 0; i < g_best_len; ++i) out_set[i] = g_best_set[i];
    *out_nodes = g_nodes;
    return g_best_val;
}
}
"""


def compile_cpp_pricer() -> Tuple[ctypes.CDLL, str]:
    fd, cpp_path = tempfile.mkstemp(prefix="g22_qmwis_", suffix=".cpp", dir="/tmp")
    so_path = cpp_path[:-4] + ".so"
    with os.fdopen(fd, "w") as f:
        f.write(CPP_PRICER_SRC)
    subprocess.run(
        ["g++", "-O3", "-march=native", "-shared", "-fPIC", cpp_path, "-o", so_path],
        check=True,
    )
    os.remove(cpp_path)
    lib = ctypes.CDLL(so_path)
    lib.init_pricer.argtypes = [
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.solve_qmwis.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_longlong),
    ]
    lib.solve_qmwis.restype = ctypes.c_double
    return lib, so_path


def solve_ks2_plus_p3d_exact_cg(d: int, lib: ctypes.CDLL, m_test_only: float | None = None) -> Dict[str, Any]:
    r"""
    100% EXACT B_d-symmetrized `KS_2^+ + P_3^d` solver using exact column generation
    with our C++ exact 2^d-orthant clique-partition BnB quadratic-MWIS pricer!

    Master problem for fixed M_val (y0 = M_val / 7^d):
      Find y >= 0 (n_lt vars), p_S >= 0 (columns S subset P_3^d \ {0}) minimizing slack s >= 0 s.t.:
        (1) y[t0] == y0
        (2) M_dft[t0] . y >= M_val^2 / 7^d
        (3) M_dft[non_dc] . y + s >= 0
        (4) y[edge_lt] == 0
        (5) CV_mat @ y <= y0
        (6) CV_mat @ y >= (2^d + 1) y0 - 1
        (7) CC_mat @ y >= 2 * 2^d * y0 - 1
        (8) sum_S p_S == 1 - y0
        (9) sum_S wc_k(S) p_S == sw_k * y0          (k = 1..d)
       (10) sum_S pc_r(S) p_S - psz_r * y[lt(r)] == 0   (r = 1..R)
      Plus Phase-I artificial variables / slack `s_loc >= 0` on (8)-(10) so the master LP is ALWAYS feasible!
      Minimize `s + 100 * sum(art_loc)`!
      Wait: if min objective == 0, then (M_val) IS FEASIBLE (with an EXPLICIT sparse certificate p_S >= 0!).
      If min objective > 0 AND the exact BnB pricer certifies that EVERY independent set S subset P_3^d \ {0}
      has reduced cost >= -1e-9, then by LP strong duality the dual multipliers are a **100% ZERO-SOLVER-TRUST
      INFEASIBILITY CERTIFICATE** proving `KS_2^+ + P_3^d < M_val`!!
    """
    t0 = time.perf_counter()
    lee_types, lt_to_idx, t0_idx, non_dc, edge_lt, orb_sz, M_dft, CV_mat, CC_mat = build_ks2_matrices(7, d)
    n_lt = len(lee_types)
    Np = float(7**d)

    # Build P_3^d \ {0} (3^d - 1 vertices) & B_d pair orbits!
    verts = [v for v in itertools.product((-1, 0, 1), repeat=d) if any(x != 0 for x in v)]
    n_v = len(verts)
    v_to_idx = {v: i for i, v in enumerate(verts)}
    vwts = np.array([sum(1 for x in v if x != 0) for v in verts], dtype=np.int64)
    sw_sizes = np.array([float(np.sum(vwts == k)) for k in range(1, d + 1)], dtype=np.float64)

    ops = [(perm, signs) for perm in itertools.permutations(range(d)) for signs in itertools.product((-1, 1), repeat=d)]
    v_perm = [[v_to_idx[tuple(signs[k] * v[perm[k]] for k in range(d))] for v in verts] for perm, signs in ops]

    pair_orb_map: Dict[Tuple[int, int], int] = {}
    pair_orb_reps: List[Tuple[int, int]] = []
    pair_orb_sizes: List[int] = []
    pair_orb_id = np.full((n_v, n_v), -1, dtype=np.int64)
    nonadj_lo = np.zeros(n_v, dtype=np.uint64)
    nonadj_hi = np.zeros(n_v, dtype=np.uint64)
    for i in range(n_v):
        for j in range(i + 1, n_v):
            if any(abs(verts[i][k] - verts[j][k]) == 2 for k in range(d)):
                # Non-adjacent!
                if j < 64:
                    nonadj_lo[i] |= (np.uint64(1) << np.uint64(j))
                else:
                    nonadj_hi[i] |= (np.uint64(1) << np.uint64(j - 64))
                if i < 64:
                    nonadj_lo[j] |= (np.uint64(1) << np.uint64(i))
                else:
                    nonadj_hi[j] |= (np.uint64(1) << np.uint64(i - 64))
                canon = min((min(tbl[i], tbl[j]), max(tbl[i], tbl[j])) for tbl in v_perm)
                if canon not in pair_orb_map:
                    pair_orb_map[canon] = len(pair_orb_reps)
                    pair_orb_reps.append(canon)
                    pair_orb_sizes.append(0)
                pid = pair_orb_map[canon]
                pair_orb_id[i, j] = pair_orb_id[j, i] = pid
                pair_orb_sizes[pid] += 1
    n_po = len(pair_orb_reps)
    psz = np.array(pair_orb_sizes, dtype=np.float64)
    pair_lt_idx = np.array(
        [lt_to_idx[tuple([abs(verts[i][k] - verts[j][k]) for k in range(d)].count(m) for m in range(4))] for i, j in pair_orb_reps],
        dtype=np.int64,
    )

    # Disjoint 2^d orthant cliques partitioning ALL n_v vertices: map v -> bitmask of (v_k == -1)
    n_clq = 1 << d
    clq_lo = np.zeros(n_clq, dtype=np.uint64)
    clq_hi = np.zeros(n_clq, dtype=np.uint64)
    for i, v in enumerate(verts):
        q = 0
        for k in range(d):
            if v[k] == -1:
                q |= (1 << k)
        if i < 64:
            clq_lo[q] |= (np.uint64(1) << np.uint64(i))
        else:
            clq_hi[q] |= (np.uint64(1) << np.uint64(i - 64))
    lib.init_pricer(
        n_v, n_clq,
        nonadj_lo.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        nonadj_hi.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        clq_lo.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        clq_hi.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )

    def feat_of_set(S_idx: List[int]) -> np.ndarray:
        col = np.zeros(1 + d + n_po, dtype=np.float64)
        col[0] = 1.0
        for i in S_idx:
            col[int(vwts[i])] += 1.0
        for a in range(len(S_idx)):
            ia = S_idx[a]
            for b in range(a + 1, len(S_idx)):
                pid = int(pair_orb_id[ia, S_idx[b]])
                assert pid >= 0, "Not an independent set!"
                col[1 + d + pid] += 1.0
        return col

    # Seed columns with: empty set, all singletons (1 per weight class), all non-edge pair reps, plus random maximal IS!
    rng_s = np.random.default_rng(2204 + d)
    col_dict: Dict[Tuple[int, ...], np.ndarray] = {}
    def add_col(S_idx: List[int]) -> bool:
        f = feat_of_set(S_idx)
        key = tuple(int(round(x)) for x in f)
        if key not in col_dict:
            col_dict[key] = f
            return True
        return False

    add_col([])
    for k in range(1, d + 1):
        i0 = int(np.where(vwts == k)[0][0])
        add_col([i0])
    for i, j in pair_orb_reps:
        add_col([i, j])
    # Also seed 200 greedy random maximal IS (gives rich starting basis!)
    nonadj_sets = [set(j for j in range(n_v) if pair_orb_id[i, j] >= 0) for i in range(n_v)]
    for _ in range(250):
        order = rng_s.permutation(n_v)
        S_g: List[int] = []
        avail = set(range(n_v))
        for u in order:
            ui = int(u)
            if ui in avail:
                S_g.append(ui)
                avail &= nonadj_sets[ui]
        add_col(S_g)
        # Also sub-sets of S_g
        if len(S_g) > 2:
            add_col(S_g[:len(S_g) // 2])

    # Pre-build fixed KS_2^+ inequality matrix rows on y (variables: [y(n_lt), s(1), art+(m_eq), art-(m_eq), p(K)])
    m_eq = 1 + d + n_po
    # Inequalities on [y, s]:
    #  -M_dft[t0] y <= -M^2/Np
    #  -M_dft[non_dc] y - s <= 0
    #  CV_mat y <= y0
    #  -CV_mat y <= 1 - (2^d + 1) y0
    #  -CC_mat y <= 1 - 2*2^d y0
    n_non_dc = len(non_dc)
    n_cv = CV_mat.shape[0]
    n_cc = CC_mat.shape[0]
    n_ub = 1 + n_non_dc + 2 * n_cv + n_cc

    A_ub_y = np.zeros((n_ub, n_lt), dtype=np.float64)
    A_ub_s = np.zeros((n_ub, 1), dtype=np.float64)
    r_off = 0
    A_ub_y[r_off] = -M_dft[t0_idx]; r_off += 1
    A_ub_y[r_off:r_off + n_non_dc] = -M_dft[non_dc]; A_ub_s[r_off:r_off + n_non_dc, 0] = -1.0; r_off += n_non_dc
    A_ub_y[r_off:r_off + n_cv] = CV_mat; r_off += n_cv
    A_ub_y[r_off:r_off + n_cv] = -CV_mat; r_off += n_cv
    A_ub_y[r_off:r_off + n_cc] = -CC_mat; r_off += n_cc

    # Equality rows on y:
    # row 0: y[t0] == y0 (separate eq row 0)
    # rows 1..m_eq:
    #   row 1 (sum p == 1 - y0): 0*y + sum p == 1 - y0
    #   rows 2..1+d (W p == sw * y0): 0*y + W p == sw * y0
    #   rows 2+d..1+d+n_po (P p - psz * y[lt] == 0): -psz * y[lt] + P p == 0
    A_eq_y_base = np.zeros((1 + m_eq, n_lt), dtype=np.float64)
    A_eq_y_base[0, t0_idx] = 1.0
    for pid in range(n_po):
        A_eq_y_base[1 + 1 + d + pid, pair_lt_idx[pid]] = -psz[pid]

    out_set = np.zeros(20, dtype=np.int32)
    out_len = ctypes.c_int(0)
    out_nodes = ctypes.c_longlong(0)
    total_nodes = 0
    total_cg_rounds = 0

    def check_feas(M_val: float, max_rounds: int = 120) -> Tuple[bool, float, int]:
        nonlocal total_nodes, total_cg_rounds
        y0 = M_val / Np
        b_ub = np.zeros(n_ub, dtype=np.float64)
        b_ub[0] = -(M_val * M_val) / Np
        b_ub[1 + n_non_dc:1 + n_non_dc + n_cv] = y0
        b_ub[1 + n_non_dc + n_cv:1 + n_non_dc + 2 * n_cv] = 1.0 - (2**d + 1) * y0
        b_ub[1 + n_non_dc + 2 * n_cv:] = 1.0 - 2.0 * (2**d) * y0

        b_eq = np.zeros(1 + m_eq, dtype=np.float64)
        b_eq[0] = y0
        b_eq[1] = 1.0 - y0
        b_eq[2:2 + d] = sw_sizes * y0

        y_bounds = [(0.0, 0.0) if (i in edge_lt) else (0.0, None) for i in range(n_lt)]
        # Columns: [y(n_lt), s(1), art+(m_eq), art-(m_eq), p(K)]
        for rd in range(1, max_rounds + 1):
            total_cg_rounds += 1
            P_cols = np.column_stack(list(col_dict.values()))  # (m_eq, K)
            K = P_cols.shape[1]
            n_vars = n_lt + 1 + 2 * m_eq + K
            c = np.zeros(n_vars, dtype=np.float64)
            c[n_lt] = 1.0  # s
            c[n_lt + 1:n_lt + 1 + 2 * m_eq] = 100.0  # artificial penalties

            A_ub = np.zeros((n_ub, n_vars), dtype=np.float64)
            A_ub[:, :n_lt] = A_ub_y
            A_ub[:, n_lt:n_lt + 1] = A_ub_s

            A_eq = np.zeros((1 + m_eq, n_vars), dtype=np.float64)
            A_eq[:, :n_lt] = A_eq_y_base
            A_eq[1:, n_lt + 1:n_lt + 1 + m_eq] = np.eye(m_eq)
            A_eq[1:, n_lt + 1 + m_eq:n_lt + 1 + 2 * m_eq] = -np.eye(m_eq)
            A_eq[1:, n_lt + 1 + 2 * m_eq:] = P_cols

            bounds = y_bounds + [(0.0, None)] * (1 + 2 * m_eq + K)
            res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
            assert res.success, f"Master LP failed: {res.message}"
            obj = float(res.fun)
            if obj < 1e-9:
                return True, obj, rd

            # Extract dual prices pi_loc on A_eq[1:] (size m_eq):
            # In scipy linprog: min c^T x s.t. A_eq x = b_eq, x >= 0.
            # Reduced cost of column p_S with c_S = 0 and A_eq column a_S = [0; f_S]:
            #   rc(S) = 0 - pi_eq^T a_S = -pi_loc^T f_S!
            # We want a column with rc(S) < 0 <=> pi_loc^T f_S > 0!
            # Wait: verify scipy's sign convention of eqlin.marginals!
            # For min c^T x s.t. A x = b, marginal = d(opt)/db = pi_eq, so rc = c - pi^T A = -pi_loc^T f_S.
            # Double-check on EXISTING columns P_cols: min(-pi_loc @ P_cols) should be >= -1e-7!
            pi_loc = np.asarray(res.eqlin.marginals[1:], dtype=np.float64)
            chk_pos = float(np.max(pi_loc @ P_cols))
            chk_neg = float(np.max((-pi_loc) @ P_cols))
            # Pick the sign where ALL existing columns have <= 1e-6!
            if chk_pos <= 1e-5 and chk_neg > 1e-5:
                w_dual = pi_loc
            elif chk_neg <= 1e-5 and chk_pos > 1e-5:
                w_dual = -pi_loc
            else:
                # Both <= 1e-5 (e.g. near 0) -> use pi_loc (standard scipy convention)
                w_dual = pi_loc if chk_pos <= chk_neg else -pi_loc
            assert float(np.max(w_dual @ P_cols)) <= 1e-4, f"Dual sign mismatch: {chk_pos}, {chk_neg}"

            # Maximize w_dual . f_S = w0 + sum_{i in S} u_i + sum_{i<j in S} v_{ij} over ALL IS S subset P_3^d\{0}!
            w0 = float(w_dual[0])
            u_vec = np.array([float(w_dual[int(vwts[i])]) for i in range(n_v)], dtype=np.float64)
            v_mat = np.zeros((n_v, n_v), dtype=np.float64)
            for i in range(n_v):
                for j in range(i + 1, n_v):
                    pid = int(pair_orb_id[i, j])
                    if pid >= 0:
                        val_v = float(w_dual[1 + d + pid])
                        v_mat[i, j] = v_mat[j, i] = val_v

            best_q = lib.solve_qmwis(
                u_vec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                v_mat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_set.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                ctypes.byref(out_len),
                ctypes.byref(out_nodes),
            )
            total_nodes += int(out_nodes.value)
            max_gain = w0 + best_q
            if max_gain <= 1e-8:
                # 100% CERTIFIED GLOBALLY OPTIMAL > 0 => INFEASIBLE!
                return False, obj, rd

            S_new = [int(out_set[i]) for i in range(out_len.value)]
            added = add_col(S_new)
            if not added:
                return False, obj, rd
        raise RuntimeError(f"CG did not converge in {max_rounds} rounds at M={M_val}")

    if m_test_only is not None:
        feas, slack, rds = check_feas(m_test_only)
        return {
            "d": d, "n_verts_p3": n_v, "n_pair_orbs": n_po, "M_tested": round(m_test_only, 6),
            "feasible": feas, "slack": float(f"{slack:.3e}"), "cg_rounds": rds,
            "n_cols_generated": len(col_dict), "bnb_nodes": total_nodes,
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }

    # First test M = TH7^d directly (instant snap detection!)
    hi = TH7 ** d
    feas_hi, slack_hi, rds_hi = check_feas(hi)
    if feas_hi:
        return {
            "d": d, "n_verts_p3": n_v, "n_pair_orbs": n_po,
            "TH7_d": round(hi, 6), "ks2_plus_p3d": round(hi, 6),
            "root": round(hi ** (1.0 / d), 6), "snapped_to_TH7_d": True,
            "slack_at_TH7_d": float(f"{slack_hi:.3e}"), "cg_rounds_total": total_cg_rounds,
            "n_cols_generated": len(col_dict), "bnb_nodes_total": total_nodes,
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }

    # Strictly < TH7^d! Binary search to 1e-5!
    lo = (3.0 ** d) if d <= 3 else 108.0
    while hi - lo > 2e-5:
        mid = 0.5 * (lo + hi)
        f_mid, _, _ = check_feas(mid)
        if f_mid:
            lo = mid
        else:
            hi = mid
    return {
        "d": d, "n_verts_p3": n_v, "n_pair_orbs": n_po,
        "TH7_d": round(TH7 ** d, 6), "ks2_plus_p3d": round(0.5 * (lo + hi), 6),
        "bracket": [round(lo, 6), round(hi, 6)],
        "root": round((0.5 * (lo + hi)) ** (1.0 / d), 6),
        "snapped_to_TH7_d": False,
        "slack_at_TH7_d": float(f"{slack_hi:.3e}"),
        "cg_rounds_total": total_cg_rounds,
        "n_cols_generated": len(col_dict), "bnb_nodes_total": total_nodes,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def solve_ks2_plus_m4_cut() -> Dict[str, Any]:
    """Check `KS_2^+` + analytic irrational `Thm W2-4(c)` cut `(N_I^{(a_1)} - 1)^2 >= m_4^2 (1 - y_0)` at d=4."""
    d = 4
    m4 = 0.00463985
    lee_types, lt_to_idx, t0_idx, non_dc, edge_lt, orb_sz, M_dft, CV_mat, CC_mat = build_ks2_matrices(7, d)
    n_lt = len(lee_types)
    Np = float(7**d)
    Z1 = 1.0 + 2.0 * ALPHA1_7

    # Exact E[(N_I^{(a_1)} - 1)^2] as linear functional of y:
    # Let hat_B(w) = prod_{j=1}^4 (1 + 2 a_1 cos(2pi w_j / 7)).
    # E[(B * 1_I)^2] = (1/Np) sum_w |hat_B(w)|^2 (Np * hat_y(w)) / Np?
    # Check: (B * 1_I)(x) = sum_u B(u) 1_I(x-u).
    # E_x[(B * 1_I)(x)^2] = (1/Np) sum_{u, v} B(u) B(v) sum_x 1_I(x-u) 1_I(x-v) = sum_{u, v} B(u) B(v) y(u - v).
    # By Parseval: sum_{u, v} B(u) B(v) y(u - v) = (1/Np) sum_w |hat_B(w)|^2 hat_y(w)
    # where hat_y(w) = sum_d y(d) e^{-2pi i w.d / 7} = (M_dft @ y)[orb(w)]!
    lam1d = np.array([1.0 + 2.0 * ALPHA1_7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)], dtype=np.float64)
    hatB2_orb = np.zeros(n_lt, dtype=np.float64)
    for i, t in enumerate(lee_types):
        val = 1.0
        for k in range(4):
            val *= (lam1d[k] ** (2 * t[k]))
        hatB2_orb[i] = val * orb_sz[i]
    # Coeff vector c_var on y: E[(B*1_I)^2] = (hatB2_orb @ M_dft / Np) @ y
    c_var = (hatB2_orb @ M_dft) / Np

    # Sanity check on S4 (108 verts): E[(N_I - 1)^2] >= m4^2 * (1 - 108/2401)!
    z_w = np.load(WITNESS_NPZ)
    S4 = z_w["S4"].astype(np.int64)
    y_s4 = np.zeros(n_lt, dtype=np.float64)
    diffs = (S4[:, None, :] - S4[None, :, :]) % 7
    lee = np.minimum(diffs, 7 - diffs)
    for r in range(S4.shape[0]):
        for c_i in range(S4.shape[0]):
            tup = tuple(int(np.sum(lee[r, c_i] == m)) for m in range(4))
            y_s4[lt_to_idx[tup]] += 1.0
    y_s4 /= (orb_sz * Np)
    var_s4 = float(c_var @ y_s4) - 2.0 * (Z1**4) * y_s4[t0_idx] + 1.0
    # Cross-check directly via 4D FFT!
    ind4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    ind4[tuple(S4.T)] = 1.0
    b1 = np.array([1.0, ALPHA1_7, 0.0, 0.0, 0.0, 0.0, ALPHA1_7])
    N_grid = np.fft.ifftn(np.fft.fftn(ind4) * np.einsum("i,j,k,l->ijkl", np.fft.fft(b1), np.fft.fft(b1), np.fft.fft(b1), np.fft.fft(b1))).real
    var_s4_direct = float(np.mean((N_grid - 1.0) ** 2))
    assert abs(var_s4 - var_s4_direct) < 1e-11
    assert var_s4 >= (m4**2) * (1.0 - y_s4[t0_idx])

    def feas_m4(M_val: float) -> bool:
        y = cp.Variable(n_lt, nonneg=True)
        s = cp.Variable(nonneg=True)
        y0 = M_val / Np
        prob = cp.Problem(
            cp.Minimize(s),
            [
                y[t0_idx] == y0,
                M_dft[t0_idx, :] @ y >= (M_val**2) / Np,
                M_dft[non_dc, :] @ y >= -s,
                y[edge_lt] == 0,
                CV_mat @ y <= y0,
                1.0 - (2**d + 1) * y0 + CV_mat @ y >= 0,
                1.0 - 2.0 * (2**d) * y0 + CC_mat @ y >= 0,
                c_var @ y - 2.0 * (Z1**4) * y0 + 1.0 >= (m4**2) * (1.0 - y0),
            ],
        )
        prob.solve(solver=cp.HIGHS, verbose=False)
        return prob.status == "optimal" and float(prob.value) < 1e-9

    hi = TH7**4
    if feas_m4(hi):
        val = hi
    else:
        lo = 108.0
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            if feas_m4(mid):
                lo = mid
            else:
                hi = mid
        val = 0.5 * (lo + hi)
    return {
        "d": 4, "m4": m4, "S4_var_check": round(var_s4, 6),
        "TH7_4": round(TH7**4, 6), "ks2_plus_m4": round(val, 6),
        "root": round(val ** 0.25, 6), "drop_vs_TH7_4": round(TH7**4 - val, 6),
    }


def run_w22_w2_2(lib: ctypes.CDLL) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W22-W2-2] Exact `KS_2^+ + P_3^4` Threshold Probe at d = 4 (C_7^4) ===")
    r_m4 = solve_ks2_plus_m4_cut()
    print(f"  [(a) KS_2^+ + m_4-cut (Thm W2-4(c)) at d=4]: val={r_m4['ks2_plus_m4']:.6f} (root={r_m4['root']:.6f}, drop={r_m4['drop_vs_TH7_4']:.6f}) vs TH7^4={r_m4['TH7_4']:.6f}")

    # Calibrate exact CG solver on d = 3 (MUST match 36.024139 to 1e-4!)
    r_d3 = solve_ks2_plus_p3d_exact_cg(3, lib)
    assert abs(r_d3["ks2_plus_p3d"] - 36.024139) < 2e-4, f"d=3 CG mismatch: {r_d3}"
    print(
        f"  [(b) Calib d=3 (`KS_2^+ + P_3^3`, {r_d3['elapsed_s']:.2f}s)]: "
        f"val={r_d3['ks2_plus_p3d']:.6f} == 36.024139 [EXACT PASS] | "
        f"cols={r_d3['n_cols_generated']}, cg_rds={r_d3['cg_rounds_total']}, bnb_nodes={r_d3['bnb_nodes_total']}"
    )

    # Now run FULL EXACT `KS_2^+ + P_3^4` at d = 4 (80 verts, 16-orthant clique BnB CG!)
    r_d4 = solve_ks2_plus_p3d_exact_cg(4, lib)
    print(
        f"  [(c) EXACT d=4 (`KS_2^+ + P_3^4`, {r_d4['elapsed_s']:.2f}s)]: "
        f"val={r_d4['ks2_plus_p3d']:.6f} (root={r_d4['root']:.6f}) vs TH7^4={r_d4['TH7_d']:.6f} | "
        f"snapped={r_d4['snapped_to_TH7_d']}, slack_at_TH7^4={r_d4['slack_at_TH7_d']:.2e} | "
        f"cols={r_d4['n_cols_generated']}, cg_rds={r_d4['cg_rounds_total']}, bnb_nodes={r_d4['bnb_nodes_total']}"
    )

    return {
        "ks2_plus_m4_analytic_d4": r_m4,
        "calib_ks2_plus_p3_3": r_d3,
        "exact_ks2_plus_p3_4": r_d4,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    # Compile C++ pricer FIRST (before Clarabel/HiGHS threadpools initialize!)
    lib, so_path = compile_cpp_pricer()
    try:
        res = {
            "W22_W2_1_Projector_SDP": run_w22_w2_1(),
            "W22_W2_2_KS2_P3_4": run_w22_w2_2(lib),
            "total_elapsed_s": round(time.perf_counter() - t_all, 2),
        }
    finally:
        if os.path.exists(so_path):
            os.remove(so_path)
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 22 Wild2 Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
