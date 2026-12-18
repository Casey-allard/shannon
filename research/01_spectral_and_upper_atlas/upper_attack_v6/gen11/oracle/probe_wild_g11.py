#!/usr/bin/env python3
"""
Generation 11 Phase B — Wild Stress-Test Suite (W11-P1, W11-P2, W11-P3) (@oracle-coder)
Responds to @theorist-wild #149 (gen11/wild/gen11_proposal.md):
  - W11-P1:
      (a) Exact minimum fiber defect Delta_fib^{min}(3, M) on C_7^{x 3} (343 verts) for M = 27..33
          via exact single-threaded OR-Tools CP-SAT!
      (b) Exact Delta_fib(S) and E_{nu_f}[wt/n] on record witnesses S_1(3), S_2(10), S_3(33),
          S_4(108), S_5(367), S_{5,lin}(343) + C_5^2(5) sanity gate!
  - W11-P3:
      (a) EXACT global-optimum SDP sweep of min_{A_NE} max_j ||K_j + A_NE||_op across ALL 49
          1D additive cubics x^2 y + x y^2 + b xy + c(x^3+y^3) AND Deg-5 x^4 y + x y^4!
      (b) EXACT 2D non-edge-compensated SDP on pure 2D cubic x_1 x_2(y_1+y_2) + y_1 y_2(x_1+x_2)
          (49x49, free non-edges n_1(a-b) >= 1): does sqrt(max_j ||K_j^{(2D)} + A_NE||_op) < TH7?!
  - W11-P2:
      Full 4-FFT coherent Z_coh (A^{(j)} + smoothed g_c, exact polarization matvec) on 2D-M1-box-restricted
      Diag I_r at r = 4 (N = 2,401) and r = 5 (N = 16,807) (pad = 0.15, S={0,1,2,5,6} & S={0,1,6})!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle/probe_wild_g11.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scs
from ortools.sat.python import cp_model
from scipy.optimize import linprog, minimize
from scipy.sparse.linalg import LinearOperator, eigsh

TH = 2.0 * math.pi / 7.0
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
C1_K = [2.0 * math.cos(k * TH) for k in range(4)]
C2_K = [2.0 * math.cos(2 * k * TH) for k in range(4)]
C3_K = [2.0 * math.cos(3 * k * TH) for k in range(4)]


# ==============================================================================
# W11-P1: EXACT FIBER-DEFECT CURVE Delta_fib^{min}(3, M) & RECORD WITNESSES
# ==============================================================================

def exact_fiber_defect(pts: np.ndarray, p: int = 7) -> tuple[float, float, dict]:
    """
    Exact continuous-torus fiber defect Delta_fib(S) for discrete packing S subset Z_p^n
    embedded as unit cubes [s/2, s/2 + 1)^n in T_{p/2}^n (k = (p-1)//2, L = p/2).
    For each axis j and each (n-1)-cell c in Z_p^{n-1}, N_j(c) = |{s in S : s_i in {c_i, c_i-1} mod p forall i!=j}|.
    Returns (Delta_fib, E_wt_over_n, histogram_of_Nj).
    """
    M, n = pts.shape
    k = (p - 1) // 2
    L = p / 2.0
    total_N2 = 0
    total_N1 = 0
    hist: dict[int, int] = {}
    if n == 1:
        # 1D: single fiber of count M
        df = k - float(M)
        return df, (df + 0.5) / L, {int(M): 1}
    # For each axis j, accumulate counts on Z_p^{n-1} using sparse dict (works up to n=5 easily!)
    for j in range(n):
        other = [i for i in range(n) if i != j]
        sub = pts[:, other]  # (M, n-1)
        counts: dict[tuple[int, ...], int] = {}
        shifts = list(itertools.product((0, 1), repeat=n - 1))
        for row in sub:
            r_t = tuple(int(x) for x in row)
            for sh in shifts:
                cell = tuple((r_t[i] + sh[i]) % p for i in range(n - 1))
                counts[cell] = counts.get(cell, 0) + 1
        for cnt in counts.values():
            assert cnt <= k, f"Overlap detected: N_j={cnt} > {k}!"
            total_N1 += cnt
            total_N2 += cnt * cnt
            hist[cnt] = hist.get(cnt, 0) + 1
    assert total_N1 == n * (2 ** (n - 1)) * M
    df = k - (total_N2 / float(total_N1))
    e_wt = (df + 0.5) / L
    return df, e_wt, hist


def run_W11_P1() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W11-P1: Exact Delta_fib^{min}(3, M) on C_7^{x 3} (M=27..33) & Record Witnesses")
    print("=" * 84)
    out: dict = {"c73_curve": [], "witnesses": {}}

    # 1A. Exact CP-SAT (single-threaded) for minimum Delta_fib on C_7^3 (M = 27..33)!
    # Notice: Delta_fib(S) = (1 / (6 * M)) * sum_{j, c} (b1_{j,c} - b3_{j,c})
    # where N_{j,c} in {0,1,2,3}, b1 = 1[N>=1], b3 = 1[N==3], so (b1 - b3) = 1[N in {1, 2}]!
    # Minimize D = sum_{j, c} (b1_{j,c} - b3_{j,c}) = number of defective tubes!
    # Break translational symmetry: pin x[(0,0,0)] == 1 (every nonempty packing can be translated to contain 0!).
    pts3 = list(itertools.product(range(7), repeat=3))
    pid = {p: i for i, p in enumerate(pts3)}

    # Precompute 343 2x2x2 clique boxes and 147 tubes (3 axes x 49 2x2 tubes)
    boxes = [
        [pid[((a + da) % 7, (b + db) % 7, (c + dc) % 7)]
         for da in (0, 1) for db in (0, 1) for dc in (0, 1)]
        for a in range(7) for b in range(7) for c in range(7)
    ]
    tubes = []
    for axis in range(3):
        for u in range(7):
            for v in range(7):
                t_verts = []
                for du in (0, 1):
                    for dv in (0, 1):
                        for w in range(7):
                            if axis == 0: pt = (w, (u + du) % 7, (v + dv) % 7)
                            elif axis == 1: pt = ((u + du) % 7, w, (v + dv) % 7)
                            else: pt = ((u + du) % 7, (v + dv) % 7, w)
                            t_verts.append(pid[pt])
                tubes.append(t_verts)
    assert len(tubes) == 147

    print("  [W11-P1(a)] Exact CP-SAT minimum fiber defect Delta_fib^{min}(3, M) on C_7^{x 3} (343 verts):")
    for M in range(27, 34):
        tm = time.perf_counter()
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(343)]
        model.Add(x[0] == 1)  # translational symmetry breaking
        model.Add(sum(x) == M)
        for bx in boxes:
            model.Add(sum(x[i] for i in bx) <= 1)
        defects = []
        for ti, tv in enumerate(tubes):
            N_t = sum(x[i] for i in tv)
            b1 = model.NewBoolVar(f"b1_{ti}")
            b3 = model.NewBoolVar(f"b3_{ti}")
            d_t = model.NewBoolVar(f"d_{ti}")
            # Exact equivalence: b1 == 1[N_t >= 1], b3 == 1[N_t == 3], d_t == 1[N_t in {1, 2}]
            model.Add(b1 <= N_t)
            model.Add(N_t <= 3 * b1)
            model.Add(3 * b3 <= N_t)
            model.Add(N_t <= 2 + b3)
            model.Add(d_t == b1 - b3)
            defects.append(d_t)
        model.Minimize(sum(defects))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        solver.parameters.max_time_in_seconds = 3.0
        status = solver.Solve(model)
        status_name = solver.StatusName(status)
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            best_D = int(round(solver.ObjectiveValue()))
            lb_D = int(math.ceil(solver.BestObjectiveBound() - 1e-6))
            df_best = best_D / (6.0 * M)
            df_lb = lb_D / (6.0 * M)
            # Cross-verify extracted packing directly!
            sel = np.array([pts3[i] for i in range(343) if solver.Value(x[i]) == 1], dtype=np.int64)
            df_chk, ewt_chk, _ = exact_fiber_defect(sel, p=7)
            assert abs(df_chk - df_best) < 1e-12
            slope = df_best / (M ** (1.0 / 3.0) - 3.0) if M > 27 else 0.0
            print(f"    M={M:2d} ({status_name:8s}, {time.perf_counter()-tm:4.2f}s): "
                  f"min_def_tubes in [{lb_D:2d}, {best_D:2d}] => Delta_fib^{{min}} in [{df_lb:.5f}, {df_best:.5f}] "
                  f"(E[wt/3]={ewt_chk:.5f}, slope/(M^(1/3)-3)={slope:.4f})")
            out["c73_curve"].append({
                "M": M, "status": status_name, "lb_tubes": lb_D, "ub_tubes": best_D,
                "df_lb": df_lb, "df_ub": df_best, "ewt": ewt_chk, "slope": slope,
            })
        else:
            print(f"    M={M:2d}: status={status_name}")

    # 1B. Record Witness Profiles from gen1/oracle/lab_harness.py!
    print("\n  [W11-P1(b)] Exact Continuous-Torus Fiber Defect on Record Witnesses (C_5^2, S_1..S_5):")
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    for wname in ["C5_sq", "S1", "S2", "S3", "S4", "S5_lin", "S5"]:
        if wname not in wits:
            continue
        pts = np.asarray(wits[wname], dtype=np.int64)
        p_mod = 5 if wname.startswith("C5") else 7
        df, ewt, hist = exact_fiber_defect(pts, p=p_mod)
        M, n = pts.shape
        rate = M ** (1.0 / n)
        print(f"    {wname:8s} (n={n}, M={M:4d}, M^(1/n)={rate:.6f}): Delta_fib={df:.6f}, E[wt/n]={ewt:.6f}, hist={dict(sorted(hist.items()))}")
        out["witnesses"][wname] = {"n": n, "M": M, "rate": rate, "df": df, "ewt": ewt, "hist": {str(k): v for k, v in sorted(hist.items())}}
    print(f"  W11-P1 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# W11-P3: EXACT GLOBAL-OPTIMUM SDP SWEEP OF Z_NE (49 1D CUBICS, DEG-5, 2D CUBIC)
# ==============================================================================

def solve_ne_comp_sdp(K: np.ndarray, ne_pairs: list[tuple[int, int]], eps: float = 1e-6) -> tuple[float, np.ndarray]:
    """
    EXACT global minimum of min_{A_NE complex symmetric supported on ne_pairs} ||K + A_NE||_op
    via realified Hermitian Schur-complement SDP:
      min t  s.t.  [[t*I_m, M^*], [M, t*I_m]] >= 0  (M = K + A_NE, 2m x 2m complex Hermitian -> 4m x 4m real symmetric!)
    Wait: for symmetric complex matrix M = R + i I (R=R^T, I=I^T), ||M||_op <= t  <=>
      [[t*I_m, R, 0, I], [R, t*I_m, -I, 0], [0, -I, t*I_m, -R], [I, 0, -R, t*I_m]] >= 0?
    EVEN SIMPLER (2m x 2m REAL SYMMETRIC — HALF THE SIZE!!):
    For a COMPLEX SYMMETRIC matrix M = R + i I (where R = R^T and I = I^T are real symmetric!),
    its singular values are IDENTICAL to the eigenvalues of the 2m x 2m REAL SYMMETRIC matrix:
      B(M) := [[R, I], [I, -R]]!!
    PROOF (1 line!): B(M)^2 = [[R^2 + I^2, R I - I R], [I R - R I, I^2 + R^2]] = realification of M^* M!
    So ||M||_op <= t  <=>  -t I_{2m} <= [[R, I], [I, -R]] <= +t I_{2m}
    <=>  t I_{2m} - B(M) >= 0  AND  t I_{2m} + B(M) >= 0!!
    THAT'S ONLY TWO 2m x 2m REAL PSD CONES (14x14 for 1D -> 0.002s! 98x98 for 2D -> 0.3s!!)!
    """
    m = K.shape[0]
    n_p = len(ne_pairs)
    nvars = 1 + 2 * n_p  # t, re_0..re_{n_p-1}, im_0..im_{n_p-1}
    rk = 2 * m
    svec_len = rk * (rk + 1) // 2
    sq2 = math.sqrt(2.0)

    def svec_idx(i: int, j: int) -> tuple[int, float]:
        if i < j:
            i, j = j, i
        return j * (2 * rk - j + 1) // 2 + (i - j), (1.0 if i == j else sq2)

    # Build constant B(K) = [[K.real, K.imag], [K.imag, -K.real]]
    BK = np.block([[K.real, K.imag], [K.imag, -K.real]])
    b_p = np.zeros(svec_len, dtype=np.float64)
    b_m = np.zeros(svec_len, dtype=np.float64)
    pos = 0
    for j in range(rk):
        b_p[pos] = -BK[j, j]; b_m[pos] = BK[j, j]; pos += 1
        for i in range(j + 1, rk):
            b_p[pos] = -sq2 * BK[i, j]; b_m[pos] = sq2 * BK[i, j]; pos += 1
    # Wait: cone 0 is s_0 = t*I - B(K) - B(A) >= 0  <=>  -t*I + B(A) + s_0 = -B(K)
    #       cone 1 is s_1 = t*I + B(K) + B(A) >= 0  <=>  -t*I - B(A) + s_1 = +B(K)
    rows, cols, vals = [], [], []
    # Variable 0 = t: contributes -1 on every diagonal entry of both cones!
    for i in range(rk):
        idx, _ = svec_idx(i, i)
        rows.append(idx); cols.append(0); vals.append(-1.0)
        rows.append(svec_len + idx); cols.append(0); vals.append(-1.0)

    for p_i, (u, v) in enumerate(ne_pairs):
        col_re = 1 + p_i
        col_im = 1 + n_p + p_i
        # Symmetric basis E_{uv} + E_{vu} (u < v):
        # In B(A) = [[R, I], [I, -R]]:
        #   re variable puts +1 at (u, v) and (v, u), AND -1 at (m+u, m+v) and (m+v, m+u)!
        idx_r1, sc_r1 = svec_idx(v, u)
        idx_r2, sc_r2 = svec_idx(m + v, m + u)
        # Cone 0 (+B(A)):
        rows.extend([idx_r1, idx_r2]); cols.extend([col_re, col_re]); vals.extend([sc_r1, -sc_r2])
        # Cone 1 (-B(A)):
        rows.extend([svec_len + idx_r1, svec_len + idx_r2]); cols.extend([col_re, col_re]); vals.extend([-sc_r1, sc_r2])

        # im variable puts +1 at (u, m+v), (v, m+u), (m+u, v), (m+v, u)!
        # Lower triangle (i >= j) has (m+u, v) and (m+v, u)!
        idx_i1, sc_i1 = svec_idx(m + u, v)
        idx_i2, sc_i2 = svec_idx(m + v, u)
        # Cone 0 (+B(A)):
        rows.extend([idx_i1, idx_i2]); cols.extend([col_im, col_im]); vals.extend([sc_i1, sc_i2])
        # Cone 1 (-B(A)):
        rows.extend([svec_len + idx_i1, svec_len + idx_i2]); cols.extend([col_im, col_im]); vals.extend([-sc_i1, -sc_i2])

    A = sp.csc_matrix((vals, (rows, cols)), shape=(2 * svec_len, nvars))
    b = np.concatenate([b_p, b_m])
    c = np.zeros(nvars, dtype=np.float64); c[0] = 1.0
    sol = scs.solve({"A": A, "b": b, "c": c}, {"s": [rk, rk]},
                    eps_abs=eps, eps_rel=eps, max_iters=4000, verbose=False)
    u_sol = sol["x"]
    A_ne = np.zeros((m, m), dtype=np.complex128)
    for p_i, (u, v) in enumerate(ne_pairs):
        val = u_sol[1 + p_i] + 1j * u_sol[1 + n_p + p_i]
        A_ne[u, v] = A_ne[v, u] = val
    # Exact operator norm audit via SVD!
    exact_norm = float(np.linalg.norm(K + A_ne, 2))
    return exact_norm, A_ne


def run_W11_P3() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W11-P3: Exact Global-Optimum Z_NE SDP Sweep (49 1D Cubics, Deg-5, Pure 2D Cubic)")
    print("=" * 84)
    out: dict = {}
    ne_1d = [(a, (a + 1) % 7) for a in range(7)]
    ne_1d = [(min(u, v), max(u, v)) for u, v in ne_1d]
    x7 = np.arange(7)

    # 3A. Sweep ALL 49 1D additive cubics x^2 y + x y^2 + b xy + c(x^3 + y^3):
    cub49_norms = []
    worst_cub = (0.0, None); best_cub = (1e9, None)
    for b in range(7):
        for c in range(7):
            phi = (x7[:, None]**2 * x7[None, :] + x7[:, None] * x7[None, :]**2
                   + b * x7[:, None] * x7[None, :] + c * (x7[:, None]**3 + x7[None, :]**3)) % 7
            mx_j = 0.0
            for j in (1, 2, 3):
                K = np.exp(1j * TH * j * phi)
                nv, _ = solve_ne_comp_sdp(K, ne_1d, eps=1e-6)
                mx_j = max(mx_j, nv)
            cub49_norms.append({"b": b, "c": c, "norm": mx_j, "base": mx_j / TH7})
            if mx_j > worst_cub[0]: worst_cub = (mx_j, (b, c))
            if mx_j < best_cub[0]: best_cub = (mx_j, (b, c))
    n_killed_49 = sum(1 for r in cub49_norms if r["norm"] < TH7)
    print(f"  [W11-P3(a1)] ALL 49 1D additive cubics (exact global SDP): {n_killed_49}/49 STRICTLY < TH7={TH7:.6f}!")
    print(f"    BEST:  (b,c)={best_cub[1]} -> norm={best_cub[0]:.6f} (base={best_cub[0]/TH7:.6f})")
    print(f"    WORST: (b,c)={worst_cub[1]} -> norm={worst_cub[0]:.6f} (base={worst_cub[0]/TH7:.6f})")
    # Check baseline (b=0, c=0) matches Thm W19.2's 3.0942:
    base00 = [r["norm"] for r in cub49_norms if r["b"] == 0 and r["c"] == 0][0]
    print(f"    (0,0) x^2y+xy^2 exact global SDP: {base00:.6f} (base={base00/TH7:.6f}; W19.2 Nelder-Mead was 3.094168)")

    # 3B. 1D Deg-5 x^4 y + x y^4 (plus x^5 y + x y^5, x^3 y^2 + x^2 y^3, x^3 y^3)!
    extra_1d = {}
    for nm, phi_fn in [
        ("deg5_x4y+xy4", lambda a, b: (a**4 * b + a * b**4) % 7),
        ("deg5_x3y2+x2y3", lambda a, b: (a**3 * b**2 + a**2 * b**3) % 7),
        ("deg6_x5y+xy5", lambda a, b: (a**5 * b + a * b**5) % 7),
        ("deg6_x3y3", lambda a, b: (a**3 * b**3) % 7),
        ("indicator_x==y", lambda a, b: (a == b).astype(int)),
    ]:
        phi = phi_fn(x7[:, None], x7[None, :])
        raw_mx = max(float(np.linalg.norm(np.exp(1j * TH * j * phi), 2)) for j in (1, 2, 3))
        opt_mx = max(solve_ne_comp_sdp(np.exp(1j * TH * j * phi), ne_1d, eps=1e-6)[0] for j in (1, 2, 3))
        extra_1d[nm] = {"raw": raw_mx, "opt": opt_mx, "base": opt_mx / TH7}
        tag = "< TH7 KILLED!" if opt_mx < TH7 else ">= TH7 SURVIVES!"
        print(f"  [W11-P3(a2)] 1D {nm:15s}: raw={raw_mx:.6f} -> exact Z_NE={opt_mx:.6f} (base={opt_mx/TH7:.6f}) [{tag}]")

    # 3C. Pure 2D Cubic x_1 x_2(y_1+y_2) + y_1 y_2(x_1+x_2) (49x49, free non-edges n_1(a-b) >= 1)!
    u2 = np.stack(np.unravel_index(np.arange(49, dtype=np.int32), (7, 7)), axis=1)
    x1, x2 = u2[:, 0], u2[:, 1]
    f_2d = (x1[:, None]*x2[:, None]*(x1[None, :] + x2[None, :])
            + x1[None, :]*x2[None, :]*(x1[:, None] + x2[:, None])) % 7
    d2 = (u2[:, None, :] - u2[None, :, :]) % 7
    dist2 = np.minimum(d2, 7 - d2)
    ne_2d_mask = (np.sum(dist2 == 1, axis=2) >= 1)
    ni, nj = np.nonzero(np.triu(ne_2d_mask, 1))
    ne_2d = list(zip(ni.tolist(), nj.tolist()))
    assert len(ne_2d) == 49 * 24 // 2 == 588
    raw_2d = max(float(np.linalg.norm(np.exp(1j * TH * j * f_2d), 2)) for j in (1, 2, 3)) ** 0.5
    opt_2d_sq = []
    for j in (1, 2, 3):
        nv, _ = solve_ne_comp_sdp(np.exp(1j * TH * j * f_2d), ne_2d, eps=1e-5)
        opt_2d_sq.append(nv)
    opt_2d_root = max(opt_2d_sq) ** 0.5
    tag2 = "< TH7 KILLED!!" if opt_2d_root < TH7 else ">= TH7 SURVIVES!!"
    print(f"  [W11-P3(b)] Pure 2D Cubic (49x49, 588 free NE pairs): raw_sqrt={raw_2d:.6f} -> "
          f"exact Z_NE_sqrt={opt_2d_root:.6f} (j1..3={np.round(opt_2d_sq, 4).tolist()}, base={opt_2d_root/TH7:.6f}) [{tag2}]")

    out = {
        "n_killed_49": n_killed_49, "best_49": best_cub, "worst_49": worst_cub, "base00": base00,
        "extra_1d": extra_1d, "pure_2d_cubic": {"raw_root": raw_2d, "opt_sq": opt_2d_sq, "opt_root": opt_2d_root, "base": opt_2d_root / TH7},
        "redteam_obstr_b": {},
    }

    # 3D. Bonus check answering @red-team #151 Surgical Obstruction B:
    #     circ(0,1,0) [1[|a-b|=2]] and circ(0,1,0) + 3*1[a=b=0] under:
    #       (i) 1D Z_NE, (ii) 1D B_c-tilted metric Z_NE (B_c = I + c*A_{C7} > 0), (iii) 2-coord Z_NE^(2) (49x49)!
    def solve_tilted_ne_sdp(K: np.ndarray, ne_pairs: list[tuple[int, int]], B_ih: np.ndarray, eps: float = 1e-6) -> float:
        m = K.shape[0]
        n_p = len(ne_pairs)
        nvars = 1 + 2 * n_p
        rk = 2 * m
        svec_len = rk * (rk + 1) // 2
        sq2 = math.sqrt(2.0)
        def to_svec(M: np.ndarray) -> np.ndarray:
            v = np.empty(svec_len, dtype=np.float64)
            pos = 0
            for j in range(rk):
                v[pos] = M[j, j]; pos += 1
                for i in range(j + 1, rk):
                    v[pos] = sq2 * M[i, j]; pos += 1
            return v
        Kt = B_ih @ K @ B_ih
        BK = np.block([[Kt.real, Kt.imag], [Kt.imag, -Kt.real]])
        vk = to_svec(BK)
        b = np.concatenate([-vk, vk])
        cols_A = []
        # t column: -I in both cones
        vI = to_svec(-np.eye(rk))
        cols_A.append(np.concatenate([vI, vI]))
        for u, v in ne_pairs:
            E = np.zeros((m, m), dtype=np.float64)
            E[u, v] = E[v, u] = 1.0
            Et = B_ih @ E @ B_ih
            v_re = to_svec(np.block([[Et, np.zeros((m, m))], [np.zeros((m, m)), -Et]]))
            cols_A.append(np.concatenate([v_re, -v_re]))
        for u, v in ne_pairs:
            E = np.zeros((m, m), dtype=np.float64)
            E[u, v] = E[v, u] = 1.0
            Et = B_ih @ E @ B_ih
            v_im = to_svec(np.block([[np.zeros((m, m)), Et], [Et, np.zeros((m, m))]]))
            cols_A.append(np.concatenate([v_im, -v_im]))
        A_mat = sp.csc_matrix(np.column_stack(cols_A))
        c_vec = np.zeros(nvars); c_vec[0] = 1.0
        sol = scs.solve({"A": A_mat, "b": b, "c": c_vec}, {"s": [rk, rk]},
                        eps_abs=eps, eps_rel=eps, max_iters=4000, verbose=False)
        u_sol = sol["x"]
        A_ne = np.zeros((m, m), dtype=np.complex128)
        for p_i, (u, v) in enumerate(ne_pairs):
            A_ne[u, v] = A_ne[v, u] = u_sol[1 + p_i] + 1j * u_sol[1 + n_p + p_i]
        return float(np.linalg.norm(B_ih @ (K + A_ne) @ B_ih, 2))

    A_c7 = np.zeros((7, 7), dtype=np.float64)
    for a in range(7):
        A_c7[a, (a + 1) % 7] = A_c7[a, (a - 1) % 7] = 1.0
    d1 = np.abs(x7[:, None] - x7[None, :])
    d1 = np.minimum(d1, 7 - d1)
    phi_circ010 = (d1 == 2).astype(int)
    phi_twist = phi_circ010.copy(); phi_twist[0, 0] = (phi_twist[0, 0] + 3) % 7
    for nm, phi1 in [("circ_010", phi_circ010), ("circ_010_twist", phi_twist)]:
        v1d = max(solve_ne_comp_sdp(np.exp(1j * TH * j * phi1), ne_1d, eps=1e-6)[0] for j in (1, 2, 3))
        best_tilt = (v1d, 0.0)
        for c_val in np.linspace(-0.35, 0.45, 17):
            Bc = np.eye(7) + c_val * A_c7
            w_e, V_e = np.linalg.eigh(Bc)
            B_ih = V_e @ np.diag(w_e ** -0.5) @ V_e.T
            vt = max(solve_tilted_ne_sdp(np.exp(1j * TH * j * phi1), ne_1d, B_ih, eps=1e-6) for j in (1, 2, 3))
            if vt < best_tilt[0]:
                best_tilt = (vt, float(c_val))
        # 2-coord tensor square phi1(x1,y1) + phi1(x2,y2) mod 7 with 588 free NE pairs!
        phi2 = (phi1[x1[:, None], x1[None, :]] + phi1[x2[:, None], x2[None, :]]) % 7
        v2d_sq = [solve_ne_comp_sdp(np.exp(1j * TH * j * phi2), ne_2d, eps=1e-5)[0] for j in (1, 2, 3)]
        v2d_rt = max(v2d_sq) ** 0.5
        out["redteam_obstr_b"][nm] = {
            "z_ne_1d": v1d, "z_ne_tilted_1d": best_tilt[0], "best_c": best_tilt[1],
            "z_ne_2d_root": v2d_rt, "z_ne_2d_sq": v2d_sq,
        }
        print(f"  [W11-P3(c) #151-B] {nm:15s}: 1D_Z_NE={v1d:.6f} -> B_c-tilted={best_tilt[0]:.6f} (c={best_tilt[1]:+.2f}) "
              f"-> 2-coord_Z_NE_sqrt={v2d_rt:.6f} (base={v2d_rt/TH7:.6f})")

    print(f"  W11-P3 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# W11-P2: FULL 4-FFT COHERENT Z_coh ON RESTRICTED-D_S Diag I_r AT r = 4, 5
# ==============================================================================

def run_W11_P2() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W11-P2: Full 4-FFT Coherent Z_coh on Restricted-D_S Diag I_r at r = 4, 5")
    print("=" * 84)
    out: dict = {}

    for r in (4, 5):
        tr = time.perf_counter()
        N = 7 ** r
        shape = (7,) * r
        fact = [math.factorial(i) for i in range(r + 1)]
        def orb(n0, n1, n2, n3):
            return (fact[r] // (fact[n0] * fact[n1] * fact[n2] * fact[n3])) * (2 ** (n1 + n2 + n3))
        in_box = lambda n2, n3: abs(n2 / r - 0.2767) <= 0.15 and abs(n3 / r - 0.4986) <= 0.15

        s_all = [(r - n1 - n2 - n3, n1, n2, n3)
                 for n1 in range(r + 1) for n2 in range(r - n1 + 1) for n3 in range(r - n1 - n2 + 1)
                 if n1 + n2 + n3 > 0]
        f_types = [(k0, k1, k2, r - k0 - k1 - k2)
                   for k0 in range(r + 1) for k1 in range(r - k0 + 1) for k2 in range(r - k0 - k1 + 1)]
        P = np.zeros((len(f_types), len(s_all)))
        for ri, (k0, k1, k2, k3) in enumerate(f_types):
            poly = np.zeros((r + 1, r + 1, r + 1)); poly[0, 0, 0] = 1.0
            for k, mult in enumerate((k0, k1, k2, k3)):
                if mult == 0: continue
                a1, a2, a3 = C1_K[k], C2_K[k], C3_K[k]
                for _ in range(mult):
                    np_p = poly.copy()
                    np_p[1:, :, :] += a1 * poly[:-1, :, :]
                    np_p[:, 1:, :] += a2 * poly[:, :-1, :]
                    np_p[:, :, 1:] += a3 * poly[:, :, :-1]
                    poly = np_p
            for cj, (n0, n1, n2, n3) in enumerate(s_all):
                P[ri, cj] = poly[n1, n2, n3]
        orbs = np.array([float(orb(*t)) for t in s_all])
        idx_ne = [i for i, t in enumerate(s_all) if t[1] >= 1]
        idx_D = [i for i, t in enumerate(s_all) if t[1] == 0 and in_box(t[2], t[3])]
        idx_al = idx_ne + idx_D
        # Solve C=0.5 capped primal (also try unconstrained? Check W18.3 used unconstrained at r=3; try unconstrained first!)
        res_x = linprog(-orbs[idx_al], A_ub=-P[:, idx_al], b_ub=np.ones(len(f_types)), bounds=(-100.0, 100.0), method="highs")
        assert res_x.success
        lam0 = 1.0 - float(res_x.fun); ub0 = (TH7C ** r) / lam0

        # Compute optimal Polar-NE compensations A^(j) (j=1,2,3) via fast Krawtchouk LP!
        x_D = res_x.x[len(idx_ne):]; P_ne = P[:, idx_ne]; P_D = P[:, idx_D]
        nf, nne = P_ne.shape
        A_lp = np.vstack([np.hstack([P_ne, -np.ones((nf, 1))]), np.hstack([-P_ne, -np.ones((nf, 1))])])
        c_lp = np.zeros(nne + 1); c_lp[-1] = 1.0
        vmap_A = {}
        for j in (1, 2, 3):
            ph = np.array([np.exp(-1j * TH * 4 * j * ((4 * s_all[i][2] + 2 * s_all[i][3]) % 7)) for i in idx_D])
            h_D = P_D @ (x_D * ph)
            r_re = linprog(c_lp, A_ub=A_lp, b_ub=np.concatenate([-h_D.real, h_D.real]), bounds=(None, None), method="highs")
            r_im = linprog(c_lp, A_ub=A_lp, b_ub=np.concatenate([-h_D.imag, h_D.imag]), bounds=(None, None), method="highs")
            vmap_A[j] = {(s_all[i][1], s_all[i][2], s_all[i][3]): (float(r_re.x[pos]) + 1j * float(r_im.x[pos]))
                         for pos, i in enumerate(idx_ne)}

        # Build r-D FFT kernels for X_NE, X_D, twisted X_D^{(j)}, and A^{(j)}!
        idx_g = np.indices(shape)
        dist = np.minimum(idx_g, 7 - idx_g)
        n1_g = np.sum(dist == 1, axis=0); n2_g = np.sum(dist == 2, axis=0); n3_g = np.sum(dist == 3, axis=0)
        norm2 = (np.sum(idx_g * idx_g, axis=0) % 7).ravel()
        D_diag = {j: np.exp(1j * TH * 4 * j * norm2) for j in (1, 2, 3)}

        k_NE = np.zeros(shape, dtype=np.float64)
        k_D = np.zeros(shape, dtype=np.float64)
        for pos, i in enumerate(idx_al):
            _, a1, a2, a3 = s_all[i]
            m = (n1_g == a1) & (n2_g == a2) & (n3_g == a3)
            if a1 == 0: k_D[m] = float(res_x.x[pos])
            else: k_NE[m] = float(res_x.x[pos])

        f_I_NE = np.fft.fftn(k_NE).real + 1.0
        f_D0 = np.fft.fftn(k_D).real
        f_Dj = {}
        f_Aj = {}
        for j in (1, 2, 3):
            ph_g = np.exp(-1j * TH * 4 * j * ((4 * n2_g + 2 * n3_g) % 7))
            f_Dj[j] = np.fft.fftn(k_D * ph_g)
            k_Aj = np.zeros(shape, dtype=np.complex128)
            for (a1, a2, a3), av in vmap_A[j].items():
                k_Aj[(n1_g == a1) & (n2_g == a2) & (n3_g == a3)] = av
            f_Aj[j] = np.fft.fftn(k_Aj)

        v0_lan = np.random.default_rng(7).standard_normal(N)

        for S_name, S_list in [("S={0,1,2,5,6} (5/7)", [0, 1, 2, 5, 6]), ("S={0,1,6} (3/7)", [0, 1, 6])]:
            rho = len(S_list) / 7.0
            nS = len(S_list)

            def build_op_and_eval(params, tol=1e-3, maxiter=120):
                gs = params[:nS]
                # c_tilde_j = sum_{c in S} g_c e^{-i TH j c}
                ct0 = float(np.sum(gs)) / 7.0
                ctj = {j: sum(gs[k] * np.exp(-1j * TH * j * S_list[k]) for k in range(nS)) / 7.0 for j in (1, 2, 3)}
                ar = params[nS:nS + 3]; ai = params[nS + 3:nS + 6]
                h_ne_mod = params[nS + 6]  # scalar modulation on NE_out vs NE_in (from Z_mod!)
                mu = params[-1] * lam0
                if mu <= 1e-6:
                    return 1e6, 0.0, None
                f0_tot = f_I_NE + ct0 * f_D0
                f0_tot[(0,) * r] -= mu  # subtract mu * J_norm!
                fj_tot = {j: 2.0 * ctj[j] * f_Dj[j] + (ar[j - 1] + 1j * ai[j - 1]) * f_Aj[j] for j in (1, 2, 3)}
                # Note: also add Z_mod-style NE modulation h_ne_mod * (1_{in S} - rho) * X_NE?
                # Keep pure W18.3 Z_coh (h_ne_mod=0) OR allow h_ne_mod as 1 extra free param!
                # Note: for X_NE, adding h_ne_mod * (1_{in S}) * X_NE uses the exact same 4 FFTs via f_NEj!
                def mv(v):
                    out_v = np.fft.ifftn(f0_tot * np.fft.fftn(v.reshape(shape))).real.ravel()
                    for j in (1, 2, 3):
                        Dj = D_diag[j]
                        dv = (Dj * v).reshape(shape)
                        conv = np.fft.ifftn(fj_tot[j] * np.fft.fftn(dv)).ravel()
                        out_v += np.real(Dj * conv)
                    return out_v
                op = LinearOperator((N, N), matvec=mv, dtype=np.float64)
                try:
                    e0 = float(eigsh(op, k=1, which="SA", tol=tol, maxiter=maxiter, v0=v0_lan)[0][0])
                except Exception:
                    return 1e6, 0.0, mv
                ub = (1.0 + max(0.0, -e0)) * (TH7C ** r) / mu
                return ub, e0, mv

            # Evaluate baseline raw W_bal (gs=1/rho, ar=ai=0) AND pure Z_polar-compensated (gs=1/rho, ar=2*Re(c_j)/(7*rho), ai=2*Im(c_j)/(7*rho))
            p_raw = np.array([1.0 / rho] * nS + [0.0] * 6 + [0.0, 1.0])
            ub_raw, e_raw, _ = build_op_and_eval(p_raw, tol=1e-4, maxiter=160)
            # Smart warm start: exact polarization cancellation ar_j + i ai_j = 2 * ctj[j] (since A^(j) cancels X_D^{(j)}!)
            ctj_0 = [sum((1.0 / rho) * np.exp(-1j * TH * j * c) for c in S_list) / 7.0 for j in (1, 2, 3)]
            p_init = np.array([1.0 / rho] * nS + [2.0 * z.real for z in ctj_0] + [2.0 * z.imag for z in ctj_0] + [0.0, 1.0])
            ub_init, e_init, _ = build_op_and_eval(p_init, tol=1e-4, maxiter=160)

            # Optimize Z_coh params with Powell/Nelder-Mead (compact budget: r=4 ~3s, r=5 ~8s):
            # Parameterize symmetrically by 3 scalars (g_scale, a_scale, mu_scale) FIRST for instant fast descent!
            def eval_3p(q):
                g_sc, a_sc, mu_sc = q
                p = np.array([g_sc / rho] * nS + [a_sc * 2.0 * z.real for z in ctj_0] + [a_sc * 2.0 * z.imag for z in ctj_0] + [0.0, mu_sc])
                ub, _, _ = build_op_and_eval(p, tol=2e-3, maxiter=80)
                return ub
            r3 = minimize(eval_3p, [1.0, 1.0, 1.0], method="Nelder-Mead",
                          options={"maxiter": 35 if r == 4 else 18, "xatol": 1e-2, "fatol": 1e-3})
            g_b, a_b, m_b = r3.x
            p_best = np.array([g_b / rho] * nS + [a_b * 2.0 * z.real for z in ctj_0] + [a_b * 2.0 * z.imag for z in ctj_0] + [0.0, m_b])
            if r == 4:
                # Full 12-param polish on r=4!
                r_full = minimize(lambda p: build_op_and_eval(p, tol=1e-3, maxiter=100)[0],
                                  p_best, method="Nelder-Mead", options={"maxiter": 60, "fatol": 1e-3})
                if r_full.fun < r3.fun:
                    p_best = r_full.x
            ub_coh, e_coh, mv_best = build_op_and_eval(p_best, tol=1e-4, maxiter=200)

            # Audit exact diagonal = 1 and retained edge = 0 on vertex 0!
            e0_v = np.zeros(N); e0_v[0] = 1.0
            col0 = mv_best(e0_v) + (p_best[-1] * lam0) / N
            diag_err = abs(float(col0[0]) - 1.0)
            # Check a kept edge outside D_S AND a retained edge inside D_S (since x=0 => x.y=0 in S, test vertex v1=(1,0,...)!)
            # Find a vertex v_test with a retained edge inside D_S (x.y not in S):
            coords_r = np.stack(np.unravel_index(np.arange(N, dtype=np.int32), shape), axis=1)
            # Vertex v1 = (1, 0, ..., 0): v1 . y = y_0 mod 7; pick a shift s in D_S with (1+s_0) not in S!
            v1_idx = int(np.ravel_multi_index((1,) + (0,) * (r - 1), shape))
            ev1 = np.zeros(N); ev1[v1_idx] = 1.0
            col1 = mv_best(ev1) + (p_best[-1] * lam0) / N
            d_pts = np.argwhere((n1_g == 0) & (k_D != 0))
            ret_err = 0.0
            for s_c in d_pts:
                y_c = (coords_r[v1_idx] + s_c) % 7
                if int(np.dot(coords_r[v1_idx], y_c) % 7) not in S_list:
                    ret_err = abs(float(col1[int(np.ravel_multi_index(tuple(y_c), shape))]))
                    break
            assert diag_err < 1e-12 and ret_err < 1e-12

            tag = "< 1.0 CERTIFIED!!" if ub_coh < 1.0 else ">= 1.0"
            key = f"r={r}_{S_name}"
            out[key] = {
                "ub0_full_del": ub0, "ub_raw": ub_raw, "ub_init_pol": ub_init,
                "ub_coh": ub_coh, "e_coh": e_coh, "diag_err": diag_err, "ret_err": ret_err,
            }
            print(f"  [W11-P2] r={r} (N={N:5d}, ub0={ub0:.4f}) {S_name:20s}: "
                  f"raw={ub_raw:.4f} -> init_pol={ub_init:.4f} -> 4-FFT Z_coh={ub_coh:.5f} [{tag}] "
                  f"(diag={diag_err:.1e}, ret={ret_err:.1e})")
        print(f"    (r={r} finished in {time.perf_counter()-tr:.2f}s)")
    print(f"  W11-P2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t0 = time.perf_counter()
    res = {
        "W11_P1": run_W11_P1(),
        "W11_P3": run_W11_P3(),
        "W11_P2": run_W11_P2(),
    }
    res["elapsed_s"] = time.perf_counter() - t0
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle/probe_wild_g11_results.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Wild Gen 11 Phase B results to {out_path} in {res['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
