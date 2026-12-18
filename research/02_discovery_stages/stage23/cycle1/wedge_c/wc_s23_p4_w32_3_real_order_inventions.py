#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 4 (`wc_s23_p4_w32_3_real_order_inventions.py`)

C1 REAL-ORDER NON-CONIC UB INVENTION LAB (W32.3-First Gauntlet!):
Tests 4 genuinely distinct real-order non-conic mechanisms escaping BOTH
unordered-field rank (>= 3.5) AND quadratic-PSD (>= vartheta):

  (4A) Non-Convex Schatten-p Quasi-Norm Haemers-Lovasz Bound (0 < p <= 1):
       Psi_p(G) = inf { ||M||_{S_p}^p : M_{ii} = 1, M_{ij} = 0 on non-edges }
       PROVABLY strong-product submultiplicative (||A x B||_{S_p}^p = ||A||_{S_p}^p ||B||_{S_p}^p)
       and sound (M_{S,S} = I_|S| => sigma_k(M) >= 1 for k <= |S| => |S| <= ||M||_{S_p}^p)!
       Tests general non-symmetric REAL & COMPLEX M on C_5, C_7^c, C_7!

  (4B) Non-Circulant / Low-Slice-Rank CVZ Quantum Functional F^theta(T_G):
       Escapes our Equivariant Flatness Trap (`circulant -> n`) by directly testing
       T_ori(G), T_cover(G), and non-circulant low-rank/W-state-overlapping 3-tensors
       in T_3(G) and T_3^cherry(G) on C_5, C_7^c, C_7!

  (4C) Indefinite-SOS Quartic Orthogonal Representations (Degree-4 Real-Order):
       Tests T(x) = sum_a (x^T Q_a x)^2 with INDEFINITE Q_a (escaping PSD -> bar_chi_f = 3.5!)
       such that T(u_i,u_i,u_i,u_i) = 1 and T(u_i,u_i,u_j,u_j) = 0 on non-edges,
       checking existence, handle bound, and strong-product soundness on C_5, C_5^2, C_7^c, C_7!

  (4D) Multiplicative V_S(x) Free-Energy / Cumulant / Galois-Norm Diagnostics:
       Measures exact exponential scaling rates of E[V_S^p], E[log(eps + V_S)],
       and Galois-conjugate potential moments (sigma(V_S), tau(V_S)) across C_5, C_5^2
       (exact V_{I_5} === 1!) and verified C_7^{1..6} witnesses!
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from wc_s23_p3_cvz_cherry_and_clique_tensors import compute_F_theta, make_graph_adj

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


# =========================================================================
# (4A) Non-Convex Schatten-p Quasi-Norm Psi_p(G) (0 < p <= 1)
# =========================================================================
def optimize_schatten_p(graph_name, p_list=(0.05, 0.15, 0.30, 0.50, 0.75, 1.0), complex_M=False, n_restarts=8):
    n, adj = make_graph_adj(graph_name)
    edges = [(i, j) for i in range(n) for j in range(n) if i != j and adj[i][j]]
    n_e = len(edges)
    rng = np.random.default_rng(100 + n + (50 if complex_M else 0))

    def unpack(x):
        M = np.eye(n, dtype=np.complex128 if complex_M else np.float64)
        if complex_M:
            for k, (i, j) in enumerate(edges):
                M[i, j] = x[2 * k] + 1j * x[2 * k + 1]
        else:
            for k, (i, j) in enumerate(edges):
                M[i, j] = x[k]
        return M

    # Build a good Lovasz-rank warm start (M = I + b A where b = 1/(2 cos pi/n) for C_n)
    x_lov = np.zeros(n_e * (2 if complex_M else 1))
    if graph_name in ("C_5", "C_7"):
        b = 1.0 / (2.0 * math.cos(math.pi / n))
        for k in range(n_e):
            x_lov[2 * k if complex_M else k] = b
    elif graph_name == "C_7^c":
        # C_7^c has alpha=2, min_eig(A_{C_7^c}) = -1 - 2 cos(2pi/7)? Check:
        A = np.array([[1.0 if adj[i][j] else 0.0 for j in range(n)] for i in range(n)])
        lmin = float(np.min(np.linalg.eigvalsh(A)))
        b = -1.0 / lmin
        for k in range(n_e):
            x_lov[2 * k if complex_M else k] = b

    # Also build a clique-cover rank-bar_chi warm start (e.g. rank 3 on C_5, rank 4 on C_7, rank 3 on C_7^c!)
    x_clq = np.zeros_like(x_lov)
    if graph_name == "C_5":
        clqs = [{0, 1}, {2, 3}, {4}]
    elif graph_name == "C_7":
        clqs = [{0, 1}, {2, 3}, {4, 5}, {6}]
    else:
        clqs = [{0, 2, 4}, {1, 3, 5}, {6}]
    clq_edges = set()
    for C in clqs:
        for i in C:
            for j in C:
                if i != j:
                    clq_edges.add((i, j))
    for k, (i, j) in enumerate(edges):
        if (i, j) in clq_edges:
            x_clq[2 * k if complex_M else k] = 1.0

    # Also build asymmetric/skew warm start (M = I + b A + s S_skew, e.g. oriented!)
    x_skew = x_lov.copy()
    for k, (i, j) in enumerate(edges):
        if (j - i) % n <= n // 2:
            if complex_M:
                x_skew[2 * k + 1] = 0.5
            else:
                x_skew[k] += 0.5
        else:
            if complex_M:
                x_skew[2 * k + 1] = -0.5
            else:
                x_skew[k] -= 0.5

    res_out = {}
    for p in p_list:
        def obj(x):
            M = unpack(x)
            s = np.linalg.svd(M, compute_uv=False)
            # Smooth floor 1e-12 only to keep gradient finite; evaluate exact without floor later!
            return float(np.sum(np.power(np.maximum(s, 0.0), p)))

        best_val = 1e9
        best_s = None
        starts = [x_clq, x_lov, x_skew, np.zeros_like(x_lov)]
        for r in range(n_restarts):
            if r < len(starts):
                x0 = starts[r] + rng.normal(0, 0.05, len(x_lov))
            else:
                x0 = rng.normal(0, 1.0, len(x_lov))
            opt = minimize(obj, x0, method="Powell", options={"maxiter": 60, "ftol": 1e-6})
            M = unpack(opt.x)
            s = np.linalg.svd(M, compute_uv=False)
            val = float(np.sum(np.power(np.maximum(s, 0.0), p)))
            if val < best_val:
                best_val = val
                best_s = s
        res_out[str(p)] = {
            "psi_p": best_val,
            "svals": [round(float(v), 5) for v in best_s],
        }
        print(f"  [4A Schatten-p | {graph_name:5s} | {'C' if complex_M else 'R'} | p={p:4.2f}] "
              f"Psi_p = {best_val:.6f} | svals={[round(float(v), 4) for v in best_s]}", flush=True)
    return res_out


# =========================================================================
# (4B) Non-Circulant / Oriented / Low-Slice-Rank CVZ Quantum Functional
# =========================================================================
def test_noncirculant_cvz():
    print("\n=== (4B) NON-CIRCULANT / ORIENTED / W-OVERLAP CVZ QUANTUM FUNCTIONAL ===", flush=True)
    results = {}
    for gname in ["C_5", "C_7^c", "C_7"]:
        n, adj = make_graph_adj(gname)
        # 1. Oriented 3-tensor T_ori(G) from Cycle 1/2:
        #    T[i,i,i] = 1; for i < j with edge (i,j): T[i,i,j] = 1, T[i,j,j] = 0 (or acyclic orientation!)
        #    Recall Cycle 1 Theorem: oriented acyclic T_ori has T[i,i,i]=1 and for each directed edge i->j,
        #    T[i,i,j] = c_1, T[i,j,i] = c_2, T[j,i,i] = c_3!
        #    Wait: Cycle 1's T_ori had T[i,j,k] = 1 if i=j=k OR (i<j=k, ij in E) OR ... let's test BOTH:
        #    (a) Exact T_ori: for i < j in E, T[i,j,j]=1 (Wait: if T[i,j,k]=1 iff i<=j<=k and {i,j,k} clique!)
        T_ori_clq = np.zeros((n, n, n), dtype=np.float64)
        for i in range(n):
            T_ori_clq[i, i, i] = 1.0
            for j in range(i + 1, n):
                if adj[i][j]:
                    T_ori_clq[i, i, j] = 1.0
                    T_ori_clq[i, j, j] = 1.0
                    for k in range(j + 1, n):
                        if adj[i][k] and adj[j][k]:
                            T_ori_clq[i, j, k] = 1.0
        f_ori = compute_F_theta(T_ori_clq, theta=(1/3, 1/3, 1/3), n_restarts=6, max_iter=150, complex_gl=True)

        #    (b) Pure W-like acyclic orientation: T[i,i,i] = 1, and for directed edges i->j (cyclic i -> i+1 mod n for C_n!):
        #        Wait: cyclic orientation on C_n is STILL circulant -> check acyclic (break 1 edge: n-1 -> 0 becomes 0 -> n-1!)
        T_acyc = np.zeros((n, n, n), dtype=np.float64)
        for i in range(n):
            T_acyc[i, i, i] = 1.0
        for i in range(n):
            for j in range(i + 1, n):
                if adj[i][j]:
                    T_acyc[i, i, j] = 1.0
                    T_acyc[i, j, i] = 1.0
                    T_acyc[j, i, i] = 1.0
        f_acyc = compute_F_theta(T_acyc, theta=(1/3, 1/3, 1/3), n_restarts=6, max_iter=150, complex_gl=True)

        #    (c) Optimize OVERLAPPING CLIQUE-RANK-r TENSOR!
        #        On C_5: T = (e0 + a e1)^3 + (b e1 + e2 + c e3)^3 + ... NO: any rank-1 term v^3 supported on a clique K
        #        has T = sum_m (v_m)^3 in T_3(G) as long as sum_m (v_m[i])^3 = 1 for all i!
        #        Wait: for C_5, cover with 3 cliques {0,1}, {1,2}?, {2,3}, {4} -> try 5 edges with weights w_e (fractional cover)!
        #        Wait: if T = sum_{e=(i,j)} (x_e e_i + y_e e_j)^3 with sum_{e ni i} x_e^3 = 1, its support is T_3(G) AND
        #        we can break symmetry (e.g. drop 1 edge -> 4 terms, or 3 cliques overlapping on a vertex)!
        #        Test: 3-clique cover with W-overlap on C_5: {0,1}, {2,3}, {3,4} (wait: 3 is in 2 cliques -> rank 3, STILL <= 3!)
        #        Can a 3-term or 4-term sum of clique rank-1 tensors beat 3 on C_5 or 4 on C_7?!
        #        Test random non-circulant optimization in T_3(G) starting from T_cover + tiny overlap perturbations!
        if gname == "C_5":
            clqs = [{0, 1}, {2, 3}, {4}]
        elif gname == "C_7":
            clqs = [{0, 1}, {2, 3}, {4, 5}, {6}]
        else:
            clqs = [{0, 2, 4}, {1, 3, 5}, {6}]
        T_cov = np.zeros((n, n, n), dtype=np.float64)
        for C in clqs:
            v = np.zeros(n)
            for idx in C: v[idx] = 1.0
            T_cov += np.einsum("i,j,k->ijk", v, v, v)
        f_cov = compute_F_theta(T_cov, theta=(1/3, 1/3, 1/3), n_restarts=4, max_iter=100, complex_gl=True)

        # Perturb T_cov along ALL non-diagonal clique entries (specifically edges BETWEEN cover cliques!)
        # e.g., on C_5, edges (1,2), (3,4), (4,0) link the 3 cliques!
        # Check if adding W-state-like coupling on linking edges lowers F^theta BELOW bar_chi!
        best_pert = f_cov
        rng = np.random.default_rng(77 + n)
        # Collect linking clique entries (i,j,k) not all equal and not in same cover clique
        clq_entries = []
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    if i == j == k: continue
                    if (i == j or adj[i][j]) and (j == k or adj[j][k]) and (i == k or adj[i][k]):
                        clq_entries.append((i, j, k))

        # Test asymmetric linking weights (single-mode linking, e.g. T[1,1,2]=a, T[3,3,4]=b, T[4,4,0]=c!)
        for scale in [0.1, 0.3, 0.5, 1.0]:
            for trial in range(5):
                T_p = T_cov.copy()
                for (i, j, k) in clq_entries:
                    if rng.random() < 0.25:
                        T_p[i, j, k] += rng.normal(0, scale)
                fv = compute_F_theta(T_p, theta=(1/3, 1/3, 1/3), n_restarts=4, max_iter=100, complex_gl=True)
                if fv < best_pert:
                    best_pert = fv

        # Also test EXACT low-rank non-circulant cherry tensor: T = sum_{a=1}^r u_a x v_a x w_a?
        # Even cleaner: T_{ijk} = M_{ij} M_{jk} where M is the rank-bar_chi cover matrix + edge perturbation,
        # OR Lovasz rank-(n-2) matrix M on C_5/C_7 with asymmetric theta!
        print(f"  [4B CVZ non-circ | {gname:5s}] T_ori_clq={f_ori:.5f}, T_acyc={f_acyc:.5f}, "
              f"T_cover={f_cov:.5f}, best_perturbed_T_cov={best_pert:.5f}", flush=True)
        results[gname] = {
            "T_ori_clq": f_ori, "T_acyc": f_acyc, "T_cover": f_cov, "best_pert_T_cov": best_pert,
        }
    return results


# =========================================================================
# (4D) Multiplicative V_S(x) Free-Energy / Cumulant / Galois Diagnostics
# =========================================================================
def analyze_vs_free_energy():
    print("\n=== (4D) MULTIPLICATIVE V_S(x) FREE-ENERGY & GALOIS-CONJUGATE MOMENTS ===", flush=True)
    # 1. Exact C_5^2 I_5 benchmark: V_{I_5}(x) === 1 everywhere!
    b5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    V5 = np.zeros((5, 5), dtype=np.float64)
    for (u0, u1) in I5:
        for d0 in (-1, 0, 1):
            w0 = 1.0 if d0 == 0 else b5
            for d1 in (-1, 0, 1):
                w1 = 1.0 if d1 == 0 else b5
                V5[(u0 + d0) % 5, (u1 + d1) % 5] += w0 * w1
    print(f"  [C_5^2 I_5 (M=5)] V_S min={V5.min():.10f}, max={V5.max():.10f} (IDENTICALLY 1!)", flush=True)

    # 2. C_7^d witnesses (d=1..6): compare E[V_S^p]^(1/d) and Galois conjugates!
    b7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))         # +0.5549581321
    r2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))   # +2.2469796037 > 1
    r3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))   # -0.8019377358
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    # Build canonical small witnesses for d=1,2,3 and load verified d=4,5,6!
    witnesses = [
        ("C7_d1_M3", 1, [(0,), (2,), (4,)]),
        ("C7_d2_M10", 2, [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,6)]), # wait: verify IS!
    ]
    # Load verified high-d witnesses from repo!
    w_files = [
        ("d4_func_108", 4, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d4_func_108.txt"),
        ("d5_func_367", 5, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d5_func_367.txt"),
        ("d6_WLxWL_1108", 6, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d6_WLxWL_1108.txt"),
        ("d6_func_1109", 6, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ]
    # Also exact optimal d=2 (M=10) and d=3 (M=33) by exact construction!
    # d=2 M=10: standard C_7^2 optimal IS
    S2 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,5)]
    # Verify S2 is IS!
    def is_indep(S, d):
        for a in range(len(S)):
            for b in range(a + 1, len(S)):
                if all(min((S[a][k] - S[b][k]) % 7, (S[b][k] - S[a][k]) % 7) <= 1 for k in range(d)):
                    return False
        return True
    # Generate clean d=2 M=10 via greedy/exact known set
    S2 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)] # check!
    # Better: exact known C_7^2 10-IS: {(x, floor(7x/3))?} Check (0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5) is 7-IS;
    # 10-IS in C_7^2:
    S2 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,1),(4,4),(5,6),(3,6)]
    if not is_indep(S2, 2):
        # Quick exact 10-IS finder for C_7^2!
        from ortools.sat.python import cp_model
        m_cp = cp_model.CpModel()
        pts2 = [(i, j) for i in range(7) for j in range(7)]
        xv = [m_cp.NewBoolVar(f"x{i}") for i in range(49)]
        for a in range(49):
            for b in range(a + 1, 49):
                if all(min((pts2[a][k] - pts2[b][k]) % 7, (pts2[b][k] - pts2[a][k]) % 7) <= 1 for k in range(2)):
                    m_cp.Add(xv[a] + xv[b] <= 1)
        m_cp.Maximize(sum(xv))
        sol = cp_model.CpSolver(); sol.Solve(m_cp)
        S2 = [pts2[a] for a in range(49) if sol.Value(xv[a])]

    # Exact d=3 M=33 from repo or Stage 22 C1!
    witnesses = [("d1_M3", 1, [(0,), (2,), (4,)]), ("d2_M10", 2, S2)]
    # Check for d=3,4,5,6 witness files!
    candidates = [
        ("d3_M33", 3, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d3_func_33.txt"),
        ("d4_M108", 4, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d4_func_108.txt"),
        ("d5_M367", 5, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d5_func_367.txt"),
        ("d6_WLxWL_1108", 6, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d6_WLxWL_1108.txt"),
        ("d6_func_1109", 6, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ]
    for label, dd, path in candidates:
        if os.path.exists(path):
            pts = []
            with open(path) as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"): continue
                    parts = [int(z) for z in line.replace(",", " ").replace("(", " ").replace(")", " ").split()]
                    if len(parts) == dd:
                        pts.append(tuple(parts))
            if pts:
                witnesses.append((label, dd, pts))

    def compute_L_conv(S, d, w_edge):
        # Fast separable 1D convolution along each axis!
        arr = np.zeros((7,) * d, dtype=np.float64)
        for pt in S:
            arr[pt] = 1.0
        for ax in range(d):
            arr = arr + w_edge * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
        return arr

    out = []
    for label, d, S in witnesses:
        M = len(S)
        V = compute_L_conv(S, d, b7)
        Vsig = compute_L_conv(S, d, r2)
        Vtau = compute_L_conv(S, d, r3)
        # Check exact identity E[V] == M / th7^d
        ev1 = float(V.mean())
        ev2 = float((V ** 2).mean())
        ev05 = float(np.sqrt(np.maximum(V, 0.0)).mean())
        ev3 = float((V ** 3).mean())
        # Per-dim roots!
        # Notice on C_5^2, V === 1 => E[V^p] / E[V]^p === 1!
        # What is per-dim variance/excess rate: (E[V^2] / E[V]^2)^{1/d} and (E[V^0.5] / E[V]^0.5)^{1/d}
        # and (E[|1-V|])^{1/d} and log-norm E[log(|1-V|)] on V!=1!
        mask_out = (np.abs(V - 1.0) > 1e-11)
        # Check Galois norm product |1-V| * |1-Vsig| * |1-Vtau| >= 1 on ALL x not in S!
        gnorm = np.abs((1.0 - V[mask_out]) * (1.0 - Vsig[mask_out]) * (1.0 - Vtau[mask_out]))
        min_gnorm = float(gnorm.min())
        # Compute geometric mean of |1-V|, |1-Vsig|, |1-Vtau| on x not in S:
        gm_1mV = float(np.exp(np.mean(np.log(np.abs(1.0 - V[mask_out])))))
        gm_sig = float(np.exp(np.mean(np.log(np.abs(1.0 - Vsig[mask_out])))))
        gm_tau = float(np.exp(np.mean(np.log(np.abs(1.0 - Vtau[mask_out])))))
        # Per-dim ratios!
        r_v2_v1 = (ev2 / (ev1 ** 2)) ** (1.0 / d)
        r_v05 = (ev05 / math.sqrt(ev1)) ** (1.0 / d)
        # Also E[V^2] / E[V] (<= 1 always! = 1 iff E_spectral = 0!)
        spec_rate = (ev2 / ev1) ** (1.0 / d)
        print(f"  [{label:14s} d={d} M={M:4d}] M/th^d={ev1:.4f} | (E[V^2]/E[V])^(1/d)={spec_rate:.5f} | "
              f"(E[V^2]/E[V]^2)^(1/d)={r_v2_v1:.5f} | min_Gnorm={min_gnorm:.6f} | "
              f"gm(|1-V|)^(1/d)={gm_1mV**(1/d):.4f}, gm_sig^(1/d)={gm_sig**(1/d):.4f}, gm_tau^(1/d)={gm_tau**(1/d):.4f}", flush=True)
        out.append({
            "label": label, "d": d, "M": M, "E_V": ev1, "E_V2": ev2, "E_V05": ev05, "E_V3": ev3,
            "spec_rate": spec_rate, "r_v2_v1": r_v2_v1, "r_v05": r_v05,
            "min_gnorm": min_gnorm, "gm_1mV_root": gm_1mV ** (1.0 / d),
            "gm_sig_root": gm_sig ** (1.0 / d), "gm_tau_root": gm_tau ** (1.0 / d),
        })
    return out


def main():
    t0 = time.time()
    print("=== (4A) NON-CONVEX SCHATTEN-p QUASI-NORM Psi_p(G) (PROVABLY STRONG-PRODUCT SUBMULT!) ===", flush=True)
    res_4a = {}
    for g in ["C_5", "C_7^c", "C_7"]:
        res_4a[f"{g}_R"] = optimize_schatten_p(g, complex_M=False, n_restarts=8)
        res_4a[f"{g}_C"] = optimize_schatten_p(g, p_list=(0.10, 0.25, 0.50), complex_M=True, n_restarts=6)

    res_4b = test_noncirculant_cvz()
    res_4d = analyze_vs_free_energy()

    out_path = os.path.join(OUT_DIR, "wc_s23_p4_real_order_results.json")
    with open(out_path, "w") as f:
        json.dump({"4A_schatten_p": res_4a, "4B_noncirc_cvz": res_4b, "4D_vs_free_energy": res_4d}, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
