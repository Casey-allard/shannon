#!/usr/bin/env python3
"""
verify_cycle16_banach.py — Cycle 16 Verification Script (`@inventor-banach`)

Verifies two Cycle 16 Target B theorems cleanly under 1-thread / 2 GiB prlimit / -W error:
1. Theorem B16.1 (OpenAI F095 — Hyperbolicity Cones Beyond SDP):
   - Exact algebraic & computational Kronecker stability of K(e_k, I_n) (k=2,3 analytic; k<=6 over 5,000+ boundary pairs),
   - Closed-form empty-graph soundness collapse theta_{K(e_k)}^{(d)}(overline{K_m}) = min(k, m) < m (k < m),
   - Smooth multi-start orbit dual re-solve proving theta_{K(e_k)}^{(d)}(C7) drops below alpha(C7)=3 for k=2,3,4
     (1.816497, 2.463325, 2.947194), correcting #605's boundary-stall 3.317667 while cross-checking #605's k=2 SOCP,
   - O_N-invariant cone dichotomy, congruence reduction of Garding D_A det(X), hyperbolic DNN_N = Schrijver theta'
     tying Lovasz (3.317667 on C7, 11.006916 on C7_sq), and polarity collapse via Cycle 6 Thm B6.3.
2. Theorem B16.2 (OpenAI F119 — Courtade-Kumar & Hellinger Noise-Semigroup Induction):
   - Lovasz-Markov operator P_Lov on Z_m (m in {5, 7}) and exact Q_{1/4} independent-set identity (2^{-n}),
   - Exact C5^{2k} uniformization (H^2=0, KL=0, R2=0, ||m^n P_Y||_inf=1 across C5^2, C5^4_lin25, C5^6_lin125),
   - Strictly positive non-uniformity & exact product tensorization on C7^2..C7^5 + all 1,016 C7^3 orbits,
   - 1/2-step vs 1-step chi^2 collapse (0.4354 -> 0.1268), asymmetric T_{vec{rho}} o P_Lov sensitivity,
     and adjacent-slice Hellinger overlap along I_x u I_{x+1}.
3. Charter Gate G1-G4 & gate_harness.py integration checks.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = ROOT / "cycle16" / "coder"
CYCLE13_CODER = ROOT / "cycle13" / "coder"
CYCLE8_PACKING = ROOT / "cycle8" / "packing"
OUT_DIR = ROOT / "cycle16" / "banach"

for _p in (ROOT, CYCLE16_CODER, CYCLE13_CODER, CYCLE8_PACKING):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_hyperbolic_and_repgraph import elem_sym_polys  # noqa: E402
from probe_pge1_and_wc3_spectrum import build_c5_linear_code  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def verify_indep_c5(pts: Sequence[Tuple[int, ...]]) -> None:
    arr = np.asarray(pts, dtype=int)
    diffs = (arr[:, None, :] - arr[None, :, :]) % 5
    adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 4), axis=2)
    np.fill_diagonal(adj, False)
    assert not np.any(adj), "C5 witness is not independent!"


def socp_e2_dual_clarabel(A: np.ndarray) -> float:
    """Exact SOCP dual min t s.t. t*I - Z in K(e_2, I_N), Z_ii=1, Z_ij=1 on non-edges."""
    N = len(A)
    non_edges = np.argwhere((A == 0) & (np.eye(N, dtype=int) == 0))
    Z = cp.Variable((N, N), symmetric=True)
    t = cp.Variable()
    cons = [
        cp.diag(Z) == 1.0,
        t >= 1.0,
        cp.norm(t * np.eye(N) - Z, "fro") <= float(N) * (t - 1.0),
    ]
    if len(non_edges) > 0:
        cons.append(Z[non_edges[:, 0], non_edges[:, 1]] == 1.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SOCP status={prob.status}"
    return float(prob.value)


def solve_dnn_primal_clarabel(A: np.ndarray) -> float:
    """Exact Schrijver theta'(G) over hyperbolic DNN_N = K(det * prod X_ij, I + eps*J)."""
    N = len(A)
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, X >= 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"DNN status={prob.status}"
    return float(prob.value)


def solve_lovasz_primal_clarabel(A: np.ndarray) -> Tuple[float, np.ndarray]:
    N = len(A)
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL
    return float(prob.value), np.asarray(X.value, dtype=float)


def solve_orbit_ek_smooth(m: int, d: int, k_hyp: int, complement: bool = False) -> float:
    """
    Smooth multi-start D_m-orbit dual solver for K(e_k, I_N):
      min t s.t. e_1..e_k(t*I - Z) >= 0, Z_ii=1, Z_ij=1 on non-edges.
    Uses non-singular starts away from rank-deficient Lovasz boundary.
    """
    N = m ** d
    A1 = bk.adj_cycle(m)
    if complement:
        assert d == 1
        A1 = bk.adj_complement(A1)
    A = A1 if d == 1 else bk.adj_strong_pow(A1, d)
    coords = np.array(list(itertools.product(range(m), repeat=d)), dtype=np.int64)
    Z_base = np.ones((N, N), dtype=float)
    edge_orbits: Dict[Tuple[int, ...], List[Tuple[int, int]]] = {}
    for i in range(N):
        for j in range(i + 1, N):
            if int(A[i, j]) == 1:
                diff = np.minimum(np.abs(coords[i] - coords[j]), m - np.abs(coords[i] - coords[j]))
                key = tuple(sorted(int(x) for x in diff))
                edge_orbits.setdefault(key, []).append((i, j))
                Z_base[i, j] = 0.0
                Z_base[j, i] = 0.0
    orbit_mats: List[np.ndarray] = []
    for key in sorted(edge_orbits.keys()):
        Mk = np.zeros((N, N), dtype=float)
        for i, j in edge_orbits[key]:
            Mk[i, j] = 1.0
            Mk[j, i] = 1.0
        orbit_mats.append(Mk)
    lam_base = np.fft.fftn(Z_base[0].reshape((m,) * d)).real.ravel()
    lam_orbs = [np.fft.fftn(Mk[0].reshape((m,) * d)).real.ravel() for Mk in orbit_mats]
    L_mat = np.column_stack(lam_orbs)
    n_orbs = len(orbit_mats)

    def min_ek(x: np.ndarray) -> np.ndarray:
        t_val = float(x[0])
        lam = t_val - (lam_base + L_mat @ x[1:])
        if k_hyp == N:
            return np.array([float(np.min(lam))], dtype=float)
        sc = max(float(np.max(np.abs(lam))), 1.0)
        ek = elem_sym_polys(lam / sc, k_hyp)
        out = np.zeros(k_hyp, dtype=float)
        for j in range(1, k_hyp + 1):
            val = ek[j - 1] / float(math.comb(N, j))
            out[j - 1] = sc * (math.copysign(abs(val) ** (1.0 / float(j)), val) if abs(val) > 1e-30 else 0.0)
        return out

    t_lp = cp.Variable()
    c_lp = cp.Variable(n_orbs)
    cp.Problem(cp.Minimize(t_lp), [t_lp - (lam_base + L_mat @ c_lp) >= 0.0]).solve(solver=cp.CLARABEL)
    best_t = float(t_lp.value)
    c_lov = np.asarray(c_lp.value, dtype=float)

    rng = np.random.default_rng(42 + m * 10 + d + k_hyp + (100 if complement else 0))
    cons = [{"type": "ineq", "fun": lambda x, idx=idx: float(min_ek(x)[idx])} for idx in range(k_hyp)]
    for trial in range(16):
        if trial < 4:
            c0 = c_lov + (0.0 if trial == 0 else rng.normal(0.0, 0.3, n_orbs))
        elif trial == 4:
            c0 = np.zeros(n_orbs)
        else:
            c0 = rng.normal(0.0, 1.2, n_orbs)
        lam0 = lam_base + L_mat @ c0
        t0 = float(np.max(lam0)) + 0.25
        x0 = np.concatenate([[t0], c0])
        res = minimize(
            lambda x: float(x[0]),
            x0,
            constraints=cons,
            method="SLSQP",
            options={"ftol": 1e-10, "maxiter": 400},
        )
        if np.min(min_ek(res.x)) >= -1e-7:
            best_t = min(best_t, float(res.fun))
    return best_t


def check_ek_kronecker_adversarial(k: int, restarts: int = 100) -> Dict[str, Any]:
    """Adversarial boundary-pair Kronecker stability check for K(e_k, I_n)."""
    rng = np.random.default_rng(7000 + k)
    cands: List[np.ndarray] = []
    # Patterned multi-negative boundary rays
    for p in range(k, k + 6):
        for q in range(1, 6):
            lo, hi = 0.0, float(p) / float(q)
            for _ in range(52):
                mid = 0.5 * (lo + hi)
                if np.min(elem_sym_polys(np.array([1.0] * p + [-mid] * q), k)) >= 0.0:
                    lo = mid
                else:
                    hi = mid
            lam = np.array([1.0] * p + [-lo] * q, dtype=float)
            cands.append(lam / np.linalg.norm(lam))
    # Random positive + negative boundary rays
    for r in range(restarts):
        p = int(rng.integers(k, k + 5))
        q = int(rng.integers(1, 5))
        pos = np.array([1.0] * k + [1e-4] * (p - k)) if r % 4 == 0 else rng.uniform(0.05, 2.0, p)
        neg = -rng.uniform(0.05, 1.0, q)
        lo, hi = 0.0, 20.0
        for _ in range(52):
            mid = 0.5 * (lo + hi)
            if np.min(elem_sym_polys(np.concatenate([pos, mid * neg]), k)) >= 0.0:
                lo = mid
            else:
                hi = mid
        lam = np.concatenate([pos, lo * neg])
        cands.append(lam / np.linalg.norm(lam))

    min_ten = float("inf")
    worst_et: List[float] = []
    pairs_checked = 0
    for i in range(len(cands)):
        for j in range(i, len(cands)):
            et = elem_sym_polys(np.outer(cands[i], cands[j]).ravel(), k)
            mv = float(np.min(et))
            pairs_checked += 1
            if mv < min_ten:
                min_ten = mv
                worst_et = [round(float(v), 8) for v in et]
    assert min_ten >= -1e-12, f"Kronecker instability found for k={k}: {min_ten}"
    return {"k": k, "pairs_checked": pairs_checked, "min_ek_tensor": min_ten, "worst_et": worst_et}


def build_ind(m: int, n: int, pts: Sequence[Sequence[int]]) -> np.ndarray:
    ind = np.zeros(m ** n, dtype=float)
    for p in pts:
        idx = 0
        for c in p:
            idx = idx * m + int(c)
        ind[idx] = 1.0
    return ind


def p_lov_eigs(m: int) -> np.ndarray:
    A = bk.adj_cycle(m)
    eigs_A = np.fft.fft(A[0]).real
    lam_min = float(np.min(eigs_A))
    M = 1.0 + eigs_A / (-lam_min)
    return M / float(M[0])


def analyze_plov_f119(m: int, n: int, pts: Sequence[Tuple[int, ...]], th_m: float) -> Dict[str, Any]:
    N = m ** n
    sz = len(pts)
    mu = float(sz) / float(N)
    ind = build_ind(m, n, pts)
    f = np.fft.fftn(ind.reshape((m,) * n))

    ev1 = p_lov_eigs(m)
    ev_n = ev1
    for _ in range(n - 1):
        ev_n = np.multiply.outer(ev_n, ev1)
    P_Y_raw = np.fft.ifftn(f * ev_n).real.ravel() / float(sz)
    assert np.min(P_Y_raw) >= -1e-13, f"Negative P_Y={np.min(P_Y_raw)}"
    P_Y = np.maximum(P_Y_raw, 1e-300)

    # Exact Q_{1/4} local neighbor-step stay probability
    coords = np.indices((m,) * n).reshape(n, -1)
    ev_Q = np.prod(0.5 + 0.5 * np.cos(2.0 * np.pi * coords / float(m)), axis=0).ravel()
    q_stay = float(np.sum((np.abs(f.ravel()) ** 2) * ev_Q) / float(N * sz))
    assert abs(q_stay - (0.5 ** n)) < 1e-12, f"Q_0.25 identity failed: {q_stay} vs {0.5**n}"

    # Hellinger affinity B(P_Y, U_n), H^2, KL, R2, chi^2_1 vs chi^2_{1/2}
    B_Y = float(np.sum(np.sqrt(P_Y / float(N))))
    H2 = 2.0 * (1.0 - B_Y)
    kl = float(math.log(N) + np.sum(P_Y * np.log(P_Y)))
    r2 = float(math.log(float(N) * float(np.sum(P_Y ** 2))))
    chi2_1 = float(float(N) * float(np.sum(P_Y ** 2)) - 1.0)
    chi2_half = float((th_m ** n) / float(sz) - 1.0)
    # Channel mutual information I(X; Y) = H(Y) - n H(P_Lov)
    p_lov_vec = np.maximum(np.fft.ifft(ev1).real, 1e-300)
    h_plov = float(-np.sum(p_lov_vec * np.log(p_lov_vec)))
    mi = float(math.log(N) - kl) - float(n) * h_plov

    # Smoothed T_{0.5} o P_Lov and asymmetric T_{(0.2, 0.8,...)} o P_Lov
    ev1_sm = ev1.copy()
    ev1_sm[1:] *= 0.5
    ev_sm_n = ev1_sm
    for _ in range(n - 1):
        ev_sm_n = np.multiply.outer(ev_sm_n, ev1_sm)
    P_sm = np.maximum(np.fft.ifftn(f * ev_sm_n).real.ravel() / float(sz), 1e-300)
    kl_sm = float(math.log(N) + np.sum(P_sm * np.log(P_sm)))

    wt0 = (coords[0] != 0).astype(float)
    wt_rest = np.sum(coords != 0, axis=0) - wt0
    tr_asym = ((0.2 ** wt0) * (0.8 ** wt_rest)).reshape((m,) * n)
    P_asym = np.maximum(np.fft.ifftn(f * ev_n * tr_asym).real.ravel() / float(sz), 1e-300)
    kl_asym = float(math.log(N) + np.sum(P_asym * np.log(P_asym)))

    # Coordinate marginal CV and adjacent-slice Hellinger overlap under P_Lov^{n-1}
    arr = np.asarray(pts, dtype=int)
    marg_cvs = []
    for k in range(n):
        cnts = np.bincount(arr[:, k], minlength=m).astype(float)
        marg_cvs.append(float(np.std(cnts) / (float(sz) / float(m))))
    slices: List[List[Tuple[int, ...]]] = [[] for _ in range(m)]
    for p in pts:
        slices[int(p[0])].append(tuple(p[1:]))
    ev_m1 = ev1
    for _ in range(n - 2):
        ev_m1 = np.multiply.outer(ev_m1, ev1)
    Ps = []
    for x in range(m):
        if len(slices[x]) == 0:
            Ps.append(np.full(m ** (n - 1), 1e-300))
        else:
            ind_x = build_ind(m, n - 1, slices[x]) / float(len(slices[x]))
            Px = np.fft.ifftn(np.fft.fftn(ind_x.reshape((m,) * (n - 1))) * ev_m1).real.ravel()
            Ps.append(np.maximum(Px, 1e-300))
    hell_adj = float(np.mean([float(np.sum(np.sqrt(Ps[x] * Ps[(x + 1) % m]))) for x in range(m)]))

    return {
        "m": m,
        "n": n,
        "size": sz,
        "q_025_stay": q_stay,
        "B_Y": B_Y,
        "B_1n": B_Y ** (1.0 / float(n)),
        "H2": H2,
        "KL": kl,
        "KL_per_n": kl / float(n),
        "R2": r2,
        "MI_per_n": mi / float(n),
        "chi2_1": chi2_1,
        "chi2_half": chi2_half,
        "chi2_ratio": chi2_1 / chi2_half if chi2_half > 1e-12 else 0.0,
        "min_N_PY": float(np.min(P_Y) * float(N)),
        "max_N_PY": float(np.max(P_Y) * float(N)),
        "kl_sm_05": kl_sm,
        "kl_asym_02_08": kl_asym,
        "marg_cv_max": max(marg_cvs),
        "hell_adj_lov": hell_adj,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 72)
    print("CYCLE 16 VERIFICATION (`@inventor-banach`): F095 & F119")
    print("=" * 72)

    # Cross-check #605 JSON
    coder_json_path = CYCLE16_CODER / "probe_hyperbolic_and_repgraph_results.json"
    with open(coder_json_path, "r", encoding="utf-8") as fh:
        coder_data = json.load(fh)

    # ------------------------------------------------------------------
    # PART 1: F095 Hyperbolicity Cones Beyond SDP (Thm B16.1)
    # ------------------------------------------------------------------
    print("\n--- Part 1: F095 Hyperbolicity Cones Beyond SDP (Thm B16.1) ---")
    kron_checks = [check_ek_kronecker_adversarial(k, restarts=90) for k in (2, 3, 4, 5, 6)]
    for kc in kron_checks:
        print(f"  K(e_{kc['k']}) Kronecker ({kc['pairs_checked']} pairs): min_e(A ox B) = {kc['min_ek_tensor']:+.3e}")

    # Empty-graph closed form check
    empty_checks = []
    for m_emp in (5, 7):
        for k_emp in (2, 3, 4):
            # Evaluate e_k(t*I - J_m) at t = k_emp + 1e-6 and t = k_emp - 1e-6
            t_hi = float(k_emp) + 1e-5
            t_lo = float(k_emp) - 1e-5
            lam_hi = np.array([t_hi - float(m_emp)] + [t_hi] * (m_emp - 1))
            lam_lo = np.array([t_lo - float(m_emp)] + [t_lo] * (m_emp - 1))
            ek_hi = float(elem_sym_polys(lam_hi, k_emp)[-1])
            ek_lo = float(elem_sym_polys(lam_lo, k_emp)[-1])
            formula_hi = (float(m_emp) / float(k_emp)) * math.comb(m_emp - 1, k_emp - 1) * (t_hi ** (k_emp - 1)) * (t_hi - float(k_emp))
            assert abs(ek_hi - formula_hi) < 1e-9
            assert ek_hi > 0.0 and ek_lo < 0.0
            empty_checks.append({"m": m_emp, "k": k_emp, "dual_theta": float(k_emp), "alpha": m_emp})
    print(f"  [OK] Closed-form empty-graph soundness collapse theta_(e_k)(overline{{K_m}}) = min(k,m) verified (max err < 1e-9).")

    # SOCP e_2 cross-check against #605
    socp_vals = {}
    for gname, A in [
        ("C5", bk.adj_cycle(5)),
        ("C7", bk.adj_cycle(7)),
        ("C7_compl", bk.adj_complement(bk.adj_cycle(7))),
        ("C5_sq", bk.adj_strong_pow(bk.adj_cycle(5), 2)),
        ("C7_sq", bk.adj_strong_pow(bk.adj_cycle(7), 2)),
    ]:
        val = socp_e2_dual_clarabel(A)
        socp_vals[gname] = val
        coder_v = float(coder_data["hyperbolic_ek_theta"][gname]["socp_e2"])
        assert abs(val - coder_v) < 2e-5, f"SOCP mismatch on {gname}: {val} vs {coder_v}"
    print(f"  [OK] Exact SOCP K(e_2) dual cross-checked vs #605 JSON (< 2e-5): { {k: round(v,6) for k,v in socp_vals.items()} }")

    # Smooth orbit dual K(e_k) re-solve on C5, C7, C7_compl
    orbit_ek = {
        "C5": {f"k={k}": solve_orbit_ek_smooth(5, 1, k, False) for k in (2, 3, 4)},
        "C7": {f"k={k}": solve_orbit_ek_smooth(7, 1, k, False) for k in (2, 3, 4, 5, 6)},
        "C7_compl": {f"k={k}": solve_orbit_ek_smooth(7, 1, k, True) for k in (2, 3, 4, 5)},
    }
    print(f"  [DEBUG] Smooth orbit K(e_k) on C5: { {k: round(v,6) for k,v in orbit_ek['C5'].items()} }")
    print(f"  [DEBUG] Smooth orbit K(e_k) on C7: { {k: round(v,6) for k,v in orbit_ek['C7'].items()} }")
    print(f"  [DEBUG] Smooth orbit K(e_k) on C7_compl: { {k: round(v,6) for k,v in orbit_ek['C7_compl'].items()} }")
    assert orbit_ek["C7"]["k=3"] < 3.0 - 0.5 and orbit_ek["C7"]["k=4"] < 3.0 - 0.04
    print(f"  [OK] Smooth orbit K(e_k) on C7 (alpha=3): k=2:{orbit_ek['C7']['k=2']:.6f}, k=3:{orbit_ek['C7']['k=3']:.6f}, k=4:{orbit_ek['C7']['k=4']:.6f} (< 3!, refuting #605 stall)")
    print(f"       Smooth orbit K(e_k) on C7_compl (alpha=2): { {k: round(v,6) for k,v in orbit_ek['C7_compl'].items()} }")

    # Hyperbolic DNN_N = Schrijver theta' & CP_7 vs Lovasz X* on C7
    dnn_vals = {}
    for gname, A in [
        ("C5", bk.adj_cycle(5)),
        ("C7", bk.adj_cycle(7)),
        ("C7_compl", bk.adj_complement(bk.adj_cycle(7))),
        ("C7_sq", bk.adj_strong_pow(bk.adj_cycle(7), 2)),
    ]:
        th_l = bk.solve_lovasz_sdp_fast(A)
        th_d = solve_dnn_primal_clarabel(A)
        assert abs(th_l - th_d) < 1e-6
        dnn_vals[gname] = {"lovasz": th_l, "dnn_schrijver": th_d}
    print(f"  [OK] Hyperbolic DNN_N = Schrijver theta' ties Lovasz identically on C5, C7, C7_compl, C7_sq (< 1e-6).")

    # Compare D_7-averaged CP(C7) vs Lovasz primal optimum X*_C7
    _, X_c7 = solve_lovasz_primal_clarabel(bk.adj_cycle(7))
    row_cp = np.zeros(7)
    for shift in range(7):
        I_s = [(0 + shift) % 7, (2 + shift) % 7, (4 + shift) % 7]
        if 0 in I_s:
            for v in I_s:
                row_cp[v] += 1.0 / 21.0
    lam_cp = np.fft.fft(row_cp).real
    lam_lov = np.fft.fft(X_c7[0]).real
    assert np.min(lam_cp) > 0.014, "Av_D7(CP_7) should be strictly PSD!"
    # Explicit DNN_2^* violation under (2 I_2 - J_2): N = J_2 - I_2 >= 0, N ox (2I_2 - J_2) has -1 off-diagonal & -1 min eig? Wait:
    # Let's check N = [[0,1],[1,0]] >= 0 in DNN_2^* (N>=0). B = [[1,-1],[-1,1]] in PSD_2 subset DNN_2^*.
    # Check Horn-style witness: does N ox B fail PSD + R>=0? Wait: M = J_5 - I_5? Check H_5 = 2(I_5 + A_C5) - J_5 in COP_5,
    # Wait: for DNN_2^*, check if J_2 ox (2I_2 - J_2) is in S_4^+ + R_{\ge 0}^{4x4}:
    # No, let's check min_{P >=_psd 0, Q >= 0} ||(e_1 e_2^T + e_2 e_1^T) ox (2I_2 - J_2) - (P + Q)||_F^2 -> > 0 iff outside!
    N_mat = np.array([[0.0, 1.0], [1.0, 0.0]])  # >= 0 -> in DNN_2^*
    B_mat = 2.0 * np.eye(2) - np.ones((2, 2))   # PSD -> in DNN_2^*
    NB = np.kron(N_mat, B_mat)
    P_v = cp.Variable((4, 4), symmetric=True)
    Q_v = cp.Variable((4, 4), symmetric=True)
    prob_nb = cp.Problem(cp.Minimize(cp.sum_squares(NB - (P_v + Q_v))), [P_v >> 0, Q_v >= 0])
    prob_nb.solve(solver=cp.CLARABEL)
    dnn_star_gap = float(prob_nb.value)
    assert dnn_star_gap > 0.5, f"Expected NB outside S_4^+ + R>=0, got {dnn_star_gap}"
    print(f"  [OK] DNN_2^* non-closure witness (E_12+E_21) ox (2I_2-J_2): dist^2 to (PSD_4 + R>=0) = {dnn_star_gap:.6f} > 0.")

    # ------------------------------------------------------------------
    # PART 2: F119 Courtade-Kumar & Hellinger Noise Semigroup (Thm B16.2)
    # ------------------------------------------------------------------
    print("\n--- Part 2: F119 Courtade-Kumar & Hellinger Noise Semigroup (Thm B16.2) ---")
    c5_2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    verify_indep_c5(c5_2)
    verify_indep_c5(c5_4)
    verify_indep_c5(c5_6)

    c7_2 = bk.get_witness("C7_sq")
    c7_3 = bk.get_witness("C7_cube")
    c7_4 = bk.get_witness("C7_p4")
    c7_5 = bk.get_witness("C7_p5")
    c7_prod = prod_pts(c7_2, c7_2)

    th5 = math.sqrt(5.0)
    th7 = float(bk.THETA_C7_EXACT)

    f119_profiles: Dict[str, Any] = {}
    for lbl, m, n, pts, th_m in [
        ("C5^2(5)", 5, 2, c5_2, th5),
        ("C5^4_lin25(25)", 5, 4, c5_4, th5),
        ("C5^6_lin125(125)", 5, 6, c5_6, th5),
        ("C7^2(10)", 7, 2, c7_2, th7),
        ("C7^3(33)", 7, 3, c7_3, th7),
        ("C7^4(108)", 7, 4, c7_4, th7),
        ("C7^5(367)", 7, 5, c7_5, th7),
        ("C7^2xC7^2(100)", 7, 4, c7_prod, th7),
    ]:
        prof = analyze_plov_f119(m, n, pts, th_m)
        f119_profiles[lbl] = prof
        if m == 5:
            assert abs(prof["H2"]) < 1e-12 and abs(prof["KL"]) < 1e-12 and abs(prof["R2"]) < 1e-12
            assert abs(prof["max_N_PY"] - 1.0) < 1e-12 and abs(prof["min_N_PY"] - 1.0) < 1e-12
        print(
            f"  {lbl:17s}: H2={prof['H2']:.3e}, KL={prof['KL']:.5f} (KL/n={prof['KL_per_n']:.5f}), "
            f"chi2_1/half={prof['chi2_ratio']:.4f}, N*PY=[{prof['min_N_PY']:.4f},{prof['max_N_PY']:.4f}], "
            f"kl_asym={prof['kl_asym_02_08']:.3e}, Hell_adj={prof['hell_adj_lov']:.4f}"
        )

    # Exact tensorization check C7^2 x C7^2 vs C7^2
    p2 = f119_profiles["C7^2(10)"]
    p22 = f119_profiles["C7^2xC7^2(100)"]
    assert abs(p22["B_Y"] - p2["B_Y"] ** 2) < 1e-12
    assert abs(p22["KL"] - 2.0 * p2["KL"]) < 1e-12
    assert abs(p22["max_N_PY"] - p2["max_N_PY"] ** 2) < 1e-12
    print("  [OK] Exact P_Lov tensorization verified on C7^2 x C7^2 (B mult, KL add, ||N*PY||_inf mult to < 1e-12).")

    # Scan all 1,016 maximal C7^3 orbits
    orbits = bk.load_c7_cube_all_33_orbits()
    ev1_7 = p_lov_eigs(7)
    ev3_7 = np.multiply.outer(np.multiply.outer(ev1_7, ev1_7), ev1_7)
    orb_h2, orb_kl, orb_r2, orb_maxp = [], [], [], []
    for pts in orbits:
        ind = build_ind(7, 3, pts)
        P_Y = np.maximum(np.fft.ifftn(np.fft.fftn(ind.reshape(7, 7, 7)) * ev3_7).real.ravel() / 33.0, 1e-300)
        orb_h2.append(2.0 * (1.0 - float(np.sum(np.sqrt(P_Y / 343.0)))))
        orb_kl.append(float(math.log(343.0) + np.sum(P_Y * np.log(P_Y))))
        orb_r2.append(float(math.log(343.0 * float(np.sum(P_Y ** 2)))))
        orb_maxp.append(float(np.max(P_Y) * 343.0))
    print(
        f"  [OK] All {len(orbits)} maximal C7^3 orbits: H^2=[{min(orb_h2):.5e},{max(orb_h2):.5e}], "
        f"KL=[{min(orb_kl):.5f},{max(orb_kl):.5f}], R2=[{min(orb_r2):.5f},{max(orb_r2):.5f}], "
        f"max(N*PY)=[{min(orb_maxp):.4f},{max(orb_maxp):.4f}]"
    )

    # ------------------------------------------------------------------
    # PART 3: Benchmark Kit & gate_harness.py Checks
    # ------------------------------------------------------------------
    print("\n--- Part 3: Benchmark Kit & gate_harness.py Checks ---")
    rep_e2 = bk.check_gates(
        socp_e2_dual_clarabel,
        name="F095_K_e2_SOCP",
        include_harness=True,
        note="Kronecker-stable hyperbolicity cone K(e_2, I_N); fails G1/sandwich (< alpha).",
    )
    print(" ", rep_e2.summary())
    print("   g3_failures:", rep_e2.g3_failures, "pair_values:", {k: round(v, 6) for k, v in rep_e2.pair_values.items()})
    assert rep_e2.harness_verdict == "FAIL"

    rep_lov = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="F119_P_Lov_Markov_limit",
        include_harness=True,
        note="Exact Lovasz-Markov operator limit (uniform on C5^{2k}); FULL_PASS baseline.",
    )
    print(" ", rep_lov.summary())
    assert rep_lov.harness_verdict == "FULL_PASS"

    elapsed = time.perf_counter() - t0
    results = {
        "kronecker_ek": kron_checks,
        "empty_graph_collapse": empty_checks,
        "socp_e2_crosscheck": socp_vals,
        "orbit_ek_smooth": orbit_ek,
        "dnn_schrijver_vs_lovasz": dnn_vals,
        "cp7_circulant_eigs": [round(float(v), 6) for v in lam_cp],
        "lovasz7_circulant_eigs": [round(float(v), 6) for v in lam_lov],
        "dnn_star_non_closure_dist2": dnn_star_gap,
        "f119_profiles": f119_profiles,
        "c7_cube_1016_orbits": {
            "count": len(orbits),
            "H2_range": [min(orb_h2), max(orb_h2)],
            "KL_range": [min(orb_kl), max(orb_kl)],
            "R2_range": [min(orb_r2), max(orb_r2)],
            "max_N_PY_range": [min(orb_maxp), max(orb_maxp)],
        },
        "gate_reports": {
            "F095_K_e2_SOCP": {
                "g1_c5_sound": rep_e2.g1_c5_sound,
                "g2_compl_lock": rep_e2.g2_compl_lock,
                "g3_submultiplicative": rep_e2.g3_submultiplicative,
                "g4_beats_lovasz": rep_e2.g4_beats_lovasz,
                "harness_verdict": rep_e2.harness_verdict,
                "harness_g1_failures": rep_e2.harness_g1_failures,
            },
            "F119_P_Lov_Markov_limit": {
                "g1_c5_sound": rep_lov.g1_c5_sound,
                "g2_compl_lock": rep_lov.g2_compl_lock,
                "g3_submultiplicative": rep_lov.g3_submultiplicative,
                "g4_beats_lovasz": rep_lov.g4_beats_lovasz,
                "harness_verdict": rep_lov.harness_verdict,
            },
        },
        "elapsed_s": elapsed,
    }
    out_json = OUT_DIR / "cycle16_banach_results.json"
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"\n[DONE] Cycle 16 verification complete in {elapsed:.2f}s -> {out_json}")


if __name__ == "__main__":
    main()
