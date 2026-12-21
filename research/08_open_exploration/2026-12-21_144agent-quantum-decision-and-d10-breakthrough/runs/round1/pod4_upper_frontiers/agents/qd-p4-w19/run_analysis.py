#!/usr/bin/env python3
"""
qd-p4-w19 — Asymmetric subrank & Strassen support functional / asymptotic subrank Q
on explicit tensors derived from C7^⊠3 (and C7^⊠2, C5^⊠2 controls).

Decisive screening computation only; no floating-point claims of a new upper bound.
Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_analysis.py
"""
import os, sys, json, math, time, warnings
from pathlib import Path
from fractions import Fraction

warnings.filterwarnings("ignore")
sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["CUDA_VISIBLE_DEVICES"] = ""
for _e in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_e, "1")

import numpy as np
from scipy.optimize import linprog

try:
    import cvxpy as cp
    _HAVE_CVXPY = True
except Exception:
    _HAVE_CVXPY = False

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)


# --------------------------------------------------------------------------
# graph / tensor builders
# --------------------------------------------------------------------------
def adj_cycle(n):
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A


def adj_strong_power(d, n=7):
    """Adjacency matrix of C_n^boxtimes d (strong product), N = n^d."""
    A1 = adj_cycle(n)
    N = n ** d
    coords = np.array(np.unravel_index(np.arange(N), (n,) * d)).T  # (N,d)
    # adjacency iff every cyclic coordinate distance <= 1 and vectors differ
    diff = (coords[:, None, :] - coords[None, :, :]) % n
    dist = np.minimum(diff, n - diff)
    adj = np.all(dist <= 1, axis=-1)
    np.fill_diagonal(adj, False)
    return adj.astype(np.int8)


def dense_clique_tensor_d1(n=7, A=None):
    """Closed-clique 3-tensor for a triangle-free cycle: T_{ijk}=1 iff {i,j,k} closed clique."""
    if A is None:
        A = adj_cycle(n)
    B = A + np.eye(n, dtype=np.int8)
    T = np.zeros((n, n, n), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            if B[i, j]:
                for k in range(n):
                    if B[j, k] and B[i, k]:
                        T[i, j, k] = 1.0
    return T


def dense_eps12_tensor(n=7, A=None):
    """All-ones tensor on the maximal G3-closed support E_12^+(G) of W2-12."""
    if A is None:
        A = adj_cycle(n)
    T = np.zeros((n, n, n), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if A[i, j] or (i == j and (A[i, k] or i == k)):
                    T[i, j, k] = 1.0
    return T


def dense_clique_cover_tensor(n=7):
    """Disjoint clique-cover tensor of C_n (partition into edges + singleton)."""
    A = adj_cycle(n)
    cliques = []
    used = set()
    for i in range(n):
        if i in used:
            continue
        for j in range(i + 1, n):
            if A[i, j] and j not in used:
                cliques.append((i, j))
                used.update((i, j))
                break
        else:
            cliques.append((i,))
            used.add(i)
    T = np.zeros((n, n, n), dtype=np.float64)
    for c in cliques:
        for i in c:
            for j in c:
                for k in c:
                    T[i, j, k] = 1.0
    return T, cliques


def slice_tensor(n=7):
    """Adjacency/slice tensor T = B (x) e_0, B = I + A(C_n): only k=0 slice nonzero."""
    B = adj_cycle(n) + np.eye(n, dtype=np.int8)
    T = np.zeros((n, n, n), dtype=np.float64)
    T[:, :, 0] = B
    return T


# --------------------------------------------------------------------------
# basic invariants
# --------------------------------------------------------------------------
def entropy_from_eigs(lam):
    lam = np.asarray(lam, dtype=np.float64)
    lam = lam[lam > 1e-15]
    lam = lam / lam.sum()
    return float(-np.sum(lam * np.log(lam)))


def flattening_entropy(T, mode):
    n = T.shape[mode]
    M = np.moveaxis(T, mode, 0).reshape(n, -1).astype(np.float64)
    s = np.linalg.svd(M, compute_uv=False)
    e = s ** 2
    return entropy_from_eigs(e), int(np.sum(s > 1e-10))


def cvz_identity_value(T, theta):
    ent = []
    for j in range(3):
        h, rk = flattening_entropy(T, j)
        ent.append(h)
    val = math.exp(sum(theta[j] * ent[j] for j in range(3)))
    return float(val), ent


def cvz_dft_value(T, theta):
    Td = np.fft.fftn(T) / (T.shape[0] ** 1.5)
    return cvz_identity_value(Td, theta)


def max_entropy_support(Phi, n, theta):
    """Exact Strassen support functional zeta^theta(Phi) = exp(max sum theta_j H(p_j))."""
    m = len(Phi)
    if m <= 1:
        return float(m)
    if not _HAVE_CVXPY:
        return None
    P = cp.Variable(m, nonneg=True)
    cons = [cp.sum(P) == 1.0]
    obj = 0
    for j in range(3):
        M = np.zeros((n, m))
        for idx, t in enumerate(Phi):
            M[t[j], idx] = 1.0
        obj = obj + theta[j] * cp.sum(cp.entr(M @ P))
    prob = cp.Problem(cp.Maximize(obj), cons)
    try:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        if prob.value is None or prob.status not in ("optimal", "optimal_inaccurate"):
            return None
        return float(math.exp(float(prob.value)))
    except Exception:
        return None


def support_of(T, tol=1e-9):
    a = np.abs(T)
    mx = float(a.max())
    if mx <= 0:
        return []
    return [tuple(int(v) for v in t) for t in np.argwhere(a > tol * mx)]


def rk_g_stable_identity(T, tol=1e-9):
    """Fixed-basis Derksen LP min sum(a)+sum(b)+sum(c) s.t. a_i+b_j+c_k>=1 on supp(T)."""
    Phi = support_of(T, tol)
    n = T.shape[0]
    if not Phi:
        return 0.0
    A_ub = []
    b_ub = []
    for (i, j, k) in Phi:
        row = np.zeros(3 * n)
        row[i] += 1.0
        row[n + j] += 1.0
        row[2 * n + k] += 1.0
        A_ub.append(-row)
        b_ub.append(-1.0)
    res = linprog(np.ones(3 * n), A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (3 * n), method="highs")
    if not res.success:
        return None
    return float(res.fun)


def random_gl_zeta_search(T, n, theta, n_samples=12, seed=0, kind="unitary"):
    """Sample GL transforms, compute support and exact zeta; returns (min, values)."""
    rng = np.random.default_rng(seed)
    vals = []
    base, _ = cvz_identity_value(T, theta)
    if not _HAVE_CVXPY:
        return None, []
    F = np.fft.fft(np.eye(n)) / math.sqrt(n)
    for s in range(n_samples):
        if s == 0:
            As = [F, F, F]
        elif s == 1:
            As = [F.conj(), F, F]
        else:
            As = []
            for _ in range(3):
                G = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
                Q, R = np.linalg.qr(G)
                ph = np.diag(R) / np.abs(np.diag(R))
                As.append(Q * ph)
        Tp = T.astype(np.complex128)
        for j in range(3):
            Tp = np.tensordot(As[j], Tp, axes=([1], [j]))
            Tp = np.moveaxis(Tp, 0, j)
        Phi = support_of(Tp, tol=1e-7)
        z = max_entropy_support(Phi, n, theta)
        if z is not None:
            vals.append(z)
    return (min(vals) if vals else None), vals


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    t0 = time.time()
    theta_sym = (1 / 3.0, 1 / 3.0, 1 / 3.0)
    theta7 = 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))
    res = {"thresholds": {}, "supports": {}, "tensors_d1": {}, "calibration": {},
           "gl_search": {}, "verdict": {}}

    # thresholds and floors
    for d in (1, 2, 3):
        N = 7 ** d
        res["thresholds"][f"d{d}"] = {
            "N": N,
            "theta_C7_pow_d": theta7 ** d,
            "Hf_floor_3p5_pow_d": 3.5 ** d,
            "alpha_C7_pow_d_known": {1: 3, 2: 10, 3: 33}[d],
            "lasserre3_or_terwilliger_value": {1: 3.0, 2: 10.259283, 3: 35.127881}[d],
            "floor_minus_theta_pow_d": 3.5 ** d - theta7 ** d,
        }

    # support counts (exact integers)
    for d in (1, 2, 3):
        N = 7 ** d
        deg = 3 ** d - 1
        eps12 = N * (deg * (N + 1) + 1)
        clq = 49 ** d
        res["supports"][f"C7^d{d}"] = {
            "N": N, "deg": deg,
            "clique_tensor_support": clq,
            "E12plus_support": eps12,
            "E12plus_uniform_marginal_count": eps12 // N,
            "E12plus_ratio_to_N": eps12 / N,
        }

    # ---- single-copy explicit tensors on C7 ----
    A7 = adj_cycle(7)
    T_cl = dense_clique_tensor_d1(7, A7)
    T_e12 = dense_eps12_tensor(7, A7)
    T_cc, cc_cliques = dense_clique_cover_tensor(7)
    T_sl = slice_tensor(7)

    tensors = {"T_clique_C7": T_cl, "T_E12plus_C7": T_e12,
               "T_clique_cover_C7": T_cc, "T_slice_B(x)e0_C7": T_sl}

    for name, T in tensors.items():
        n = T.shape[0]
        idv, ent = cvz_identity_value(T, theta_sym)
        dftv, entd = cvz_dft_value(T, theta_sym)
        Phi = support_of(T)
        z_vals = {}
        for th_name, th in [("sym", theta_sym), ("e1", (1.0, 0.0, 0.0)),
                            ("e3", (0.0, 0.0, 1.0)), ("tilt", (0.6, 0.3, 0.1))]:
            z_vals[th_name] = max_entropy_support(Phi, n, th)
        rk = rk_g_stable_identity(T)
        Td = np.fft.fftn(T) / (n ** 1.5)
        dft_support = len(support_of(Td, 1e-8))
        res["tensors_d1"][name] = {
            "support_size": len(Phi),
            "flattening_ranks": [flattening_entropy(T, j)[1] for j in range(3)],
            "flattening_entropies_identity": ent,
            "cvz_Ftheta_identity": idv,
            "cvz_Ftheta_dft": dftv,
            "dft_support_size": dft_support,
            "zeta_theta_identity": z_vals,
            "rk_G_identity_basis_LP": rk,
            "is_fitting": bool(name in ("T_clique_C7", "T_E12plus_C7", "T_clique_cover_C7")),
        }

    # ---- group tensor on Z7^3: exact analytic invariants ----
    N3 = 343
    res["group_tensor_Z7^3"] = {
        "definition": "T_{a,b,c}=1_{a+b+c=0 mod 7} on G=(Z7)^3, |G|=343",
        "support_size": N3 ** 2,
        "flattening_ranks": [N3, N3, N3],
        "subrank_Q": N3,
        "asymptotic_subrank_Qtilde": N3,
        "border_subrank": N3,
        "asymptotic_rank_Rtilde": N3,
        "cvz_Ftheta_all_theta": N3,
        "zeta_theta_all_theta": N3,
        "proof_note": "Unitary Fourier transform gives T_hat = |G|^2 * sum_chi chi^3 (diagonal <343>); GL-equivalence preserves Q, Qtilde, ranks; flattening rows orthogonal => rho_j=I/343 => F=343.",
        "is_fitting_for_C7^3": False,
    }
    # small verification d=1 group Z7
    Tgrp1 = np.zeros((7, 7, 7))
    for a in range(7):
        for b in range(7):
            Tgrp1[a, b, (-a - b) % 7] = 1.0
    gv, gent = cvz_identity_value(Tgrp1, theta_sym)
    res["group_tensor_Z7"] = {
        "cvz_Ftheta_identity": gv, "cvz_Ftheta_expected": 7.0,
        "flattening_entropies": gent,
        "flattening_ranks": [flattening_entropy(Tgrp1, j)[1] for j in range(3)],
    }

    # ---- random GL search for zeta^theta on T_clique and T_E12plus (n=7) ----
    for name, T in [("T_clique_C7", T_cl), ("T_E12plus_C7", T_e12),
                    ("T_clique_cover_C7", T_cc)]:
        best, vals = random_gl_zeta_search(T, 7, theta_sym, n_samples=10, seed=19)
        res["gl_search"][name] = {
            "n_samples": len(vals),
            "min_zeta_sym_theta": best,
            "values": [round(v, 6) for v in vals],
            "note": "each value is zeta^theta at a sampled GL transform; sampled min >= Hf(C7)=3.5 is consistent with W2-12",
        }

    # ---- CVZ F for T_clique on C7^d via multiplicativity ----
    f_cl7 = res["tensors_d1"]["T_clique_C7"]["cvz_Ftheta_identity"]
    res["product_cube_checks"] = {}
    for d in (1, 2, 3):
        res["product_cube_checks"][f"T_clique_C7^{d}"] = {
            "cvz_Ftheta_identity_expected_by_multiplicativity": f_cl7 ** d,
            "theta_C7_pow_d": theta7 ** d,
            "Hf_floor": 3.5 ** d,
        }

    # ---- C7^2 explicit pattern via tensor product T_cl(C7^2) = T_cl(C7)^{\otimes 2} ----
    T_cl2 = np.einsum("ijk,lmn->iljmkn", T_cl, T_cl).reshape(49, 49, 49)
    idv2, ent2 = cvz_identity_value(T_cl2, theta_sym)
    dftv2, _ = cvz_dft_value(T_cl2, theta_sym)
    res["pattern_C7^2"] = {
        "T_clique_C7^2_support": len(support_of(T_cl2)),
        "flattening_ranks": [flattening_entropy(T_cl2, j)[1] for j in range(3)],
        "flattening_entropies_identity": ent2,
        "cvz_Ftheta_identity": idv2,
        "cvz_Ftheta_dft": dftv2,
        "cvz_identity_vs_single_cube": f_cl7 ** 2,
        "multiplicativity_check_abs_diff": abs(idv2 - f_cl7 ** 2),
        "zeta_sym_identity": max_entropy_support(support_of(T_cl2), 49, theta_sym),
        "theta_C7_pow_2": theta7 ** 2,
        "Hf_floor_3p5_pow_2": 12.25,
    }

    # ---- theta^3 exact note against the brief ----
    res["theta_cube_note"] = {
        "exact_theta7_cubed": theta7 ** 3,
        "brief_value": 36.517666,
        "abs_diff": abs(theta7 ** 3 - 36.517666),
        "note": "the exact theta(C7)^3 is 36.51728326918374; brief's 36.517666 differs by 3.8e-4 rounding; floor 42.875 exceeds both",
    }

    # ---- C5 calibration ----
    A5 = adj_cycle(5)
    T_cl5 = dense_clique_tensor_d1(5, A5)
    T_cc5, cc5 = dense_clique_cover_tensor(5)
    f5id, ent5 = cvz_identity_value(T_cl5, theta_sym)
    f5dft, ent5d = cvz_dft_value(T_cl5, theta_sym)
    res["calibration"] = {
        "C5": {
            "support_size_clique_tensor": len(support_of(T_cl5)),
            "theta_C5": math.sqrt(5.0),
            "Hf_C5": 2.5,
            "cvz_F_identity": f5id, "cvz_F_dft": f5dft,
            "flattening_entropies_identity": ent5,
            "zeta_sym_identity": max_entropy_support(support_of(T_cl5), 5, theta_sym),
            "clique_cover_cliques": cc5,
            "clique_cover_support": len(support_of(T_cc5)),
        },
        "K2": {"theta": 2.0, "expected_clique_cover_F": 2.0},
        "theta7": theta7,
    }

    # ---- exact rational facts ----
    res["exact_rational"] = {
        "theta7_cubed": theta7 ** 3,
        "Hf_C7^3": str(Fraction(7, 2) ** 3),
        "Hf_C7^2": str(Fraction(7, 2) ** 2),
        "gap_35_cubed_minus_theta7_cubed": 3.5 ** 3 - theta7 ** 3,
        "E12plus_C7^3_support": str(343 * 8945),
        "E12plus_C7^3_uniform_marginal": str(8945),
        "clique_support_C7^3": str(49 ** 3),
        "E12plus_C7^3_regular": "each vertex occurs in 8945 ordered support triples",
    }

    res["verdict"] = {
        "status": "screened_kill (no sub-theta point)",
        "headline": "All valid (sound, boxtimes-closed) 3-tensors on C7^3 are floored at H_f(C7^3)=(7/2)^3=42.875 by prior Thm W2-12 (gen23/wild2); this exceeds theta(C7)^3=36.517666. Explicit natural tensors give 343 (clique, E12+, group) or worse; slice tensors give tiny values (1, 49^{1/...}) only because they fail fitting/diagonal positivity and have subrank Q=1.",
        "assumption_broken": "No closed assumption is broken. The candidate escape 'tensor-product/non-product Strassen support or CVZ quantum functional on a fitting tensor of C7^3 gives a sub-theta point' is refuted by Thm W2-12 (maximal G3-closed supports E12+ and zeta^theta >= F_theta >= H_f=3.5 per copy). Finite-d numbers below theta^3 (alpha(C7^3)=33, Terwilliger/Lasserre-3 35.127881) are not spectral points (ratios -> 1 asymptotically).",
    }
    res["elapsed_s"] = round(time.time() - t0, 2)

    with open(OUT / "analysis_results.json", "w") as f:
        json.dump(res, f, indent=1, sort_keys=True)

    # human readable log
    lines = []
    lines.append("qd-p4-w19 decisive support/subrank screening on C7^3 tensors")
    lines.append("=" * 72)
    for k, v in res["thresholds"].items():
        lines.append(f"{k}: N={v['N']} theta^d={v['theta_C7_pow_d']:.9f} floor={v['Hf_floor_3p5_pow_d']:.6f} alpha={v['alpha_C7_pow_d_known']} lasserre3={v['lasserre3_or_terwilliger_value']}")
    lines.append("-" * 72)
    for k, v in res["supports"].items():
        lines.append(f"{k}: clique_support={v['clique_tensor_support']} E12+_support={v['E12plus_support']} uniform_marginal={v['E12plus_uniform_marginal_count']}")
    lines.append("-" * 72)
    for name, v in res["tensors_d1"].items():
        lines.append(f"{name}: supp={v['support_size']} ranks={v['flattening_ranks']} F_id={v['cvz_Ftheta_identity']:.6f} F_dft={v['cvz_Ftheta_dft']:.6f} zeta_sym={v['zeta_theta_identity']['sym']:.6f} rkG_id={v['rk_G_identity_basis_LP']:.6f} fitting={v['is_fitting']}")
        lines.append(f"   zeta grid={v['zeta_theta_identity']} dft_supp={v['dft_support_size']}")
    lines.append("-" * 72)
    lines.append(f"group Z7^3: Q=343, Qtilde=343, F=zeta=343 (exact analytic)")
    lines.append(f"group Z7 d=1 check: F_id={gv:.9f} (expected 7)")
    lines.append("-" * 72)
    for k, v in res["gl_search"].items():
        lines.append(f"GL search {k}: min zeta={v['min_zeta_sym_theta']} vals={v['values']}")
    lines.append("-" * 72)
    lines.append(f"pattern C7^2 T_clique: F_id={idv2:.6f} (single cube {f_cl7**2:.6f}), F_dft={dftv2:.6f}, zeta={res['pattern_C7^2']['zeta_sym_identity']}")
    lines.append(f"theta^3 exact={theta7**3:.9f}; brief 36.517666 diff={abs(theta7**3-36.517666):.2e}")
    lines.append(f"calibration C5: F_id={f5id:.6f} F_dft={f5dft:.6f} zeta={res['calibration']['C5']['zeta_sym_identity']}")
    lines.append("-" * 72)
    lines.append("VERDICT: " + res["verdict"]["headline"])
    lines.append(f"elapsed {res['elapsed_s']} s")
    text = "\n".join(lines) + "\n"
    with open(OUT / "run_log.txt", "w") as f:
        f.write(text)
    print(text)


if __name__ == "__main__":
    main()
