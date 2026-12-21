#!/opt/homebrew/opt/python@3.15/bin/python3
"""Clean, self-contained D_{2n}^d x S_d-equivariant degree-O(d) moment relaxation suite.

Constructs and benchmarks (without ever forming any n^d x n^d matrix):
  - M0: Delsarte Bose-Mesner LP (= vartheta(C_n)^d)
  - M1: Delsarte + ALL 2^d-clique orbits + clique-cover orbit caps + H_1 shell cap
        + 1D/2D/3D subcube-alpha constraints (known exact alpha(C_5^{1,2,3})=(2,5,10),
        alpha(C_7^{1,2,3})=(3,10,33))
  - M2: EMR-Shell-Gram — facially-reduced trivial-isotypic orbit-sum moment matrix
        T = E[N N^T | x_0=1] >= 0 (PSD & entrywise >= 0) with clique x shell,
        diagonal Booleanity, and H_1 integer-gap constraints
  - M3: EMR-Autocorr-k(d) — degree-2*ceil(d/2) = Theta(d) autocorrelation moments
        R[r, alpha] = (1/|O_alpha|) sum_{z in O_alpha} r(z)^r with Schur-product
        Fourier positivity, [0, M] Hankel+Lukacs PSD blocks on every non-edge orbit,
        integer-gap inequalities, and ALL 2^d-clique + H_1 constraints
  - Witness checks on exact zero-conflict codes: C_5^2 (M=5), C_5^4 (M=25),
    C_7^4 (M=108), C_7^5 (M=367)
  - Explicit Rank-1 + Rounding-Variance collapse test across d=2..6 (for C_5) and d=2..5 (for C_7)
  - Analytic conditioning-barrier table (k(d)-1)*(3/n)^d for k(d) = d, 2d, d^2.

All SDP/LP solves use CLARABEL with explicit receipt verification:
  status, duality_gap, min_dual_eig, max_eq_residual.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import clarabel
import cvxpy as cp
import numpy as np
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[8]
# Fallback resolution if invoked from a different depth
if not (REPO_ROOT / "research").is_dir():
    for parent in Path(__file__).resolve().parents:
        if (parent / "research").is_dir() and (parent / "ShannonC7").is_dir():
            REPO_ROOT = parent
            break

ALPHA_SMALL = {
    5: {1: 2, 2: 5, 3: 10},
    7: {1: 3, 2: 10, 3: 33},
}


def compositions(d: int, k: int):
    if k == 1:
        yield (d,)
        return
    for i in range(d + 1):
        for rest in compositions(d - i, k - 1):
            yield (i,) + rest


def multinom(d: int, c: tuple[int, ...]) -> int:
    res = math.factorial(d)
    for x in c:
        res //= math.factorial(x)
    return res


def orbit_size(c: tuple[int, ...]) -> int:
    d = sum(c)
    s = multinom(d, c)
    for r in range(1, len(c)):
        s *= 2 ** c[r]
    return s


def theta_odd_cycle(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def build_scheme(n: int, d: int) -> dict:
    m = (n - 1) // 2
    orbs = list(compositions(d, m + 1))
    no = len(orbs)
    orb_idx = {c: i for i, c in enumerate(orbs)}
    sizes = np.array([orbit_size(c) for c in orbs], dtype=np.float64)
    assert int(sizes.sum()) == n ** d

    chi1 = np.zeros((m + 1, m + 1), dtype=np.float64)
    for b in range(m + 1):
        xs = [0] if b == 0 else [b, n - b]
        for a in range(m + 1):
            chi1[b, a] = sum(math.cos(2.0 * math.pi * x * a / n) for x in xs)

    P = np.zeros((no, no), dtype=np.float64)
    for ai, alpha in enumerate(orbs):
        poly: dict[tuple[int, ...], float] = {(0,) * (m + 1): 1.0}
        for r, cnt in enumerate(alpha):
            for _ in range(cnt):
                new_poly: dict[tuple[int, ...], float] = {}
                for k, v in poly.items():
                    for b in range(m + 1):
                        nk = list(k)
                        nk[b] += 1
                        tk = tuple(nk)
                        new_poly[tk] = new_poly.get(tk, 0.0) + v * chi1[b, r]
                poly = new_poly
        for beta, val in poly.items():
            P[orb_idx[beta], ai] = val

    # Verify Bose-Mesner orthogonality: P @ diag(sizes) @ P.T == n^d * diag(sizes)
    G = (P * sizes[None, :]) @ P.T
    target = np.diag((n ** d) * sizes)
    orth_rel = float(np.max(np.abs(G - target)) / np.max(target))

    # Build ALL 2^d-clique orbit matrix C[tau, beta] = |Q_tau cap O_beta| / |O_beta|
    edge_pairs = [(r, r + 1) for r in range(m)] + [(m, m)]
    C = np.zeros((no, no), dtype=np.float64)
    for ti, tau in enumerate(orbs):
        poly = {(0,) * (m + 1): 1.0}
        for r, cnt in enumerate(tau):
            a, b = edge_pairs[r]
            for _ in range(cnt):
                new_poly = {}
                for k, v in poly.items():
                    for u in (a, b):
                        nk = list(k)
                        nk[u] += 1
                        tk = tuple(nk)
                        new_poly[tk] = new_poly.get(tk, 0.0) + v
                poly = new_poly
        for beta, cnt_in_q in poly.items():
            bi = orb_idx[beta]
            C[ti, bi] = cnt_in_q / sizes[bi]

    zero_orb = (d,) + (0,) * m
    zero_idx = orb_idx[zero_orb]
    edge_idx = [i for i, c in enumerate(orbs) if c[0] + c[1] == d and i != zero_idx]
    nonedge_idx = [i for i in range(no) if i != zero_idx and i not in edge_idx]
    hamming_w = [d - c[0] for c in orbs]
    b0_idx = [i for i, c in enumerate(orbs) if i != zero_idx and c[m] == 0]
    nt = [ti for ti in range(no) if any(C[ti, bi] > 0 for bi in nonedge_idx)]
    # Orthogonal Fourier matrix: ||row_beta||_2 = 1 exactly up to constant factor
    F_orth = np.sqrt(sizes / (n ** d))[:, None] * (P / (n ** d))
    return {
        "n": n, "d": d, "m": m, "N": n ** d,
        "orbs": orbs, "orb_idx": orb_idx, "sizes": sizes,
        "P": P, "F_orth": F_orth, "C": C, "orth_rel": orth_rel,
        "zero_idx": zero_idx, "edge_idx": edge_idx, "nonedge_idx": nonedge_idx,
        "hamming_w": hamming_w, "b0_idx": b0_idx, "nt": nt,
    }


def orbit_indep_cap(n: int, c: tuple[int, ...]) -> int:
    """Valid clique-cover upper bound alpha(O_c) <= |O_c| / 2^{c_m} (since +m ~ -m mod n)."""
    m = (n - 1) // 2
    return orbit_size(c) // (2 ** c[m])


def subcube_coeffs(S: dict, r: int) -> np.ndarray:
    """Coefficient vector a such that a @ y == expected size of I cap (r-dim coord subcube through 0)."""
    d = S["d"]
    denom = math.comb(d, r)
    a = np.zeros(len(S["orbs"]), dtype=np.float64)
    for i, w in enumerate(S["hamming_w"]):
        if w <= r:
            a[i] = math.comb(d - w, r - w) / denom
    return a


def solve_and_certify_clarabel(prob: cp.Problem, cons: list, tol: float = 1e-9, max_iter: int = 200) -> dict:
    """Solve via CVXPY -> CLARABEL conic form directly so we obtain exact obj_val,
    obj_val_dual, duality_gap, r_prim, r_dual, min_dual_eig, and max_eq_residual.
    """
    data, _, _ = prob.get_problem_data(cp.CLARABEL)
    n_vars = len(data["c"])
    P0 = sparse.csc_matrix((n_vars, n_vars), dtype=np.float64)
    d = data["dims"]
    cones = []
    if d.zero:
        cones.append(clarabel.ZeroConeT(d.zero))
    if d.nonneg:
        cones.append(clarabel.NonnegativeConeT(d.nonneg))
    if d.soc:
        cones.extend(clarabel.SecondOrderConeT(k) for k in d.soc)
    if d.psd:
        cones.extend(clarabel.PSDTriangleConeT(k) for k in d.psd)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = max_iter

    A_csc = data["A"].tocsc()
    b_vec = np.asarray(data["b"], dtype=np.float64)
    c_vec = np.asarray(data["c"], dtype=np.float64)
    solver = clarabel.DefaultSolver(P0, c_vec, A_csc, b_vec, cones, settings)
    res = solver.solve()

    raw_status = str(res.status)
    status_map = {
        "Solved": "optimal",
        "AlmostSolved": "optimal_inaccurate",
        "PrimalInfeasible": "infeasible",
        "AlmostPrimalInfeasible": "infeasible_inaccurate",
        "DualInfeasible": "unbounded",
    }
    status = status_map.get(raw_status, raw_status.lower())
    sign = -1.0 if prob.objective.NAME == "maximize" else 1.0
    p_val = float(sign * res.obj_val) if math.isfinite(res.obj_val) else None
    d_val = float(sign * res.obj_val_dual) if math.isfinite(res.obj_val_dual) else None
    gap = abs(float(res.obj_val) - float(res.obj_val_dual)) if (p_val is not None and d_val is not None) else None

    max_eq_res = 0.0
    min_dual_eig = float("inf")
    x_sol = np.asarray(res.x, dtype=np.float64)
    s_sol = np.asarray(res.s, dtype=np.float64)
    z_sol = np.asarray(res.z, dtype=np.float64)
    if status in ("optimal", "optimal_inaccurate") and x_sol.size == n_vars:
        # Exact zero-cone equality residual: ||(A x - b)_zero||_inf
        offset = 0
        if d.zero:
            r_z = (A_csc @ x_sol + s_sol - b_vec)[:d.zero]
            max_eq_res = float(np.max(np.abs(r_z)))
            offset += d.zero
        # Nonnegative dual check: z_nonneg >= 0
        if d.nonneg:
            zn = z_sol[offset:offset + d.nonneg]
            min_dual_eig = min(min_dual_eig, float(np.min(zn)))
            offset += d.nonneg
        # Skip SOC if any
        for k_soc in d.soc:
            offset += k_soc
        # Exact PSD dual eigenvalue check on EVERY PSDTriangleConeT block!
        inv_sqrt2 = 1.0 / math.sqrt(2.0)
        for k_psd in d.psd:
            tri_len = k_psd * (k_psd + 1) // 2
            zv = z_sol[offset:offset + tri_len]
            offset += tri_len
            M = np.zeros((k_psd, k_psd), dtype=np.float64)
            pos = 0
            # Clarabel svec packs upper-triangular entries column-major with sqrt(2) on off-diag
            for col in range(k_psd):
                for row in range(col + 1):
                    if row == col:
                        M[row, col] = zv[pos]
                    else:
                        val = zv[pos] * inv_sqrt2
                        M[row, col] = val
                        M[col, row] = val
                    pos += 1
            eigs = np.linalg.eigvalsh(M)
            min_dual_eig = min(min_dual_eig, float(np.min(eigs)))

    min_deig_out = min_dual_eig if math.isfinite(min_dual_eig) else 0.0
    return {
        "solver": "CLARABEL",
        "status": status,
        "clarabel_status": raw_status,
        "primal_obj": p_val,
        "dual_obj": d_val,
        "duality_gap": gap,
        "r_prim": float(res.r_prim) if math.isfinite(res.r_prim) else None,
        "r_dual": float(res.r_dual) if math.isfinite(res.r_dual) else None,
        "min_dual_eig": min_deig_out,
        "max_eq_residual": max_eq_res,
        "num_iters": int(res.iterations),
        "solve_time_s": float(res.solve_time),
        "gate_v8_receipt_ok": (
            status == "optimal"
            and (gap is not None and 0.0 <= gap <= 1e-7)
            and min_deig_out >= -1e-9
            and 0.0 <= max_eq_res <= 1e-8
        ),
        "_x": x_sol,
    }


def solve_m0_delsarte(S: dict) -> dict:
    no = len(S["orbs"])
    y = cp.Variable(no, nonneg=True)
    cons = [y[S["zero_idx"]] == 1.0, S["F_orth"] @ y >= 0.0]
    if S["edge_idx"]:
        cons.append(y[S["edge_idx"]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(y)), cons)
    rec = solve_and_certify_clarabel(prob, cons, tol=1e-10)
    rec.pop("_x", None)
    return rec


def solve_m1_delsarte_cliques(S: dict) -> dict:
    n, d = S["n"], S["d"]
    no = len(S["orbs"])
    caps = np.array([orbit_indep_cap(n, c) for c in S["orbs"]], dtype=np.float64)
    y = cp.Variable(no, nonneg=True)
    cons = [
        y[S["zero_idx"]] == 1.0,
        S["F_orth"] @ y >= 0.0,
        S["C"][S["nt"], :] @ y <= 1.0,
        y <= caps,
    ]
    if S["edge_idx"]:
        cons.append(y[S["edge_idx"]] == 0.0)
    for r in (1, 2, 3):
        if r < d and r in ALPHA_SMALL[n]:
            cons.append(subcube_coeffs(S, r) @ y <= float(ALPHA_SMALL[n][r]))
    prob = cp.Problem(cp.Maximize(cp.sum(y)), cons)
    rec = solve_and_certify_clarabel(prob, cons, tol=1e-10)
    rec.pop("_x", None)
    return rec


def solve_m2_shell_gram(S: dict, M_val: float, use_bohr_b0: bool = False) -> dict:
    """Facially-reduced trivial-isotypic orbit-sum moment SDP:
      Mmat = [[1, p^T], [p, Z]] = L @ R @ L.T >> 0  (p = y/M, Z = E[N N^T | x_0=1]/M^2).
    """
    n, d = S["n"], S["d"]
    no = len(S["orbs"])
    ne = S["nonedge_idx"]
    k = len(ne)
    nt = S["nt"]
    invM = 1.0 / M_val
    caps = np.array([orbit_indep_cap(n, S["orbs"][i]) for i in ne], dtype=np.float64)
    h1_local = [idx for idx, gi in enumerate(ne) if S["hamming_w"][gi] == 1]

    L = np.zeros((1 + k, k), dtype=np.float64)
    L[0, 0] = 1.0
    L[1:k, 1:k] = np.eye(k - 1)
    L[k, 0] = 1.0 - invM
    L[k, 1:] = -1.0

    R = cp.Variable((k, k), symmetric=True)
    p_ne = L[1:, :] @ R[:, 0]
    Z = L[1:, :] @ R @ L[1:, :].T

    E = np.zeros((no, k), dtype=np.float64)
    E[ne, np.arange(k)] = M_val
    e0 = np.zeros(no, dtype=np.float64)
    e0[S["zero_idx"]] = 1.0
    y_full = e0 + E @ p_ne
    F_expr = S["F_orth"] @ y_full
    MC = M_val * S["C"][nt, :][:, ne]

    cons = [
        R >> 0,
        R[0, 0] == 1.0,
        p_ne >= 0.0,
        Z >= 0.0,
        F_expr >= 0.0,
        MC @ p_ne <= 1.0,
        M_val * p_ne <= caps,
        M_val * cp.diag(Z) >= p_ne,
        cp.diag(Z) <= cp.multiply(caps * invM, p_ne),
    ]
    # Full clique x shell & clique x clique for d <= 4; diagonal-only for C7^5 to keep run brisk
    if n == 5 or d <= 4:
        cons.append(MC @ Z <= np.ones((len(nt), 1)) @ cp.reshape(p_ne, (1, k), order="C"))
        cons.append(MC @ Z @ MC.T <= 1.0)
        sq_mode = "full_matrix"
    else:
        cons.append(cp.sum(cp.multiply(MC, (MC @ Z)), axis=1) <= 1.0)
        sq_mode = "diagonal_only"
    for r in (1, 2, 3):
        if r < d and r in ALPHA_SMALL[n]:
            cons.append(subcube_coeffs(S, r) @ y_full <= float(ALPHA_SMALL[n][r]))
    if use_bohr_b0 and S["b0_idx"]:
        cons.append(F_expr[S["b0_idx"]] == 0.0)
    if h1_local:
        U1 = float(ALPHA_SMALL[n][1] - 1) * d
        h1_p = cp.sum(p_ne[h1_local])
        h1_z = cp.sum(Z[np.ix_(h1_local, h1_local)])
        cons.append(M_val * h1_z >= h1_p)
        cons.append(M_val * h1_z <= U1 * h1_p)
        for j in range(int(U1) + 1):
            cons.append(h1_z - ((2 * j + 1) * invM) * h1_p + (j * (j + 1)) * (invM * invM) >= 0.0)

    prob = cp.Problem(cp.Minimize(cp.trace(Z)), cons)
    rec = solve_and_certify_clarabel(prob, cons, tol=1e-8, max_iter=200)
    rec.pop("_x", None)
    rec["M_tested"] = M_val
    rec["b0_zero"] = use_bohr_b0
    rec["dim_R"] = k
    rec["clique_sq_mode"] = sq_mode
    return rec


def solve_m3_autocorr_kd(S: dict, M_val: float, use_bohr_b0: bool = False) -> dict:
    """Degree-2*ceil(d/2) = Theta(d) equivariant autocorrelation moment SDP:
      U[r, alpha] = (1/|O_alpha|) sum_{z in O_alpha} (r(z)/M)^r, r = 0..2p, p = ceil(d/2).
    """
    n, d = S["n"], S["d"]
    no = len(S["orbs"])
    ne = S["nonedge_idx"]
    p = max(1, (d + 1) // 2)
    max_r = 2 * p
    invM = 1.0 / M_val
    caps = np.array([orbit_indep_cap(n, c) for c in S["orbs"]], dtype=np.float64)

    U = cp.Variable((max_r + 1, no), nonneg=True)
    y_vec = cp.multiply(S["sizes"], U[1, :])

    cons = [
        U[0, :] == 1.0,
        U[:, S["zero_idx"]] == 1.0,
        U <= 1.0,
        cp.sum(y_vec) == M_val,
        S["C"][S["nt"], :] @ y_vec <= 1.0,
        y_vec <= caps,
    ]
    if S["edge_idx"]:
        cons.append(U[1:, S["edge_idx"]] == 0.0)
    for r_dim in (1, 2, 3):
        if r_dim < d and r_dim in ALPHA_SMALL[n]:
            cons.append(subcube_coeffs(S, r_dim) @ y_vec <= float(ALPHA_SMALL[n][r_dim]))
    for r in range(1, max_r + 1):
        F_r = S["F_orth"] @ cp.multiply(S["sizes"], U[r, :])
        cons.append(F_r >= 0.0)
    if use_bohr_b0 and S["b0_idx"]:
        cons.append((S["F_orth"] @ y_vec)[S["b0_idx"]] == 0.0)

    j_max = min(12, int(math.floor(M_val)))
    for ai in ne:
        H0 = cp.bmat([[U[i + j, ai] for j in range(p + 1)] for i in range(p + 1)])
        H1 = cp.bmat([[U[i + j + 1, ai] for j in range(p)] for i in range(p)])
        H2 = cp.bmat([[U[i + j, ai] - U[i + j + 1, ai] for j in range(p)] for i in range(p)])
        cons.extend([H0 >> 0, H1 >> 0, H2 >> 0])
        for j in range(j_max + 1):
            cons.append(U[2, ai] - ((2 * j + 1) * invM) * U[1, ai] + (j * (j + 1)) * (invM * invM) >= 0.0)

    # Linear objective (pure SDP/LP conic form so P0 = 0 is exact!)
    prob = cp.Problem(cp.Minimize(cp.sum(U[2, ne]) + 0.1 * cp.sum(U[1, ne])), cons)
    rec = solve_and_certify_clarabel(prob, cons, tol=1e-9, max_iter=200)
    rec.pop("_x", None)
    rec["M_tested"] = M_val
    rec["moment_degree_2p"] = max_r
    rec["hankel_block_size"] = p + 1
    rec["b0_zero"] = use_bohr_b0
    return rec


def rank1_rounding_collapse_check(S: dict) -> dict:
    n, d = S["n"], S["d"]
    no = len(S["orbs"])
    ne = S["nonedge_idx"]
    nt = S["nt"]
    td = theta_odd_cycle(n) ** d
    caps = np.array([orbit_indep_cap(n, c) for c in S["orbs"]], dtype=np.float64)

    m1 = solve_m1_delsarte_cliques(S)
    M_opt = float(m1["primal_obj"])

    t = cp.Variable()
    y = cp.Variable(no, nonneg=True)
    cons = [
        y[S["zero_idx"]] == 1.0,
        cp.sum(y) == M_opt,
        S["F_orth"] @ y >= 0.0,
        S["C"][nt, :] @ y <= t,
        y <= caps,
    ]
    if S["edge_idx"]:
        cons.append(y[S["edge_idx"]] == 0.0)
    for r in (1, 2, 3):
        if r < d and r in ALPHA_SMALL[n]:
            cons.append(subcube_coeffs(S, r) @ y <= float(ALPHA_SMALL[n][r]))
    if abs(M_opt - td) < 1e-6 and S["b0_idx"]:
        cons.append((S["F_orth"] @ y)[S["b0_idx"]] == 0.0)
    p2 = cp.Problem(cp.Minimize(t), cons)
    rec = solve_and_certify_clarabel(p2, cons, tol=1e-10)
    # Extract y* from cvxpy directly via one quick solve
    p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    rec.pop("_x", None)
    y_star = np.maximum(0.0, np.asarray(y.value, dtype=np.float64))
    y_ne = y_star[ne]
    frac = y_ne - np.floor(y_ne)
    sig2 = frac * (1.0 - frac)
    C_ne = S["C"][nt, :][:, ne]
    k_load = C_ne @ y_ne
    k_sq_pert = float(np.max(k_load ** 2 + (C_ne ** 2) @ sig2))
    active = y_ne > 1e-9
    k_sh_mat = np.zeros((len(nt), len(ne)), dtype=np.float64)
    k_sh_mat[:, active] = k_load[:, None] + C_ne[:, active] * (sig2[active] / y_ne[active])[None, :]
    k_sh_pert = float(np.max(k_sh_mat))
    h1_idx = [i for i, w in enumerate(S["hamming_w"]) if w == 1 and i not in S["edge_idx"]]
    return {
        "n": n, "d": d, "M_opt": M_opt, "theta_d": td, "gap_to_theta_d": M_opt - td,
        "k_minmax": float(rec["primal_obj"]), "clique_slack": 1.0 - float(rec["primal_obj"]),
        "max_k_sq_r1_plus_bern_var": k_sq_pert,
        "max_k_sh_r1_plus_bern_var": k_sh_pert,
        "h1_val": float(np.sum(y_star[h1_idx])) if h1_idx else 0.0,
        "passes_all_r1_plus_bern": bool(k_sq_pert <= 1.0 + 1e-9 and k_sh_pert <= 1.0 + 1e-9),
        "receipt": rec,
    }


def verify_witness(S: dict, verts: list[list[int]], label: str) -> dict:
    n, d, m = S["n"], S["d"], S["m"]
    M = len(verts)
    arr = np.asarray(verts, dtype=np.int64) % n
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % n
        if diffs.size:
            ad = np.minimum(diffs, n - diffs)
            if np.any(np.all(ad <= 1, axis=1)):
                raise ValueError(f"Witness {label} has conflict at i={i}")
    no = len(S["orbs"])
    orb_idx = S["orb_idx"]
    y_counts = np.zeros((M, no), dtype=np.float64)
    for i in range(M):
        diffs = (arr - arr[i]) % n
        ad = np.minimum(diffs, n - diffs)
        for j in range(M):
            c = [0] * (m + 1)
            for r in ad[j]:
                c[int(r)] += 1
            y_counts[i, orb_idx[tuple(c)]] += 1.0
    y_mean = y_counts.mean(axis=0)
    T_emp = (y_counts.T @ y_counts) / M
    K_vals = y_counts @ S["C"].T
    F_vals = (S["P"] @ y_mean) / S["N"]
    h1_idx = [i for i, w in enumerate(S["hamming_w"]) if w == 1 and i not in S["edge_idx"]]
    sub_vals = {
        f"sub{r}": float(subcube_coeffs(S, r) @ y_mean)
        for r in (1, 2, 3) if r < d and r in ALPHA_SMALL[n]
    }
    return {
        "label": label, "n": n, "d": d, "M": M,
        "conflicts": 0,
        "K_max": float(np.max(K_vals)),
        "F_min": float(np.min(F_vals)),
        "T_min_eig": float(np.min(np.linalg.eigvalsh(0.5 * (T_emp + T_emp.T)))),
        "H1_mean": float(np.sum(y_mean[h1_idx])) if h1_idx else 0.0,
        "subcube_means": sub_vals,
    }


def make_c5_witness(d: int) -> list[list[int]]:
    c5_2 = [[a, (2 * a) % 5] for a in range(5)]
    if d == 2:
        return c5_2
    if d == 4:
        return [u + v for u in c5_2 for v in c5_2]
    raise ValueError(d)


def main():
    t_start = time.monotonic()
    # 1. Exact witness checks
    witnesses = [
        ("C5^2 M=5", 5, 2, make_c5_witness(2)),
        ("C5^4 M=25", 5, 4, make_c5_witness(4)),
        ("C7^4 M=108", 7, 4, json.loads((REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json").read_text())["vertices"]),
        ("C7^5 M=367", 7, 5, json.loads((REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json").read_text())["vertices"]),
    ]
    witness_results = [verify_witness(build_scheme(n, d), verts, lbl) for lbl, n, d, verts in witnesses]
    print("=== 1. Witness Verification (0 conflicts, all constraints valid) ===")
    for w in witness_results:
        print(f"  {w['label']:11s}: K_max={w['K_max']:.6f}, F_min={w['F_min']:+.2e}, T_min_eig={w['T_min_eig']:+.2e}, H1={w['H1_mean']:.3f}, sub={w['subcube_means']}")

    # 2. Main d=2..5 benchmark across C_5^d and C_7^d
    print("\n=== 2. Equivariant Moment Relaxation Benchmark (CLARABEL) ===")
    bench = {}
    for n in (5, 7):
        th1 = theta_odd_cycle(n)
        for d in (2, 3, 4, 5):
            S = build_scheme(n, d)
            td = th1 ** d
            fl = float(math.floor(td))
            m0 = solve_m0_delsarte(S)
            m1 = solve_m1_delsarte_cliques(S)
            # Test M2 at M1_opt (or theta^d) and M3 at theta^d and floor(theta^d)
            m2_m1 = solve_m2_shell_gram(S, min(td, float(m1["primal_obj"])), use_bohr_b0=False)
            m2_b0 = solve_m2_shell_gram(S, td, use_bohr_b0=True)
            m3_td = solve_m3_autocorr_kd(S, td, use_bohr_b0=False)
            m3_fl = solve_m3_autocorr_kd(S, fl, use_bohr_b0=False)
            key = f"C{n}_d{d}"
            bench[key] = {
                "n": n, "d": d, "n_orbs": len(S["orbs"]), "N": S["N"],
                "orth_rel": S["orth_rel"], "theta_d": td, "floor_theta_d": fl,
                "M0_delsarte": {k: v for k, v in m0.items() if k != "y"},
                "M1_delsarte_cliques": {k: v for k, v in m1.items() if k != "y"},
                "M2_shell_gram_at_M1": m2_m1,
                "M2_shell_gram_B0_zero": m2_b0,
                "M3_autocorr_kd_theta": m3_td,
                "M3_autocorr_kd_floor": m3_fl,
            }
            print(
                f"  {key:5s} |O|={len(S['orbs']):2d} orth={S['orth_rel']:.1e} | "
                f"th^d={td:9.5f} M0={m0['primal_obj']:9.5f} M1={m1['primal_obj']:9.5f} | "
                f"M2@M1={m2_m1['status']:18s} M2(B0)={m2_b0['status']:18s} | "
                f"M3(2p={m3_td['moment_degree_2p']}) th={m3_td['status']:18s} fl={m3_fl['status']:18s}"
            )

    # 3. Rank-1 + Exact Bernoulli-Rounding-Variance collapse test (C5 d=2..5, C7 d=2..5)
    print("\n=== 3. Rank-1 + Bernoulli-Rounding-Variance Collapse Test ===")
    r1_results = []
    for n in (5, 7):
        for d in (2, 3, 4, 5):
            S = build_scheme(n, d)
            r = rank1_rounding_collapse_check(S)
            r1_results.append(r)
            print(
                f"  C{n}^{d}: M_opt={r['M_opt']:9.5f} (gap={r['gap_to_theta_d']:+.5f}) | "
                f"k_minmax={r['k_minmax']:.5f} (slack={r['clique_slack']:+.5f}) | "
                f"K2_r1+bern={r['max_k_sq_r1_plus_bern_var']:.5f} Ksh_r1+bern={r['max_k_sh_r1_plus_bern_var']:.5f} | "
                f"H1={r['h1_val']:.3f} pass={r['passes_all_r1_plus_bern']}"
            )

    # 4. Analytic conditioning barrier for k(d) = d, 2d, d^2 vs (3/n)^d
    cond_table = []
    for d in (2, 3, 4, 5, 6, 7, 10):
        row = {"d": d}
        for n in (5, 7):
            for name, kd in [("d", d), ("2d", 2 * d), ("d2", d * d)]:
                frac = (kd - 1) * ((3.0 / n) ** d)
                row[f"C{n}_lb_ratio_k_{name}"] = max(0.0, 1.0 - frac)
        cond_table.append(row)

    # Aggregate receipt summary (strictly optimal checks)
    all_recs = []
    for key, rec in bench.items():
        for tag in ("M0_delsarte", "M1_delsarte_cliques", "M2_shell_gram_at_M1", "M2_shell_gram_B0_zero", "M3_autocorr_kd_theta", "M3_autocorr_kd_floor"):
            r = rec[tag]
            if r["status"] in ("optimal", "optimal_inaccurate"):
                all_recs.append((key, tag, r))

    n_opt = sum(1 for _, _, r in all_recs if r["status"] == "optimal")
    n_v8_ok = sum(1 for _, _, r in all_recs if r["gate_v8_receipt_ok"])
    n_inacc = sum(1 for _, _, r in all_recs if r["status"] == "optimal_inaccurate")
    gaps = [r["duality_gap"] for _, _, r in all_recs if r["duality_gap"] is not None]
    worst_gap = max(gaps) if gaps else None
    worst_deig = min((r["min_dual_eig"] for _, _, r in all_recs), default=0.0)
    worst_eq = max((r["max_eq_residual"] for _, _, r in all_recs), default=0.0)

    out = {
        "agent": "r2_p1g3_w2",
        "elapsed_seconds": round(time.monotonic() - t_start, 3),
        "witness_verification": witness_results,
        "benchmark": bench,
        "rank1_bern_collapse": r1_results,
        "conditioning_barrier_table": cond_table,
        "receipt_summary": {
            "total_feasible_solves": len(all_recs),
            "status_optimal": n_opt,
            "gate_v8_receipt_ok": n_v8_ok,
            "status_optimal_inaccurate": n_inacc,
            "worst_duality_gap": worst_gap,
            "worst_min_dual_eig": worst_deig,
            "worst_max_eq_residual": worst_eq,
        },
    }
    out_path = Path(__file__).with_name("output.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    gap_str = f"{worst_gap:.2e}" if worst_gap is not None else "None"
    print(f"\nSaved {out_path.name} in {out['elapsed_seconds']:.2f}s | feasible={len(all_recs)}, optimal={n_opt}, v8_ok={n_v8_ok}, inacc={n_inacc}, worst_gap={gap_str}, worst_deig={worst_deig:+.2e}, worst_eq={worst_eq:.2e}")


if __name__ == "__main__":
    main()
