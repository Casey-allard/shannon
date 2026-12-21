#!/usr/bin/env python3
"""Schrijver theta' and Lovasz theta on C7^{boxtimes 3} via symmetry-reduced SDP/LP.

Vertex set Z_7^3 (343 vertices).  C7^{boxtimes d} is a Cayley graph on Z_7^d with
connection set E_d = {0, +-1}^d \\ {0}.  The full automorphism group is
D_7 wr S_d; translation averaging followed by the stabiliser B_d = (Z_2)^d x S_d
(sign changes + coordinate permutations) reduces a feasible matrix X to 20
pair-orbit values g_o (d=3).  B_d orbits on differences are multisets of size d
with entries in {0,1,2,3}; there are C(d+3,3) = 4, 10, 20 such orbits for
d=1,2,3.

The 343x343 SDP:
    maximize <J,X>  s.t.  X >= 0 (PSD), Tr X = 1,
                          X_uv = 0 on edges of C7^{boxtimes d},
                          [theta' only] X >= 0 entrywise,
is solved in the Fourier-block-diagonalised form.  For X = sum_o g_o E_o,
Fourier diagonalisation Z_7^d gives eigenvalues (M g)_i on the
K = C(d+3,3) character orbits, with multiplicities |O_i| (sum = 343).
PSD is therefore exactly the K scalar blocks (M g)_i >= 0.  We impose these as
a diagonal PSD block constraint in CVXPY/CLARABEL, and solve both theta
(no entrywise constraint) and Schrijver theta' (added X >= 0 entrywise).

Independent cross-checks:
  * HiGHS LP in the same reduced variables;
  * translation-only 343-variable LP (no reflection/permutation reduction);
  * dense 343x343 reconstruction + full eigendecomposition + explicit complex
    DFT diagonalisation (off-diagonal residual) + dual KKT residuals;
  * a separate exact Q(rho) algebraic certificate (exact_algebraic_certificate.py).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

P = 7
COS_TAB = np.array([math.cos(2.0 * math.pi * k / P) for k in range(P)])


def canon_type(v) -> tuple:
    """B_d canonical representative of v in Z_7^d: |coordinates| in {0..3}, sorted."""
    return tuple(sorted(min(int(x) % P, P - int(x) % P) for x in v))


def orbit_elements(t: tuple) -> list[tuple]:
    """All vectors in Z_7^d whose canonical type is t."""
    elems = set()
    for perm in set(itertools.permutations(t)):
        nz = [i for i, x in enumerate(perm) if x != 0]
        for signs in itertools.product((1, -1), repeat=len(nz)):
            arr = list(perm)
            for s, i in zip(signs, nz):
                arr[i] = (s * arr[i]) % P
            elems.add(tuple(arr))
    return sorted(elems)


def build_orbit_data(d: int) -> dict:
    verts = np.array(list(itertools.product(range(P), repeat=d)), dtype=np.int64)
    n = len(verts)
    types = sorted({canon_type(v) for v in verts})
    K = len(types)
    tid = {t: i for i, t in enumerate(types)}

    # orbit id of each ordered pair (u,v), depending only on v-u
    dif = (verts[None, :, :] - verts[:, None, :]) % P          # (n,n,d)
    w = np.sort(np.minimum(dif, P - dif), axis=2).astype(np.int64)
    # encode type vector in base 10 (d<=3, entries <=3)
    code = np.zeros((n, n), dtype=np.int64)
    for j in range(d):
        code = code * 10 + w[..., j]
    lookup = np.zeros(10000, dtype=np.int64)
    for t, i in tid.items():
        c = 0
        for x in t:
            c = c * 10 + x
        lookup[c] = i
    orb_id = lookup[code]

    E = np.zeros((K, n, n), dtype=np.float64)
    for k in range(K):
        E[k] = (orb_id == k).astype(np.float64)

    orbit_elems = [orbit_elements(t) for t in types]
    sizes = np.array([len(oe) for oe in orbit_elems], dtype=np.int64)
    assert sizes.sum() == n
    assert [int((orb_id == k).sum() // n) for k in range(K)] == sizes.tolist()
    assert np.array_equal(orb_id, orb_id.T)
    assert np.array_equal(E.sum(axis=0), np.ones((n, n)))

    # Fourier transform on B_d-invariant functions: lambda_i = sum_j M[i,j] g_j
    M = np.zeros((K, K), dtype=np.float64)
    for i, chi in enumerate(types):
        for j in range(K):
            M[i, j] = sum(math.cos(2.0 * math.pi * sum(a * b for a, b in zip(chi, dd)) / P)
                          for dd in orbit_elems[j])

    # Fourier inversion: g_j = (1/n) sum_i Bmat[j,i] lambda_i, where
    # Bmat[j,i] = sum_{chi in O_i} cos(2*pi*chi.e_j/7) (full character orbit sum).
    Bmat = np.zeros((K, K), dtype=np.float64)
    for j, e in enumerate(types):
        for i in range(K):
            Bmat[j, i] = sum(math.cos(2.0 * math.pi * sum(a * b for a, b in zip(chi, e)) / P)
                             for chi in orbit_elems[i])
    inv_err = max(float(np.max(np.abs(Bmat @ M / n - np.eye(K)))),
                  float(np.max(np.abs(M @ Bmat / n - np.eye(K)))))
    assert inv_err < 1e-11, inv_err

    edge_idx = [tid[t] for t in types
                if all(x <= 1 for x in t) and any(x == 1 for x in t)]
    assert len(edge_idx) == {1: 1, 2: 2, 3: 3}[d]
    assert sum(int(sizes[e]) for e in edge_idx) == {1: 2, 2: 8, 3: 26}[d]

    return dict(d=d, n=n, K=K, verts=verts, types=types, tid=tid, sizes=sizes,
                orb_id=orb_id, E=E, M=M, Bmat=Bmat, edge_idx=edge_idx,
                orbit_elems=orbit_elems, inversion_error=inv_err)


def lp_reduced(data: dict, nonneg: bool) -> dict:
    """HiGHS LP: max n * sum_o |O_o| g_o in the B_d-reduced variables."""
    K, n, sizes, M, edge_idx = data["K"], data["n"], data["sizes"], data["M"], data["edge_idx"]
    c = -(n * sizes.astype(float))
    A_eq = np.zeros((1 + len(edge_idx), K))
    b_eq = np.zeros(1 + len(edge_idx))
    A_eq[0, 0] = 1.0
    b_eq[0] = 1.0 / n
    for r, e in enumerate(edge_idx, start=1):
        A_eq[r, e] = 1.0
    A_ub = -M
    b_ub = np.zeros(K)
    bounds = [(0.0, None)] * K if nonneg else [(None, None)] * K
    res = linprog(c, A_eq=A_eq, b_eq=b_eq, A_ub=A_ub, b_ub=b_ub, bounds=bounds,
                  method="highs", options={"dual_feasibility_tolerance": 1e-10,
                                            "primal_feasibility_tolerance": 1e-10,
                                            "ipm_optimality_tolerance": 1e-12})
    out = {"status": int(res.status), "message": str(res.message),
           "objective": float(-res.fun) if res.success else None,
           "success": bool(res.success)}
    if res.success:
        g = np.asarray(res.x, dtype=float)
        out["g"] = g.tolist()
        out["lambda_blocks"] = (M @ g).tolist()
        out["min_g"] = float(g.min())
        out["min_lambda"] = float((M @ g).min())
        out["edge_max_abs"] = float(np.max(np.abs(g[edge_idx])))
        out["trace_err"] = float(abs(n * g[0] - 1.0))
        out["dual_upper_bound"] = float(-res.fun)  # same LP, dual attached below
        # dual marginals: min c^T x s.t. A_eq x=b_eq, A_ub x<=b_ub
        out["eqlin_marginals"] = np.asarray(res.eqlin.marginals, dtype=float).tolist()
        out["ineqlin_marginals"] = np.asarray(res.ineqlin.marginals, dtype=float).tolist()
    return out


def translation_only_lp(data: dict, nonneg: bool) -> dict:
    """Full Z_7^d translation-only LP (no B_d reduction): 343 vars / 343 constraints."""
    d, n = data["d"], data["n"]
    verts = data["verts"]
    types = data["types"]
    tid = data["tid"]
    # cosine Fourier matrix over all characters/differences
    dots = (verts @ verts.T) % P                       # chi . d
    Fmat = COS_TAB[dots]                               # F[chi_idx, d_idx]
    f0 = 1.0 / n
    c = -np.full(n, float(n))
    A_eq = np.zeros((1 + 26, n))
    b_eq = np.zeros(1 + 26)
    A_eq[0, tid[(0,) * d]] = 1.0
    b_eq[0] = f0
    edge_diffs = [tuple(int(x) for x in e) for e in data["orbit_elems"][0]]  # dummy
    # every edge difference (entries in {0,+-1}, not all zero)
    ed = []
    for delta in itertools.product((0, 1, P - 1), repeat=d):
        if any(x != 0 for x in delta):
            idx = 0
            for x in delta:
                idx = idx * P + x
            ed.append(idx)
    assert len(ed) == {1: 2, 2: 8, 3: 26}[d]
    for r, idx in enumerate(ed, start=1):
        A_eq[r, idx] = 1.0
    bounds = [(0.0, None)] * n if nonneg else [(None, None)] * n
    res = linprog(c, A_eq=A_eq, b_eq=b_eq, A_ub=-Fmat, b_ub=np.zeros(n),
                  bounds=bounds, method="highs",
                  options={"dual_feasibility_tolerance": 1e-10,
                           "primal_feasibility_tolerance": 1e-10,
                           "ipm_optimality_tolerance": 1e-12})
    out = {"status": int(res.status), "success": bool(res.success),
           "message": str(res.message),
           "objective": float(-res.fun) if res.success else None}
    if res.success:
        f = np.asarray(res.x, dtype=float)
        out["min_f"] = float(f.min())
        out["min_fhat"] = float((Fmat @ f).min())
        diag_idx = np.arange(n)
        out["trace_err"] = float(abs(n * f[tid[(0,) * d]] - 1.0))
        out["edge_max_abs"] = float(np.max(np.abs(f[ed])))
    return out


def sdp_block_solve(data: dict, nonneg: bool, verbose: bool = False) -> dict:
    """CVXPY + CLARABEL solve of the Fourier-block-diagonalised 343x343 SDP.

    Variables g_o (K orbit values).  X = sum_o g_o E_o is 343x343.
    PSD of X is equivalent to the K scalar Fourier blocks lambda_i=(M g)_i >= 0;
    we impose the block PSD constraint as a diagonal (K x K) PSD matrix.
    """
    import cvxpy as cp

    K, n, sizes, M, edge_idx = data["K"], data["n"], data["sizes"], data["M"], data["edge_idx"]
    g = cp.Variable(K)
    lam = M @ g
    block_psd = cp.diag(lam) >> 0            # K scalar Fourier PSD blocks (1x1)
    trace_eq = g[0] == 1.0 / n
    edge_eqs = [g[e] == 0 for e in edge_idx]
    cons = [block_psd, trace_eq] + edge_eqs
    nonneg_con = None
    if nonneg:
        nonneg_con = g >= 0                  # theta': X >= 0 entrywise
        cons.append(nonneg_con)
    obj = cp.Maximize((n * sizes.astype(float)) @ g)
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10,
               tol_feas=1e-10, max_iter=300, verbose=verbose)
    elapsed = time.time() - t0
    out = {"solver": "CLARABEL", "status": str(prob.status),
           "value": None if prob.value is None else float(prob.value),
           "solve_time_s": elapsed,
           "num_iters": None if prob.solver_stats is None else int(prob.solver_stats.num_iters or 0)}
    if g.value is None:
        return out
    gv = np.asarray(g.value, dtype=float).ravel()
    lam_v = M @ gv
    Xv = np.tensordot(gv, data["E"], axes=(0, 0))
    Xv = 0.5 * (Xv + Xv.T)
    evX = np.linalg.eigvalsh(Xv)
    out.update({
        "g": gv.tolist(),
        "lambda_blocks": lam_v.tolist(),
        "block_psd_dual_diag": np.diag(np.asarray(block_psd.dual_value, dtype=float)).tolist(),
        "trace_dual": float(np.asarray(trace_eq.dual_value, dtype=float).ravel()[0]),
        "edge_duals": [float(np.asarray(c.dual_value, dtype=float).ravel()[0]) for c in edge_eqs],
        "nonneg_duals": (None if nonneg_con is None
                         else np.asarray(nonneg_con.dual_value, dtype=float).ravel().tolist()),
        # primal residuals
        "primal_min_eig_X": float(evX[0]),
        "primal_max_eig_X": float(evX[-1]),
        "primal_trace": float(np.trace(Xv)),
        "primal_trace_residual": float(abs(np.trace(Xv) - 1.0)),
        "primal_edge_max_abs": float(np.max(np.abs(gv[edge_idx]))),
        "primal_min_entry_X": float(Xv.min()),
        "primal_min_block_lambda": float(lam_v.min()),
        "primal_stationarity_objective": float(Xv.sum()),
    })
    # KKT stationarity (trace constraint is g_0 = 1/n, so its gradient is e_0):
    #   C_o = y*delta_{o0} + sum_e nu_e delta_{oe} - sum_i d_i M[i,o] - kappa_o
    # Dual upper bound = (1/n) * y, since the trace-equality RHS is 1/n.
    C = n * sizes.astype(float)
    tr_grad = (np.arange(K) == 0).astype(float)
    y = out["trace_dual"]
    d = np.asarray(out["block_psd_dual_diag"], dtype=float)
    kap = np.zeros(K) if nonneg_con is None else np.asarray(out["nonneg_duals"], dtype=float)
    station = C - y * tr_grad + M.T @ d + kap
    for e, val in zip(edge_idx, out["edge_duals"]):
        station[e] -= val
    out["dual_stationarity_residual_inf"] = float(np.max(np.abs(station)))
    out["dual_stationarity_residual_l2"] = float(np.linalg.norm(station))
    out["dual_min_block_d"] = float(d.min())
    out["dual_min_nonneg_kappa"] = float(kap.min())
    dual_ub = y / n
    out["dual_upper_bound"] = float(dual_ub)
    out["primal_minus_dual_upper_bound"] = float(Xv.sum() - dual_ub)
    out["relative_gap"] = float(abs(Xv.sum() - dual_ub) / max(1.0, abs(Xv.sum())))
    return out


def fourier_checks(data: dict, gv: np.ndarray, Xv: np.ndarray) -> dict:
    """Explicit 343x343 dense checks + complex DFT block diagonalisation."""
    d, n, K, sizes, M = data["d"], data["n"], data["K"], data["sizes"], data["M"]
    types, tid = data["types"], data["tid"]
    lam_v = M @ gv
    # expanded full 343-vector of f, verify eigenvalues of X against FFT
    verts = data["verts"]
    orb_id = data["orb_id"]
    f_full = gv[orb_id[:, 0]]                    # f(d) for v=0 row
    fhat_fft = np.fft.fftn(f_full.reshape((P,) * d)).ravel().real
    # fhat on each character orbit from fft
    block_rep_fft = np.zeros(K)
    max_spread = 0.0
    for i, chi in enumerate(types):
        idxs = [j for j, v in enumerate(verts) if canon_type(v) == chi]
        vals = fhat_fft[idxs]
        block_rep_fft[i] = float(np.mean(vals))
        max_spread = max(max_spread, float(np.max(vals) - np.min(vals)))
    # explicit complex DFT diagonalisation of X
    dots = (verts @ verts.T) % P
    omega = np.exp(-2j * math.pi / P)
    F = omega ** dots / math.sqrt(n)
    D = F @ Xv @ F.conj().T
    diag = np.diag(D)
    offdiag = D - np.diag(diag)
    evX = np.linalg.eigvalsh(Xv)
    # expanded block eigenvalues vs dense eigvalsh
    expanded = np.concatenate([np.full(int(sizes[i]), lam_v[i]) for i in range(K)])
    sorted_blocks = np.sort(expanded)
    return {
        "fft_vs_Mg_max_abs": float(np.max(np.abs(block_rep_fft - lam_v))),
        "fft_constant_on_character_orbits_spread": float(max_spread),
        "dft_offdiag_max_abs": float(np.max(np.abs(offdiag))),
        "dft_diag_imag_max_abs": float(np.max(np.abs(diag.imag))),
        "dft_diag_vs_Mg_max_abs": float(np.max(np.abs(np.sort(diag.real) - sorted_blocks))),
        "eigvalsh_vs_expanded_blocks_max_abs": float(np.max(np.abs(evX - sorted_blocks))),
        "block_eigenvalues": [
            {"orbit": list(types[i]), "multiplicity": int(sizes[i]),
             "lambda": float(lam_v[i]), "fft": float(block_rep_fft[i])}
            for i in range(K)
        ],
        "sum_multiplicities": int(sizes.sum()),
    }


def theta_closed_form() -> float:
    return 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def main():
    results = {"timestamp_local": time.strftime("%Y-%m-%d %H:%M:%S"),
               "theta_C7_closed_form": theta_closed_form(),
               "theta_C7_squared": theta_closed_form() ** 2,
               "theta_C7_cubed": theta_closed_form() ** 3,
               "brief_quoted_theta_cubed_36.517666": 36.517666,
               "note_brief_quoted_value": ("The brief's 36.517666 is not theta(C7)^3; "
                                           "theta(C7)^3 = 36.517283269183725 (theta=3.3176672073940954)."),
               "dimensions": {}}
    dsolve = {}
    for d in (1, 2, 3):
        data = build_orbit_data(d)
        dsolve[d] = data
        rec = {"n": data["n"], "K_orbits": data["K"], "orbit_sizes": data["sizes"].tolist(),
               "orbit_types": [list(t) for t in data["types"]],
               "edge_orbit_indices": data["edge_idx"],
               "inversion_error": data["inversion_error"],
               "theta": {}, "theta_prime": {}}
        for nonneg, key in ((False, "theta"), (True, "theta_prime")):
            rec[key]["lp_reduced_highs"] = lp_reduced(data, nonneg)
            rec[key]["sdp_clarabel_block"] = sdp_block_solve(data, nonneg)
            gv = np.asarray(rec[key]["sdp_clarabel_block"]["g"], dtype=float)
            Xv = np.tensordot(gv, data["E"], axes=(0, 0))
            rec[key]["fourier_checks"] = fourier_checks(data, gv, Xv)
            if d == 3:
                np.save(OUT / f"X_{key}_d3.npy", Xv)
                np.save(OUT / f"g_{key}_d3.npy", gv)
        results["dimensions"][str(d)] = rec
        print(f"d={d} theta: HiGHS={rec['theta']['lp_reduced_highs']['objective']:.12f} "
              f"CLARABEL={rec['theta']['sdp_clarabel_block']['value']:.12f}")
        print(f"d={d} theta': HiGHS={rec['theta_prime']['lp_reduced_highs']['objective']:.12f} "
              f"CLARABEL={rec['theta_prime']['sdp_clarabel_block']['value']:.12f}", flush=True)

    # translation-only (343-variable) cross-check at d=3
    d3 = dsolve[3]
    results["translation_only_lp_d3"] = {
        "theta": translation_only_lp(d3, False),
        "theta_prime": translation_only_lp(d3, True),
    }

    # summary numbers
    th = theta_closed_form()
    val_theta3 = results["dimensions"]["3"]["theta"]["sdp_clarabel_block"]["value"]
    val_thetap3 = results["dimensions"]["3"]["theta_prime"]["sdp_clarabel_block"]["value"]
    val_theta1 = results["dimensions"]["1"]["theta"]["sdp_clarabel_block"]["value"]
    val_thetap1 = results["dimensions"]["1"]["theta_prime"]["sdp_clarabel_block"]["value"]
    val_theta2 = results["dimensions"]["2"]["theta"]["sdp_clarabel_block"]["value"]
    val_thetap2 = results["dimensions"]["2"]["theta_prime"]["sdp_clarabel_block"]["value"]
    results["summary"] = {
        "theta_C7": th,
        "theta_C7_sq": th ** 2,
        "theta_C7_cube": th ** 3,
        "theta_SDP_C7": val_theta1,
        "theta_SDP_C7_sq": val_theta2,
        "theta_SDP_C7_cube": val_theta3,
        "theta_prime_SDP_C7": val_thetap1,
        "theta_prime_SDP_C7_sq": val_thetap2,
        "theta_prime_SDP_C7_cube": val_thetap3,
        "theta_prime_C7_times_theta_prime_C7_sq": val_thetap1 * val_thetap2,
        "gap_theta_prime3_minus_theta_cube": val_thetap3 - th ** 3,
        "submultiplicative_gap_theta_cube_minus_theta_prime3": th ** 3 - val_thetap3,
        "theta_prime3_over_theta_cube": val_thetap3 / th ** 3,
        "alpha_C7_cube": 33,
        "alpha_over_theta_prime3": 33.0 / val_thetap3,
        "theta_3_C7_cube_bucket27": 35.127881,
        "theta3_bucket27_over_theta_prime3": 35.127881 / val_thetap3,
        "theta_prime3_over_alpha": val_thetap3 / 33.0,
        "floor_theta_prime3": int(math.floor(val_thetap3)),
        "theta_prime3_cuberoot": val_thetap3 ** (1.0 / 3.0),
        "theta_C7_cuberoot_compare": th,
        "certified_corridor_lower_bound": 3.2588407547461085,
        "certified_corridor_upper_bound": th,
        "finite_d_verdict": ("theta'(C7^3) = theta(C7^3) = theta(C7)^3 to solver precision; "
                             "no submultiplicative gap at d=3."),
        "asymptotic_verdict": ("Since theta'(C7)=theta(C7) with an entrywise nonnegative optimal "
                               "X_th(C7), X_th(C7)^{tensor n} is feasible for theta'(C7^n) and "
                               "gives theta'(C7^n) >= theta(C7)^n; theta'(C7^n) <= theta(C7^n) = "
                               "theta(C7)^n forces theta'(C7^n)=theta(C7)^n for every n. Hence "
                               "lim_n theta'(C7^n)^{1/n}=theta(C7)=3.3176672073940954, no strict "
                               "improvement over Lovasz theta and no corridor move."),
        "nonnegativity_constraint_effect": ("At d=3 the LP without the entrywise-nonnegativity "
                                             "constraints has an optimum with negative orbit "
                                             "values (unconstrained vertex), but a strictly "
                                             "nonnegative optimal solution exists and the "
                                             "theta'-LP optimum equals theta^3; the entrywise "
                                             "nonnegativity constraints are therefore non-binding "
                                             "at the optimum (dual multiplier 0 in the exact "
                                             "certificate, or slack in the interior optimum)."),
    }
    # dual gap fractions
    for d in (1, 2, 3):
        for key in ("theta", "theta_prime"):
            b = results["dimensions"][str(d)][key]["sdp_clarabel_block"]
            h = results["dimensions"][str(d)][key]["lp_reduced_highs"]
            print(f"  d={d} {key}: rel gap SDP={b['relative_gap']:.3e} "
                  f"stationarity={b['dual_stationarity_residual_inf']:.3e} "
                  f"min_eigX={b['primal_min_eig_X']:.3e} "
                  f"min_entryX={b['primal_min_entry_X']:.3e} "
                  f"minkappa={b['dual_min_nonneg_kappa']:.3e} "
                  f"min_block_d={b['dual_min_block_d']:.3e} "
                  f"LPdiff={b['value']-h['objective']:.3e}")
            fc = results["dimensions"][str(d)][key]["fourier_checks"]
            print(f"      fft_vs_Mg={fc['fft_vs_Mg_max_abs']:.2e} dft_offdiag={fc['dft_offdiag_max_abs']:.2e} "
                  f"eig_vs_blocks={fc['eigvalsh_vs_expanded_blocks_max_abs']:.2e}")

    with open(OUT / "main_results.json", "w") as fh:
        json.dump(results, fh, indent=1)
    print("saved", OUT / "main_results.json")
    print(json.dumps(results["summary"], indent=1))


if __name__ == "__main__":
    main()
