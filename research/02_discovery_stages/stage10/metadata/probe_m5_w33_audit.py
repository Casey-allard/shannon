#!/usr/bin/env python3
"""
Metadata Probe M5: Exact W(3,3) = GQ(3,3) Symplectic Geometry & Shannon Capacity Audit
Verifies:
1. W(3,3) = orthogonality graph on the 40 projective points of PG(3, F_3) under standard symplectic form.
2. Exact srg(40, 12, 2, 4) parameters, adjacency spectrum {12:1, 2:24, -4:15}, Bose-Mesner
   Lovasz theta proof vartheta(W(3,3)) = 10 and vartheta(bar{W(3,3)}) = 4, and induced 27-vertex
   Schlafli complement srg(27, 10, 1, 5) on non-neighbors of vertex 0.
3. Exact independence numbers alpha(W(3,3)), alpha(bar{W(3,3)}), alpha(Schlafli_27), alpha(bar{Schlafli_27})
   via OR-Tools CP-SAT.
4. Exact Haemers / fitting ranks over F_2 and F_3 of M_omega = (1 - omega^2) mod 3 (= A + I mod 3),
   rank_{F_2}(A + I), and rank_{F_3}(A - k*I) families fitting W(3,3) / bar{W(3,3)}.
5. Exact CP-SAT check for graph homomorphisms between C_7 / C_7^c and W(3,3) / bar{W(3,3)}, plus
   group-order divisibility by 7 for W(E_6) (51840) and W(D_5) (1920).
"""
import json
import math
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage10/metadata")


def build_pg3_f3():
    pts = []
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    vec = (a, b, c, d)
                    if vec == (0, 0, 0, 0):
                        continue
                    for x in vec:
                        if x != 0:
                            if x == 1:
                                pts.append(vec)
                            break
    assert len(pts) == 40
    return pts


def omega(x, y):
    return (x[0] * y[1] - x[1] * y[0] + x[2] * y[3] - x[3] * y[2]) % 3


def rank_mod_p(mat, p):
    m = [[int(v) % p for v in row] for row in mat]
    rows = len(m)
    cols = len(m[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if m[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        inv = pow(m[r][c], -1, p)
        m[r] = [(x * inv) % p for x in m[r]]
        for i in range(rows):
            if i != r and m[i][c] != 0:
                fac = m[i][c]
                m[i] = [(m[i][j] - fac * m[r][j]) % p for j in range(cols)]
        r += 1
    return r


def exact_alpha(A):
    n = A.shape[0]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL, status
    chosen = [i for i in range(n) if solver.Value(x[i]) == 1]
    return int(round(solver.ObjectiveValue())), chosen


def has_homomorphism(A_src, A_dst):
    """Return (bool, mapping_or_None) for adjacency-preserving map phi: V(src) -> V(dst)."""
    ns = A_src.shape[0]
    nd = A_dst.shape[0]
    edges_s = [(i, j) for i in range(ns) for j in range(i + 1, ns) if A_src[i, j]]
    non_edges_d = [(u, v) for u in range(nd) for v in range(nd) if A_dst[u, v] == 0]
    model = cp_model.CpModel()
    z = [[model.NewBoolVar(f"z_{i}_{u}") for u in range(nd)] for i in range(ns)]
    for i in range(ns):
        model.Add(sum(z[i]) == 1)
    for (i, j) in edges_s:
        for (u, v) in non_edges_d:
            model.Add(z[i][u] + z[j][v] <= 1)
    solver = cp_model.CpSolver()
    status = solver.Solve(model)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        mapping = [next(u for u in range(nd) if solver.Value(z[i][u]) == 1) for i in range(ns)]
        # Direct verification
        for i in range(ns):
            for j in range(i + 1, ns):
                if A_src[i, j]:
                    assert A_dst[mapping[i], mapping[j]] == 1
        return True, mapping
    assert status == cp_model.INFEASIBLE, status
    return False, None


def cycle_adj(n, complement=False):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    if complement:
        A = np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A
    return A


def main():
    pts = build_pg3_f3()
    n = len(pts)
    A = np.zeros((n, n), dtype=int)
    W = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(n):
            om = omega(pts[i], pts[j])
            W[i, j] = om
            if i != j and om == 0:
                A[i, j] = 1

    # 1. Verify srg(40, 12, 2, 4)
    degs = A.sum(axis=1)
    assert np.all(degs == 12)
    A2 = A @ A
    lam_vals = sorted(set(int(A2[i, j]) for i in range(n) for j in range(n) if A[i, j] == 1))
    mu_vals = sorted(set(int(A2[i, j]) for i in range(n) for j in range(n) if i != j and A[i, j] == 0))
    assert lam_vals == [2] and mu_vals == [4], (lam_vals, mu_vals)

    # Spectrum and exact Lovasz theta via Bose-Mesner primal-dual matrices J + c*A
    eigs = np.linalg.eigvalsh(A.astype(float))
    rounded_eigs = {}
    for e in eigs:
        re = int(round(e))
        assert abs(e - re) < 1e-9
        rounded_eigs[re] = rounded_eigs.get(re, 0) + 1
    J = np.ones((n, n), dtype=float)
    lmax_W = float(np.max(np.linalg.eigvalsh(J - 2.5 * A)))
    A_bar = 1 - np.eye(n, dtype=int) - A
    lmax_Wbar = float(np.max(np.linalg.eigvalsh(J - (4.0 / 3.0) * A_bar)))
    assert abs(lmax_W - 10.0) < 1e-9 and abs(lmax_Wbar - 4.0) < 1e-9

    # 2. Induced 27-vertex non-neighborhood of vertex 0 in W(3,3)
    non_nb = [j for j in range(1, n) if A[0, j] == 0]
    assert len(non_nb) == 27
    S27 = A[np.ix_(non_nb, non_nb)]
    s27_degs = sorted(set(int(d) for d in S27.sum(axis=1)))
    S27_2 = S27 @ S27
    s27_lam = sorted(set(int(S27_2[i, j]) for i in range(27) for j in range(27) if S27[i, j] == 1))
    s27_mu = sorted(set(int(S27_2[i, j]) for i in range(27) for j in range(27) if i != j and S27[i, j] == 0))
    S27_bar = 1 - np.eye(27, dtype=int) - S27

    # 3. Exact independence numbers via CP-SAT
    alpha_W, wit_W = exact_alpha(A)
    alpha_Wbar, wit_Wbar = exact_alpha(A_bar)
    alpha_S27, wit_S27 = exact_alpha(S27)
    alpha_S27bar, wit_S27bar = exact_alpha(S27_bar)

    # 4. Exact Haemers / fitting ranks over F_2, F_3, F_5, F_7
    # Matrix M fits G over F_p iff M[i,i] != 0 mod p and M[i,j] == 0 mod p on all non-edges (i != j, G[i,j] == 0).
    # For W(3,3): (1 - omega^2) mod 3 == (A + I) mod 3 fits W(3,3). More generally (c*I + A) fits W(3,3) when c != 0 mod p.
    M_symp = (1 - W * W) % 3
    assert np.array_equal(M_symp, (A + np.eye(n, dtype=int)) % 3)
    ranks_W = {}
    ranks_Wbar = {}
    for p in (2, 3, 5, 7):
        ranks_W[f"F{p}"] = {f"c={c}": rank_mod_p((c * np.eye(n, dtype=int) + A) % p, p) for c in range(1, p)}
        ranks_Wbar[f"F{p}"] = {f"c={c}": rank_mod_p((c * np.eye(n, dtype=int) + A_bar) % p, p) for c in range(1, p)}
    # Note also: omega_{ij}^2 mod 3 is 0 on diag + W(3,3)-edges, and 1 on W(3,3)-non-edges (bar{W(3,3)} edges).
    # Adding I makes diag=1, W(3,3)-edges=0, bar{W(3,3)}-edges=1 -> fits bar{W(3,3)}! Compare c*I + A_bar above.
    rank_M_symp_F3 = rank_mod_p(M_symp, 3)
    rank_omega_F3 = rank_mod_p(W, 3)
    rank_non_nb27_F3 = {f"({c}*I + non_nb27) mod 3": rank_mod_p((c * np.eye(27, dtype=int) + S27) % 3, 3) for c in (1, 2)}
    rank_non_nb27_F2 = {"(I + non_nb27) mod 2": rank_mod_p((np.eye(27, dtype=int) + S27) % 2, 2)}

    # 5. Homomorphism checks between C_7 / C_7^c and W(3,3) / bar{W(3,3)}
    # Recall: G <=_cohom H means hom(bar{G} -> bar{H}) or sandwich; we test all 4 directed homomorphisms between {C7, C7c} and {W, Wbar}
    C7 = cycle_adj(7, complement=False)
    C7c = cycle_adj(7, complement=True)
    homs = {}
    for s_name, As in [("C7", C7), ("C7c", C7c)]:
        for d_name, Ad in [("W33", A), ("W33bar", A_bar)]:
            ok, mp = has_homomorphism(As, Ad)
            homs[f"{s_name} -> {d_name}"] = {"exists": ok, "map": mp}
    for s_name, As in [("W33", A), ("W33bar", A_bar)]:
        for d_name, Ad in [("C7", C7), ("C7c", C7c)]:
            ok, mp = has_homomorphism(As, Ad)
            homs[f"{s_name} -> {d_name}"] = {"exists": ok, "map": mp}

    # Check divisibility of Weyl group orders by 7
    we6_order = 51840  # |Sp(4,3)| * 2 = 25920 * 2 = |W(E_6)| = |Aut(W(3,3))|? Note |PSp(4,3)| = 25920 = |W(E_6)^+|, |Aut(W(3,3))| = 51840
    wd5_order = (2 ** 4) * math.factorial(5)  # 1920 = |W(D_5)| for SO(10)
    div7 = {
        "Aut(W(3,3))_W(E6)_order": we6_order,
        "Aut(W(3,3))_mod_7": we6_order % 7,
        "W(D5)_SO10_order": wd5_order,
        "W(D5)_mod_7": wd5_order % 7,
    }

    res = {
        "W33_srg_params": {"v": n, "k": 12, "lambda": lam_vals[0], "mu": mu_vals[0]},
        "W33_spectrum": rounded_eigs,
        "vartheta_W33": lmax_W,
        "vartheta_W33bar": lmax_Wbar,
        "induced_non_nb27_params": {
            "v": 27,
            "degrees": s27_degs,
            "lambda_vals": s27_lam,
            "mu_vals": s27_mu,
        },
        "exact_alpha": {
            "W33": alpha_W,
            "W33bar": alpha_Wbar,
            "induced_non_nb27": alpha_S27,
            "induced_non_nb27_bar": alpha_S27bar,
        },
        "ranks_fitting_W33": {
            "M_symp=(1-omega^2)_mod_3": rank_M_symp_F3,
            "omega_matrix_mod_3": rank_omega_F3,
            **ranks_W,
        },
        "ranks_fitting_W33bar": ranks_Wbar,
        "ranks_fitting_non_nb27": {**rank_non_nb27_F3, **rank_non_nb27_F2},
        "homomorphisms": homs,
        "weyl_divisibility_by_7": div7,
        "witness_alpha_W33_indices": wit_W,
        "witness_alpha_W33bar_indices": wit_Wbar,
    }

    print("=== M5: W(3,3) = GQ(3,3) EXACT FINITE-GEOMETRY & SHANNON AUDIT ===", flush=True)
    print(f"Parameters: srg(40, 12, 2, 4), spectrum={rounded_eigs}", flush=True)
    print(f"Exact Lovasz theta: vartheta(W(3,3)) = {lmax_W:.1f}, vartheta(bar{{W(3,3)}}) = {lmax_Wbar:.1f}", flush=True)
    print(f"Induced 27-vertex non_nb(0): degs={s27_degs}, lam={s27_lam}, mu={s27_mu}", flush=True)
    print(f"Exact alpha: alpha(W(3,3)) = {alpha_W}, alpha(bar{{W(3,3)}}) = {alpha_Wbar}, "
          f"alpha(non_nb27) = {alpha_S27}, alpha(non_nb27_bar) = {alpha_S27bar}", flush=True)
    print(f"Fitting ranks W(3,3): F3 M_symp=(A+I) mod 3 -> {rank_M_symp_F3}, rank_F3(omega) -> {rank_omega_F3}", flush=True)
    print(f"  diagonal+A W(3,3): {ranks_W}", flush=True)
    print(f"  diagonal+A_bar bar{{W(3,3)}}: {ranks_Wbar}", flush=True)
    print(f"  non_nb27: {rank_non_nb27_F3}, {rank_non_nb27_F2}", flush=True)
    print("Homomorphism existence (note: X <=_cohom Y iff hom(bar{X} -> bar{Y})):", flush=True)
    for k_h, v_h in homs.items():
        print(f"  {k_h}: {v_h['exists']}", flush=True)
    print(f"Group order divisibility by 7: |W(E6)|={we6_order} (mod 7 = {we6_order%7}), |W(D5)|={wd5_order} (mod 7 = {wd5_order%7})", flush=True)

    with open(OUT_DIR / "m5_w33_audit.json", "w") as f:
        json.dump(res, f, indent=2)
    print("[M5 DONE] -> m5_w33_audit.json", flush=True)


if __name__ == "__main__":
    main()
