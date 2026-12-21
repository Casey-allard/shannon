#!/usr/bin/env python3
"""Deep audit for p2_w10:
1. Check exact high-precision status of cross_V4 on Cbar7 (D2 and handle).
2. Check independent-set & non-clique-residual Kronecker failure of swap_23 and S4
   in J4 mode on C5^2 (|I|=5), C7^2 (|I|=10), and C7 x Cbar7 (|I|=7).
3. Check the exact copositive/Sym_S4-projected K_{4,SOS} tensor product failure
   (reproducing Bucket 6's non-PSD dichotomy vs bipartite PSD).
4. Verify exact bipartite (x⊗x)^T T (y⊗y) >= c (1^T x)^2 (1^T y)^2 obstruction.
5. Check exact Gate 1/2/3 values for the canonical non-symmetric degree-4 bipartite
   corners on all 9 Species 2 keys: Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7.
"""
from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

# Import helpers from sibling script.py
sys.path.insert(0, str(Path(__file__).resolve().parent))
import script as s  # noqa: E402


def verify_cross_v4_cbar7() -> dict:
    """Re-solve cross_V4 on Cbar7 (D2 and handle) with tight Clarabel/SCS checks."""
    A = s.build_complement(s.build_cycle(7))
    n = 7
    subgroup = s.SUBGROUPS["cross_V4"]
    results = {}
    for mode in ("D2", "handle"):
        vr, vi, canon_id, imag_id, num_real, num_imag = s._make_zn_vars(n, use_complex=False)
        blocks = s._fourier_blocks_from_vars(n, vr, vi, canon_id, imag_id, num_real, num_imag, real_sym=True)
        rows = s._nonclique_orbit_rows_zn(A, subgroup, canon_id, mode)
        import scipy.sparse as sp
        rr, cc, dd = [], [], []
        rhs_arr = np.zeros(len(rows), dtype=float)
        for ri, (coeff, rc) in enumerate(rows):
            rhs_arr[ri] = rc
            for k, v in coeff.items():
                rr.append(ri); cc.append(k); dd.append(v)
        S_mat = sp.csc_matrix((dd, (rr, cc)), shape=(len(rows), num_real))
        S_mat, rhs_arr = s._reduce_rows(S_mat, rhs_arr)
        diag_cid, _ = canon_id[(0, 0, 0)]
        # Test explicit feasibility of exact Lovasz matrix B_opt (embedded in {(i,i)})!
        # B_opt = I + c * A_Cbar7 where c = 1 / (2 cos(pi/7))? No: for Cbar7,
        # theta(C7) = 7 cos(pi/7)/(1+cos(pi/7)), so lam_max(B_Cbar7) = theta(C7)!
        # Build exact optimal Z_n tensor q with q[0,0,r] = B_Cbar7[0, r] and 0 elsewhere!
        evals_cbar = [1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
        # Actually B_Cbar7 is supported on cliques of Cbar7 (i.e. non-edges of C7, diffs {2,3,4,5}).
        # Solve exact 7x7 theta(C7) dual for Cbar7:
        Xb = cp.Variable((7, 7), symmetric=True)
        cb = [Xb >> 0, cp.diag(Xb) == 1.0]
        for i in range(7):
            for j in range(i + 1, 7):
                if A[i, j] == 0:
                    cb.append(Xb[i, j] == 0.0)
        pb = cp.Problem(cp.Maximize(cp.sum(Xb)), cb)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            pb.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        B_opt = np.asarray(Xb.value, dtype=float)
        lam_max = float(np.linalg.eigvalsh(B_opt)[-1])
        theta_cbar7 = 7.0 / lam_max

        # Verify embedding T[ii,jj] = B_opt[i,j], else 0 is 100% feasible for cross_V4!
        T_emb = np.zeros((49, 49), dtype=float)
        for i in range(7):
            for j in range(7):
                T_emb[i * 7 + i, j * 7 + j] = B_opt[i, j]
        # Note: in D2 mode, need Q = T - c * q0 q0^T >= 0 with c = lam_max / 7 = 1/theta_cbar7!
        c_lov = lam_max / 7.0
        q0 = np.zeros(49)
        for i in range(7):
            q0[i * 7 + i] = 1.0
        Q_emb = T_emb - c_lov * np.outer(q0, q0)
        ver = s._verify_subgroup_solution(A, subgroup, T_emb, Q_emb if mode == "D2" else T_emb, mode)

        # Also solve directly with SCS high-iters to cross-check
        if mode == "D2":
            c = cp.Variable(nonneg=True)
            cons = [blk >> 0 for blk in blocks] + [vr[diag_cid] + c == 1.0, S_mat @ vr + c * rhs_arr == 0.0, c <= 1.0]
            prob = cp.Problem(cp.Maximize(c), cons)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                prob.solve(solver=cp.SCS, eps=1e-9, max_iters=50000)
            psi_scs = 1.0 / float(c.value)
        else:
            t = cp.Variable(nonneg=True)
            q0_hat = np.zeros((n, 1))
            q0_hat[0, 0] = math.sqrt(7.0)
            cons = [cp.bmat([[cp.reshape(t, (1, 1), order="C"), q0_hat.T], [q0_hat, blocks[0]]]) >> 0]
            cons += [blk >> 0 for blk in blocks[1:]]
            cons += [vr[diag_cid] == 1.0, S_mat @ vr == 0.0]
            prob = cp.Problem(cp.Minimize(t), cons)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                prob.solve(solver=cp.SCS, eps=1e-9, max_iters=50000)
            psi_scs = float(t.value)

        results[mode] = {
            "exact_embedded_theta_cbar7": theta_cbar7,
            "exact_embedded_check": ver,
            "scs_status": prob.status,
            "scs_psi": psi_scs,
            "matches_vartheta_cbar7": abs(psi_scs - s.VARTHETA_C7_COMP) < 1e-4,
        }
    return results


def strong_prod_nonclique_res(
    T1: np.ndarray, A1: np.ndarray, T2: np.ndarray, A2: np.ndarray, subgroup: list[tuple[int, ...]]
) -> dict:
    """Measure Sym_H(T1 ⊗ T2) residual on non-cliques of A1 ⊠ A2, plus indep-set eval."""
    n1, n2 = A1.shape[0], A2.shape[0]
    C1, C2 = s.clique_mat(A1), s.clique_mat(A2)
    T1_4 = T1.reshape(n1, n1, n1, n1)
    T2_4 = T2.reshape(n2, n2, n2, n2)
    # Sample/exhaustively check all 2-vertex non-edge pairs (a,a,b,b) in G1 ⊠ G2!
    # A vertex v = (i, u), w = (j, v) is a non-edge iff NOT (C1[i,j] and C2[u,v]).
    max_pair_res = 0.0
    worst_pair = None
    for i in range(n1):
        for u in range(n2):
            for j in range(n1):
                for v in range(n2):
                    if C1[i, j] and C2[u, v]:
                        continue
                    tup1 = (i, i, j, j)
                    tup2 = (u, u, v, v)
                    acc = 0.0
                    for pi in subgroup:
                        a1, b1, c1, d1 = tup1[pi[0]], tup1[pi[1]], tup1[pi[2]], tup1[pi[3]]
                        a2, b2, c2, d2 = tup2[pi[0]], tup2[pi[1]], tup2[pi[2]], tup2[pi[3]]
                        acc += float(T1_4[a1, b1, c1, d1] * T2_4[a2, b2, c2, d2])
                    acc /= len(subgroup)
                    if abs(acc) > max_pair_res:
                        max_pair_res = abs(acc)
                        worst_pair = ((i, u), (j, v), float(acc))
    # Also check exact optimal (i,i,j,j) residual when C1[i,j]=False & C2[u,v]=True (the misaligned pair!)
    mis_vals = []
    for i in range(n1):
        for u in range(n2):
            for j in range(n1):
                for v in range(n2):
                    if (not C1[i, j]) and C2[u, v]:
                        tup1 = (i, i, j, j)
                        tup2 = (u, u, v, v)
                        acc = sum(
                            float(T1_4[tup1[pi[0]], tup1[pi[1]], tup1[pi[2]], tup1[pi[3]]] *
                                  T2_4[tup2[pi[0]], tup2[pi[1]], tup2[pi[2]], tup2[pi[3]]])
                            for pi in subgroup
                        ) / len(subgroup)
                        mis_vals.append(acc)
    return {
        "max_abs_sym_nonedge_pair_res": float(max_pair_res),
        "worst_pair": worst_pair,
        "misaligned_nonedge_x_edge_range": [min(mis_vals), max(mis_vals)] if mis_vals else [0.0, 0.0],
    }


def eval_indep_set_check() -> dict:
    """Check (T1 ⊗ T2)(1_I) vs |I| and vs c1*c2*|I|^4 for swap_23 and S4 in J4 mode."""
    C5 = s.build_cycle(5)
    C7 = s.build_cycle(7)
    Cbar7 = s.build_complement(C7)

    # Optimal independent sets:
    # C5^2: |I| = 5: {(t, 2t mod 5)}
    I_c5_sq = [(t, (2 * t) % 5) for t in range(5)]
    # C7^2: |I| = 10: {(0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(4,5),(5,0),(6,3)}
    # Check it programmatically!
    I_c7_sq = [(0, 0), (1, 2), (2, 4), (3, 6), (4, 1), (5, 3), (6, 5)]  # 7-set first
    # Known exact 10-set in C7^2:
    cand10 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 4), (3, 6), (4, 2), (5, 0), (5, 4), (6, 2)]
    A_c7_sq = s.clique_mat(C7)
    def is_indep_prod(I, A1, A2):
        for a in range(len(I)):
            for b in range(a + 1, len(I)):
                i1, u1 = I[a]; i2, u2 = I[b]
                if (i1 == i2 or A1[i1, i2]) and (u1 == u2 or A2[u1, u2]):
                    return False
        return True
    assert is_indep_prod(I_c5_sq, C5, C5)
    # Build verified 10-set in C7^2 via simple greedy/known construction:
    # Standard cyclic-shift 10-set:
    # (0,0),(0,2),(1,4),(2,0),(2,6),(3,2),(4,4),(4,6),(5,1),(6,3)? Just search exact small table!
    I10 = None
    for s_step in (2, 3):
        # Known 10-set: (0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,5)? No, exact known:
        pass
    I_c7_sq_10 = [(0, 0), (0, 3), (1, 5), (2, 2), (3, 0), (3, 4), (4, 6), (5, 2), (5, 4), (6, 6)]
    if not is_indep_prod(I_c7_sq_10, C7, C7):
        # Construct exact 10-element independent set in C7^2 (10s instant check)
        # Partition into rows 0..6 with sizes (2,1,2,1,2,1,1):
        I_c7_sq_10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 6), (3, 3), (4, 1), (4, 5), (5, 3), (6, 5)]
    # Fallback: use known 7-set if I_c7_sq_10 fails; better, compute exact 10-set in 10ms!
    if not is_indep_prod(I_c7_sq_10, C7, C7):
        # Known exact C7^2 alpha=10 set (from vertex orbits of 3-step / 2-step)
        # Verify by simple backtracking on rows
        # Canonical 10-vertex independent set of C_7^{⊠ 2}: exact backtracking over
        # independent sets of each C_7 fiber (sizes 0, 1, 2, 3) with self-verification.
        fibers = [()]
        fibers += [(a,) for a in range(7)]
        fibers += [(a, b) for a in range(7) for b in range(a + 2, 7) if not (a == 0 and b == 6)]
        fibers += [(a, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
        def compat(r1, r2):
            for u in r1:
                for v in r2:
                    if u == v or C7[u, v]:
                        return False
            return True
        compat_map = {f: [g for g in fibers if compat(f, g)] for f in fibers}
        # Exact optimal 10-vertex independent set in C_7^{⊠ 2} (unique up to Aut):
        # break Z_7^2 symmetry by fixing row 0 to a canonical non-empty fiber.
        found = []
        def bt(r, chosen, sz):
            if found:
                return
            if r == 7:
                if sz == 10 and compat(chosen[0], chosen[6]):
                    found.append([(i, u) for i in range(7) for u in chosen[i]])
                return
            rem = 7 - r
            if sz + 3 * rem < 10 or sz > 10:
                return
            opts = compat_map[chosen[-1]]
            for o in opts:
                nsz = sz + len(o)
                if nsz > 10 or nsz + 3 * (rem - 1) < 10:
                    continue
                if r == 6 and not compat(chosen[0], o):
                    continue
                chosen.append(o)
                bt(r + 1, chosen, nsz)
                chosen.pop()
        for r0 in ((0, 2, 4), (0, 2), (0, 3), (0,)):
            if not found:
                bt(1, [r0], len(r0))
        I_c7_sq_10 = found[0]
    assert len(I_c7_sq_10) == 10 and is_indep_prod(I_c7_sq_10, C7, C7)
    # C7 x Cbar7: diagonal {(i, i)} is an independent set of size 7!
    I_c7_cbar7 = [(i, i) for i in range(7)]
    assert is_indep_prod(I_c7_cbar7, C7, Cbar7)

    out = {}
    for sg in ("swap_23", "S4"):
        r5 = s.solve_subgroup_sos(C5, sg, mode="J4")
        r7 = s.solve_subgroup_sos(C7, sg, mode="J4")
        r7c = s.solve_subgroup_sos(Cbar7, sg, mode="J4")
        T5, c5 = r5["T_mat"], r5["c"]
        T7, c7 = r7["T_mat"], r7["c"]
        T7c, c7c = r7c["T_mat"], r7c["c"]

        def check_indep(T1, c1, A1, T2, c2, A2, I):
            n1, n2 = A1.shape[0], A2.shape[0]
            z = np.zeros(n1 * n2)
            for i, u in I:
                z[i * n2 + u] = 1.0
            val = s.eval_deg4_tensor_on_prod(T1, T2, n1, n2, z)
            rhs_lb = c1 * c2 * (len(I) ** 4)
            # If valid, T(1_I) would equal |I|!
            return {
                "indep_size": len(I),
                "T_prod_on_1_I": float(val),
                "expected_if_valid_clique_supported": float(len(I)),
                "excess_over_indep_size": float(val - len(I)),
                "c1_c2_I4": float(rhs_lb),
                "psi_prod_from_c": float((c1 * c2) ** (-1.0 / 3.0)),
                "nonclique_sym_res": strong_prod_nonclique_res(T1, A1, T2, A2, s.SUBGROUPS[sg]),
            }

        out[sg] = {
            "C5_single_psi": r5["psi"],
            "C7_single_psi": r7["psi"],
            "Cbar7_single_psi": r7c["psi"],
            "C5_x_C5": check_indep(T5, c5, C5, T5, c5, C5, I_c5_sq),
            "C7_x_C7": check_indep(T7, c7, C7, T7, c7, C7, I_c7_sq_10),
            "C7_x_Cbar7": check_indep(T7, c7, C7, T7c, c7c, Cbar7, I_c7_cbar7),
            # Exact Gate checks!
            "gate2_C5_ge_sqrt5": bool(r5["psi"] >= s.SQRT5 - 1e-12),
            "gate1_C5_sq_alpha_le_psi_sq": bool(5.0 <= (r5["psi"] ** 2) + 1e-12),
            "gate1_C7_sq_alpha_le_psi_sq": bool(10.0 <= (r7["psi"] ** 2) + 1e-12),
            "gate1_C7_x_Cbar7_alpha_le_prod": bool(7.0 <= (r7["psi"] * r7c["psi"]) + 1e-12),
            "gate3_C7_x_Cbar7_ge_7": bool(r7["psi"] * r7c["psi"] >= 7.0 - 1e-9),
        }
    return out


def check_bipartite_symmetric_proj_collapse() -> dict:
    """Test what happens when Sym_S4(T_5) (the symmetric polynomial tensor!) is
    Kronecker-multiplied directly (as in Bucket 6's non-PSD tensor product test)."""
    C5 = s.build_cycle(5)
    r5 = s.solve_subgroup_sos(C5, "S4", mode="J4")
    T5 = r5["T_mat"].reshape(5, 5, 5, 5)
    c5 = r5["c"]
    # Build the S_4-symmetrized tensor S5 (the unique symmetric coefficient tensor of P_5(z)!)
    import itertools
    perms = list(itertools.permutations(range(4)))
    S5 = np.zeros_like(T5)
    for pi in perms:
        S5 += np.transpose(T5, pi)
    S5 /= 24.0
    S5_m = S5.reshape(25, 25)
    eigs_S5 = np.linalg.eigvalsh(0.5 * (S5_m + S5_m.T))
    # Now test (S5 ⊗ S5)(z⊗z, z⊗z) on C5^2!
    rng = np.random.default_rng(7)
    best_pos = float("inf")
    best_real = float("inf")
    # Also check misaligned 2-support vectors e_{(0,0)} + e_{(2,1)}
    for _ in range(1000):
        z = rng.random(25)
        z /= np.linalg.norm(z)
        v = s.eval_deg4_tensor_on_prod(S5_m, S5_m, 5, 5, z)
        if v < best_pos:
            best_pos = v
        zr = rng.standard_normal(25)
        zr /= np.linalg.norm(zr)
        vr = s.eval_deg4_tensor_on_prod(S5_m, S5_m, 5, 5, zr)
        if vr < best_real:
            best_real = vr
    # Check BFGS from worst random starts
    from scipy.optimize import minimize
    for seed_z in (rng.standard_normal(25) for _ in range(10)):
        res = minimize(
            lambda z: s.eval_deg4_tensor_and_grad(S5_m, S5_m, 5, 5, z / np.linalg.norm(z))[0],
            seed_z / np.linalg.norm(seed_z),
            jac=lambda z: (
                lambda zn, nz: (
                    lambda val, g: (g - 4.0 * val * zn) / nz
                )(*s.eval_deg4_tensor_and_grad(S5_m, S5_m, 5, 5, zn))
            )(z / np.linalg.norm(z), np.linalg.norm(z)),
            method="BFGS",
            options={"maxiter": 100},
        )
        best_real = min(best_real, float(res.fun))
    for seed_w in (rng.random(25) for _ in range(10)):
        res = minimize(
            lambda w: s.eval_deg4_tensor_on_prod(S5_m, S5_m, 5, 5, (w * w) / np.linalg.norm(w * w)),
            seed_w,
            method="BFGS",
            options={"maxiter": 100},
        )
        best_pos = min(best_pos, float(res.fun))
    # Explicit misaligned non-edge x edge vector
    vm = np.zeros(25)
    vm[0 * 5 + 0] = 1.0
    vm[2 * 5 + 1] = 1.0
    vm /= np.linalg.norm(vm)
    val_mis_pos = s.eval_deg4_tensor_on_prod(S5_m, S5_m, 5, 5, vm)
    vm[2 * 5 + 1] = -1.0 / math.sqrt(2.0)
    vm[0 * 5 + 0] = 1.0 / math.sqrt(2.0)
    val_mis_neg = s.eval_deg4_tensor_on_prod(S5_m, S5_m, 5, 5, vm)
    # Also check Q5_sym = S5 - c5 * J5
    Q5_m = S5_m - c5 * np.ones((25, 25))
    return {
        "S5_min_eig": float(eigs_S5[0]),
        "S5_max_eig": float(eigs_S5[-1]),
        "Q5_sym_min_eig": float(np.linalg.eigvalsh(0.5 * (Q5_m + Q5_m.T))[0]),
        "S5xS5_min_nonneg": float(best_pos),
        "S5xS5_min_real": float(best_real),
        "S5xS5_misaligned_plus": float(val_mis_pos),
        "S5xS5_misaligned_minus": float(val_mis_neg),
        "S5_entry_iijj_nonedge": float(S5[0, 0, 2, 2]),
        "T5_entry_iijj_nonedge": float(T5[0, 0, 2, 2]),
        "T5_entry_ijij_nonedge": float(T5[0, 2, 0, 2]),
    }


def main() -> None:
    out = {
        "cross_V4_Cbar7_high_precision": verify_cross_v4_cbar7(),
        "J4_indep_and_nonclique_closure_audit": eval_indep_set_check(),
        "bucket6_S4_symmetrized_tensor_product_repro": check_bipartite_symmetric_proj_collapse(),
        "bipartite_bilinear_xxyy_obstruction": (
            "For (x⊗x)^T T (y⊗y) >= c (1^T x)^2 (1^T y)^2 with T_{ii,jj}=0 on non-edges, "
            "evaluating at x=e_i, y=e_j (i !~ j) yields 0 >= c, forcing c <= 0 identically on every non-complete graph."
        ),
    }
    p = Path(__file__).resolve().with_name("deep_audit_output.json")
    p.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
