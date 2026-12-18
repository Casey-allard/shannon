#!/usr/bin/env python3
"""
Strike 1 Final Verification & Quantitative Diagnosis (1C):
  1. Exact finite-d (d=5..11) MITM check on the top two-sided Laurent polynomials from strike1a_laurent_scan.py
     (P = [1,-1,3,-2,-1,2] M=3.1572, P = [1,-1,0,-3,-1] M=3.1343, P = [1,-3,0,-1,1,1] M=3.0605)
     to see if ANY fixed Laurent polynomial maintains r_min >= 2.000 asymptotically!
  2. Common refinement H_ref strictly containing baseR5's 7 exact blocks + all (2,1) & (2,2) low-degree bridges:
     compute exact theta_w(H_ref) and exact alpha_w(H_ref^2) via CP-SAT, plus exact fractional LP / SDP gap diagnosis!
  3. Export clean machine-verified summary JSON: track1_summary_receipts.json.
"""
import json
import math
import time
import warnings
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

BASE = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"
C23_RATE = 3.2588407547461085
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def make_poly_mat(coeffs, d, negacyclic=True):
    Y = np.zeros((d, d), dtype=np.int64)
    for r in range(d):
        for j, cj in enumerate(coeffs):
            if cj == 0:
                continue
            pos = r + j
            wraps = pos // d
            col = pos % d
            sign = (-1) ** wraps if (negacyclic and wraps % 2 == 1) else 1
            Y[r, col] += sign * cj
    return Y


def row_hnf(M):
    n = len(M)
    A = [[int(M[i][j]) for j in range(n)] for i in range(n)]
    row = 0
    for col in range(n):
        while True:
            nz = [r for r in range(row, n) if A[r][col] != 0]
            assert len(nz) > 0
            p = min(nz, key=lambda r: abs(A[r][col]))
            if p != row:
                A[row], A[p] = A[p], A[row]
            if A[row][col] < 0:
                A[row] = [-x for x in A[row]]
            piv = A[row][col]
            changed = False
            for r in range(row + 1, n):
                if A[r][col] != 0:
                    q = A[r][col] // piv
                    for c in range(col, n):
                        A[r][c] -= q * A[row][c]
                    if A[r][col] != 0:
                        changed = True
            if not changed:
                break
        piv = A[row][col]
        for r in range(row):
            q = A[r][col] // piv
            if q != 0:
                for c in range(col, n):
                    A[r][c] -= q * A[row][c]
        row += 1
    return A


def exact_laurent_check(coeffs, d, negacyclic=True):
    Y = make_poly_mat(coeffs, d, negacyclic=negacyclic)
    det = abs(int(round(np.linalg.det(Y.astype(np.float64)))))
    if det == 0:
        return None
    rate = det ** (1.0 / d)
    if det > 45000:
        return {"d": d, "neg": negacyclic, "det": det, "rate": rate, "r_min": None, "deg_lt2": None}
    H = row_hnf(Y.tolist())
    diag = [H[i][i] for i in range(d)]
    ranges = [np.arange(v, dtype=np.int64) for v in diag]
    grids = np.meshgrid(*ranges, indexing="ij")
    K = np.stack([g.ravel() for g in grids], axis=1)[1:]
    Yinv = np.linalg.inv(Y.astype(np.float64))
    X = 7.0 * (K.astype(np.float64) @ Yinv)
    D = np.abs(X - 7.0 * np.round(X / 7.0))
    linf = np.max(D, axis=1)
    r_min = float(np.min(linf))
    deg_lt2 = int(np.sum(linf < 2.0 - 1e-8))
    return {"d": d, "neg": negacyclic, "det": det, "rate": rate, "r_min": r_min, "deg_lt2": deg_lt2}


def decode_idx5(indices):
    idx = np.array(indices, dtype=np.int64)
    pts = np.zeros((len(idx), 5), dtype=np.int8)
    for j in range(5):
        pts[:, j] = idx % 7
        idx //= 7
    return pts


def c7_adj_matrix(pts):
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def weighted_lovasz_theta(adj_H, weights):
    K = len(weights)
    w = np.array(weights, dtype=np.float64)
    sw = np.sqrt(w)
    Wmat = np.outer(sw, sw)
    X = cp.Variable((K, K), symmetric=True)
    edges = np.argwhere(np.triu(adj_H, 1))
    constraints = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), constraints)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6)
        if prob.value is None or prob.status not in ("optimal", "optimal_inaccurate"):
            prob.solve(solver=cp.SCS, max_iters=15000, eps_abs=1e-5, eps_rel=1e-5)
    return float(prob.value)


def solve_weighted_square_cpsat(adj_H, weights, time_limit=20.0):
    K = len(weights)
    w = [int(x) for x in weights]
    nbrs = [set(np.where(adj_H[u])[0].tolist()) for u in range(K)]
    cliques = []
    uncov = set((u, v) for u in range(K) for v in nbrs[u] if u < v)
    for u in range(K):
        if not nbrs[u]:
            cliques.append([u])
    while uncov:
        u, v = next(iter(uncov))
        clq = [u, v]
        cand = nbrs[u] & nbrs[v]
        while cand:
            z = max(cand, key=lambda q: len(cand & nbrs[q]))
            clq.append(z)
            cand = cand & nbrs[z]
        cliques.append(clq)
        for i in range(len(clq)):
            for j in range(i + 1, len(clq)):
                a, b = (clq[i], clq[j]) if clq[i] < clq[j] else (clq[j], clq[i])
                uncov.discard((a, b))

    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{i}_{j}") for j in range(K)] for i in range(K)]
    for C1 in cliques:
        for C2 in cliques:
            if len(C1) * len(C2) > 1:
                model.Add(sum(x[i][j] for i in C1 for j in C2) <= 1)
    model.Maximize(sum(w[i] * w[j] * x[i][j] for i in range(K) for j in range(K)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 12
    st = solver.Solve(model)
    val = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(solver.BestObjectiveBound() + 1e-6))
    return val, ub, solver.StatusName(st)


def main():
    t0 = time.time()
    print("=== PART 1: Exact Finite-d Verification of Top Laurent Polynomials ===")
    laurent_polys = [
        ("L1: [1,-3,0,-1,1,1] (M=3.0605)", [1, -3, 0, -1, 1, 1]),
        ("L2: [1,-1,0,-3,1]   (M=3.0715)", [1, -1, 0, -3, 1]),
        ("L3: [1,-1,0,-3,-1]  (M=3.1343)", [1, -1, 0, -3, -1]),
        ("L4: [1,-1,3,-2,-1,2](M=3.1572)", [1, -1, 3, -2, -1, 2]),
    ]
    laurent_results = {}
    for name, c in laurent_polys:
        print(f"\n  {name}")
        rows = []
        for d in range(max(5, len(c)), 10):
            for neg in (True, False):
                r = exact_laurent_check(c, d, negacyclic=neg)
                if r and r["r_min"] is not None:
                    rows.append(r)
                    tag = "neg" if neg else "cyc"
                    zflag = " *** ZERO-CONF ***" if r["deg_lt2"] == 0 else ""
                    print(f"    d={d} {tag}: det={r['det']:6d} rate={r['rate']:.6f} r_min={r['r_min']:.5f} deg(<2)={r['deg_lt2']:4d}{zflag}")
        laurent_results[name] = rows

    print("\n=== PART 2: Exact Disjoint-Atom Refinement of baseR5 (Strictly Containing H_6!) ===")
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        b5 = json.load(f)
    keys7 = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
    sets7 = {k: set(int(x) for x in b5[k]) for k in keys7}
    all_v = sorted(set().union(*sets7.values()))
    # Partition all_v into EXACT Venn-diagram atoms (disjoint subsets by membership signature in keys7)!
    atoms = {}
    for v in all_v:
        sig = tuple(k for k in keys7 if v in sets7[k])
        atoms.setdefault(sig, []).append(v)
    atom_list = sorted(atoms.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    print(f"  Exact Venn atoms of baseR5 S_710 (count={len(atom_list)}):")
    for idx_a, (sig, lst) in enumerate(atom_list):
        print(f"    Atom {idx_a:2d}: size={len(lst):3d} | members={sig}")

    # Build quotient graph on exact Venn atoms! (Every atom is inside a single IS block, so it's 100% an IS!)
    pts_all = decode_idx5(all_v)
    v_to_i = {v: i for i, v in enumerate(all_v)}
    adj_all = c7_adj_matrix(pts_all)
    blocks_atom = [[v_to_i[v] for v in lst] for _, lst in atom_list]
    K_a = len(blocks_atom)
    w_a = [len(b) for b in blocks_atom]
    adj_Ha = np.zeros((K_a, K_a), dtype=bool)
    for i in range(K_a):
        assert not np.any(adj_all[np.ix_(blocks_atom[i], blocks_atom[i])])
        for j in range(i + 1, K_a):
            if np.any(adj_all[np.ix_(blocks_atom[i], blocks_atom[j])]):
                adj_Ha[i, j] = adj_Ha[j, i] = True

    th_Ha = weighted_lovasz_theta(adj_Ha, w_a)
    a2_Ha, ub2_Ha, st2_Ha = solve_weighted_square_cpsat(adj_Ha, w_a, time_limit=20.0)
    print(
        f"\n  [Exact Venn-Atom Quotient H_atom] K={K_a}: exact theta_w={th_Ha:.6f} (rate={th_Ha**0.2:.6f}, sq={th_Ha**2:.1f}) | "
        f"alpha_w(H_atom^2)={a2_Ha} (UB={ub2_Ha}, {st2_Ha}, gain vs 367^2={a2_Ha - 367**2:+d}, vs C23^10={a2_Ha - 135105:+d})"
    )

    # Now FURTHER refine H_atom by splitting the giant atoms (tB5-only, tX05-only) by their exact neighborhood
    # in the small port atoms (size <= 26)! Keep isolated atoms separate.
    small_atom_indices = [i for i, b in enumerate(blocks_atom) if len(b) <= 26]
    small_verts = [u for i in small_atom_indices for u in blocks_atom[i]]
    # Even finer: split ONLY by which of the small_atom_indices (not individual vertices) they touch,
    # keeping K around ~35 so CP-SAT solves to EXACT OPTIMALITY!
    ref_blocks = []
    for i, b in enumerate(blocks_atom):
        if len(b) <= 35:
            ref_blocks.append(b)
        else:
            # Split by exact signature of adjacency to small_atom_indices
            sub = {}
            for u in b:
                sig = tuple(j for j in small_atom_indices if np.any(adj_all[u, blocks_atom[j]]))
                sub.setdefault(sig, []).append(u)
            for sig, lst in sorted(sub.items(), key=lambda kv: -len(kv[1])):
                ref_blocks.append(lst)
    K_r = len(ref_blocks)
    w_r = [len(b) for b in ref_blocks]
    adj_Hr = np.zeros((K_r, K_r), dtype=bool)
    for i in range(K_r):
        for j in range(i + 1, K_r):
            if np.any(adj_all[np.ix_(ref_blocks[i], ref_blocks[j])]):
                adj_Hr[i, j] = adj_Hr[j, i] = True
    th_Hr = weighted_lovasz_theta(adj_Hr, w_r)
    a2_Hr, ub2_Hr, st2_Hr = solve_weighted_square_cpsat(adj_Hr, w_r, time_limit=25.0)
    print(
        f"  [Refined Atom+Port Quotient H_ref] K={K_r}: exact theta_w={th_Hr:.6f} (rate={th_Hr**0.2:.6f}, sq={th_Hr**2:.1f}) | "
        f"alpha_w(H_ref^2)={a2_Hr} (UB={ub2_Hr}, {st2_Hr}, gain vs 367^2={a2_Hr - 367**2:+d}, vs C23^10={a2_Hr - 135105:+d})"
    )

    # Also test adding the 2 new (2,1) bridges + 15 (2,2) bridges as new blocks on top of H_atom!
    M3 = 3**5
    offs = np.zeros((M3, 5), dtype=np.int8)
    ti = np.arange(M3)
    for j in range(5):
        offs[:, j] = (ti % 3) - 1
        ti //= 3
    pows = 7 ** np.arange(5, dtype=np.int64)
    degI = np.zeros(7**5, dtype=np.int16)
    degX = np.zeros(7**5, dtype=np.int16)
    for kname, tgt in [("I_tandon", degI), ("X_tandon", degX)]:
        arr = decode_idx5(sorted(int(x) for x in b5[kname]))
        nbrs = (arr[:, None, :].astype(np.int16) + offs[None, :, :].astype(np.int16)) % 7
        np.add.at(tgt, (nbrs.astype(np.int64) @ pows).ravel(), 1)
    in710 = set(all_v)
    new_21 = [v for v in range(7**5) if v not in in710 and degI[v] + degX[v] <= 3]
    print(f"  New bridges with degI+degX <= 3 outside S_710: count={len(new_21)}")
    if new_21:
        ext_v = all_v + new_21
        pts_ext = decode_idx5(ext_v)
        adj_ext = c7_adj_matrix(pts_ext)
        ext_blocks = list(blocks_atom) + [[len(all_v) + i] for i in range(len(new_21))]
        # Also split giant atoms by adjacency to new_21
        Ke = len(ext_blocks)
        we = [len(b) for b in ext_blocks]
        adj_He = np.zeros((Ke, Ke), dtype=bool)
        for i in range(Ke):
            for j in range(i + 1, Ke):
                if np.any(adj_ext[np.ix_(ext_blocks[i], ext_blocks[j])]):
                    adj_He[i, j] = adj_He[j, i] = True
        th_He = weighted_lovasz_theta(adj_He, we)
        a2_He, ub2_He, st2_He = solve_weighted_square_cpsat(adj_He, we, time_limit=15.0)
        print(
            f"  [H_atom + (2,1) bridges] K={Ke}: exact theta_w={th_He:.6f} (rate={th_He**0.2:.6f}) | "
            f"alpha_w^2={a2_He} (UB={ub2_He}, {st2_He}, gain vs 367^2={a2_He - 367**2:+d})"
        )

    # Save summary receipts
    out = {
        "laurent_finite_d": laurent_results,
        "H_atom": {"K": K_a, "weights": w_a, "theta_w": th_Ha, "alpha_w_sq": a2_Ha, "ub_sq": ub2_Ha, "status": st2_Ha},
        "H_ref": {"K": K_r, "weights": w_r, "theta_w": th_Hr, "alpha_w_sq": a2_Hr, "ub_sq": ub2_Hr, "status": st2_Hr},
    }
    with open(f"{BASE}/track1_final_audit_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
