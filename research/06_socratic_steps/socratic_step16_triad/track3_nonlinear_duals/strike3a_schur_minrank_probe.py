r"""
Socratic Step 16 — Track 3 (Strike 3A, Part 1):
Exact Schur-Complement Minrank Probe on OR-Powers:
  1. \overline{C_7}^{*2} (49v, K={0,1}^2 of size 4): exact chi(C_7^2), exact minrk_{F_2} at r=4, 5.
  2. C_5^{*3} (125v, K={0,1}^3 of size 8):
     - Exact Schur complement S(X) = D - C B (117 x 117) around I_8.
     - Structural analysis of zero-forced pairs (x, y) where N_bar(x) cap N_bar(y) cap K = empty!
     - Exact CP-SAT over F_2 (and F_3!) for minrk(C_5^{*3}) <= r at r = 9, 10, 11 (d = 1, 2, 3)!
     - Also check F_2 on small induced subgraphs / shells around K to locate minimal cores!
"""
import itertools
import time
import numpy as np
from ortools.sat.python import cp_model


def build_cn_strong_adj(q, n):
    r"""Adjacency matrix of C_q^{\boxtimes n} (edges = forced ZEROS of fitting matrix of \overline{C_q}^{*n}!)."""
    verts = list(itertools.product(range(q), repeat=n))
    N = len(verts)
    A = np.zeros((N, N), dtype=int)
    for i in range(N):
        vi = verts[i]
        for j in range(i + 1, N):
            vj = verts[j]
            if all(min((vi[k] - vj[k]) % q, (vj[k] - vi[k]) % q) <= 1 for k in range(n)):
                A[i, j] = A[j, i] = 1
    return verts, A


def exact_chi_cpsat(A, k, time_limit=15.0):
    """Check if graph with adjacency A has a proper k-coloring (gives rank-k 0/1 fitting matrix of complement!)."""
    N = A.shape[0]
    model = cp_model.CpModel()
    c = [model.NewIntVar(0, k - 1, f"c_{i}") for i in range(N)]
    # Symmetry breaking: fix a maximal clique if possible
    for i in range(N):
        for j in range(i + 1, N):
            if A[i, j] == 1:
                model.Add(c[i] != c[j])
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    coloring = [solver.Value(c[i]) for i in range(N)] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    return solver.StatusName(st), coloring


def schur_cpsat_fp(verts, A_zero, K_idx, V_sub_idx, d, p=2, time_limit=30.0, sym_break=True):
    """
    Test if induced subgraph on K_idx u V_sub_idx has a fitting matrix M over F_p
    with M_{ii} = 1, M_{ij} = 0 whenever A_zero[i, j] == 1, and rk(M) <= |K_idx| + d.

    Exact Schur reduction around M[K, K] = I_{|K|}:
      For x, y in V_sub:
        M[x, y] = sum_{k in K: A_zero[x,k]==0 and A_zero[k,y]==0} a_{x,k} * b_{k,y} + sum_{t=0}^{d-1} u_{x,t} * z_{y,t}  (mod p)
      Constraints ONLY on:
        - x == y: LHS == 1 (mod p)
        - x != y and A_zero[x, y] == 1: LHS == 0 (mod p)
    """
    t0 = time.time()
    # Verify K is a clique of A_zero (so M[K, K] = I_{|K|})
    for a in range(len(K_idx)):
        for b in range(a + 1, len(K_idx)):
            assert A_zero[K_idx[a], K_idx[b]] == 1

    model = cp_model.CpModel()
    m = len(V_sub_idx)
    k_len = len(K_idx)

    # Free entries a[i, k] = M[V_sub[i], K[k]] iff A_zero[V_sub[i], K[k]] == 0
    # Free entries b[k, j] = M[K[k], V_sub[j]] iff A_zero[K[k], V_sub[j]] == 0
    a_var = {}
    b_var = {}
    free_k = []
    for i, vx in enumerate(V_sub_idx):
        fk = [ki for ki, vk in enumerate(K_idx) if A_zero[vx, vk] == 0]
        free_k.append(fk)
        for ki in fk:
            if p == 2:
                a_var[(i, ki)] = model.NewBoolVar(f"a_{i}_{ki}")
                b_var[(ki, i)] = model.NewBoolVar(f"b_{ki}_{i}")
            else:
                a_var[(i, ki)] = model.NewIntVar(0, p - 1, f"a_{i}_{ki}")
                b_var[(ki, i)] = model.NewIntVar(0, p - 1, f"b_{ki}_{i}")

    u_var = {}
    z_var = {}
    for i in range(m):
        for t in range(d):
            if p == 2:
                u_var[(i, t)] = model.NewBoolVar(f"u_{i}_{t}")
                z_var[(i, t)] = model.NewBoolVar(f"z_{i}_{t}")
            else:
                u_var[(i, t)] = model.NewIntVar(0, p - 1, f"u_{i}_{t}")
                z_var[(i, t)] = model.NewIntVar(0, p - 1, f"z_{i}_{t}")

    def mul_mod_p(x, y, name):
        if p == 2:
            pr = model.NewBoolVar(name)
            # pr == x AND y
            model.AddBoolAnd([x, y]).OnlyEnforceIf(pr)
            model.AddBoolOr([x.Not(), y.Not()]).OnlyEnforceIf(pr.Not())
            return pr
        else:
            raw = model.NewIntVar(0, (p - 1) * (p - 1), name + "_raw")
            model.AddMultiplicationEquality(raw, [x, y])
            pr = model.NewIntVar(0, p - 1, name)
            model.AddModuloEquality(pr, raw, p)
            return pr

    n_eq = 0
    n_zero_common = 0
    for i in range(m):
        vx = V_sub_idx[i]
        fk_i = set(free_k[i])
        for j in range(m):
            vy = V_sub_idx[j]
            if i == j:
                rhs = 1
            elif A_zero[vx, vy] == 1:
                rhs = 0
            else:
                continue
            common_k = sorted(fk_i & set(free_k[j]))
            if i != j and len(common_k) == 0:
                n_zero_common += 1
            terms = []
            for ki in common_k:
                terms.append(mul_mod_p(a_var[(i, ki)], b_var[(ki, j)], f"pk_{i}_{j}_{ki}"))
            for t in range(d):
                terms.append(mul_mod_p(u_var[(i, t)], z_var[(j, t)], f"pu_{i}_{j}_{t}"))
            if not terms:
                if rhs != 0:
                    return "INFEASIBLE_TRIVIAL", time.time() - t0, None
            else:
                if p == 2:
                    # Exact XOR mod 2 via parity helper q: sum(terms) == 2*q + rhs
                    q = model.NewIntVar(0, len(terms) // 2, f"q_{i}_{j}")
                    model.Add(sum(terms) == 2 * q + rhs)
                else:
                    q = model.NewIntVar(0, len(terms) * (p - 1) // p, f"q_{i}_{j}")
                    model.Add(sum(terms) == p * q + rhs)
            n_eq += 1

    # Mild symmetry breaking on d columns of U (lex order on first few rows doesn't hurt unless symmetric)
    if sym_break and d >= 2 and p == 2:
        # Order columns t=0..d-1 by sum of u[:, t] descending
        col_sums = [sum(u_var[(i, t)] for i in range(m)) for t in range(d)]
        for t in range(d - 1):
            model.Add(col_sums[t] >= col_sums[t + 1])

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    dt = time.time() - t0
    name = solver.StatusName(st)
    witness = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        # Reconstruct full (|K|+m) x (|K|+m) fitting matrix M over F_p and verify rank!
        idx_all = list(K_idx) + list(V_sub_idx)
        n_all = len(idx_all)
        U_mat = np.zeros((n_all, k_len + d), dtype=int)
        V_mat = np.zeros((n_all, k_len + d), dtype=int)
        for ki in range(k_len):
            U_mat[ki, ki] = 1
            V_mat[ki, ki] = 1
        for i in range(m):
            for ki in free_k[i]:
                U_mat[k_len + i, ki] = solver.Value(a_var[(i, ki)])
                V_mat[k_len + i, ki] = solver.Value(b_var[(ki, i)])
            for t in range(d):
                U_mat[k_len + i, k_len + t] = solver.Value(u_var[(i, t)])
                V_mat[k_len + i, k_len + t] = solver.Value(z_var[(i, t)])
        M_rec = (U_mat @ V_mat.T) % p
        # Verify exact fitting condition!
        for r in range(n_all):
            assert M_rec[r, r] == 1, f"diag fail at {r}"
            for c in range(n_all):
                if r != c and A_zero[idx_all[r], idx_all[c]] == 1:
                    assert M_rec[r, c] == 0, f"zero fail at ({r},{c})"
        witness = (U_mat, V_mat, M_rec)
    return name, dt, witness


def main():
    print("=== PART 1: \\overline{C_7}^{*2} (49v) EXACT CHI & F_2 / F_3 MINRANK ===")
    v7_2, A7_2 = build_cn_strong_adj(7, 2)
    for k in [4, 5, 6]:
        st, col = exact_chi_cpsat(A7_2, k, time_limit=10.0)
        print(f"  chi(C_7^2) <= {k}: {st}")
        if col is not None:
            sizes = [col.count(c) for c in range(k)]
            print(f"    color class sizes: {sizes}")
            break
    K7 = [v7_2.index(x) for x in itertools.product([0, 1], repeat=2)]
    rest7 = [i for i in range(49) if i not in K7]
    for p in [2, 3]:
        for d in [0, 1]:
            st, dt, wit = schur_cpsat_fp(v7_2, A7_2, K7, rest7, d=d, p=p, time_limit=15.0)
            print(f"  minrk_{{F_{p}}}(\\overline{{C_7}}^*2) <= {4 + d} (d={d}): {st} ({dt:.3f}s)")

    print("\n=== PART 2: C_5^{*3} (125v) EXACT CHI & SCHUR-COMPLEMENT STRUCTURE ===")
    v5_3, A5_3 = build_cn_strong_adj(5, 3)
    K5 = [v5_3.index(x) for x in itertools.product([0, 1], repeat=3)]
    rest5 = [i for i in range(125) if i not in K5]
    # Check chi(C_5^3) <= 12 vs 13? (We know alpha(C_5^3)=10 => chi >= 13; check quickly!)
    # Analyze |free_k(x)| distribution for x in V \ K!
    fk_counts = {}
    for vx in rest5:
        cnt = sum(1 for vk in K5 if A5_3[vx, vk] == 0)
        fk_counts[cnt] = fk_counts.get(cnt, 0) + 1
    print(f"  C_5^{{*3}} (|K|=8, |V\\K|=117): distribution of |non-adj(x) cap K| = {sorted(fk_counts.items())}")
    # Notice: vertices with x in {0,1,2,3,4}^3:
    #   coord 0 or 1: adj to BOTH 0,1 in K (so does NOT create non-adj)
    #   coord 2: adj to 1, non-adj to 0 (gives non-adj iff K_j = 0)
    #   coord 4: adj to 0, non-adj to 1 (gives non-adj iff K_j = 1)
    #   coord 3: non-adj to BOTH 0 and 1!
    # Therefore: x is adjacent to k in K iff for EVERY j, (x_j != 3) and not(x_j==2 and k_j==0) and not(x_j==4 and k_j==1)!
    # So |adj(x) cap K| = 0 if any x_j==3, else 2^{#{j: x_j in {0,1}}}!
    # Thus |non-adj(x) cap K| = 8 - |adj(x) cap K| in {4, 6, 7, 8}!
    # WAIT: Look at vertices with |non-adj(x) cap K| == 4 (exactly ONE coord in {2,4}, two coords in {0,1}):
    #   There are 3 * 2 * 4 = 24 such vertices! They are the 3 axis shells S_2, S_4!
    # Let's test Schur CP-SAT over F_2 on:
    #   (a) The 36-vertex axis core: vertices with TWO coords in {0,1} (3 * 3 * 4 = 36 vertices! Exact union of three 5-tubes around K!)
    #   (b) The 117-vertex FULL C_5^{*3} at r = 9 (d=1), r = 10 (d=2), r = 11 (d=3)!
    axis_core = [i for i in rest5 if sum(1 for c in v5_3[i] if c in (0, 1)) >= 2]
    shell2_core = [i for i in rest5 if sum(1 for c in v5_3[i] if c in (0, 1)) >= 1]
    print(f"  Nested subgraphs around K (size 8): 1D-tubes={len(axis_core)}v (+8={len(axis_core)+8}), "
          f"2D-slices={len(shell2_core)}v (+8={len(shell2_core)+8}), full={len(rest5)}v (+8=125)")

    for label, sub in [("1D-tubes (44v)", axis_core), ("2D-slices (98v)", shell2_core), ("FULL C_5^{*3} (125v)", rest5)]:
        for d in [1, 2]:
            st, dt, wit = schur_cpsat_fp(v5_3, A5_3, K5, sub, d=d, p=2, time_limit=25.0)
            print(f"  [F_2] {label:22s} rk <= {8 + d:2d} (d={d}): {st:12s} ({dt:.3f}s)")
            if st == "INFEASIBLE":
                break  # if infeasible on smaller sub, still test higher d on it!
        # Wait: let's also explicitly test d=2 on FULL even if d=1 infeasible!
    print("\n--- Testing d=1,2,3 explicitly on 1D-tubes, 2D-slices, and FULL over F_2 and F_3 ---")
    for p in [2, 3]:
        for d in [1, 2, 3]:
            if p == 3 and d == 3:
                continue
            for label, sub in [("1D-tubes (44v)", axis_core), ("FULL (125v)", rest5)]:
                if label == "FULL (125v)" and p == 3 and d >= 2:
                    continue
                tl = 35.0 if (label == "FULL (125v)" and d >= 2) else 15.0
                st, dt, wit = schur_cpsat_fp(v5_3, A5_3, K5, sub, d=d, p=p, time_limit=tl)
                print(f"  [F_{p}] {label:16s} rk <= {8 + d:2d} (d={d}): {st:12s} ({dt:.3f}s)")


if __name__ == "__main__":
    main()
