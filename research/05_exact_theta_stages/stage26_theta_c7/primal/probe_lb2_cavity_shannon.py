r"""
Stage 26 Cycle 1 — Frontier L-B2 (Sharpest Non-baseR5 Asymmetric Weighted Core Strike):
Shannon Disjoint-Union Cavity Lifting on Non-baseR5 Crystals (d=4 euler_108, d=6 chiral_1118, d=7 chiral_3674).

Mathematical Theorem:
  For any independent set I in C_7^d and any carved subset S subset I, let B = I \ S and
  V_cav = {x in Z_7^d : N[x] cap B = empty} (note S subseteq V_cav), H_cav = C_7^d[V_cav].
  Because B is independent and 100% separated from V_cav, Shannon's disjoint-union theorem yields:
      Theta(C_7)^d >= |B| + Theta(H_cav) >= |B| + alpha(C_5 ⊠ H_cav) / sqrt(5)
  with exact Lovasz upper ceiling:
      |B| + vartheta(H_cav)  (Minute-5 Gate: MUST exceed 3.258840066218353^d!).

Asymptotic Litmus Test:
  If this succeeds, it moves 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly
  via Theta(C_7) >= (|B| + alpha(C_5 ⊠ H_cav)/sqrt(5))^(1/d) > 3.258840066218353 (or H_cav^2)
  on a strictly non-baseR5 crystal, with zero finite-d lock because Shannon disjoint-union lifting
  gives an unconditional k -> infinity asymptotic lower bound.
"""
import json
import math
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

CERT_LB = 3.258840066218353


def load_crystal(path):
    with open(path) as f:
        data = json.load(f)
    verts = np.array(data["vertices"], dtype=np.int8)
    return int(data["d"]), verts


def get_cavity(d, verts, keep_mask):
    """Given B = verts[keep_mask], compute exact V_cav = {x in Z_7^d : N[x] cap B = empty}."""
    B = verts[keep_mask]
    arrB = np.zeros((7,) * d, dtype=np.int32)
    if len(B) > 0:
        arrB[tuple(B[:, i] for i in range(d))] = 1
    covB = arrB.copy()
    for axis in range(d):
        covB = covB + np.roll(covB, 1, axis=axis) + np.roll(covB, -1, axis=axis)
    cav_pts = np.argwhere(covB == 0).astype(np.int8)
    return len(B), cav_pts


def build_c7_adj(d, pts):
    """Build adjacency matrix of C_7^d induced on pts."""
    n = len(pts)
    if n == 0:
        return np.zeros((0, 0), dtype=bool)
    # Vectorized diff check: (a - b) mod 7 in {0, 1, 6} for all coords
    # Process in chunks if n > 1000
    adj = np.zeros((n, n), dtype=bool)
    for i in range(n):
        diff = (pts[i + 1:] - pts[i]) % 7
        close = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
        adj[i, i + 1:] = close
        adj[i + 1:, i] = close
    return adj


def lovasz_theta_graph(adj):
    """Exact Lovasz theta of unweighted graph (for n <= 260 via Clarabel/SCS)."""
    n = adj.shape[0]
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    # Dual: min t s.t. t*I + Z - J >= 0, Z_ii = 0, Z_ij = 0 on non-edges
    # Wait: if edges are denser than non-edges, primal with vars on non-edges is much faster!
    n_edges = int(np.sum(adj) // 2)
    n_nonedges = n * (n - 1) // 2 - n_edges
    if n > 280:
        return -1.0
    import scipy.sparse as sp
    if n_edges <= n_nonedges:
        # Dual: variables only on edges + t!
        es = np.argwhere(np.triu(adj, 1))
        m = len(es)
        t = cp.Variable()
        if m > 0:
            y = cp.Variable(m)
            r_idx, c_idx = [], []
            for k, (i, j) in enumerate(es):
                r_idx.append(i * n + j)
                c_idx.append(k)
                r_idx.append(j * n + i)
                c_idx.append(k)
            A = sp.csc_matrix((np.ones(len(r_idx)), (r_idx, c_idx)), shape=(n * n, m))
            Z = cp.reshape(A @ y, (n, n), order="C")
            M = t * np.eye(n) + Z - np.ones((n, n))
        else:
            M = t * np.eye(n) - np.ones((n, n))
        prob = cp.Problem(cp.Minimize(t), [M >> 0])
    else:
        # Primal: variables only on diag + non-edges!
        nes = np.argwhere(np.triu(~adj & ~np.eye(n, dtype=bool), 1))
        m = len(nes)
        d_var = cp.Variable(n)
        if m > 0:
            ne_var = cp.Variable(m)
            r_idx, c_idx = [], []
            for i in range(n):
                r_idx.append(i * n + i)
                c_idx.append(i)
            for k, (i, j) in enumerate(nes):
                r_idx.append(i * n + j)
                c_idx.append(n + k)
                r_idx.append(j * n + i)
                c_idx.append(n + k)
            A = sp.csc_matrix((np.ones(len(r_idx)), (r_idx, c_idx)), shape=(n * n, n + m))
            X = cp.reshape(A @ cp.hstack([d_var, ne_var]), (n, n), order="C")
            obj = cp.Maximize(cp.sum(d_var) + 2.0 * cp.sum(ne_var))
        else:
            X = cp.diag(d_var)
            obj = cp.Maximize(cp.sum(d_var))
        prob = cp.Problem(obj, [cp.sum(d_var) == 1, X >> 0])

    if n <= 90:
        try:
            prob.solve(solver=cp.CLARABEL)
            if prob.value is not None and prob.status in ("optimal", "optimal_inaccurate"):
                return float(prob.value)
        except Exception:
            pass
    try:
        prob.solve(solver=cp.SCS, max_iters=2500, eps=1e-4)
        if prob.value is not None:
            return float(prob.value)
    except Exception:
        pass
    return -1.0


def solve_c5_prod_alpha(adj, time_limit=15.0):
    """Exact alpha(C_5 ⊠ H_cav) via CP-SAT with maximal-clique or edge constraints."""
    n = adj.shape[0]
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{c}_{i}") for i in range(n)] for c in range(5)]
    # 1. Within each vertex i, C_5 edges: x[c][i] + x[(c+1)%5][i] <= 1
    for i in range(n):
        for c in range(5):
            model.Add(x[c][i] + x[(c + 1) % 5][i] <= 1)
    # 2. For each edge (i, j) of H_cav, {i, j} x {c, c+1} is a 4-clique in C_5 ⊠ H_cav!
    es = np.argwhere(np.triu(adj, 1))
    for i, j in es:
        i, j = int(i), int(j)
        for c in range(5):
            c2 = (c + 1) % 5
            model.Add(x[c][i] + x[c2][i] + x[c][j] + x[c2][j] <= 1)
    model.Maximize(sum(x[c][i] for c in range(5) for i in range(n)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    best = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    ub = float(solver.BestObjectiveBound())
    return best, ub, solver.StatusName(status)


def solve_alpha_graph(adj, time_limit=8.0):
    n = adj.shape[0]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    es = np.argwhere(np.triu(adj, 1))
    for i, j in es:
        model.Add(x[int(i)] + x[int(j)] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    return int(round(solver.ObjectiveValue())), solver.StatusName(status)


def test_cavities(name, path):
    d, verts = load_crystal(path)
    M = len(verts)
    gate = CERT_LB ** d
    print(f"\n============================================================", flush=True)
    print(f"Cavity Lifting on {name} (d={d}, |I|={M}, Gate={gate:.2f}, need excess > +{gate - M:.2f})", flush=True)

    # Generate diverse structured cavity carvings S subset I:
    # (1) 1D coordinate slabs: x_c in {a}, x_c in {a, a+1}, x_c in {a, a+1, a+2}
    # (2) 2D coordinate wedges: x_0 in {a,a+1} and x_1 in {b,b+1}
    # (3) Hamming / L_inf ball cavities around a vertex v_0 in I!
    carvings = []
    # 1D slabs
    for c in range(min(d, 3)):
        for width in [1, 2, 3]:
            vals = set(range(width))
            s_mask = np.isin(verts[:, c], list(vals))
            carvings.append((f"slab1D_c{c}_w{width}", ~s_mask))
    # 2D wedges
    for w1, w2 in [(2, 2), (3, 3), (4, 4)]:
        s_mask = np.isin(verts[:, 0], list(range(w1))) & np.isin(verts[:, 1], list(range(w2)))
        carvings.append((f"wedge2D_{w1}x{w2}", ~s_mask))
    # L_inf / L_1 balls around verts[0]
    v0 = verts[0]
    diffs = np.minimum((verts - v0) % 7, (v0 - verts) % 7)
    l1 = np.sum(diffs, axis=1)
    for k_del in [8, 16, 28, 45, 70]:
        if k_del >= M:
            continue
        order = np.argsort(l1)
        keep = np.ones(M, dtype=bool)
        keep[order[:k_del]] = False
        carvings.append((f"L1_ball_del{k_del}", keep))
    # Also for d=4: delete half along sum(x) mod 7 in {0,1,2}
    if d == 4:
        s_sum = np.sum(verts, axis=1) % 7
        for w in [1, 2, 3, 4]:
            carvings.append((f"diag_sum_w{w}", ~np.isin(s_sum, list(range(w)))))

    seen_sizes = set()
    for tag, keep_mask in carvings:
        nB, cav_pts = get_cavity(d, verts, keep_mask)
        nS = M - nB
        nV = len(cav_pts)
        key = (nB, nV)
        if key in seen_sizes or nS == 0:
            continue
        seen_sizes.add(key)
        # First check exact ratio nV / nS; only run SDP if nV <= 280 (else report size & estimate)
        if nV <= 260:
            adj = build_c7_adj(d, cav_pts)
            th = lovasz_theta_graph(adj)
            tot_ub = nB + th
            excess = th - nS
            rate_ub = tot_ub ** (1.0 / d) if tot_ub > 0 else 0.0
            status_str = "*** PASS GATE ***" if tot_ub > gate else "FAIL"
            print(f"  {tag:18s}: |B|={nB:4d}, |S|={nS:3d}, |V_cav|={nV:4d} | theta(H)={th:7.3f} (exc={excess:+6.3f}) -> |B|+theta={tot_ub:8.3f} (rate={rate_ub:.6f}) [{status_str}]", flush=True)
            if tot_ub > gate:
                # Immediately test C_5 ⊠ H_cav!!
                a1, st1 = solve_alpha_graph(adj, time_limit=5.0)
                c5_best, c5_ub, c5_st = solve_c5_prod_alpha(adj, time_limit=15.0)
                sh_lb = nB + c5_best / math.sqrt(5.0)
                sh_ub = nB + c5_ub / math.sqrt(5.0)
                print(f"      >>> C_5 ⊠ H_cav TEST: alpha(H)={a1} ({st1}), alpha(C_5⊠H)={c5_best} (UB={c5_ub:.1f}, {c5_st})", flush=True)
                print(f"      >>> SHANNON LB = {sh_lb:.4f} (rate={sh_lb**(1/d):.6f}) vs Gate {gate:.2f} | C_5-UB={sh_ub:.4f} (rate={sh_ub**(1/d):.6f})", flush=True)
        else:
            # Too large for dense Clarabel; report cavity size and check C_5 ⊠ H_cav directly if nV <= 700!
            extra = ""
            if nV <= 700 and d == 4:
                adj = build_c7_adj(d, cav_pts)
                c5_best, c5_ub, c5_st = solve_c5_prod_alpha(adj, time_limit=12.0)
                sh_lb = nB + c5_best / math.sqrt(5.0)
                extra = f" | C_5⊠H={c5_best} (UB={c5_ub:.1f}, {c5_st}) -> LB={sh_lb:.3f} (rate={sh_lb**(1/d):.6f})"
            print(f"  {tag:18s}: |B|={nB:4d}, |S|={nS:3d}, |V_cav|={nV:5d} (nV/nS={nV/nS:.2f}){extra}", flush=True)


def main():
    test_cavities("euler_d4_108", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json")
    test_cavities("d6_chiral_1118", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json")
    test_cavities("d7_chiral_3674", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json")


if __name__ == "__main__":
    main()
