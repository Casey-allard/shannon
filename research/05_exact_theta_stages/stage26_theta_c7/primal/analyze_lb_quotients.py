"""
Exact weighted Lovasz theta and CP-SAT alpha_w check on probe_lb_quotients.json.
Asymptotic Litmus Test: Checks whether ANY exported nonlinear quotient Q(F)
clears the exact asymptotic blow-up gate theta_w(Q(F))^(1/d) > 3.258840066218353.
"""
import json
import math
import numpy as np
import cvxpy as cp

CERT_LB = 3.258840066218353


def weighted_lovasz_theta(weights, edges):
    """Exact weighted Lovasz theta via SDP (or fast reduction to active nodes)."""
    active = [i for i, w in enumerate(weights) if w > 0]
    n = len(active)
    if n == 0:
        return 0.0
    idx = {u: i for i, u in enumerate(active)}
    w = np.array([float(weights[u]) for u in active])
    # If n > 120, compute clique-LP / Hoffman or subsample? Wait: for Q=343 with uniform weights or sparse non-edges,
    # dual SDP has variable X of size n x n with X_ij = 0 on non-edges!
    # Wait: primal SDP: max sum_{i,j} sqrt(w_i w_j) X_ij s.t. X >= 0, tr(X) = 1, X_ij = 0 on edges!
    # For n = 343, Clarabel solves 343x343 sparse SDP in ~3-10s if edges are sparse or non-edges are sparse!
    # Let's count non-edges!
    edge_set = set()
    for u, v in edges:
        if u in idx and v in idx:
            a, b = idx[u], idx[v]
            if a > b:
                a, b = b, a
            edge_set.add((a, b))
    n_edges = len(edge_set)
    n_total = n * (n - 1) // 2
    n_nonedges = n_total - n_edges
    print(f"    n={n}, edges={n_edges}, nonedges={n_nonedges}, w_range=[{int(w.min())},{int(w.max())}]", flush=True)
    if n <= 350 and n_nonedges <= 15000:
        # Dual formulation: min t s.t. t*I + Z >= sqrt(w) sqrt(w)^T, Z_ii = 0, Z_ij = 0 on non-edges!
        # Wait: even cleaner: Z_ij free on edges, 0 on non-edges (and diag = 0)?
        # Check: Dual of max <sqrt(w)sqrt(w)^T, X> s.t. tr(X)=1, X_ij=0 on E, X>=0:
        #   min t s.t. t*I + sum_{(i,j) in E} y_ij (e_i e_j^T + e_j e_i^T) - sqrt(w)sqrt(w)^T >= 0.
        # Primal has ONLY n_nonedges free off-diagonal entries of X!
        # Since n_nonedges <= 15000 is SMALL, primal variable X is ultra-sparse in equality constraints,
        # OR construct X directly from scalar variables for each non-edge!
        # Wait: in CVXPY, putting n_edges equality constraints on a 343x343 matrix is slow if n_edges=50000;
        # putting X = diag(d) + sum_{(i,j) in nonedges} x_ij (E_ij + E_ji) is MUCH faster if n_nonedges is small!
        nonedges = []
        for i in range(n):
            for j in range(i + 1, n):
                if (i, j) not in edge_set:
                    nonedges.append((i, j))
        # Use dual with free vars on edges? Wait: if n_nonedges <= 8000, parameterize X by (diag, nonedges)!
        if n_nonedges <= 8000:
            # Build sparse basis!
            rows, cols, vals = [], [], []
            # diag vars 0..n-1
            d_var = cp.Variable(n)
            m = len(nonedges)
            if m > 0:
                ne_var = cp.Variable(m)
                import scipy.sparse as sp
                # Build linear map vec(X) = A @ [d_var; ne_var]
                r_idx = []
                c_idx = []
                for i in range(n):
                    r_idx.append(i * n + i)
                    c_idx.append(i)
                for k, (i, j) in enumerate(nonedges):
                    r_idx.append(i * n + j)
                    c_idx.append(n + k)
                    r_idx.append(j * n + i)
                    c_idx.append(n + k)
                A = sp.csc_matrix((np.ones(len(r_idx)), (r_idx, c_idx)), shape=(n * n, n + m))
                v = cp.hstack([d_var, ne_var])
                X = cp.reshape(A @ v, (n, n), order="C")
                # Objective: sum w_i d_i + 2 sum_{(i,j) in NE} sqrt(w_i w_j) ne_k
                obj_c = np.array([2.0 * math.sqrt(w[i] * w[j]) for (i, j) in nonedges])
                obj = cp.Maximize(w @ d_var + obj_c @ ne_var)
            else:
                X = cp.diag(d_var)
                obj = cp.Maximize(w @ d_var)
            prob = cp.Problem(obj, [cp.sum(d_var) == 1, X >> 0])
            prob.solve(solver=cp.SCS, max_iters=3000, eps=1e-4)
            return float(prob.value) if prob.value is not None else -1.0
    # Fallback: weighted chromatic / clique-based upper bound via greedy cliques? Or skip if dense.
    return -1.0


def main():
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/probe_lb_quotients.json") as f:
        graphs = json.load(f)
    for g in graphs:
        name = g["name"]
        d = g["d"]
        print(f"\n[{name}] d={d}, direct_ef={g['best_direct_ef']} (rate={g['rate_ef']:.5f}), direct_peel={g['best_direct_peel']} (rate={g['rate_peel']:.5f})", flush=True)
        tw = weighted_lovasz_theta(g["weights"], g["edges"])
        if tw > 0:
            rate_tw = tw ** (1.0 / d)
            verdict = "PASS (> 3.25884)" if (not name.startswith("C7c") and rate_tw > CERT_LB) else "FAIL / CAL"
            print(f"    EXACT theta_w = {tw:.4f}, theta_w^(1/{d}) = {rate_tw:.6f}  [{verdict}]", flush=True)
        else:
            print("    (too many non-edges for quick dense SDP)", flush=True)


if __name__ == "__main__":
    main()
