"""Greedy search for theta-cores: induced subgraphs H of G with theta(H) = theta(G) (to tol)."""
import sys, json
import numpy as np, cvxpy as cp
from graphs import cycle, strong, complement, g27_meeting


def theta_val(A):
    N = A.shape[0]
    if N == 0:
        return 0.0
    B = cp.Variable((N, N), symmetric=True)
    iu, ju = np.nonzero(np.triu(A, 1))
    cons = [B >> 0, cp.trace(B) == 1] + [B[i, j] == 0 for i, j in zip(iu, ju)]
    p = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    p.solve(solver="CLARABEL", tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_iter=400)
    return p.value


def greedy_core(A, target, tol, order, verbose=True):
    keep = list(range(A.shape[0]))
    for v in order:
        trial = [u for u in keep if u != v]
        t = theta_val(A[np.ix_(trial, trial)])
        if t >= target - tol:
            keep = trial
            if verbose:
                print(f"  drop {v}: |H|={len(keep)} theta={t:.9f}", flush=True)
    return keep


if __name__ == "__main__":
    name = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    th7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
    if name == "C7xC7":
        A = strong(cycle(7), cycle(7)); target = th7 ** 2
    elif name == "C7barxC7bar":
        A = strong(complement(cycle(7)), complement(cycle(7))); target = (7 / th7) ** 2
    elif name == "C5xC5":
        A = strong(cycle(5), cycle(5)); target = 5.0
    elif name == "C7xC7bar":
        A = strong(cycle(7), complement(cycle(7))); target = 7.0
    rng = np.random.default_rng(seed)
    order = rng.permutation(A.shape[0])
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-8
    keep = greedy_core(A, target, tol, order)
    print(name, "seed", seed, "core size", len(keep), "theta", theta_val(A[np.ix_(keep, keep)]), "target", target)
    print("core vertices (a,b):", [(v // 7, v % 7) if A.shape[0] == 49 else v for v in keep])
    json.dump({"name": name, "seed": seed, "core": [int(v) for v in keep]}, open(f"core_{name}_s{seed}.json", "w"))
