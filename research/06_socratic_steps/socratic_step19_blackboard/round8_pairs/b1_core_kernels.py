"""Seat beta b1.  Claim checked (Lemma beta-1 applied to theta-cores of C7 x C7):
for an induced subgraph H of C7^2 with theta(H) = theta(C7)^2, every optimal weighting of H lies in
  N_H = { v in ker Z_{C7^2} : v = 0 off H },   ker Z_{C7^2} = span{chi_t : t = 0 or some t_i = +-3}.
We compute dim N_H, the stabiliser Gamma of H in Aut(C7^2) (order-392 group), dim N_H^Gamma, and, when that
dimension is 1, the explicit Gamma-averaged optimal point; we compare with a direct SDP solve."""
import itertools, json, math, sys
import numpy as np
import cvxpy as cp

T7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
BASE = "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r6_branchA/"


def kernel_basis():
    """real basis of ker Z_{C7^2} as columns (49 x 25); vertex index = 7*i + j."""
    cols = []
    I, Jm = np.meshgrid(range(7), range(7), indexing="ij")
    seen = set()
    for k1 in range(7):
        for k2 in range(7):
            if (k1, k2) != (0, 0) and not (k1 in (3, 4) or k2 in (3, 4)):
                continue
            key = min((k1, k2), ((-k1) % 7, (-k2) % 7))
            if key in seen:
                continue
            seen.add(key)
            ph = 2 * np.pi * (k1 * I + k2 * Jm) / 7
            cols.append(np.cos(ph).ravel())
            if (k1, k2) != (0, 0):
                cols.append(np.sin(ph).ravel())
    return np.array(cols).T


def strong_adj():
    C = np.zeros((7, 7), int)
    for i in range(7):
        C[i, (i + 1) % 7] = C[(i + 1) % 7, i] = 1
    return np.kron(C + np.eye(7, dtype=int), C + np.eye(7, dtype=int)) - np.eye(49, dtype=int)


def automorphisms():
    out = []
    for a, b, c, d, sw in itertools.product((1, -1), range(7), (1, -1), range(7), (0, 1)):
        perm = np.zeros(49, int)
        for i in range(7):
            for j in range(7):
                x, y = (a * i + b) % 7, (c * j + d) % 7
                if sw:
                    x, y = y, x
                perm[7 * i + j] = 7 * x + y
        out.append(perm)
    return out


def null_space(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M)
    r = int((s > tol).sum())
    return vt[r:].T


def analyse(name, H):
    H = sorted(H)
    Hc = [v for v in range(49) if v not in H]
    B = kernel_basis()
    coef = null_space(B[Hc, :])
    N = B @ coef                      # 49 x dimN, vanishing off H
    stab = [p for p in automorphisms() if set(p[H]) == set(H)]
    P = np.zeros((49, 49))
    for p in stab:
        M = np.zeros((49, 49)); M[p, np.arange(49)] = 1
        P += M
    P /= len(stab)
    Ninv = P @ N
    s = np.linalg.svd(Ninv, compute_uv=False)
    dinv = int((s > 1e-9).sum())
    orbits = {}
    for v in H:
        orbits.setdefault(min(p[v] for p in stab), []).append(v)
    print(f"{name}: |H|={len(H)} dim N_H={N.shape[1]} |Stab|={len(stab)} #orbits={len(orbits)} dim N_H^Gamma={dinv}")
    # direct SDP (max sum x over TH(H)) for comparison, Gamma-averaged
    A = strong_adj()[np.ix_(H, H)]
    n = len(H)
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1] + [Y[i + 1, i + 1] == Y[0, i + 1] for i in range(n)]
    cons += [Y[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j]]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.diag(Y)[1:])), cons)
    pr.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    x = np.zeros(49); x[H] = np.diag(Y.value)[1:]
    xbar = P @ x
    print(f"   theta(H)={pr.value:.9f}  theta7^2={T7**2:.9f}  dist(x, N_H)={np.linalg.norm(x - N @ np.linalg.lstsq(N, x, rcond=None)[0]):.2e}")
    if dinv == 1:
        u, sv, vt = np.linalg.svd(Ninv)
        v = u[:, 0]; v = v * (T7 ** 2 / v.sum())
        print(f"   explicit averaged point: min={v[H].min():.6f} max={v[H].max():.6f}  |SDP avg - explicit|_inf={np.abs(xbar - v).max():.2e}")
        vals = sorted(set(np.round(v[H], 9)))
        print("   distinct values:", vals)
    return dinv


def main():
    for s in (0, 1, 2):
        with open(BASE + f"core_C7xC7_s{s}.json") as fh:
            core = json.load(fh)["core"]
        analyse(f"core_s{s}", core)
    D = [7 * i + (i + d) % 7 for d in range(6) for i in range(7)]
    analyse("D_0..5 (C7^2 minus the diagonal j-i=6)", D)
    # all single-diagonal-type removals: remove a 'line' {(i, m*i + c)} for m in 1..6, and axis lines
    for m in range(1, 7):
        Hm = [7 * i + j for i in range(7) for j in range(7) if (j - m * i) % 7 != 6]
        analyse(f"C7^2 minus line j = {m} i + 6", Hm)


if __name__ == "__main__":
    main()
