#!/usr/bin/env python3
"""Empirical test of the two unproved hypotheses for rho_2 (Lasserre level 2):

  (H2) cohomomorphism monotonicity:  G <=_c H  (hom Gbar -> Hbar)  =>  rho_2(G) <= rho_2(H)
  (H3) strong-product submultiplicativity up to C:  rho_2(G boxtimes H) <= C rho_2(G) rho_2(H)

We enumerate all graphs on <= 4 vertices (deduplicated up to isomorphism) and all graphs on
5 vertices (34 unlabeled), compute rho_2 by CVXPY, test (H2) on all pairs whose domain has
<= 5 vertices, and test (H3) on a small list of products.

Outputs: outputs/04_monotonicity_submult.json
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def canon(A):
    n = A.shape[0]
    best = None
    for p in itertools.permutations(range(n)):
        B = A[np.ix_(p, p)]
        key = tuple(B[np.triu_indices(n, 1)].tolist())
        if best is None or key < best:
            best = key
    return best


def all_graphs_upto(nmax):
    reps = {}
    for n in range(1, nmax + 1):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = len(pairs)
        for mask in range(1 << m):
            A = np.zeros((n, n), dtype=int)
            for k, (i, j) in enumerate(pairs):
                if mask >> k & 1:
                    A[i, j] = A[j, i] = 1
            key = canon(A)
            if key not in reps:
                reps[key] = A.copy()
    return list(reps.values())


def lasserre2(A, solver="CLARABEL"):
    n = A.shape[0]
    independent_cache = {}

    def independent(U):
        U = tuple(sorted(set(U)))
        if U in independent_cache:
            return independent_cache[U]
        ok = True
        for a in range(len(U)):
            for b in range(a + 1, len(U)):
                if A[U[a], U[b]]:
                    ok = False
                    break
            if not ok:
                break
        independent_cache[U] = ok
        return ok

    basis = [()] + [(i,) for i in range(n)] + [(i, j) for i in range(n) for j in range(i + 1, n)]
    b = len(basis)
    vars_U = {}
    for k in range(5):
        for U in itertools.combinations(range(n), k):
            if independent(U):
                vars_U[tuple(U)] = cp.Variable()

    def mu(U):
        if len(U) == 0:
            return 1.0
        return vars_U[tuple(U)]

    M = cp.Variable((b, b), symmetric=True)
    cons = [M >> 0]
    for p, S in enumerate(basis):
        for q in range(p, b):
            T = basis[q]
            U = tuple(sorted(set(S) | set(T)))
            if not independent(U):
                cons.append(M[p, q] == 0)
            else:
                cons.append(M[p, q] == mu(U))
            if p != q:
                cons.append(M[q, p] == M[p, q])
    prob = cp.Problem(cp.Maximize(sum(M[0, 1 + i] for i in range(n))), cons)
    try:
        val = prob.solve(solver=solver)
        return None if val is None else float(val)
    except Exception:
        return None


def has_hom(A, B):
    """exists phi: V(A)->V(B) with edges of A mapped to edges of B."""
    na, nb = A.shape[0], B.shape[0]
    adjB = [set(np.flatnonzero(B[i]).tolist()) for i in range(nb)]
    # order A vertices by degree descending for pruning
    order = sorted(range(na), key=lambda v: -int(A[v].sum()))
    assign = {}

    def bt(idx):
        if idx == len(order):
            return True
        v = order[idx]
        for w in range(nb):
            ok = True
            for u in order[:idx]:
                if A[v, u] and w not in adjB[assign[u]]:
                    ok = False
                    break
            if ok:
                assign[v] = w
                if bt(idx + 1):
                    return True
                del assign[v]
        return False

    return bt(0)


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = ((np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))) > 0).astype(int)
    return M - np.eye(n * m, dtype=int)


def main():
    t0 = time.time()
    graphs = all_graphs_upto(4)  # 1+2+4+11 = 18? check
    print("unlabeled graphs on <=4 vertices:", len(graphs))
    rho = {}
    for idx, A in enumerate(graphs):
        key = canon(A)
        rho[key] = lasserre2(A)
    print("computed rho2 for", len(rho), "graphs in", round(time.time() - t0, 2), "s")

    # --- (H2) monotonicity test among <=4-vertex graphs --------------------
    keys = list(rho.keys())
    viol = []
    tested = 0
    for kg, Ag in zip(keys, graphs):
        for kh, Ah in zip(keys, graphs):
            if kg == kh:
                continue
            # cohom order G <=_c H  <=>  hom(Gbar -> Hbar)
            if has_hom(1 - Ag - np.eye(Ag.shape[0], dtype=int), 1 - Ah - np.eye(Ah.shape[0], dtype=int)):
                tested += 1
                if rho[kg] is not None and rho[kh] is not None and rho[kg] > rho[kh] + 1e-5:
                    viol.append({"G": kg, "H": kh, "rho_G": rho[kg], "rho_H": rho[kh]})
    res = {
        "n_graphs_le4": len(graphs),
        "rho2_le4": {str(k): v for k, v in rho.items()},
        "H2_pairs_tested": tested,
        "H2_violations": viol,
        "H2_holds_on_testbed": len(viol) == 0,
    }
    print("H2 tested", tested, "violations", len(viol))

    # --- (H3) submultiplicativity on small products -------------------------
    def cycle(n):
        A = np.zeros((n, n), dtype=int)
        for i in range(n):
            A[i, (i + 1) % n] = 1
            A[i, (i - 1) % n] = 1
        return A

    named = {
        "K2": np.ones((2, 2), dtype=int) - np.eye(2, dtype=int),
        "K3": np.ones((3, 3), dtype=int) - np.eye(3, dtype=int),
        "Kbar2": np.zeros((2, 2), dtype=int),
        "P3": np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=int),
        "C4": cycle(4),
        "C5": cycle(5),
    }
    base = {}
    for name, A in named.items():
        base[name] = lasserre2(A)
    sub_res = {}
    pairs = [("K2", "K3"), ("K2", "P3"), ("K2", "C4"), ("K2", "C5"), ("P3", "P3"), ("K3", "P3")]
    for a, b in pairs:
        A, B = named[a], named[b]
        if A.shape[0] * B.shape[0] > 12:
            continue
        P = strong(A, B)
        t1 = time.time()
        vP = lasserre2(P)
        # also alpha(P) lower bound via MILP not needed here
        ratio = None if (vP is None or base[a] is None or base[b] is None) else vP / (base[a] * base[b])
        sub_res[f"{a} x {b}"] = {
            "n": int(A.shape[0] * B.shape[0]),
            "rho2_product": vP,
            "rho2_a": base[a],
            "rho2_b": base[b],
            "ratio": ratio,
            "seconds": round(time.time() - t1, 2),
        }
        print("submult", a, b, "ratio", ratio)
    res["H3_products"] = sub_res
    res["base_rho2"] = base
    res["note"] = (
        "H2 tests only graphs with <=4 vertices; SDP tolerance 1e-5. "
        "H3 ratios > 1 quantify the minimal constant C needed on these pairs; a ratio >1 is "
        "expected because alpha is supermultiplicative (e.g. alpha(C5^2)=5>4=alpha(C5)^2)."
    )
    (OUT / "04_monotonicity_submult.json").write_text(json.dumps(res, indent=2))
    print("done in", round(time.time() - t0, 2), "s")


if __name__ == "__main__":
    main()
