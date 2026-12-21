#!/usr/bin/env python3
"""p2-w06 Round-2 PO-1: exact counterexample to global tensor closure of
P2-W04-CLOSEDWALK-FCC.

Object (frozen Round 1):
    N(G)=I+A_G, c_j(v,G)=((N(G))^j)_{vv}, w_v(G)=c4(v,G)^3 * c5(v,G)^(-2.23)
    QSTAB(G)={x>=0: x(C)<=1 for every clique C of G}
    C(G)=D_{w(G)} QSTAB(G)^o  cap  STAB(G)^o
    STAB(G)^o={b>=0: b(I)<=1 for every independent set I of G}
    phi(G)=1/max_{b in C(G)} min_v b_v

Claim proved here (computer-assisted, exact rational/integer arithmetic):
    C(C7) (x) C(C7)  is NOT contained in  C(C7 boxtimes C7).

Witness:
    b = (27/200,27/200,27/200,27/200,27/200,73/100,73/100) in C(C7),
    I = {(0,3),(0,6),(1,1),(2,3),(3,0),(3,5),(4,2),(5,4),(5,6),(6,1)}
      = row-major indices [3,6,8,17,21,26,30,39,41,43] in V(C7 boxtimes C7),
      which is an independent set of size 10 in C7 boxtimes C7,
    sum_{(u,v) in I} b_u b_v = 40729/40000 = 1.018225 > 1,
hence b (x) b is NOT in STAB(C7 boxtimes C7)^o, so b(x)b is not in C(C7 boxtimes C7).

Structural context (proved in README):
  * QSTAB(G)^o = down conv{1_C: C clique} is tensor-closed because cliques of
    G boxtimes H are products of cliques.
  * N(G boxtimes H)=N(G) tensor N(H) implies c_j((u,v))=c_j(u)c_j(v) and
    w_{(u,v)}(G boxtimes H)=w_u(G) w_v(H), so D_w is tensor-multiplicative.
  * Therefore D_w QSTAB^o is tensor-closed; the ONLY obstruction is the
    STAB^o intersection, exactly where the witness lives.
"""
from __future__ import annotations
import itertools, json
from fractions import Fraction as F


def cycle_edges(n):
    return {(i, (i + 1) % n) for i in range(n)} | {((i + 1) % n, i) for i in range(n)}


def solve_frac(A, bb):
    """Exact Gaussian elimination; returns unique solution or None."""
    n = len(A)
    M = [list(A[i]) + [bb[i]] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                fac = M[r][c]
                M[r] = [M[r][j] - fac * M[c][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


def c7_adj_rows():
    A = [[0] * 7 for _ in range(7)]
    for i in range(7):
        A[i][(i + 1) % 7] = A[i][(i - 1) % 7] = 1
    return A


def main():
    out = {}
    # ---- 1. closed-walk counts and exact lower bound for w(C7) ----
    # Integer matrix powers N^4,N^5 in pure Python; diagonal entries all 19,51.
    A = c7_adj_rows()
    N = [[A[i][j] + (1 if i == j else 0) for j in range(7)] for i in range(7)]

    def matmul(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(7)) for j in range(7)] for i in range(7)]

    P = N
    for _ in range(3):
        P = matmul(P, N)
    c4 = [P[i][i] for i in range(7)]
    P = matmul(P, N)
    c5 = [P[i][i] for i in range(7)]
    assert c4 == [19] * 7 and c5 == [51] * 7
    # w = 19^3 * 51^(-223/100) > 427/400  <=>  (400*19^3)^100 > 427^100 * 51^223
    lhs = (400 * 19 ** 3) ** 100
    rhs = 427 ** 100 * 51 ** 223
    assert lhs > rhs  # exact integer certificate
    out["C7_closed_walks"] = {"c4": c4, "c5": c5,
                              "w_formula": "19^3 * 51^(-223/100)",
                              "w_float": 19 ** 3 / 51 ** 2.23,
                              "w_gt_427_over_400_exact": True,
                              "integer_certificate": "(400*19^3)^100 > 427^100 * 51^223"}

    # ---- 2. exact witness b in C(C7) ----
    a = F(27, 200)
    d = F(73, 100)
    b = [a] * 5 + [d] * 2
    edges7 = cycle_edges(7)
    # 2a. STAB(C7)^o: check ALL independent sets of C7
    max_stab = F(0); arg_stab = None
    for k in range(1, 8):
        for S in itertools.combinations(range(7), k):
            if all((i, j) not in edges7 for i, j in itertools.combinations(S, 2)):
                val = sum(b[i] for i in S)
                if val > max_stab:
                    max_stab, arg_stab = val, S
    assert max_stab == 1
    out["b_in_STAB_o"] = {"max_independent_set_sum": str(max_stab),
                          "attained_at": list(arg_stab), "ok": True}

    # 2b. D_w QSTAB(C7)^o: QSTAB(C7)=FRAC(C7)={x>=0: x_i+x_{i+1}<=1}.
    # Enumerate all vertices of FRAC(C7) exactly over Fractions, verify
    # max_{x in QSTAB(C7)} b.x = 427/400 < w.
    n = 7
    cons = []
    for i in range(n):
        row = [F(0)] * n; row[i] = F(-1); cons.append((row, F(0)))
    for i in range(n):
        row = [F(0)] * n; row[i] = F(1); row[(i + 1) % n] = F(1); cons.append((row, F(1)))
    verts = set()
    for comb in itertools.combinations(range(14), 7):
        Aeq = [cons[k][0] for k in comb]
        beq = [cons[k][1] for k in comb]
        x = solve_frac(Aeq, beq)
        if x is None:
            continue
        if all(v >= 0 for v in x) and all(
                sum(ll * v for ll, v in zip(row, x)) <= rr for row, rr in cons):
            verts.add(tuple(x))
    assert len(verts) == 30
    max_bx = max(sum(b[i] * x[i] for i in range(7)) for x in verts)
    assert max_bx == F(427, 400)
    assert max_bx < F(427, 400) + F(1, 10 ** 9)  # exact max at half-vector
    # rigorous rational lower bound max_bx < w follows from w > 427/400 above
    out["b_in_weighted_QSTAB_o"] = {
        "QSTAB_C7": "FRAC(C7) = {x>=0: x_i+x_{i+1}<=1} (C7 triangle-free)",
        "num_FRAC_C7_vertices_exact": len(verts),
        "max_x_in_QSTAB_b_dot_x": str(max_bx),
        "requires_b_dot_x_lt_w": True,
        "w_gt_max_bx_exact": True,
        "ok": True,
    }
    out["b"] = [str(v) for v in b]
    out["b_float"] = [float(v) for v in b]
    assert max_stab <= 1 and max_bx < F(19 ** 3, 1) / F(1)  # sanity
    # note: b_i <= w checked by max b_i = 73/100 < 427/400 < w (singleton constraints)

    # ---- 3. exact violation on C7 boxtimes C7 ----
    I = [(0, 3), (0, 6), (1, 1), (2, 3), (3, 0), (3, 5), (4, 2), (5, 4), (5, 6), (6, 1)]
    idx = sorted(u * 7 + v for u, v in I)
    assert idx == [3, 6, 8, 17, 21, 26, 30, 39, 41, 43]

    def adj_strong(u, v):
        if u == v:
            return False
        u1, v1 = divmod(u, 7); u2, v2 = divmod(v, 7)
        d1 = (u2 - u1) % 7; d2 = (v2 - v1) % 7
        ok1 = (d1 in (0, 1, 6)); ok2 = (d2 in (0, 1, 6))
        return ok1 and ok2

    for x, y in itertools.combinations(idx, 2):
        assert not adj_strong(x, y), (x, y)
    tot = sum(b[u] * b[v] for u, v in I)
    assert tot == F(40729, 40000) and tot > 1
    out["violation_C7xC7"] = {
        "independent_set_I_rowmajor_indices": idx,
        "independent_set_I_pairs": [list(p) for p in I],
        "size": len(I),
        "alpha_C7xC7": 10,
        "weight_sum_b_tensor_b": str(tot),
        "weight_sum_float": float(tot),
        "exceeds_1_by": str(tot - 1),
        "is_independent_verified_exactly": True,
        "STAB_o_violated": True,
    }

    # ---- 4. structural statement: only STAB^o intersection can fail ----
    out["structural_reduction"] = {
        "QSTAB_o_tensor_closed": "cliques of G boxtimes H are exactly products C x D "
                                "of cliques; 1_{CxD}=1_C tensor 1_D; downward closure and "
                                "convex hull inherit x(C)<=1, so QSTAB(G)^o (x) QSTAB(H)^o "
                                "subset QSTAB(G boxtimes H)^o.",
        "D_w_tensor_multiplicative": "N_{G boxtimes H}=N_G tensor N_H => "
                                     "c_j((u,v),G boxtimes H)=c_j(u,G)c_j(v,H) => "
                                     "w_{(u,v)}(G boxtimes H)=w_u(G)w_v(H).",
        "conclusion": "D_w QSTAB^o is tensor-closed automatically; closure of C can fail "
                      "only through the STAB^o intersection.  The witness above violates "
                      "exactly STAB(C7 boxtimes C7)^o.",
    }
    out["verdict"] = {
        "status": "refuted",
        "statement": "C(C7) (x) C(C7) is not contained in C(C7 boxtimes C7); "
                     "the PO-1 global tensor-closure claim for P2-W04-CLOSEDWALK-FCC is false.",
        "trust": "computer-assisted exact rational/integer arithmetic; no floating-point "
                 "inequality is used (w > 427/400 proved by exact integer exponentiation).",
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
