#!/usr/bin/env python3
"""Generate the four P2-W10 candidate directories (manifest.json + evaluate.py)."""
from __future__ import annotations
import json, os
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAND = HERE / "candidates"

CORE = r'''
import json, math
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A

def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C

def empty_graph(m):
    return np.zeros((m, m), dtype=bool)

def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M

def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A

def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A

def gate_graphs():
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }

def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out

def enumerate_induced_cycles(A, L):
    """All induced cycles of length L (5 or 7), canonical tuple (min vertex first, one orientation)."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    cycles = []
    seen = set()
    allmask = (1 << n) - 1
    for start in range(n):
        higher = allmask & ~((1 << (start + 1)) - 1)
        nonnbr = higher & ~nbr[start]
        first = nbr[start] & higher
        while first:
            b = first & -first
            v = b.bit_length() - 1
            first ^= b
            path = [start, v]

            def dfs(avail):
                last = path[-1]
                if len(path) == L - 1:
                    pmask = 0
                    for u in path:
                        pmask |= 1 << u
                    cand = nbr[last] & nbr[start] & higher & ~pmask
                    for u in path[1:-1]:
                        cand &= ~nbr[u]
                    while cand:
                        bb = cand & -cand
                        w = bb.bit_length() - 1
                        cand ^= bb
                        t = tuple(path + [w])
                        rt = tuple([start] + list(reversed(path[1:] + [w])))
                        key = min(t, rt)
                        if key not in seen:
                            seen.add(key)
                            cycles.append(key)
                    return
                cand = nbr[last] & avail
                for u in path[:-1]:
                    cand &= ~nbr[u]
                while cand:
                    bb = cand & -cand
                    w = bb.bit_length() - 1
                    cand ^= bb
                    path.append(w)
                    dfs(avail & ~bb)
                    path.pop()

            dfs(nonnbr & ~b)
    return cycles

def alpha_exact(A):
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, 1))
    m = len(edges)
    if m == 0:
        return n
    M = coo_matrix((np.ones(2 * m), (np.repeat(np.arange(m), 2), edges.ravel())), shape=(m, n)).tocsr()
    res = milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M, -np.inf * np.ones(m), np.ones(m)))
    if not res.success:
        raise RuntimeError("alpha MILP failed: " + str(res.message))
    return int(round(-res.fun))

def solve_lp(A, clique_weight, hole_weight, need_alpha=False):
    """max sum_v x_v s.t. clique sums <= clique_weight, hole sums <= hole_weight, x>=0."""
    n = A.shape[0]
    cliques = maximal_cliques(A)
    omega = max(len(C) for C in cliques)
    alpha = alpha_exact(A) if need_alpha else None
    stats = {"n": n, "omega": omega, "alpha": alpha}
    cons = []
    rhs = []
    for C in cliques:
        cons.append(C)
        rhs.append(float(clique_weight(len(C), stats)))
    for L in (5, 7):
        if n >= L:
            hs = enumerate_induced_cycles(A, L)
            if hs:
                w = float(hole_weight(L, stats))
                cons.extend(hs)
                rhs.extend([w] * len(hs))
    rows = []
    cols = []
    for r, C in enumerate(cons):
        rows.extend([r] * len(C))
        cols.extend(C)
    M = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cons), n)).tocsr()
    res = linprog(-np.ones(n), A_ub=M, b_ub=np.asarray(rhs, dtype=float),
                  bounds=[(0, None)] * n, method="highs")
    if not res.success:
        raise RuntimeError("clique/hole LP failed: " + str(res.message))
    return float(-res.fun)
'''

PARAMS = {
 "P2-W10-001": {
   "dir": "P2-W10-001_weighted_oh_length_multiplier",
   "body": r'''
S5 = 5.0 / 2.0     # induced C5-hole RHS (valid: alpha(C5)=2 <= 2.5)
S7 = 33.0 / 10.0   # induced C7-hole RHS (valid: alpha(C7)=3 <= 3.3; also above certified Theta lower 3.25884)
def clique_weight(k, stats):
    return 1.0
def hole_weight(L, stats):
    return S5 if L == 5 else S7
def compute_values():
    G = gate_graphs()
    return {name: solve_lp(A, clique_weight, hole_weight, need_alpha=False) for name, A in G.items()}
''',
   "claim": "Valid weighted odd-hole/clique LP with length-dependent multipliers d5=5/2, d7=33/10 (clique RHS 1); C5=5/2, C7=33/10, Cbar7=7/3, all gate-v5 known lower bounds hold, but C7_sq=49/4 > (33/10)^2=10.89 and C7_x_Cbar7=49/6 > (33/10)(7/3)=7.7, so shared gate v5 fails on C7^2 and C7 x Cbar7.",
   "definitions": "phi(G)=max sum_v x_v over x>=0, sum_{v in K} x_v <= 1 for every maximal clique K of G, sum_{v in H} x_v <= d_|H| for every induced odd hole H of length 5 or 7, with d5=5/2 and d7=33/10. Dual form: phi(G)=min sum_K y_K + sum_H d_|H| z_H s.t. sum_{K ni v} y_K + sum_{H ni v} z_H >= 1, y,z>=0 (fractional clique + odd-hole cover). All inequalities are valid on STAB(G): independent sets meet a clique in <=1 vertex and an odd hole of length L in <=(L-1)/2 vertices.",
   "closest":[1,17],
   "why":"This is a pointwise-valid nonnegative packing LP (Bucket 1 family) generalizing the killed phi_OH by length-dependent odd-hole multipliers. It does not break the Bucket 1 nonnegative-packing wall: the uniform point 1/omega remains feasible on C7^2 and C5^2, so product-graph values cannot drop below the fractional clique cover while single-graph hole inequalities are tightened. It is not the earlier unweighted phi_OH (which used d5=2,d7=3) and not phi_rect; the weighted repair is killed by the same uniform-point mechanism, with exact falsifying witnesses on C7^2 and C7 x Cbar7.",
   "queries":["weighted fractional clique cover odd hole LP multiplier","odd-hole inequality clique relaxation strong product submultiplicativity","fractional clique cover C7 strong product C7 squared uniform point"]
 },
 "P2-W10-002": {
   "dir": "P2-W10-002_graphdep_alpha_hole_multiplier",
   "body": r'''
NU5 = 7.0 / 5.0
NU7 = 109.0 / 100.0
def _q(stats):
    return (stats["alpha"] / stats["n"]) / (3.0 / 7.0)
def clique_weight(k, stats):
    return 1.0
def hole_weight(L, stats):
    q = _q(stats)
    return ((L - 1) / 2.0) * (NU5 if L == 5 else NU7) * q
def compute_values():
    G = gate_graphs()
    return {name: solve_lp(A, clique_weight, hole_weight, need_alpha=True) for name, A in G.items()}
''',
   "claim": "Graph-dependent hole-multiplier LP with q(G)=(alpha(G)/|V(G)|)/(3/7), d5=2(7/5)q, d7=3(109/100)q and unit clique RHS: passes C5=2.5, C7=3.27<vartheta, Cbar7=7/3, C5_sq=5.45<=2.5^2, all gate-v5 known lower bounds, and alpha-validity on the vertex-transitive gate graphs, but C7_sq=10.90 > 3.27^2=10.6929, so shared gate v5 fails at C7^2.",
   "definitions": "phi(G)=LP max sum_v x_v with x>=0, sum_{v in K} x_v <= 1 for every maximal clique K, and sum_{v in H} x_v <= ((|H|-1)/2)*nu_|H|*q(G) for every induced C5 or C7 hole H, where q(G)=(alpha(G)/|V(G)|)/(3/7), nu5=7/5, nu7=109/100. The multipliers are graph-dependent through the independence ratio alpha(G)/n(G) (computed exactly for the nine gate graphs by integer programming); the dual form is a fractional clique/odd-hole cover with the same weights. The hole RHS is tuned to alpha/n so the LP remains >=alpha on the nine gate graphs but drops below the STAB threshold (L-1)/2 on product graphs.",
   "closest":[1,17],
   "why":"This attempts to repair the uniform-point obstruction of Bucket 1/phi_OH by making odd-hole weights graph-dependent through a multiplicative-looking density q(G) (a weighted fractional clique cover with signed-like density compensation). The compensation is nonnegative and bounded by alpha/n; it lowers product-graph hole RHS below their STAB values but cannot lower C7^2 enough without violating validity; the exact falsifier is C7^2 with excess 10.90-10.6929=0.207. It also breaks the STAB-validity threshold on product graphs, showing graph-dependent weights do not escape the uniform-point theorem unless they leave the valid packing cone.",
   "queries":["graph-dependent weighted odd hole inequality fractional clique cover","independence ratio weighted clique cover LP strong product","phi_OH weighted repair odd-hole multiplier collapse"]
 },
 "P2-W10-003": {
   "dir": "P2-W10-003_weighted_clique_power_cover",
   "body": r'''
S_EXP = -2.0 / 25.0   # clique weight |K|^s with s=-0.08
MU = 7.0 / 5.0
def clique_weight(k, stats):
    return float(k) ** S_EXP
def hole_weight(L, stats):
    return MU * ((L - 1) / 2.0) * (float(L) ** S_EXP)
def compute_values():
    G = gate_graphs()
    return {name: solve_lp(A, clique_weight, hole_weight, need_alpha=True) for name, A in G.items()}
''',
   "claim": "Power-weighted fractional clique-cover + odd-hole LP with c_k=k^s (s=-2/25) and d_L=(7/5)((L-1)/2)L^s: passes the nine original gate inequalities with exact product equalities (C7=3.31120<3.31767, Cbar7=2.13701, product 7.0761>=7), but fails shared gate v5 at gate0 P3=1.89212<2, C4=1.89212<2, P6=2.83817<3 and is killed by validity at K_2: phi(K_2)=2^{-2/25}=0.946058 < 1=alpha(K_2).",
   "definitions": "phi_s(G)=max sum_v x_v over x>=0 with sum_{v in K} x_v <= |K|^s for every maximal clique K and sum_{v in H} x_v <= (7/5)((|H|-1)/2)|H|^s for every induced odd hole H of length 5 or 7, where s=-2/25. Dual: phi_s(G)=min sum_K |K|^s y_K + sum_H (7/5)((|H|-1)/2)|H|^s z_H s.t. vertex coverage >=1. The clique weights tensorize exactly: |K x K'|^s=|K|^s|K'|^s. For every s<=0 the functional is submultiplicative under strong product (push a product fractional cover to maximal cliques, whose |M|^s<=|K|^s|K'|^s). Odd-hole weights are scaled by 7/5 so they are slack on all gate graphs; for s in [1-ln7/ln6, 1+log2(vartheta7/7)) the nine gate inequalities hold (equal on all three products). However s<0 makes every clique of size >=2 have RHS <1, so phi_s is not a valid upper bound on alpha for graphs containing K_2; the smallest witness is K_2 with phi=2^s<1=alpha(K_2).",
   "closest":[1,17],
   "why":"It is a new weighted fractional clique-cover / odd-hole LP with graph-dependent size-power weights (clique capacity |K|^s, odd-hole capacity proportional to |H|^s), dual to a fractional packing. It breaks the Bucket 1/phi_OH uniform-point obstruction by leaving the valid STAB cone: the clique capacity |K|^s<1 for cliques of size>=2 is not a valid clique inequality (K_2 is the smallest witness, phi(K_2)=0.946<1=alpha(K_2)). It also shows the shared nine-graph gate alone is insufficient: a nonnegative tensorizing weight can pass it while failing the fundamental validity axiom f(G)>=alpha(G). Bucket 7 entropy/chain-rule is not needed; the escape is pure negative-exponent volume under-normalization.",
   "queries":["power weighted fractional clique cover clique size exponent strong product","weighted clique cover LP |K|^s multiplicative submultiplicative","clique weight exponent validity K2 counterexample"]
 },
 "P2-W10-004": {
   "dir": "P2-W10-004_graphdep_omega_power_hole_lp",
   "body": r'''
P_EXP = 11.0 / 10.0
NU5 = 13.0 / 10.0
NU7 = 109.0 / 100.0
C0 = (3.0 / 7.0) * NU7
def _q(stats):
    return max((2.0 / stats["omega"]) ** P_EXP, (stats["alpha"] / stats["n"]) / C0)
def clique_weight(k, stats):
    return 1.0
def hole_weight(L, stats):
    q = _q(stats)
    return ((L - 1) / 2.0) * (NU5 if L == 5 else NU7) * q
def compute_values():
    G = gate_graphs()
    return {name: solve_lp(A, clique_weight, hole_weight, need_alpha=True) for name, A in G.items()}
''',
   "claim": "Graph-dependent omega-power odd-hole multiplier LP: unit clique RHS, hole RHS ((L-1)/2)*nu_L*q(G) with q(G)=max((2/omega(G))^{11/10}, (alpha(G)/|V(G)|)/((3/7)(109/100))), nu5=13/10, nu7=109/100. It passes the full 14-key shared gate v5 (C7=3.27<3.31767, Cbar7=7/3, C7_sq=10.67856<=10.6929, cross=7.0<=7.63, all known lower bounds met), but is killed by validity at K_4 disjoint-union C5: phi=2.85525 < 3=alpha.",
   "definitions": "phi(G)=max sum_v x_v over x>=0, sum_{v in K} x_v <= 1 for every maximal clique K, and sum_{v in H} x_v <= ((|H|-1)/2)*nu_|H|*q(G) for every induced C5/C7 hole H, where nu5=13/10, nu7=109/100, q(G)=max((2/omega(G))^{11/10}, (alpha(G)/|V(G)|)/((3/7)(109/100))). Dual: fractional clique/odd-hole cover with these weights. The omega-power factor is designed to tensorize the hole-bound radius across strong products; the alpha/n floor keeps the LP >=alpha on the vertex-transitive gate graphs. On K_4 disjoint union C5 the floor does not save the C5 component because a large clique raises omega and lowers q.",
   "closest":[1,17],
   "why":"This is a graph-dependent weighted fractional clique-cover/odd-hole LP whose omega-power weight is an attempt to make the odd-hole envelope tensorize (compensating the C7^2 uniform-point obstruction). It escapes the nine-graph gate numerically but breaks the Bucket 1 nonnegative-packing validity assumption: on the disconnected graph K_4 disjoint union C5 (n=9, omega=4, alpha=3), q is lowered by omega, the C5-hole RHS drops below alpha(C5)=2, and phi=2.855<3=alpha. It also shows the gate's validity checks (only Kbar_m) miss disconnected/clique-joined witnesses.",
   "queries":["graph-dependent omega exponent weighted odd-hole fractional clique cover","strong product submultiplicative graph-dependent hole weight alpha density","weighted clique cover validity disconnected union clique odd hole"]
 }
}

MANIFEST = {
  "species": "species2",
  "script": "evaluate.py",
  "source": {"pod": "pod2_vrana", "agent": "p2-w10", "subteam": "weighted_clique_cover"},
}

def main():
    CAND.mkdir(parents=True, exist_ok=True)
    for cid, spec in PARAMS.items():
        d = CAND / spec["dir"]
        d.mkdir(parents=True, exist_ok=True)
        ev = '''#!/usr/bin/env python3
"""Self-contained Species-2 evaluator for candidate ''' + cid + ''' (P2-W10, weighted clique/odd-hole LP)."""
from __future__ import annotations
''' + CORE + spec["body"] + '''

def main():
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "''' + cid + '''", "values": values}, sort_keys=True))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
'''
        (d / "evaluate.py").write_text(ev, encoding="utf-8")
        man = {"candidate_id": cid, "species": "species2", "claim": spec["claim"],
               "definitions": spec["definitions"], "script": "evaluate.py",
               "source": {"pod": "pod2_vrana", "agent": "p2-w10", "subteam": "weighted_clique_cover"},
               "novelty": {"closest_buckets": spec["closest"], "why_not_any_closed_bucket": spec["why"],
                           "prior_art_queries": spec["queries"]}}
        (d / "manifest.json").write_text(json.dumps(man, indent=2) + "\n", encoding="utf-8")
        print("wrote", d)

if __name__ == "__main__":
    main()
