#!/usr/bin/env python3
"""Build the seven p2-w13 candidate directories and run the shared gate."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[3] if False else None

# Locate the campaign root (contains checks/verify_candidate.py)
camp = HERE
while not (camp / "checks" / "verify_candidate.py").is_file():
    camp = camp.parent
print("campaign root:", camp)
CAND_ROOT = HERE / "candidates"
CAND_ROOT.mkdir(exist_ok=True)

COMMON = r'''#!/usr/bin/env python3
"""Self-contained Species-2 evaluator for CANDIDATE_ID (agent p2-w13)."""
from __future__ import annotations

import json
import math

import numpy as np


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
    return [c for c in out if c]


def num_components(A):
    n = A.shape[0]
    seen = [False] * n
    Adj = A | np.eye(n, dtype=bool)
    comps = 0
    for s in range(n):
        if not seen[s]:
            comps += 1
            stack = [s]
            seen[s] = True
            while stack:
                v = stack.pop()
                for w in np.where(Adj[v])[0]:
                    if not seen[w]:
                        seen[w] = True
                        stack.append(int(w))
    return comps
'''

EVALS = {
    "P2-W13-TROP-DDTHETA": COMMON + r'''

def phi(A):
    n = A.shape[0]
    return float(n - int(A.sum(axis=1).min()))


def main():
    vals = {k: phi(A) for k, A in gate_graphs().items()}
    print(json.dumps({"species": "species2", "candidate_id": "P2-W13-TROP-DDTHETA", "values": vals}, sort_keys=True))


if __name__ == "__main__":
    main()
''',
    "P2-W13-TROP-FCCLASS": COMMON + r'''
from scipy.optimize import milp, LinearConstraint, Bounds


def phi(A):
    n = A.shape[0]
    cliques = maximal_cliques(A)
    M = np.zeros((n, len(cliques)))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
    res = milp(
        c=np.ones(len(cliques)),
        integrality=np.ones(len(cliques)),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M, lb=np.ones(n), ub=np.full(n, np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return float(round(res.fun))


def main():
    vals = {k: phi(A) for k, A in gate_graphs().items()}
    print(json.dumps({"species": "species2", "candidate_id": "P2-W13-TROP-FCCLASS", "values": vals}, sort_keys=True))


if __name__ == "__main__":
    main()
''',
    "P2-W13-TROP-CCPOWER": COMMON + r'''
from scipy.optimize import linprog

POWER_A = 0.082


def phi(A):
    n = A.shape[0]
    cliques = maximal_cliques(A)
    if not cliques:
        return 1.0
    M = np.zeros((n, len(cliques)))
    costs = np.zeros(len(cliques))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
        costs[k] = float(len(C)) ** (-POWER_A)
    res = linprog(costs, A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(max(1.0, res.fun))


def main():
    vals = {k: phi(A) for k, A in gate_graphs().items()}
    print(json.dumps({"species": "species2", "candidate_id": "P2-W13-TROP-CCPOWER", "values": vals}, sort_keys=True))


if __name__ == "__main__":
    main()
''',
    "P2-W13-MAXPLUS-DEG": COMMON + r'''

def karp_max_cycle_mean(W):
    n = W.shape[0]
    NEG = -1e300
    finite = np.isfinite(W)
    F = np.full((n + 1, n), NEG, dtype=float)
    F[0, :] = 0.0
    for k in range(n):
        for v in range(n):
            cols = np.where(finite[:, v])[0]
            if cols.size:
                F[k + 1, v] = float(np.max(F[k, cols] + W[cols, v]))
    best = -np.inf
    for v in range(n):
        if F[n, v] <= NEG / 2:
            continue
        mins = [(F[n, v] - F[k, v]) / (n - k) for k in range(n) if F[k, v] > NEG / 2]
        if mins:
            best = max(best, min(mins))
    return float(best)


def phi(A):
    n = A.shape[0]
    deg = A.sum(axis=1).astype(float)
    u = np.log(deg + 1.0)
    W = np.full((n, n), -np.inf)
    supp = A.copy()
    np.fill_diagonal(supp, True)
    ii, jj = np.where(supp)
    W[ii, jj] = u[ii] + u[jj]
    rho = karp_max_cycle_mean(W)
    return float(max(round(math.exp(rho / 2.0)), num_components(A)))


def main():
    vals = {k: phi(A) for k, A in gate_graphs().items()}
    print(json.dumps({"species": "species2", "candidate_id": "P2-W13-MAXPLUS-DEG", "values": vals}, sort_keys=True))


if __name__ == "__main__":
    main()
''',
    "P2-W13-MAXPLUS-DEGC": COMMON + r'''

DEG_C = math.log(10.0) / math.log(9.0)


def karp_max_cycle_mean(W):
    n = W.shape[0]
    NEG = -1e300
    finite = np.isfinite(W)
    F = np.full((n + 1, n), NEG, dtype=float)
    F[0, :] = 0.0
    for k in range(n):
        for v in range(n):
            cols = np.where(finite[:, v])[0]
            if cols.size:
                F[k + 1, v] = float(np.max(F[k, cols] + W[cols, v]))
    best = -np.inf
    for v in range(n):
        if F[n, v] <= NEG / 2:
            continue
        mins = [(F[n, v] - F[k, v]) / (n - k) for k in range(n) if F[k, v] > NEG / 2]
        if mins:
            best = max(best, min(mins))
    return float(best)


def phi(A):
    n = A.shape[0]
    deg = A.sum(axis=1).astype(float)
    u = np.log(deg + 1.0)
    W = np.full((n, n), -np.inf)
    supp = A.copy()
    np.fill_diagonal(supp, True)
    ii, jj = np.where(supp)
    W[ii, jj] = u[ii] + u[jj]
    rho = karp_max_cycle_mean(W)
    base = round(math.exp(rho / 2.0))
    return float(max(base ** DEG_C, num_components(A) ** DEG_C))


def main():
    vals = {k: phi(A) for k, A in gate_graphs().items()}
    print(json.dumps({"species": "species2", "candidate_id": "P2-W13-MAXPLUS-DEGC", "values": vals}, sort_keys=True))


if __name__ == "__main__":
    main()
''',
    "P2-W13-TROPPERM": COMMON + r'''
from scipy.optimize import linear_sum_assignment


def tropical_permanent_mu(A):
    n = A.shape[0]
    BIG = 1e6
    cost = np.full((n, n), BIG, dtype=float)
    np.fill_diagonal(cost, 0.0)
    cost[A] = -1.0
    r, c = linear_sum_assignment(cost)
    return int(round(-float(cost[r, c].sum())))


def phi(A):
    return float(max(tropical_permanent_mu(A), num_components(A)))


def main():
    vals = {k: phi(A) for k, A in gate_graphs().items()}
    print(json.dumps({"species": "species2", "candidate_id": "P2-W13-TROPPERM", "values": vals}, sort_keys=True))


if __name__ == "__main__":
    main()
''',
    "P2-W13-TROPDET": COMMON + r'''
from scipy.optimize import linear_sum_assignment


def tropical_permanent_mu(A):
    n = A.shape[0]
    BIG = 1e6
    cost = np.full((n, n), BIG, dtype=float)
    np.fill_diagonal(cost, 0.0)
    cost[A] = -1.0
    r, c = linear_sum_assignment(cost)
    return int(round(-float(cost[r, c].sum())))


def phi(A):
    return float(A.shape[0] - tropical_permanent_mu(A))


def main():
    vals = {k: phi(A) for k, A in gate_graphs().items()}
    print(json.dumps({"species": "species2", "candidate_id": "P2-W13-TROPDET", "values": vals}, sort_keys=True))


if __name__ == "__main__":
    main()
''',
}

MANIFESTS = {
    "P2-W13-TROP-DDTHETA": {
        "candidate_id": "P2-W13-TROP-DDTHETA",
        "species": "species2",
        "claim": "Piecewise-linear tropical-PSD Lovasz theta deformation phi_DD(G)=n-min_deg(G) passes Gate 2, duality and the P3/C4/P6/C9/Pet anchors (values 2,2,5,7,7), gives C5=3,C7=5,Cbar7=3, but fails Gate-1 strong-product submultiplicativity on all three required products (C5^2 17>9, C7^2 41>25, C7xCbar7 35>15) and fails Gate 3 with C7=5>vartheta(C7)=3.317667.",
        "definitions": "For a graph G on n vertices with minimum degree m, phi_DD(G)=max{sum_{ij}X_ij: X symmetric, X_ii=x_i>=0, sum_i x_i=1, X_ij=0 for edges, 2|X_ij|<=x_i+x_j}; the optimum equals n-m. This replaces the PSD cone of the Lovasz theta SDP by the piecewise-linear tropical/max-plus diagonal-dominance inequality 2X_ij<=X_ii+X_jj.",
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w13"},
        "novelty": {
            "closest_buckets": [1, 3, 4],
            "why_not_any_closed_bucket": "It is not a Hilbert/PSD relaxation (Bucket 3) nor an l_p operator norm (Bucket 4) nor the fractional clique-cover LP (Bucket 1): it replaces the PSD cone by a piecewise-linear max-plus diagonally-dominant cone. The tropical-PSD inequality is not closed under Kronecker product, which is exactly why submultiplicativity fails.",
            "prior_art_queries": ["tropical positive semidefinite matrix diagonally dominant", "Lovasz theta PSD cone piecewise linear deformation", "max-plus PSD inequality theta graph"],
        },
    },
    "P2-W13-TROP-FCCLASS": {
        "candidate_id": "P2-W13-TROP-FCCLASS",
        "species": "species2",
        "claim": "Tropicalizing the fractional clique-cover LP over the max-plus semiring yields the ordinary integer clique-cover number chi_bar(G): C5=3,C7=4,Cbar7=3,C5^2=8,C7^2=14,C7xCbar7=11, with anchors P3=2,C4=2,P6=3,C9=5,Pet=5. It is valid and submultiplicative on all gate products but fails Gate 3 at C7=4>vartheta(C7)=3.317667.",
        "definitions": "phi_FCCLASS(G)=min{sum_C w_C: w_C in {0,1}, every vertex lies in a chosen clique C} = chi_bar(G), the ordinary clique-cover number; this is the max-plus/zerosumfree tropicalization of the fractional clique-cover LP (constraints replaced by max over incident cliques, objective integer weights). Evaluated exactly by MILP over maximal cliques.",
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w13"},
        "novelty": {
            "closest_buckets": [1, 2, 16, 28],
            "why_not_any_closed_bucket": "This is not the signed tropical hyperfield rank of I4 (Bucket 28) and not a field/Haemers rank (Buckets 2,16). It is an unsigned max-plus/zerosumfree clique-cover valuation, so it collapses to the ordinary clique-cover number and to the zerosumfree semiring rank theorem Thm P4-W3.4; explicit witness C7=4 versus fractional chi_bar_f=3.5, both above vartheta(C7), so it is killed as a collapsed duplicate, not a new point.",
            "prior_art_queries": ["tropical fractional clique cover", "zerosumfree semiring rank clique cover", "Boolean semiring biclique rank C5 C7"],
        },
    },
    "P2-W13-TROP-CCPOWER": {
        "candidate_id": "P2-W13-TROP-CCPOWER",
        "species": "species2",
        "claim": "Power-valuation tilt phi_a(G)=max(1,min sum_C w_C |C|^{-a}) with a=0.082 is strong-product submultiplicative on all graphs and passed the original nine-key gate (C5=2.361868, C7=3.306615<3.317667, Cbar7=2.132322>2.109916, C7*Cbar7=7.050768>=7), but fails gate v5 anchors P3 and C4: phi(P3)=phi(C4)=1.889494<2=alpha(P3)=alpha(C4), and P6: phi=2.834241<3=alpha(P6) (C9=4.251361>=4 and Pet=4.723735>=4 pass).",
        "definitions": "For graph G let C range over cliques and W_a(G)=min{sum_C w_C |C|^{-a}: w_C>=0, sum_{C containing v} w_C>=1 for all v}; phi_a(G)=max(1,W_a(G)). The cost c(C)=|C|^{-a} is a multiplicative valuation on clique sizes, so product cliques prove submultiplicativity on all graphs. a=0.082 lies in the exact scalar gate window 0.0771857<a<=0.0860331.",
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w13"},
        "novelty": {
            "closest_buckets": [1, 7, 28],
            "why_not_any_closed_bucket": "It is not the ordinary fractional clique-cover LP (Bucket 1), not an entropic/chain-rule bound (Bucket 7), and not any signed tropical hyperfield rank (Bucket 28): it is a nonnegative clique-cover LP with a multiplicative power-law valuation tilt |C|^{-a}. It breaks complement symmetry through clique size but is not a spectral point, as the 3-vertex path P3 falsifies validity.",
            "prior_art_queries": ["valuation tilted fractional clique cover", "power law weighted clique cover strong product", "Renyi weighted fractional clique cover"],
        },
    },
    "P2-W13-MAXPLUS-DEG": {
        "candidate_id": "P2-W13-MAXPLUS-DEG",
        "species": "species2",
        "claim": "The max-plus spectral-radius functional phi(G)=max(Delta(G)+1,c(G)) from the degree-weighted closed-neighborhood matrix passed the original nine-key gate (C5=3,C7=3,Cbar7=5; products 9<=9,9<=9,15<=15), but fails gate v5 known-lower-bound anchors: C7=3<3.258840066218353, C7^2=9<10, C9=3<4 (P3=3>=2,C4=3>=2,P6=3>=3,Pet=4>=4 pass); it is not a valid upper bound (phi(P3 disjoint 2K1)=3<4).",
        "definitions": "Put u_G(i)=log(deg_G(i)+1) and let W_G be the max-plus matrix with W_ij=u(i)+u(j) when i=j or ij is an edge and -infinity otherwise. Its maximum cycle mean is rho(W_G)=2log(Delta(G)+1), since every cycle averages 2u_i; exp(rho/2)=Delta+1. Let c(G) be the number of connected components. Then phi_MP(G)=max(exp(rho(W_G)/2),c(G)). Because deg+1 and c are multiplicative under strong product, W_{G boxtimes H}=W_G tensor_max W_H and rho is additive, so phi_MP is submultiplicative.",
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w13"},
        "novelty": {
            "closest_buckets": [3, 4, 16, 28],
            "why_not_any_closed_bucket": "It is a max-plus (idempotent) spectral radius / maximum cycle mean value functional on ordinary real log-degree weights, not an l2/Hilbert PSD bound (Bucket 3), not an l_p operator norm (Bucket 4), not a fractional Haemers rank (Bucket 16), and not any tropical matrix rank or signed tropical hyperfield rank (Bucket 28). It breaks the PSD spectral theorem with the idempotent spectral radius, and is killed by validity at C7^2 and P3 disjoint 2K1.",
            "prior_art_queries": ["max-plus spectral radius graph strong product", "tropical Hoffman bound independent set", "max-plus cycle mean degree weighted adjacency matrix"],
        },
    },
    "P2-W13-MAXPLUS-DEGC": {
        "candidate_id": "P2-W13-MAXPLUS-DEGC",
        "species": "species2",
        "claim": "The power-normalized max-plus spectral functional phi(G)=max((Delta(G)+1)^c,c(G)^c), c=log_9 10=1.0479516, passed the original nine-key gate and is valid on the original nine graphs, but fails gate v5 gate0 anchors C7=3.162278<3.258840066218353 and C9=3.162278<4 (P3=3.162278>=2,C4=3.162278>=2,P6=3.162278>=3,Pet=4.274937>=4 pass); it also fails validity on P3 disjoint 2K1 (3.162278<4) and on C7^3 (27^c=31.622777<33=alpha(C7^3)).",
        "definitions": "With W_G, rho(W_G)=2log(Delta(G)+1) and c(G) the component count as in P2-W13-MAXPLUS-DEG, define phi_c(G)=max(exp(rho(W_G)/2)^c,c(G)^c)=max((Delta(G)+1)^c,c(G)^c) with c=log_9 10. The exponent is the boundary value making the nine-graph value at C7^2 equal alpha=10; any c in [log_9 10, log_3 vartheta(C7)) passes the nine-graph gate and nine-graph validity but fails validity on P3 disjoint 2K1 (5 vertices).",
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w13"},
        "novelty": {
            "closest_buckets": [3, 4, 16, 28],
            "why_not_any_closed_bucket": "A degree-weighted max-plus spectral radius/cycle-mean value functional, not a PSD/Hilbert relaxation (Bucket 3), not an l_p norm (Bucket 4), not fractional Haemers rank (Bucket 16), not any tropical matrix rank or signed tropical hyperfield rank (Bucket 28). It shows the nine-graph gate and even pointwise validity on those nine can be passed by an invalid degree-spectral formula, falsified at 5 vertices by P3 disjoint 2K1.",
            "prior_art_queries": ["max-plus spectral radius graph strong product", "tropical Hoffman bound independent set", "tropical spectral radius degree power graph"],
        },
    },
    "P2-W13-TROPPERM": {
        "candidate_id": "P2-W13-TROPPERM",
        "species": "species2",
        "claim": "The tropical permanent (max-plus assignment) of the fitting matrix with zero diagonal and unit edge weights equals mu(G)=maximum number of vertices covered by disjoint cycles of length at least 2. phi(G)=max(mu(G),c(G)) gives C5=5,C7=7,Cbar7=7,C5^2=25,C7^2=49,C7xCbar7=49 and passes all v5 anchors (P3=2,C4=4,P6=6,C9=9,Pet=10); it passes all formal gate checks except Gate 3 at C7=7>vartheta(C7) and fails validity on the star K1,3: phi=2<3=alpha.",
        "definitions": "Let M_G have M_ii=0, M_ij=1 for edges ij and -infinity otherwise. per_trop(M_G)=max over permutations sigma supported on M_G of sum_i M_{i,sigma(i)} = mu(G), the maximum number of moved vertices in a cycle cover (disjoint cycles of length >=2). phi_perm(G)=max(mu(G),c(G)); evaluated exactly by a linear assignment solver.",
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w13"},
        "novelty": {
            "closest_buckets": [2, 8, 28],
            "why_not_any_closed_bucket": "This is an assignment/cycle-cover valuation (tropical permanent), not the Barvinok/Kapranov/minrank or signed tropical hyperfield rank of Bucket 28 or of Thm M2-6(b). It uses no signed cancellation and no Puiseux field. It is killed by validity on the 4-vertex star K1,3 and by Gate 3 at C7=7.",
            "prior_art_queries": ["tropical permanent fitting matrix", "max-plus assignment independence number", "cycle cover functional strong product"],
        },
    },
    "P2-W13-TROPDET": {
        "candidate_id": "P2-W13-TROPDET",
        "species": "species2",
        "claim": "The tropical determinant defect phi_det(G)=n-mu(G), i.e. the minimum number of fixed points in a cycle cover of the fitting matrix, equals 0 on C5,C7,Cbar7,C5^2,C7^2,C7xCbar7 and also fails the v5 anchors (P3=1<2, C4=0<2, P6=0<3, C9=0<4, Pet=0<4); it fails validity on C5 (0<2), Gate 2 (0<sqrt5), Gate 3 on Cbar7 (0<2.109916) and complement duality (0<7).",
        "definitions": "Let N_G have N_ii=1, N_ij=0 for edges ij, and -infinity otherwise. det_trop(N_G)=min over supported permutations sigma of sum_i N_{i,sigma(i)} = n-mu(G), where mu(G) is the maximum number of vertices covered by disjoint cycles of length >=2. phi_det(G)=det_trop(N_G).",
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w13"},
        "novelty": {
            "closest_buckets": [2, 8, 28],
            "why_not_any_closed_bucket": "This is the tropical determinant (minimum assignment) value of a fitting matrix, not the tropical determinant rank, Barvinok/Kapranov rank or signed tropical hyperfield rank of Bucket 28; no signed cancellation or Puiseux field is used. It is killed immediately because the determinant relaxation is zero on Hamiltonian graphs (violates validity already on C5).",
            "prior_art_queries": ["tropical determinant fitting matrix", "tropical determinant rank closure", "min-plus assignment graph functional"],
        },
    },
}


def main():
    for cid, ev in EVALS.items():
        d = CAND_ROOT / cid
        d.mkdir(exist_ok=True)
        # substitute candidate id string in evaluator header
        ev = ev.replace("CANDIDATE_ID", cid)
        (d / "evaluate.py").write_text(ev, encoding="utf-8")
        man = MANIFESTS[cid]
        (d / "manifest.json").write_text(json.dumps(man, indent=2) + "\n", encoding="utf-8")
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        r = subprocess.run([sys.executable, "-B", "-W", "error", str(d / "evaluate.py")], cwd=str(d), env=env, capture_output=True, text=True, timeout=60)
        if r.returncode != 0:
            print("EVALUATOR FAIL", cid, r.stderr)
            continue
        (d / "output.json").write_text(r.stdout, encoding="utf-8")
        cmd = [sys.executable, "-B", "-W", "error", str(camp / "checks" / "verify_candidate.py"), "--manifest", str(d / "manifest.json"), "--json-out", str(d / "gate_result.json")]
        g = subprocess.run(cmd, cwd=str(camp), env=env, capture_output=True, text=True, timeout=90)
        res = json.loads((d / "gate_result.json").read_text())
        print(cid, "gate passed:", res.get("passed"), "failed:", res.get("failed_checks"), "eval_rc:", g.returncode, "time:", res.get("run", {}).get("runtime_seconds"))


if __name__ == "__main__":
    main()
