#!/usr/bin/env python3
"""Generate the six P2-W08 candidate directories (manifests + v5 evaluators).

Gate v5 (2026-12-20-v5) requires 14 keys:
  Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Pet, C5, C7, Cbar7,
  C5_sq, C7_sq, C7_x_Cbar7.
All values are computed from each candidate's own functional on those graphs.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CAND = ROOT / "candidates"
CAND.mkdir(exist_ok=True)

COMMON = '''#!/usr/bin/env python3
"""Self-contained Species-2 evaluator (p2-w08). Deterministic, no randomness."""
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


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def gate_graphs():
    C5, C7 = cycle(5), cycle(7)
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


def alpha_exact(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, size + 1)
            cand &= ~b
            c &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


def clique_incidence(A):
    cls = maximal_cliques(A)
    n = A.shape[0]
    R = np.zeros((n, len(cls)))
    for j, c in enumerate(cls):
        for v in c:
            R[v, j] = 1.0
    return cls, R
'''

VALUES_BODY = {
"P2-W08-TSALLIS-PCC-108": '''
def compute_values(G):
    """phi_p(G)=min sum_C w_C^p over fractional clique covers, p=1.08.

    Vertex/edge-transitive gate graphs: uniform optimal cover gives K/r^p.
    P3: endpoint constraints force w=(1,1), value 2.
    P6: endpoint constraints force w1=w5=1; the inner convex minimisation
        2x^p+(1-x)^p is minimised at x*=1/(1+2^{1/(p-1)}), value
        2 + 2 x*^p + (1-x*)^p.
    """
    p = 1.08
    out = {}
    for k, A in G.items():
        if k == "P3":
            out[k] = 2.0
        elif k == "P6":
            x = 1.0 / (1.0 + 2.0 ** (1.0 / (p - 1.0)))
            out[k] = float(2.0 + 2.0 * x ** p + (1.0 - x) ** p)
        else:
            cls, R = clique_incidence(A)
            r = R.sum(axis=1)
            assert np.allclose(r, r[0])
            out[k] = float(len(cls) * (1.0 / float(r[0])) ** p)
    return out
''',
"P2-W08-LP-NORM-PCC-2": '''
def compute_values(G):
    """psi_p(G)=(min sum_C w_C^p)^(1/p) over fractional clique covers, p=2."""
    p = 2.0
    out = {}
    for k, A in G.items():
        if k == "P3":
            out[k] = float(2.0 ** (1.0 / p))
        elif k == "P6":
            x = 1.0 / (1.0 + 2.0 ** (1.0 / (p - 1.0)))
            out[k] = float((2.0 + 2.0 * x ** p + (1.0 - x) ** p) ** (1.0 / p))
        else:
            cls, R = clique_incidence(A)
            r = R.sum(axis=1)
            assert np.allclose(r, r[0])
            out[k] = float((len(cls) * (1.0 / float(r[0])) ** p) ** (1.0 / p))
    return out
''',
"P2-W08-RENYI-DUAL-Q132": '''
def compute_values(G):
    """phi_q(G)=max_{P in Delta(V)} [sum_C P(C)^q]^{-1/(q-1)}, q=13.2.

    Vertex-transitive gate graphs: uniform P is optimal, value
      [K (omega/n)^q]^{-1/(q-1)}.
    P3: P=(1/2,0,1/2) gives F=2^{1-q}, value 2.
    P6: symmetric reduction p=(a,b,c,c,b,a), a+b+c=1/2 gives
      F(c)=2(1/2-c)^q+(2+2^q)c^q, minimised at
      c*=1/(2(1+r)), r=(1+2^{q-1})^{1/(q-1)}.
    """
    q = 13.2
    out = {}
    for k, A in G.items():
        if k == "P3":
            out[k] = 2.0
        elif k == "P6":
            r = (1.0 + 2.0 ** (q - 1.0)) ** (1.0 / (q - 1.0))
            c = 1.0 / (2.0 * (1.0 + r))
            F = 2.0 * (0.5 - c) ** q + (2.0 + 2.0 ** q) * c ** q
            out[k] = float(F ** (-1.0 / (q - 1.0)))
        else:
            cls, _ = clique_incidence(A)
            n = A.shape[0]
            omega = max(len(c) for c in cls)
            K = len(cls)
            S = K * (omega / n) ** q
            out[k] = float(S ** (-1.0 / (q - 1.0)))
    return out
''',
"P2-W08-RENYI-CKLMS-Q2": '''
def compute_values(G):
    """Renyi-order-q CKLMS entropy on STAB(complement G), q=2.

    The minimax collapse gives f_q(G)=chi_bar_f(G) for every graph and q>1.
    For vertex-transitive G this is n/omega; for the two paths the fractional
    clique cover values are chi_bar_f(P3)=2 and chi_bar_f(P6)=3.
    """
    out = {}
    for k, A in G.items():
        if k == "P3":
            out[k] = 2.0
        elif k == "P6":
            out[k] = 3.0
        else:
            cls, _ = clique_incidence(A)
            n = A.shape[0]
            omega = max(len(c) for c in cls)
            out[k] = float(n / omega)
    return out
''',
"P2-W08-RENYI-MAXENT-ALPHA": '''
def compute_values(G):
    """exp(max_P H_q(P)) over distributions supported on one independent set
    equals alpha(G) for every q in (0, infinity]."""
    return {k: float(alpha_exact(A)) for k, A in G.items()}
''',
"P2-W08-COVER-ENTROPY-K": '''
def compute_values(G):
    """exp(H_2(p*)) where p* is the normalised min-Euclidean-norm optimal
    fractional clique cover (unique because ||w||_2^2 is strictly convex).

    On every vertex-transitive gate graph the optimal cover is uniform on the
    K maximal cliques, so the value is K.  P3: unique cover w=(1,1), value 2.
    P6: unique optimal cover w=(1,0,1,0,1), p* uniform on 3 cliques, value 3.
    """
    out = {}
    for k, A in G.items():
        if k == "P6":
            out[k] = 3.0
        else:
            out[k] = float(len(clique_incidence(A)[0]))
    return out
''',
}

TAIL = '''

def main():
    values = compute_values(gate_graphs())
    print(json.dumps({"species": "species2", "candidate_id": CID, "values": values}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

MANIFESTS = {
"P2-W08-TSALLIS-PCC-108": {
  "claim": "The p-power (Tsallis) fractional clique cover phi_p with p=1.08=27/25 fails the v5 14-graph Species-2 gate at C4 (phi_p(C4)=1.892115293451<2) and P6 (phi_p(P6)=2.999986190608<3); the old-nine scalar gates and products still hold with C7 margin 6.465e-3, but the functional is not a valid upper bound.",
  "definitions": "For a finite graph G with maximal cliques K(G): phi_p(G)=min{sum_{C in K(G)} w_C^p : w_C>=0, sum_{C ni v} w_C>=1 for all v in V(G)}, p=1.08=27/25. p=1 is the fractional clique cover chi_bar_f. On the vertex/edge-transitive gate graphs the minimiser is uniform w_C=1/r and phi_p(G)=K(G)/r^p; on P3 the endpoint constraints force w=(1,1) giving 2; on P6 the inner minimisation gives 2+min_x(2x^p+(1-x)^p)=2.999986190608. Strong-product submultiplicativity holds for all p>0 via tensor-product covers; validity phi>=alpha fails at C4 and P6 for p>1.",
  "closest_buckets": [1, 7, 13, 24],
  "why_not_any_closed_bucket": "Bucket 1 closes the linear (p=1) fractional clique cover chi_bar_f and nonnegative packing; here the objective is the strictly convex nonlinear p-power / ell_p^p / Tsallis deformation of the cover LP (p=1.08 != 1), which is not a linear programme, not a chain-rule Shannon/non-Shannon LP (Bucket 7), not a Schatten/ell_p Bessel matrix norm (Bucket 13), and not a conic or 3-tensor functor (Bucket 24). The deformation passes the old nine-graph gate but breaks the universal validity axiom phi>=alpha already on the 4-vertex cycle C4 (and marginally on P6).",
  "prior_art_queries": ["Renyi entropy fractional clique cover", "Tsallis power objective fractional clique cover", "ell_p fractional clique cover weights", "fractional chromatic number entropy order q", "max entropy distribution independent sets Renyi order q"],
},
"P2-W08-LP-NORM-PCC-2": {
  "claim": "The literal ell_p-norm fractional clique cover psi_p(G)=min (sum_C w_C^p)^(1/p) at p=2 fails the v5 Species-2 gate: psi_2(Kbar_2)=sqrt(2)<2, and it also lies below alpha on P3, C4, P6, C9 and Pet.",
  "definitions": "For a finite graph G with maximal cliques K(G): psi_p(G)=min{(sum_{C in K(G)} w_C^p)^(1/p) : w_C>=0, sum_{C ni v} w_C>=1 for all v}. p=2. On Kbar_m the maximal cliques are the m singletons, so psi_p(Kbar_m)=m^(1/p), which is < m for every p>1; strong-product submultiplicativity holds via tensor-product covers but the normalization/validity gate already fails at Kbar_2. On the vertex/edge-transitive gate graphs psi_2=sqrt(K/r^2)=sqrt(K)/r; on P3 it is sqrt(2); on P6 it is sqrt(8/3)=1.632993161855.",
  "closest_buckets": [1, 13, 24],
  "why_not_any_closed_bucket": "Bucket 1 closes the linear fractional clique cover; this is the un-powered ell_p norm variant of the cover LP. Unlike Bucket 13's Schatten/ell_p-Bessel operator-matrix norms this operates on the clique-cover LP weight vector, and unlike Bucket 24 it is a scalar graph functional not a 3-tensor/conic functor. It is killed immediately by the Species-2 normalization requirement at Kbar_2.",
  "prior_art_queries": ["ell_p norm fractional clique cover", "Renyi entropy fractional clique cover order q", "fractional cover l_p minimization", "fractional chromatic number ell_p relaxation"],
},
"P2-W08-RENYI-DUAL-Q132": {
  "claim": "The Renyi-order-q dual over clique-mass distributions at q=13.2=66/5 fails the v5 14-graph Species-2 gate at C4 (phi_q(C4)=1.889537023384<2) and P6 (phi_q(P6)=2.999982580957<3); the old-nine scalar gates pass with C7 margin 1.098e-2 but validity fails.",
  "definitions": "For q>1 define phi_q(G)=max_{P in Delta(V(G))} [sum_{C in K(G)} P(C)^q]^{-1/(q-1)}, where P(C)=sum_{v in C} P_v over maximal cliques K(G); q=13.2=66/5. As q->infinity this tends to max_P 1/max_C P(C)=chi_bar_f(G) (the fractional clique cover LP dual). On vertex-transitive gate graphs F(P)=sum_C P(C)^q is convex and invariant, so uniform P is optimal and the value is [sum_C (|C|/n)^q]^{-1/(q-1)}. On P3 the minimiser is P=(1/2,0,1/2) giving 2. On P6 the symmetric reduction p=(a,b,c,c,b,a), a+b+c=1/2 minimises F(c)=2(1/2-c)^q+(2+2^q)c^q at c*=1/(2(1+r)), r=(1+2^{q-1})^{1/(q-1)}, giving 2.999982580957. Strong-product submultiplicativity is inherited from the primal cover representation; validity fails already at C4 and P6.",
  "closest_buckets": [1, 3, 7, 13],
  "why_not_any_closed_bucket": "This is a Renyi-order-q dual deformation of the fractional clique cover LP, not the linear p=1 LP (Bucket 1), not a PSD/operator Renyi theta (Bucket 3: there is no matrix kernel or Hilbert embedding, only a probability vector on vertices and clique masses), not a Shannon/non-Shannon chain-rule LP (Bucket 7: q!=1 is a nonlinear order-q distortion outside polymatroid inequalities), and not a Schatten/ell_p Bessel matrix norm (Bucket 13). It passes the old gate but is invalid at the 4-vertex cycle and (marginally) at P6.",
  "prior_art_queries": ["Renyi order q dual fractional clique cover", "Renyi entropy graph fractional chromatic", "clique mass distribution Renyi", "order q distortion fractional cover"],
},
"P2-W08-RENYI-CKLMS-Q2": {
  "claim": "The Renyi-order-q CKLMS graph entropy on STAB(complement G) collapses identically to chi_bar_f(G) for every q>1 on every graph; at q=2 it gives C7=3.5>vartheta(C7) and fails Gate 3.",
  "definitions": "For q>1 and a graph G set H_q^B(P)=(1/(q-1)) log min_{a in STAB(complement G)} sum_v P_v a_v^{1-q} and f_q(G)=exp(max_{P in Delta(V)} H_q^B(P)); at q->1 this is the CKLMS/Koerner graph entropy of the complement whose max is chi_f(complement G)=chi_bar_f(G). By Sion minimax on STAB(complement G)=conv(clique incidence vectors of G), exp(max_P H_q^B(P))=1/max_{a in STAB(complement G)} min_v a_v = chi_bar_f(G), independently of q. Values on gate graphs: Kbar_m=m, P3=2, C4=2, P6=3, C9=9/2, Pet=5, C5=5/2, C7=7/2, Cbar7=7/3, C5_sq=25/4, C7_sq=49/4, C7_x_Cbar7=49/6. Gate 1 and Gate 2 pass; Gate 3 fails at C7.",
  "closest_buckets": [1, 7, 13, 24],
  "why_not_any_closed_bucket": "It is the order-q Renyi extension of the CKLMS/Koerner entropy corner rather than the q=1 Shannon chain-rule LP of Bucket 7, and it is not a Schatten/ell_p Bessel matrix object (Bucket 13) or 3-tensor/conic functor (Bucket 24). The order-q distortion is genuinely nonlinear, but on vertex-transitive graphs the symmetric corner point forces an exact collapse to the fractional clique cover value n/omega, so it is killed at C7 while being a useful no-go statement.",
  "prior_art_queries": ["Renyi graph entropy CKLMS order q", "Renyi entropy stable set polytope", "Koerner graph entropy fractional chromatic Renyi", "Renyi order q fractional clique cover"],
},
"P2-W08-RENYI-MAXENT-ALPHA": {
  "claim": "The naively defined max-Renyi-entropy distribution on independent sets gives f_q(G)=alpha(G) for every order q (Shannon q->1 and min-entropy q->infinity alike), which fails Gate 2 (C5=2<sqrt5) and strong-product submultiplicativity on C5^2 (5>4).",
  "definitions": "For q in (0,infinity] and a graph G let f_q(G)=exp(max_{P} H_q(P)) where P ranges over probability distributions supported on a single independent set I of G and H_q is Renyi entropy of order q. For every q the maximizer is uniform on a maximum independent set, so f_q(G)=alpha(G). Values: Kbar_m=m, P3=2, C4=2, P6=3, C9=4, Pet=4, C5=2, C7=3, Cbar7=2, C5_sq=5, C7_sq=10, C7_x_Cbar7=7. This interpolates Shannon (q->1) and min-entropy (q->infinity) trivially and is not multiplicative: alpha(C5_sq)=5>4=alpha(C5)^2.",
  "closest_buckets": [1, 13],
  "why_not_any_closed_bucket": "This is not a closed linear/conic engine; it is the direct test of the assignment's 'max-entropy distribution on independent sets with Renyi order q' reading. The result is a collapse to the independence number (which is not submultiplicative under the strong product), so it is retained as a kill with smallest witness C5_sq.",
  "prior_art_queries": ["max entropy distributions independent sets Renyi entropy order q", "Renyi entropy independent set graph capacity", "min-entropy independent set alpha graph"],
},
"P2-W08-COVER-ENTROPY-K": {
  "claim": "The Renyi entropy exp(H_2(p*)) of the normalised min-norm optimal fractional clique-cover weights equals the number K(G) of maximal cliques on every vertex-transitive gate graph (C5=5, C7=7, Cbar7=7, squares 25/49, C4=4, C9=9, Pet=15) and 3 on P6, and fails Gate 3 at C7.",
  "definitions": "Let w* be the unique minimiser of the Euclidean norm ||w||_2 among the optimal solutions of sum_C w_C subject to sum_{C ni v} w_C>=1, w>=0 (the fractional clique cover LP; strict convexity gives uniqueness), and let p*_C=w*_C/sum_C w*_C. Define phi_q(G)=exp(H_q(p*)) with H_q the Renyi entropy of order q; q=2 is used. On every vertex-transitive gate graph w* is uniform on the K(G) maximal cliques, hence phi_q(G)=K(G); P3 has unique cover w=(1,1) giving 2; P6 has unique optimal cover w=(1,0,1,0,1) giving 3. Submultiplicativity and Gate 2 pass on the suite, but Gate 3 fails at C7 (7>vartheta(C7)).",
  "closest_buckets": [1, 7, 24],
  "why_not_any_closed_bucket": "It is a Renyi-entropy diagnostic attached to the p=1 fractional clique cover optimal distribution, not the linear cover bound itself (Bucket 1), not a Shannon chain-rule LP (Bucket 7), and not a 3-tensor/conic functor (Bucket 24). The entropy of the optimal cover is q-independent only on the symmetric gate graphs and equals the clique count, so it is far above vartheta(C7).",
  "prior_art_queries": ["Renyi entropy optimal fractional clique cover weights", "entropy of fractional clique cover distribution", "Renyi entropy clique cover graph"],
},
}

for cid, body in VALUES_BODY.items():
    d = CAND / cid
    d.mkdir(parents=True, exist_ok=True)
    header = COMMON + "\n\nCID = \"" + cid + "\"\n"
    (d / "evaluate.py").write_text(header + body + TAIL, encoding="utf-8")
    m = MANIFESTS[cid]
    manifest = {
        "candidate_id": cid,
        "species": "species2",
        "claim": m["claim"],
        "definitions": m["definitions"],
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w08"},
        "novelty": {
            "closest_buckets": m["closest_buckets"],
            "why_not_any_closed_bucket": m["why_not_any_closed_bucket"],
            "prior_art_queries": m["prior_art_queries"],
        },
    }
    (d / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("wrote", d)
