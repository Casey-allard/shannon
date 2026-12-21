"""Constructive families of C7-fitting tensors (order d >= 3)."""
import sys
sys.dont_write_bytecode = True
import numpy as np
from fractions import Fraction
from itertools import product, permutations
from lib_tensors import P, is_clique, allowed_tuples, adj, flat, unflat


def _zero(d, dtype=object):
    return np.zeros((P,) * d, dtype=dtype)


def clique_tensor(d, diag=1, offdiag=1):
    """All-ones (or weighted) closed-clique indicator tensor."""
    T = _zero(d)
    for t in allowed_tuples(d):
        vals = set(t)
        if len(vals) == 1:
            T[t] = diag
        else:
            T[t] = offdiag
    return T


def cover_tensor(d, parts=None, weights=None):
    """Sum over a partition of the vertices into cliques of (sum_{v in part} e_v)^{otimes d}.
    Default partition {(0,1),(2,3),(4,5),(6,)}."""
    if parts is None:
        parts = [(0, 1), (2, 3), (4, 5), (6,)]
    if weights is None:
        weights = [1] * len(parts)
    T = _zero(d)
    for part, w in zip(parts, weights):
        u = [0] * P
        for v in part:
            u[v] = 1
        for t in product(part, repeat=d):
            T[t] += w * np.prod([u[x] for x in t])
    return T


def symmetric_from_diag_edge(diag, q, r):
    """Build symmetric fitting 3-tensor from
    diag[v] = T_{vvv},
    q[v]    = T_{v,v,v+1}   (two v, one v+1),
    r[v]    = T_{v,v+1,v+1} (one v, two v+1),
    for edge {v,v+1}.  Indices modulo 7."""
    T = _zero(3)
    for t in allowed_tuples(3):
        s = sorted(set(t))
        if len(s) == 1:
            T[t] = diag[t[0]]
        else:
            # values are adjacent: identify oriented edge {a,a+1}
            a, b = s
            if (b - a) % P == 1:
                left, right = a, b
            elif (a - b) % P == 1:
                left, right = b, a
            else:
                raise ValueError("not adjacent")
            k = sum(1 for x in t if x == left)
            T[t] = q[left] if k == 2 else r[left]
    return T


def random_symmetric_fitting(rng, diag=None, field="Q"):
    if diag is None:
        diag = [1] * P
    if field == "Q":
        q = [int(x) for x in rng.integers(-3, 4, size=P)]
        r = [int(x) for x in rng.integers(-3, 4, size=P)]
    elif field == "C":
        q = rng.normal(size=P)
        r = rng.normal(size=P)
    return symmetric_from_diag_edge(diag, q, r)


def random_fitting3(rng, field="Q", vals=(-2, -1, 0, 1, 2)):
    """Random general C7-fitting 3-tensor with diagonal 1."""
    T = _zero(3)
    for v in range(P):
        T[(v, v, v)] = 1
    for t in allowed_tuples(3):
        if len(set(t)) == 2:
            if field == "Q":
                T[t] = int(rng.choice(vals))
            else:
                T[t] = rng.normal()
    return T


def translation_invariant_general(d, coeffs):
    """Translation-invariant d-tensor: value depends on differences (t_i - t_0) mod P.
    coeffs: dict diff-tuple -> value for allowed diff patterns."""
    T = _zero(d)
    for t in allowed_tuples(d):
        diff = tuple((x - t[0]) % P for x in t)
        T[t] = coeffs.get(diff, 0)
    return T


def edge_rank1_sum(d, alphas, betas):
    """T = sum_{v=0..6} (alpha_v e_v + beta_v e_{v+1})^{otimes d}."""
    T = np.zeros((P,) * d, dtype=object)
    for v in range(P):
        a = [0] * P
        b = [0] * P
        a[v] = alphas[v]
        b[(v + 1) % P] = betas[v]
        # expand tensor product of vector a+b with itself d times
        vec = [a[i] + b[i] for i in range(P)]
        for t in product(range(P), repeat=d):
            p = 1
            for x in t:
                p = p * vec[x]
            T[t] += p
    return T


def diagonal_lift_3to4(T3, mode="first"):
    """Order-4 tensor T4[i,j,k,l] = T3[i,j,k] * delta_{i,l} (or another delta).
    Support stays clique (condition on a subset of factors) and diagonal is nonzero."""
    T4 = np.zeros((P,) * 4, dtype=object)
    for i in range(P):
        for j in range(P):
            for k in range(P):
                v = T3[i, j, k]
                if v != 0:
                    T4[i, j, k, i] += v
    return T4


def symmetric_power_lift(T3):
    """Sum over the 4 positions where the four factors repeat one index of a 3-tensor?
    T4[i,j,k,l] = sum over choices?  Use T4 = T3 tensor with a diagonal factor does
    not stay non-product; instead define T4_{ijkl} = T3_{ijk} delta_{i,l} is the lift."""
    return diagonal_lift_3to4(T3)


def generic_symmetric_translation_invariant(d, params, diag=1):
    """D_d-symmetric (translation + reflection) symmetric order-d fitting tensor.
    params: dict k -> value for profile with k copies of the left endpoint of an edge
    (k=1..d-1, with profile d-k identified by reflection if dihedral=True; caller may
    pass unrestricted)."""
    # rep tuple: (0 repeated k, 1 repeated d-k)
    reps = {}
    for k in range(1, d):
        t = (0,) * k + (1,) * (d - k)
        reps[k] = t
    A = np.zeros((P,) * d, dtype=object)
    for t in product(range(P), repeat=d):
        vals = set(t)
        if len(vals) == 1:
            A[t] = diag
            continue
        if len(vals) != 2:
            continue
        a, b = sorted(vals)
        # edges in C7: {v,v+1} or {0,6}
        if b == a + 1:
            left, right = a, b
        elif a == 0 and b == P - 1:
            left, right = b, a   # oriented edge {6,0} -> left=6,right=0
        else:
            continue
        k = sum(1 for x in t if x == left)
        A[t] = params.get(k, 0)
    return A
