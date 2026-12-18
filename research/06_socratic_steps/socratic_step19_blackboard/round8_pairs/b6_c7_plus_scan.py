"""Seat beta b6.  Idea tested: is there a small NON-rigid gadget with data in Q(theta7)?
Scan C7 + one extra vertex (all neighbourhoods up to dihedral symmetry) and C7 + two extra vertices
(adjacent or not): report theta, whether theta is in Q(theta7) (PSLQ, small height), the new-vertex weight,
rank of the optimal X, and the rank of its Aut-invariant block (rigid iff invariant rank = 1)."""
import itertools, math, sys, warnings
import numpy as np, cvxpy as cp, mpmath as mp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob

T7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def rel(v):
    mp.mp.dps = 20
    return mp.pslq([mp.mpf(float(v)), 1, mp.mpf(T7), mp.mpf(T7) ** 2], tol=1e-8, maxcoeff=60, maxsteps=10**5)


def auts(A):
    n = A.shape[0]
    deg = A.sum(0)
    out = []
    for p in itertools.permutations(range(n)):
        if any(deg[p[i]] != deg[i] for i in range(n)):
            continue
        if all(A[p[i], p[j]] == A[i, j] for i in range(n) for j in range(i + 1, n)):
            out.append(p)
    return out


def report(name, A):
    n = A.shape[0]
    th, Y, st = th_prob(A)
    x = np.diag(Y)[1:]; X = Y[1:, 1:]
    r = rel(th)
    if r is None or abs(th - T7) < 1e-7 or abs(th - round(th)) < 1e-7:
        return False
    ev = np.linalg.eigvalsh(X); rk = int((ev > 1e-6).sum())
    G = auts(A)
    P = np.zeros((n, n))
    for p in G:
        M = np.zeros((n, n)); M[list(p), range(n)] = 1; P += M
    P /= len(G)
    Xi = P @ X @ P
    evi = np.linalg.eigvalsh(Xi); rki = int((evi > 1e-6).sum())
    print(f"{name}: theta={th:.9f} rel{r} |Aut|={len(G)} rank X={rk} invariant rank={rki} x={np.round(x, 5)}", flush=True)
    return True


def main():
    C = np.zeros((7, 7), int)
    for i in range(7):
        C[i, (i + 1) % 7] = C[(i + 1) % 7, i] = 1
    seen = set(); hits = 0
    for mask in range(1, 128):
        S = [i for i in range(7) if mask >> i & 1]
        key = min(tuple(sorted(((m * s + t) % 7) for s in S)) for m in (1, -1) for t in range(7))
        if key in seen:
            continue
        seen.add(key)
        A = np.zeros((8, 8), int); A[:7, :7] = C
        for s in S:
            A[7, s] = A[s, 7] = 1
        hits += report(f"C7+v~{S}", A)
    print("one-vertex extensions with theta in Q(theta7), != theta7, non-integer:", hits)
    seen = set(); hits2 = 0
    for m1 in range(1, 128):
        for m2 in range(m1, 128):
            for e in (0, 1):
                S1 = [i for i in range(7) if m1 >> i & 1]; S2 = [i for i in range(7) if m2 >> i & 1]
                key = min(tuple(sorted([tuple(sorted(((m * s + t) % 7) for s in S1)), tuple(sorted(((m * s + t) % 7) for s in S2))])) + (e,)
                          for m in (1, -1) for t in range(7))
                if key in seen:
                    continue
                seen.add(key)
                A = np.zeros((9, 9), int); A[:7, :7] = C
                for s in S1:
                    A[7, s] = A[s, 7] = 1
                for s in S2:
                    A[8, s] = A[s, 8] = 1
                A[7, 8] = A[8, 7] = e
                hits2 += report(f"C7+u~{S1}+v~{S2}+uv={e}", A)
    print("two-vertex extensions with theta in Q(theta7), != theta7, non-integer:", hits2)


if __name__ == "__main__":
    main()
