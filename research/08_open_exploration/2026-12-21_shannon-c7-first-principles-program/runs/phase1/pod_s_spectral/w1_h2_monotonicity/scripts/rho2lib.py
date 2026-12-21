"""rho2lib.py -- independent implementation of the level-2 Lasserre / degree-4 SOS
independence bound rho_2, plus exact graph-homomorphism and unlabeled-graph helpers.

Definition (as assigned for Phase 1 / worker w1):
  For a finite simple graph G on V:
    basis B = { S subset V : S is independent, |S| <= 2 }   (contains empty set)
    variables mu_U for every independent U subset V with 1 <= |U| <= 4
    mu_empty = 1, mu_U = 0 if U is not independent
    moment matrix M_{S,T} = mu_{S union T}  (S,T in B)
    constraints M >= 0 (PSD)
    rho_2(G) = max sum_{v in V} mu_{ {v} }.
Including dependent (edge) subsets in the basis would only add zero rows/columns,
so this is equivalent to the full degree-4 moment formulation.

All computations use only numpy + cvxpy/scipy.  No third-party graph libraries.
"""
from __future__ import annotations

import itertools
import warnings

import cvxpy as cp
import numpy as np


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=int) - np.eye(n, dtype=int)
    return A


def empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = (np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int)) > 0).astype(int)
    return M - np.eye(n * m, dtype=int)


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def kneser(n: int, k: int) -> np.ndarray:
    """Kneser graph KG(n,k): vertices k-subsets, adjacent if disjoint."""
    V = list(itertools.combinations(range(n), k))
    N = len(V)
    A = np.zeros((N, N), dtype=int)
    for i in range(N):
        si = set(V[i])
        for j in range(i + 1, N):
            if not (si & set(V[j])):
                A[i, j] = A[j, i] = 1
    return A


# ---------------------------------------------------------------------------
# rho_2
# ---------------------------------------------------------------------------
def independent_subsets(A: np.ndarray, maxk: int):
    n = A.shape[0]
    out = {0: [()]}
    for k in range(1, maxk + 1):
        lst = []
        for U in itertools.combinations(range(n), k):
            ok = True
            for a in range(k):
                for b in range(a + 1, k):
                    if A[U[a], U[b]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                lst.append(U)
        out[k] = lst
    return out


def rho2(A: np.ndarray, solver: str = "CLARABEL", return_details: bool = False,
         tol: float = 1e-10):
    """Solve the level-2 Lasserre bound rho_2(G) for adjacency matrix A (0/1 symmetric).

    Returns (status, value) or (status, value, details) when return_details=True.
    """
    A = np.asarray(A, dtype=int)
    n = A.shape[0]
    ind = independent_subsets(A, 4)
    basis = [()] + [(i,) for i in range(n)] + list(ind[2])
    b = len(basis)
    varsU = {}
    for k in range(1, 5):
        for U in ind[k]:
            varsU[U] = cp.Variable()
    M = cp.Variable((b, b), symmetric=True)
    cons = [M >> 0, M[0, 0] == 1]
    for p, S in enumerate(basis):
        for q in range(p, b):
            T = basis[q]
            U = tuple(sorted(set(S) | set(T)))
            if len(U) == 0:
                val = 1.0
            elif U in varsU:
                val = varsU[U]
            else:
                val = 0.0
            cons.append(M[p, q] == val)
    obj = cp.Maximize(sum(varsU[(i,)] for i in range(n)))
    prob = cp.Problem(obj, cons)
    kw = {}
    if solver == "CLARABEL":
        kw = dict(tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        try:
            prob.solve(solver=solver, **kw)
        except Exception as e:  # pragma: no cover
            if return_details:
                return "exception", None, {"error": str(e)}
            return "exception", None
    val = None if prob.value is None else float(prob.value)
    if not return_details:
        return prob.status, val
    det = {
        "status": prob.status,
        "value": val,
        "basis_size": b,
        "n_variables_mu": len(varsU),
        "n_independent_subsets_by_size": {str(k): len(ind[k]) for k in range(5)},
    }
    try:
        Mv = np.asarray(M.value)
        det["min_eig_M"] = float(np.linalg.eigvalsh(Mv)[0])
        det["mu_diag_singletons"] = [float(varsU[(i,)].value) for i in range(n)]
        det["mu"] = {",".join(map(str, U)): float(v.value) for U, v in varsU.items()}
    except Exception:
        pass
    return prob.status, val, det


# ---------------------------------------------------------------------------
# exact graph homomorphism existence (backtracking)
# ---------------------------------------------------------------------------
def hom_map(A: np.ndarray, B: np.ndarray):
    """Return a homomorphism phi: V(A)->V(B) (list mapping A vertices to B), or None."""
    A = np.asarray(A, dtype=int)
    B = np.asarray(B, dtype=int)
    na, nb = A.shape[0], B.shape[0]
    if na == 0:
        return []
    adjB = [set(np.flatnonzero(B[i]).tolist()) for i in range(nb)]
    adjA = [set(np.flatnonzero(A[i]).tolist()) for i in range(na)]
    order = sorted(range(na), key=lambda v: (-len(adjA[v]), v))
    assign = {}

    def bt(idx):
        if idx == na:
            return True
        v = order[idx]
        cand = set(range(nb))
        for u, w in assign.items():
            if v in adjA[u]:  # u~v in A => phi(u)~phi(v) in B
                cand &= adjB[w]
                if not cand:
                    return False
        for w in sorted(cand):
            assign[v] = w
            if bt(idx + 1):
                return True
            del assign[v]
        return False

    if not bt(0):
        return None
    return [assign[i] for i in range(na)]


def hom_exists(A: np.ndarray, B: np.ndarray) -> bool:
    """Exists phi: V(A)->V(B) with A_uv=1 => B_{phi(u),phi(v)}=1."""
    return hom_map(A, B) is not None


def cohom_le(G: np.ndarray, H: np.ndarray) -> bool:
    """Correct order for upper bounds on alpha: G <=_c H iff hom(Gbar -> Hbar).

    Equivalently any map phi:V(G)->V(H) sending NON-edges of G to NON-edges of H.
    Then independent sets of G map forward into independent sets of H, so
    alpha(G) <= alpha(H); H2 is rho_2(G) <= rho_2(H).
    """
    return hom_exists(complement(G), complement(H))


# ---------------------------------------------------------------------------
# unlabeled graph representatives (canonical under S_n)
# ---------------------------------------------------------------------------
def all_unlabeled_graphs(n: int):
    """Return list of adjacency matrices of all unlabeled simple graphs on n vertices."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = len(pairs)
    pair_index = {p: k for k, p in enumerate(pairs)}
    perms = list(itertools.permutations(range(n)))
    # bit maps: old bit k -> new bit index
    perm_maps = []
    for p in perms:
        mp = []
        for (i, j) in pairs:
            a, b = p[i], p[j]
            if a > b:
                a, b = b, a
            mp.append(pair_index[(a, b)])
        perm_maps.append(mp)

    def apply(mask, mp):
        out = 0
        for k in range(m):
            if (mask >> k) & 1:
                out |= 1 << mp[k]
        return out

    seen = bytearray(1 << m)
    reps = []
    for mask in range(1 << m):
        if seen[mask]:
            continue
        orbit = set()
        for mp in perm_maps:
            orbit.add(apply(mask, mp))
        for x in orbit:
            seen[x] = 1
        rep = min(orbit)
        A = np.zeros((n, n), dtype=int)
        for k, (i, j) in enumerate(pairs):
            if (rep >> k) & 1:
                A[i, j] = A[j, i] = 1
        reps.append(A)
    return reps


def canon_key(A: np.ndarray):
    """Simple canonical key (minimum adjacency bit string under S_n)."""
    A = np.asarray(A, dtype=int)
    n = A.shape[0]
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    best = None
    for p in itertools.permutations(range(n)):
        bits = tuple(int(A[p[i], p[j]]) for (i, j) in pairs)
        if best is None or bits < best:
            best = bits
    return best
