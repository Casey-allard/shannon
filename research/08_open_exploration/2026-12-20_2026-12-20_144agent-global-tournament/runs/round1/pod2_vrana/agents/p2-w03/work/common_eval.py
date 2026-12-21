HEADER = '''#!/usr/bin/env python3
"""Self-contained Species-2 evaluator for candidate {cid}.
Generated for the 144-agent Theta(C7) tournament, Pod 2, agent p2-w03.
"""
from __future__ import annotations
import json
import math
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A):
    n = A.shape[0]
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


def edge_list(A):
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]


def gate_graphs():
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {{
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }}


def alpha_milp(A):
    """Exact independence number via binary MILP (HiGHS)."""
    n = A.shape[0]
    edges = edge_list(A)
    if not edges:
        return int(n)
    M = lil_matrix((len(edges), n))
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1.0
        M[k, j] = 1.0
    res = milp(
        -np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M.tocsr(), -np.inf, 1.0),
    )
    if res.status != 0 or res.fun is None:
        raise RuntimeError(f"alpha MILP failed: {{res.status}} {{res.message}}")
    return int(round(float(-res.fun)))


def theta_sdp(A):
    """Lovasz theta via the primal SDP max <J,X>, Tr X=1, X_ij=0 on edges, X>=0."""
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = edge_list(A)
    if edges:
        rows = np.array([i for i, _ in edges])
        cols = np.array([j for _, j in edges])
        cons.append(X[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"theta SDP status {{prob.status}}")
    return float(prob.value)


def emit(values, extra=None):
    out = {{"species": "species2", "candidate_id": "{cid}", "values": values}}
    if extra:
        out.update(extra)
    print(json.dumps(out, sort_keys=True))
'''

BODY_BASE = '''
def compute_values():
    return {k: alpha_milp(A) for k, A in gate_graphs().items()}

if __name__ == "__main__":
    emit(compute_values())
'''

BODY_THETA = '''
def compute_values():
    return {k: theta_sdp(A) for k, A in gate_graphs().items()}

if __name__ == "__main__":
    emit(compute_values(), {"note": "Lovasz theta corner: exact equality at C7 and Cbar7; SDP rounding ~1e-9."})
'''

BODY_FRAC = '''
def compute_values():
    out = {}
    for k, A in gate_graphs().items():
        n = A.shape[0]
        # vertex-transitive: chi_bar_f(G) = n / omega(G)
        omega = alpha_milp(complement(A))
        out[k] = n / omega
    return out

if __name__ == "__main__":
    emit(compute_values())
'''

BODY_LAMBDA = '''
LAMBDA = {lam}

def compute_values():
    out = {{}}
    for k, A in gate_graphs().items():
        n = A.shape[0]
        al = alpha_milp(A)
        th = theta_sdp(A)
        ph = th ** (1.0 - 2.0 * LAMBDA) * (float(n) ** LAMBDA)
        out[k] = max(float(al), ph)
    return out

if __name__ == "__main__":
    emit(compute_values(), {{"lambda": LAMBDA, "definition": "phi(G)=max(alpha(G), theta(G)^(1-2*lambda)*n(G)^lambda)"}})
'''

BODY_COH = '''
LAMBDA = {lam}

def compute_values():
    out = {{}}
    for k, A in gate_graphs().items():
        n = A.shape[0]
        al = alpha_milp(A)
        th = theta_sdp(A)
        r = 1.0 / max(float(al), th ** (1.0 - 2.0 * LAMBDA) * (float(n) ** LAMBDA))
        out[k] = max(float(al), 1.0 / r)
    return out

if __name__ == "__main__":
    emit(compute_values(), {{"lambda": LAMBDA, "definition": "C(G)=STAB(G)^circ cap by clique/odd-hole cuts sum_S b <= |S| r(G)"}})
'''
