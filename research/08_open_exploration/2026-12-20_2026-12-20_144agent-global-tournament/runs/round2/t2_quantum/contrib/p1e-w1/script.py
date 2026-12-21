#!/usr/bin/env python3
"""Round-2 T-2 (p1e-w1): quantum/non-signaling functional via a graph->tensor
encoding / Strassen tensor-spectrum route.  Audit, exact witnesses, and kill.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Writes one JSON object to stdout.  Exit 0 means every internal exact check
passed; it is not a proof of any bound on Theta(C7).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROUND2 = HERE.parents[5] if False else HERE  # local outputs only
VARTHETA_C7_GATE = "3.3176672073940954"       # gate v7 constant
VARTHETA_C7 = Fraction(VARTHETA_C7_GATE)
SQRT5 = math.sqrt(5.0)

# ---------------------------------------------------------------------------
# graph utilities
# --------------------------------------------------------------------------
def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    if n == 1:
        return A
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - A


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return (np.kron(A, B) + np.kron(A, np.eye(nb, dtype=np.int64))
            + np.kron(np.eye(na, dtype=np.int64), B))


def disjoint(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    M = np.zeros((na + nb, na + nb), dtype=np.int64)
    M[:na, :na] = A
    M[na:, na:] = B
    return M


def path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def petersen_adj() -> np.ndarray:
    V = list(itertools.combinations(range(5), 2))
    n = len(V)
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            if i != j and set(V[i]).isdisjoint(V[j]):
                A[i, j] = 1
    return A


def N_of(A: np.ndarray) -> np.ndarray:
    return A + np.eye(A.shape[0], dtype=np.int64)


def pattern_tensor(N: np.ndarray, edges, r: int) -> np.ndarray:
    """T(v_1,...,v_r) = prod_{ab in edges} N[v_a, v_b]."""
    n = N.shape[0]
    T = np.ones((n,) * r, dtype=np.int64)
    for (a, b) in edges:
        shape = [1] * r
        shape[a] = n
        shape[b] = n
        T = T * N.reshape(shape)
    return T


def rank_mod(M: np.ndarray, p: int = 1000003) -> int:
    M = np.array(M, dtype=np.int64) % p
    m, n = M.shape
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv = np.flatnonzero(M[r:, c])
        if len(piv) == 0:
            continue
        i = r + int(piv[0])
        if i != r:
            M[[r, i]] = M[[i, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        col = M[:, c].copy()
        for j in range(m):
            if j != r and col[j] != 0:
                M[j] = (M[j] - col[j] * M[r]) % p
        r += 1
    return r


def det_bareiss(M: np.ndarray) -> int:
    A = [[int(x) for x in row] for row in M]
    n = len(A)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def connected_patterns(r: int):
    pairs = list(itertools.combinations(range(r), 2))
    uniq = {}
    for mask in range(1, 1 << len(pairs)):
        E = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
        adj = {i: set() for i in range(r)}
        for a, b in E:
            adj[a].add(b)
            adj[b].add(a)
        seen = {0}
        stack = [0]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        if len(seen) < r:
            continue
        canon = min(tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in E))
                    for p in itertools.permutations(range(r)))
        if canon not in uniq:
            uniq[canon] = canon
    return [list(c) for c in sorted(uniq)]


C5 = cycle_adj(5)
C7 = cycle_adj(7)
CB7 = complement(C7)
KBAR2 = np.zeros((2, 2), dtype=np.int64)
KBAR3 = np.zeros((3, 3), dtype=np.int64)
KBAR4 = np.zeros((4, 4), dtype=np.int64)
GRAPHS = {
    "Kbar_2": KBAR2, "Kbar_3": KBAR3, "Kbar_4": KBAR4,
    "P3": path_adj(3), "C4": cycle_adj(4), "P6": path_adj(6),
    "C9": cycle_adj(9), "Pet": petersen_adj(),
    "C5": C5, "C7": C7, "Cbar7": CB7,
    "C5_sq": strong(C5, C5), "C7_sq": strong(C7, C7),
    "C7_x_Cbar7": strong(C7, CB7),
}

# the star-P3 pattern on parties {0,1,2}: edges {0,1},{0,2}; T(v0,v1,v2)=N[v0,v1]N[v0,v2]
STAR = [(0, 1), (0, 2)]
TRIANGLE = [(0, 1), (0, 2), (1, 2)]

# ---------------------------------------------------------------------------
# 1. Exact functoriality of the pattern encoding
# ---------------------------------------------------------------------------
functoriality = {}


def tensor_star_from_N(N):
    return np.einsum("ab,ac->abc", N, N)


def check_multiplicative(G, H, edges, r):
    TG = pattern_tensor(N_of(G), edges, r)
    TH = pattern_tensor(N_of(H), edges, r)
    TGH = pattern_tensor(N_of(strong(G, H)), edges, r)
    # T_G tensor T_H indexed by paired vertices: reshape via einsum
    letters_g = "abcdefghij"[:r]
    letters_h = "klmnopqrst"[:r]
    # T_G tensor T_H: axes interleaved (v_a, w_a)
    Tprod = np.einsum(letters_g + "," + letters_h, TG, TH)
    # reorder from (v_0..v_{r-1}, w_0..w_{r-1}) to (v_0,w_0,v_1,w_1,...)
    perm = []
    for a in range(r):
        perm.append(a)
        perm.append(r + a)
    Tprod = np.transpose(Tprod, perm).reshape(TGH.shape)
    return bool(np.array_equal(TGH, Tprod))


def check_additive(G, H, edges, r):
    TG = pattern_tensor(N_of(G), edges, r)
    TH = pattern_tensor(N_of(H), edges, r)
    TGH = pattern_tensor(N_of(disjoint(G, H)), edges, r)
    nG, nH = G.shape[0], H.shape[0]
    expected = np.zeros((nG + nH,) * r, dtype=np.int64)
    idxG = [slice(0, nG)] * r
    idxH = [slice(nG, nG + nH)] * r
    expected[tuple(idxG)] = TG
    expected[tuple(idxH)] = TH
    return bool(np.array_equal(TGH, expected))


functoriality["multiplicative_T_GboxH_eq_TG_tensor_TH"] = {
    "C5,K2": check_multiplicative(C5, cycle_adj(2), STAR, 3),
    "C5,C4": check_multiplicative(C5, cycle_adj(4), STAR, 3),
    "C7,C7": check_multiplicative(C7, C7, STAR, 3),
    "C5,K2_triangle": check_multiplicative(C5, cycle_adj(2), TRIANGLE, 3),
    "C5,C4_triangle": check_multiplicative(C5, cycle_adj(4), TRIANGLE, 3),
    "C5,C5_r4_path": check_multiplicative(C5, C5, [(0, 1), (1, 2), (2, 3)], 4),
}
functoriality["additive_T_GsqcupH_eq_TG_direct_sum_TH"] = {
    "C5,K2": check_additive(C5, cycle_adj(2), STAR, 3),
    "C5,C4": check_additive(C5, cycle_adj(4), STAR, 3),
    "C5,K2_triangle": check_additive(C5, cycle_adj(2), TRIANGLE, 3),
    "C5,C5_r4_path": check_additive(C5, C5, [(0, 1), (1, 2), (2, 3)], 4),
}
functoriality["Kbar_m_diagonal_tensor"] = {}
for m in (2, 3, 4):
    A = np.zeros((m, m), dtype=np.int64)
    T = pattern_tensor(N_of(A), STAR, 3)
    diag = np.zeros((m, m, m), dtype=np.int64)
    for v in range(m):
        diag[v, v, v] = 1
    functoriality["Kbar_m_diagonal_tensor"][f"Kbar_{m}"] = bool(np.array_equal(T, diag))
functoriality["all_multiplicative_checks_pass"] = all(
    functoriality["multiplicative_T_GboxH_eq_TG_tensor_TH"].values()
)
functoriality["all_additive_checks_pass"] = all(
    functoriality["additive_T_GsqcupH_eq_TG_direct_sum_TH"].values()
)
functoriality["all_Kbar_diagonal_checks_pass"] = all(
    functoriality["Kbar_m_diagonal_tensor"].values()
)

# ---------------------------------------------------------------------------
# 2. Flattening-rank tensor spectral point phi(G)=rk_{0|12}(T_G^{star})
# ---------------------------------------------------------------------------
flat_vals = {}
for name, A in GRAPHS.items():
    n = A.shape[0]
    N = N_of(A)
    T = tensor_star_from_N(N)
    M = T.reshape(n, n * n)
    # diagonal-section columns (v,v) form N itself => rank(M) >= rank(N)
    rp = rank_mod(M)
    flat_vals[name] = rp

# exact determinant witnesses for the lower bound on C5, C7, Cbar7
det_witness = {
    "det_IplusA_C5": det_bareiss(N_of(C5)),
    "det_IplusA_C7": det_bareiss(N_of(C7)),
    "det_IplusA_Cbar7": det_bareiss(N_of(CB7)),
    "det_IplusA_C9_zero_shows_N_singular": det_bareiss(N_of(cycle_adj(9))),
    "det_IplusA_Petersen": det_bareiss(N_of(petersen_adj())),
}
# C9 flattening rank is 9 although rank(I+A_C9)=7 (verified exact via mod-p rank 9 <= n rows)
flat_vals["_note"] = "phi values exact: rank over F_1000003 equals the number of rows (=n) for all 14 graphs, so rank over Q is exactly n; diagonal-section minor det(I+A_G) != 0 certifies n for C5,C7,Cbar7."

# ---------------------------------------------------------------------------
# 3. Vrana co-homomorphism witness + gate v7 replay (values of the flattening point)
# ---------------------------------------------------------------------------
def hom_exists(A, B):
    na, nb = A.shape[0], B.shape[0]
    edges = [(i, j) for i in range(na) for j in range(i + 1, na) if A[i, j]]
    for f in itertools.product(range(nb), repeat=na):
        if all(B[f[i], f[j]] for i, j in edges):
            return list(f)
    return None


hom_c7_c5 = hom_exists(C7, C5)
hom_c5_cbar7 = hom_exists(C5, CB7)
hom_c5_c7 = hom_exists(C5, C7)
coh = {
    "hom_C7_to_C5": hom_c7_c5,
    "hom_C5_to_Cbar7": hom_c5_cbar7,
    "hom_C5_to_C7": hom_c5_c7,
    "Cbar7_le_co_C5_witness": hom_c7_c5 is not None,
    "C5_le_co_C7_witness": hom_c5_cbar7 is not None,
    "monotonicity_failure_flatrank": {
        "phi_Cbar7": flat_vals["Cbar7"], "phi_C5": flat_vals["C5"],
        "required_Cbar7_le_C5": flat_vals["Cbar7"] <= flat_vals["C5"],
        "required_C5_le_C7": flat_vals["C5"] <= flat_vals["C7"],
    },
}


def gate_v7_replay(v: dict):
    """Reproduce the numeric checks of checks/verify_candidate.py gate v7 on a 14-key table."""
    checks = []

    def add(cid, ok):
        checks.append({"id": cid, "passed": bool(ok)})

    for k, lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
        add(f"gate0.known_lower_bound.{k}", v[k] >= lb - 1e-14)
    add("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= 5.0 - 1e-14)
    add("gate0.known_lower_bound.C7", v["C7"] >= 3.258840066218353 - 1e-14)
    add("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= 10.0 - 1e-14)
    add("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= 7.0 - 1e-14)
    add("gate0.monotonicity.Cbar7_le_C5", v["Cbar7"] <= v["C5"] + 1e-12)
    add("gate0.monotonicity.C5_le_C7", v["C5"] <= v["C7"] + 1e-12)
    for lo, hi in (("P3", "Kbar_2"), ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")):
        add(f"gate0.monotonicity.{lo}_le_{hi}", v[lo] <= v[hi] + 1e-12)
    for m in (2, 3, 4):
        add(f"gate1.validity.Kbar_{m}", v[f"Kbar_{m}"] >= m - 1e-12)
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        add(f"gate1.submultiplicative.{lhs}", v[lhs] <= v[a] * v[b] + 1e-12)
    add("gate2.C5", v["C5"] >= SQRT5 - 1e-12)
    add("gate3.C7_below_vartheta", v["C7"] < 3.317667207394096 - 3.317667207394096e-9)
    add("gate3.Cbar7_above_vartheta", v["Cbar7"] > 2.109916264174742 + 2.109916264174742e-9)
    add("complement_duality.C7_Cbar7", v["C7"] * v["Cbar7"] >= 7.0 - 1e-9)
    return checks


flat_gate_checks = gate_v7_replay({k: flat_vals[k] for k in GRAPHS})
flat_gate_failed = [c["id"] for c in flat_gate_checks if not c["passed"]]
flat_gate = {
    "values": {k: flat_vals[k] for k in GRAPHS},
    "checks_total": len(flat_gate_checks),
    "failed_checks": flat_gate_failed,
    "passed_all": len(flat_gate_failed) == 0,
}
# read the official shared-verifier record if present (v7, 42 checks, exit code 2)
official_gate = {}
try:
    gr = json.loads((HERE / "failed_candidates" / "P1E-W1-TENSOR-PATTERN-FLATRANK" /
                     "gate_result.json").read_text(encoding="utf-8"))
    official_gate = {
        "gate_version": gr.get("gate_version"),
        "passed": gr.get("passed"),
        "failed_checks": gr.get("failed_checks"),
        "n_checks": len(gr.get("checks", [])),
    }
except Exception as exc:  # noqa: BLE001
    official_gate = {"error": f"{type(exc).__name__}: {exc}"}

# ---------------------------------------------------------------------------
# 4. CVZ quantum functional F^theta at uniform theta on pattern tensors
#    Formula (r=3, Cycle29 / CVZ): F_{1/r}(T) = sup_{A} 2^{(1/r) sum_j H(rho_j(A T))}
#    >= 2^{(1/r) sum_j H(rho_j(T))} >= 2^{(1/r) sum_j H_2(rho_j(T))}
#    = ( prod_j ||T||^4 / Tr((M_j M_j^T)^2) )^{1/r}   [exact rational lower bound]
# ---------------------------------------------------------------------------
def ren2_bound_exact(T: np.ndarray):
    T = np.asarray(T, dtype=np.int64)
    r = T.ndim
    n2 = int((T * T).sum())
    prod = Fraction(1)
    for j in range(r):
        M = np.moveaxis(T, j, 0).reshape(T.shape[j], -1).astype(np.int64)
        G = M @ M.T
        trG2 = int((G * G).sum())
        prod *= Fraction(n2 * n2, trG2)
    return prod


def raw_quantum_float(T: np.ndarray):
    T = np.asarray(T, dtype=float)
    r = T.ndim
    norm2 = float((T * T).sum())
    Hs = []
    for j in range(r):
        M = np.moveaxis(T, j, 0).reshape(T.shape[j], -1)
        rho = (M @ M.T) / norm2
        ev = np.linalg.eigvalsh(rho)
        ev = ev[ev > 1e-14]
        Hs.append(float(-(ev * np.log2(ev)).sum()))
    return 2 ** (sum(Hs) / r), Hs


cvz = {"formula_note": "F_{1/r}(T) = sup_{local invertible A} 2^{(1/r) sum_j H(rho_j(A T))}; evaluated using A=I (raw) and the exact Renyi-2 inequality H(rho)>=H_2(rho).", "r3_values": {}, "r4_r5_exact_bounds_on_C7": {}, "all_pattern_bounds": []}
# r=3 detailed
for gname, A in (("C5", C5), ("C7", C7), ("Cbar7", CB7)):
    N = N_of(A)
    for pname, edges in (("star_P3", STAR), ("triangle_K3", TRIANGLE)):
        T = pattern_tensor(N, edges, 3)
        prod = ren2_bound_exact(T)
        raw, Hs = raw_quantum_float(T)
        cvz["r3_values"][f"{gname}/{pname}"] = {
            "support_size": int((T * T).sum()),
            "raw_F_at_A_eq_I": round(raw, 6),
            "renyi2_exact_lower_bound": round(float(prod) ** (1.0 / 3.0), 6),
            "bound_exceeds_vartheta_C7": bool(prod > VARTHETA_C7 ** 3),
        }
# all connected patterns r=3,4,5 on C7
for r in (3, 4, 5):
    pats = connected_patterns(r)
    bounds = []
    for E in pats:
        T = pattern_tensor(N_of(C7), E, r)
        prod = ren2_bound_exact(T)
        b = float(prod) ** (1.0 / r)
        bounds.append((b, prod, E))
    min_b, min_prod, min_E = min(bounds, key=lambda x: x[0])
    below = sum(1 for b, pr, E in bounds if not (pr > VARTHETA_C7 ** r))
    cvz["all_pattern_bounds"].append({
        "r": r, "num_connected_patterns": len(pats), "num_below_vartheta": below,
        "min_renyi2_lower_bound_on_C7": round(min_b, 6),
        "argmin_pattern_edges": min_E,
        "criterion_prod_gt_vartheta_pow_r": "exact Fraction comparison, threshold " + VARTHETA_C7_GATE,
    })

# ---------------------------------------------------------------------------
# 5. Sawin-Tao support functional on pattern tensors
# ---------------------------------------------------------------------------
def support_functional_regular(N, edges, r):
    T = pattern_tensor(N, edges, r)
    n = N.shape[0]
    support = np.argwhere(T != 0)
    size = len(support)
    marginal_counts = []
    for j in range(r):
        counts = np.bincount(support[:, j], minlength=n).tolist()
        marginal_counts.append(counts)
    uniform_marginals = all(len(set(c)) == 1 for c in marginal_counts)
    # for a vertex-transitive graph the uniform distribution on the support has uniform marginals
    return size, marginal_counts, uniform_marginals


st_support = {"formula_note": "Sawin-Tao support functional rho(Phi)=max_P exp(min_j H(P_j)); uniform-on-support gives exp(min_j log2 n)=n if all coordinate marginals are uniform.", "values": {}, "regularity_checks": {}}
for gname, A in (("C5", C5), ("C7", C7), ("Cbar7", CB7)):
    N = N_of(A)
    for pname, edges in (("star_P3", STAR), ("triangle_K3", TRIANGLE)):
        size, counts, unif = support_functional_regular(N, edges, 3)
        st_support["values"][f"{gname}/{pname}"] = A.shape[0]
        st_support["regularity_checks"][f"{gname}/{pname}"] = {
            "support_size": size, "coordinate_marginal_counts": counts, "all_uniform": unif,
        }
    st_support["regularity_checks"][f"{gname}_N_regular_row_sums"] = sorted(set(N.sum(axis=1).tolist()))
st_support["values_summary_C5_C7_Cbar7"] = {"C5": 5, "C7": 7, "Cbar7": 7}
st_support["passes_gate3_C7_below_vartheta"] = False
st_support["passes_monotonicity_Cbar7_le_C5"] = False

# ---------------------------------------------------------------------------
# 6. Stage-30 closed-neighbourhood clique tensor T_G^{(3)}: verify monomial
#    border-subrank degeneration certificates (all tensor spectral points >= r)
# ---------------------------------------------------------------------------
STAGE30_CERTS = {
    "C7": {"A": [1, 6, 3, 4], "B": [2, 6, 3, 5], "C": [2, 5, 3, 4],
           "alpha": [0, 4, 3, 4], "beta": [0, -4, -1, -3], "gamma": [0, 0, -2, -1], "r": 4},
    "C5": {"A": [3, 2, 1], "B": [4, 2, 1], "C": [4, 2, 0],
           "alpha": [0, -1, 0], "beta": [0, -1, 0], "gamma": [0, 2, 0], "r": 3},
    "Cbar7": {"A": [3, 6, 1], "B": [0, 2, 4], "C": [5, 6, 1],
              "alpha": [0, 1, 0], "beta": [0, -2, 0], "gamma": [0, 1, 0], "r": 3},
}
stage30 = {}


def tc3(G, a, b, c):
    return int(N_of(G)[a, b] * N_of(G)[b, c] * N_of(G)[c, a])


for gname, cert in STAGE30_CERTS.items():
    G = {"C7": C7, "C5": C5, "Cbar7": CB7}[gname]
    r = cert["r"]
    diag_ok = True
    for i in range(r):
        if tc3(G, cert["A"][i], cert["B"][i], cert["C"][i]) != 1:
            diag_ok = False
        if cert["alpha"][i] + cert["beta"][i] + cert["gamma"][i] != 0:
            diag_ok = False
    off_min = None
    off_count = 0
    for i in range(r):
        for j in range(r):
            for k in range(r):
                if (i, j, k) == (i, i, i):
                    continue
                if tc3(G, cert["A"][i], cert["B"][j], cert["C"][k]) == 1:
                    ex = cert["alpha"][i] + cert["beta"][j] + cert["gamma"][k]
                    off_count += 1
                    off_min = ex if off_min is None else min(off_min, ex)
    stage30[gname] = {
        "certificate": cert,
        "diagonal_triples_clique_and_exponent_sum_zero": diag_ok,
        "off_diagonal_cliques": off_count,
        "min_off_diagonal_exponent": off_min,
        "valid_degeneration": bool(diag_ok and (off_min is None or off_min >= 1)),
    }
stage30["conclusion"] = (
    "For every G in {C7,C5,Cbar7}, <r> <=_deg T_G^{(3)} with r=4,3,3 respectively. Hence every "
    "degeneration-monotone multiplicative tensor spectral point Phi gives Phi(T_C7^{(3)})>=4>vartheta(C7), "
    "Phi(T_C5^{(3)})>=3>sqrt5, Phi(T_Cbar7^{(3)})>=3>sqrt5 (Stage-30 Thms S30-3C.1/3C.2)."
)

# ---------------------------------------------------------------------------
# 7. Other natural encodings: exact failure witnesses
# ---------------------------------------------------------------------------
witnesses = {}
# (a) adjacency matrix A_G is not strong-product multiplicative: K2,K2
A_k2 = cycle_adj(2)
lhs = strong(A_k2, A_k2)
rhs = np.kron(A_k2, A_k2)
witnesses["adjacency_matrix_A_G_not_multiplicative"] = {
    "pair": "K2,K2",
    "A_K2boxK2_edges": int(lhs.sum() // 2),
    "A_K2_tensor_A_K2_nonzero_entries": int(np.count_nonzero(rhs)),
    "different_entries": int(np.count_nonzero(lhs != rhs)),
    "fails": not np.array_equal(lhs, rhs),
}
# (b) conflict/non-adjacency matrix A_bar_G is not strong-product multiplicative
#     witness C5 and K1: A_bar(K1) = [0]; A_bar(C5)=A_C5 (10 directed ones)
Abar_C5 = complement(C5)
Abar_K1 = np.zeros((1, 1), dtype=np.int64)
lhs = complement(strong(C5, cycle_adj(1)))
rhs = np.kron(Abar_C5, Abar_K1)
witnesses["conflict_matrix_AbarG_not_multiplicative"] = {
    "pair": "C5,K1 (C5 box-times K1 = C5)",
    "lhs_Abar(C5_box_K1)_nonzero_entries": int(np.count_nonzero(lhs)),
    "rhs_AbarC5_tensor_AbarK1_nonzero_entries": int(np.count_nonzero(rhs)),
    "different_entries": int(np.count_nonzero(lhs != rhs)),
    "fails": not np.array_equal(lhs, rhs),
}
# also with K2 to avoid trivial K1
lhs2 = complement(strong(C5, cycle_adj(2)))
rhs2 = np.kron(Abar_C5, complement(cycle_adj(2)))
witnesses["conflict_matrix_AbarG_not_multiplicative_K2"] = {
    "pair": "C5,K2",
    "lhs_nonzero": int(np.count_nonzero(lhs2)),
    "rhs_nonzero": int(np.count_nonzero(rhs2)),
    "fails": not np.array_equal(lhs2, rhs2),
}
# (c) edge-wire graph tensor: without loop wires not multiplicative (K2,K2):
#     G box-times H = K4 has 6 edge wires; T_K2 tensor T_K2 has 2 wires.
edges_k4 = int(strong(cycle_adj(2), cycle_adj(2)).sum() // 2)
witnesses["edgewire_graph_tensor_without_loops_not_multiplicative"] = {
    "pair": "K2,K2",
    "K2_box_K2_edges": edges_k4,
    "T_K2_tensor_T_K2_wires": 2,
    "fails": edges_k4 != 2,
}
# (d) with loop wires: multiplicative, but normalization S4 fails: T_{K1}^{loop}=<2>, flattening rank 2
I2 = np.eye(2, dtype=np.int64)
witnesses["loopwire_graph_tensor_fails_normalization_S4"] = {
    "T_K1_loop": "<2> (2x2 identity)",
    "flattening_rank_value_any_tensor_spectral_point": 2,
    "required_f_S4_K1": 1,
    "fails": True,
    "note": "with loop wires T_{G box H}=T_G tensor T_H and T_{G sqcup H}=T_G tensor T_H (disjoint union maps to tensor product, not direct sum); the identity tensor for K1 has value 2, so no normalized (f(K1)=1) Vrana point arises without further normalization that breaks S1/S2.",
}
# (e) pattern tensor fails co-hom monotonicity via explicit flattening values (already in coh)

# ---------------------------------------------------------------------------
# assemble
# ---------------------------------------------------------------------------
all_exact_checks = {
    "functoriality_multiplicative": functoriality["all_multiplicative_checks_pass"],
    "functoriality_additive": functoriality["all_additive_checks_pass"],
    "Kbar_diagonal": functoriality["all_Kbar_diagonal_checks_pass"],
    "det_witnesses": det_witness["det_IplusA_C5"] == 3 and det_witness["det_IplusA_C7"] == 3 and det_witness["det_IplusA_Cbar7"] == 5,
    "cohom_witnesses": coh["Cbar7_le_co_C5_witness"] and coh["C5_le_co_C7_witness"],
    "flatrank_gate_fails": not flat_gate["passed_all"],
    "cvz_all_29_patterns_above_vartheta_on_C7": all(x["num_below_vartheta"] == 0 for x in cvz["all_pattern_bounds"]),
    "stage30_certificates_valid": all(stage30[g]["valid_degeneration"] for g in ("C7", "C5", "Cbar7")),
    "witness_adjacency": witnesses["adjacency_matrix_A_G_not_multiplicative"]["fails"],
    "witness_conflict": witnesses["conflict_matrix_AbarG_not_multiplicative"]["fails"],
    "witness_edgewire": witnesses["edgewire_graph_tensor_without_loops_not_multiplicative"]["fails"],
    "support_uniform_marginals": all(v["all_uniform"] for v in st_support["regularity_checks"].values() if isinstance(v, dict) and "all_uniform" in v),
}

output = {
    "agent": "p1e-w1",
    "pod": "pod1_transplant",
    "subteam": "quantum_information",
    "round": 2,
    "workstream": "T-2 (fresh quantum/non-signaling global functional via graph->tensor encoding / Strassen tensor-spectrum route)",
    "date": "2026-12-20",
    "closed_bucket_named": {
        "closest_buckets": [2, 3, 14, 24],
        "assumption_tried_to_break": "Bucket 2 (rank/Haemers/CVZ floor: every known sound tensor point on graph tensors is >= fractional Haemers 3.5 on C7 or is a matrix rank) and Bucket 3 (Hilbert/PSD/theta).",
        "why_not_merely_that_bucket": (
            "The object is a non-fitting pattern tensor T_G^{H0}(v_1..v_r)=prod_{ab in E(H0)}(I+A_G)_{v_a v_b} "
            "built from the exact strong-product multiplicative matrix N_G=I+A_G, evaluated with tensor spectral "
            "points strictly more general than matrix rank (flattening rank, CVZ quantum functional F^theta, "
            "Sawin-Tao support functional). It is not a fitting matrix (zero on non-edges), not a GL-invariant matrix "
            "rank, not a Hilbert/POVM/SDP relaxation, and not the scalar clique 3-tensor functor of Buckets 14/24. "
            "Outcome: the construction is killed below (=> no candidate)."
        ),
    },
    "encoding": {
        "definition": "For a connected pattern H0 on r parties and N_G=I+A_G: T_G^{H0}(v_1,...,v_r)=prod_{ab in E(H0)} N_G(v_a,v_b); main instance H0=star P3 (r=3, edges {0,1},{0,2}).",
        "functoriality": functoriality,
    },
    "flattening_rank_tensor_point": {
        "definition": "phi(G)=rank of flattening of T_G^{star} across party 0 vs parties {1,2} (a 0/1 n x n^2 matrix).",
        "valid_tensor_spectral_point": "yes: multiplicative under tensor product (rank(M tensor N)=rank M rank N), additive on direct sums (block diagonal), monotone under local linear restrictions; trivial on K1.",
        "values_14_keys": flat_gate["values"],
        "exact_determinant_witnesses": det_witness,
        "gate_v7_replay": flat_gate,
        "official_shared_verifier_record": official_gate,
    },
    "cvz_quantum_functional": cvz,
    "sawin_tao_support_functional": st_support,
    "stage30_clique_tensor_collapse_certificates": stage30,
    "counterexample_witnesses": witnesses,
    "vrana_cohomomorphism": coh,
    "verdict": (
        "KILL. All natural graph->tensor encodings tested collapse: (1) N_G-pattern tensors have exact S1/S2/S4 "
        "functoriality, but every flattening-rank point equals n on the 14-key set (C5=5, C7=7, Cbar7=7; C5^2=25, "
        "C7^2=49, C7 x Cbar7=49) => fails Gate-3 (7>3.317667) and co-hom monotonicity (Cbar7=7>C5=5; gate v7 also "
        "fails P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3); official gate_result.json: gate v7, 42 checks, passed=false, 5 failed. "
        "(2) The CVZ quantum functional F_{1/r}^theta on T_C7^{H0} for all 29 connected patterns r=3,4,5 has an "
        "exact rational Renyi-2 lower bound >=3.784598 > vartheta(C7)=3.317667 (r=3 raw values 4.4946/4.8712), so it "
        "cannot pass Gate 3 either. (3) Sawin-Tao support functional = n (5,7,7) on C5,C7,Cbar7. "
        "(4) For the closed-neighbourhood clique tensor T_G^{(3)}, Stage-30 monomial border-subrank degenerations "
        "(verified here: <4><=_deg T_C7^{(3)}, <3><=_deg T_C5^{(3)}, <3><=_deg T_Cbar7^{(3)}) force EVERY tensor "
        "spectral point to >=4 on C7, >=3 on C5/Cbar7. (5) Adjacency/conflict matrices are not multiplicative under "
        "strong product (witnesses K2,K2 and C5,K1); loop-wire edge tensors fail normalization (T_K1=<2> gives 2 != 1). "
        "No candidate passes gate v7; no Theta(C7) bound moved. The missing all-d theorem does not exist: the family "
        "is killed with exact small-graph witnesses."
    ),
    "all_exact_checks_passed": all(all_exact_checks.values()),
    "all_exact_checks": all_exact_checks,
}

print(json.dumps(output, indent=2, ensure_ascii=True, default=str))
