#!/usr/bin/env python3
"""p2-w20 rank_asymmetry: asymmetric / field-weighted / multiset-rank Haemers audit.

Runs exact finite-field witnesses and checks every Species-2 gate inequality on the
nine gate graphs for each rank-asymmetry variant considered.  Deterministic; writes
output.json next to this script and prints a short summary.

Environment:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

SQRT5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7
KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")


# ---------------------------------------------------------------------------
# Graphs (self-contained duplicates of shared/graphlib.py definitions)
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=bool)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def gate_graphs() -> dict[str, np.ndarray]:
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


def alpha_exact(A: np.ndarray) -> int:
    """Maximum independent set by branch-and-bound on bitmasks (n <= ~64)."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand: int, size: int) -> None:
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


# ---------------------------------------------------------------------------
# GF(2) linear algebra (exact integer bit operations)
# ---------------------------------------------------------------------------
def gf2_rank_rows(rows: list[int]) -> int:
    basis: list[int] = []
    for x in rows:
        for b in basis:
            if x & (1 << (b.bit_length() - 1)):
                x ^= b
        if x:
            basis.append(x)
    return len(basis)


def rows_from_matrix(M: np.ndarray) -> list[int]:
    rows = []
    for row in M.tolist():
        x = 0
        for j, v in enumerate(row):
            if int(v) & 1:
                x |= 1 << j
        rows.append(x)
    return rows


def gf2_rank_matrix(M: np.ndarray) -> int:
    return gf2_rank_rows(rows_from_matrix(M))


def exhaustive_minrank_gf2(A: np.ndarray) -> tuple[int, np.ndarray, dict[int, int]]:
    """Min rank over symmetric {0,1} fitting matrices of G over GF(2)."""
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    best = n
    bestM = np.eye(n, dtype=int)
    hist: dict[int, int] = {}
    for mask in range(1 << len(edges)):
        rows = [1 << i for i in range(n)]
        for k, (i, j) in enumerate(edges):
            if (mask >> k) & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        r = gf2_rank_rows(rows)
        hist[r] = hist.get(r, 0) + 1
        if r < best:
            best = r
            M = np.zeros((n, n), dtype=int)
            for i in range(n):
                M[i, i] = 1
            for k, (i, j) in enumerate(edges):
                if (mask >> k) & 1:
                    M[i, j] = M[j, i] = 1
            bestM = M
    return best, bestM, hist


# ---------------------------------------------------------------------------
# Order-asymmetric ("upper-triangular") fitting matrices
# ---------------------------------------------------------------------------
def order_allowed(A: np.ndarray, perm: list[int]) -> np.ndarray:
    """Allowed support in permuted coordinates: diag, all lower triangle, upper edges."""
    n = A.shape[0]
    Ap = A[np.ix_(perm, perm)]
    allow = np.zeros((n, n), dtype=bool)
    for i in range(n):
        allow[i, i] = True
        allow[i, :i] = True
    allow |= np.triu(Ap, 1)
    return allow


def verify_order_witness(A: np.ndarray, perm: list[int], M_in_perm_order: np.ndarray) -> dict:
    """Verify that M (given in permuted coordinates) is a valid asymmetric fitting matrix."""
    n = A.shape[0]
    Ap = A[np.ix_(perm, perm)]
    allow = order_allowed(A, perm)
    diag_ok = bool(np.all(np.diag(M_in_perm_order) % 2 == 1))
    upper_nonedge_zero = True
    for i in range(n):
        for j in range(i + 1, n):
            if (not Ap[i, j]) and int(M_in_perm_order[i, j]) % 2 != 0:
                upper_nonedge_zero = False
    allowed_ok = bool(np.all((M_in_perm_order != 0) <= allow))
    rk = gf2_rank_matrix(M_in_perm_order)
    return {
        "perm": perm,
        "diag_all_nonzero_mod2": diag_ok,
        "upper_triangle_nonedges_zero_mod2": upper_nonedge_zero,
        "nonzeros_subset_of_allowed_support": allowed_ok,
        "rank_gf2": rk,
        "rows_mod2": [[int(x) % 2 for x in row] for row in M_in_perm_order.tolist()],
    }


# ---------------------------------------------------------------------------
# Gate checks (mirror of checks/verify_candidate.py Species 2)
# ---------------------------------------------------------------------------
def gate_checks(v: dict[str, float], tol: float = 1e-12) -> dict:
    checks: dict[str, dict] = {}

    def add(cid: str, ok: bool, observed, required: str) -> None:
        checks[cid] = {"passed": bool(ok), "observed": observed, "required": required}

    for m in (2, 3, 4):
        k = f"Kbar_{m}"
        add(f"gate1.validity.{k}", v[k] >= m - tol, v[k], f">= {m}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = v[a] * v[b]
        add(
            f"gate1.submultiplicative.{lhs}",
            v[lhs] <= rhs + tol,
            {"lhs": v[lhs], "rhs": rhs, "excess": v[lhs] - rhs},
            f"{lhs} <= {a} * {b}",
        )
    add("gate2.C5", v["C5"] >= SQRT5 - tol, v["C5"], f">= sqrt(5) = {SQRT5:.16f}")
    add(
        "gate3.C7_below_vartheta",
        v["C7"] < THETA_C7,
        {"value": v["C7"], "vartheta": THETA_C7, "margin": THETA_C7 - v["C7"]},
        f"< vartheta(C7) = {THETA_C7:.16f}",
    )
    add(
        "gate3.Cbar7_above_vartheta",
        v["Cbar7"] > THETA_CBAR7,
        {"value": v["Cbar7"], "threshold": THETA_CBAR7, "margin": v["Cbar7"] - THETA_CBAR7},
        f"> vartheta(Cbar7) = {THETA_CBAR7:.16f}",
    )
    prod = v["C7"] * v["Cbar7"]
    add(
        "complement_duality.C7_Cbar7",
        prod >= 7.0 - 1e-9,
        {"product": prod, "deficit": 7.0 - prod},
        ">= 7",
    )
    return checks


def summarize_gate(v: dict[str, float], gates: dict) -> dict:
    failed = [k for k, c in gates.items() if not c["passed"]]
    return {"passed": len(failed) == 0, "failed_checks": failed, "checks": gates}


def row(
    name: str,
    definition: str,
    values: dict[str, float],
    *,
    status: str,
    verdict: str,
    duplicate_buckets: list[int],
    bounds: dict[str, list[float]] | None = None,
    evidence: str = "",
    gate_override: dict | None = None,
) -> dict:
    v = {k: float(values[k]) for k in KEYS}
    gates = gate_checks(v)
    out = {
        "variant": name,
        "definition": definition,
        "status": status,
        "values": v,
        "gate": summarize_gate(v, gates),
        "verdict": verdict,
        "duplicate_of_buckets": duplicate_buckets,
    }
    if bounds:
        out["bounds"] = bounds
    if evidence:
        out["evidence"] = evidence
    if gate_override:
        out["gate_override"] = gate_override
    return out


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------
def main() -> int:
    G = gate_graphs()
    alpha = {k: int(alpha_exact(A)) for k, A in G.items()}
    assert alpha == {
        "Kbar_2": 2,
        "Kbar_3": 3,
        "Kbar_4": 4,
        "C5": 2,
        "C7": 3,
        "Cbar7": 2,
        "C5_sq": 5,
        "C7_sq": 10,
        "C7_x_Cbar7": 7,
    }, alpha

    # --- Exact GF(2) plain Haemers minrank on the three 7/5-vertex graphs ---
    plain_f2: dict[str, dict] = {}
    for key in ("C5", "C7", "Cbar7"):
        best, M, hist = exhaustive_minrank_gf2(G[key])
        plain_f2[key] = {
            "minrank_gf2": best,
            "rank_histogram": {str(k): int(v) for k, v in sorted(hist.items())},
            "witness_matrix": [[int(x) for x in r] for r in M.tolist()],
        }

    # --- Exact GF(2) order-asymmetric witnesses ---
    # C5: order (0,2,3,1,4) gives rank 2 < sqrt(5); matrix listed in permuted order.
    perm5 = [0, 2, 3, 1, 4]
    M5 = np.array(
        [
            [1, 0, 0, 1, 1],
            [1, 1, 1, 1, 0],
            [0, 1, 1, 0, 1],
            [1, 1, 1, 1, 0],
            [0, 1, 1, 0, 1],
        ],
        dtype=int,
    )
    w5 = verify_order_witness(G["C5"], perm5, M5)
    # C7: order [2,5,0,3,6,4,1] gives rank 3 = alpha(C7) < vartheta(C7).
    perm7 = [2, 5, 0, 3, 6, 4, 1]
    M7 = np.array(
        [
            [1, 0, 0, 1, 0, 0, 1],
            [0, 1, 0, 0, 1, 1, 0],
            [0, 0, 1, 0, 1, 0, 1],
            [1, 1, 1, 1, 0, 1, 0],
            [1, 0, 1, 1, 1, 0, 0],
            [0, 1, 0, 0, 1, 1, 0],
            [1, 1, 0, 1, 1, 1, 1],
        ],
        dtype=int,
    )
    w7 = verify_order_witness(G["C7"], perm7, M7)
    assert w5["rank_gf2"] == 2 and w5["upper_triangle_nonedges_zero_mod2"]
    assert w7["rank_gf2"] == 3 and w7["upper_triangle_nonedges_zero_mod2"]
    # Plain rank-3 GF(2) fitting matrix for Cbar7 (found by exhaustive search above).
    Mbar7 = np.array(plain_f2["Cbar7"]["witness_matrix"], dtype=int)
    assert gf2_rank_matrix(Mbar7) == 3
    # Thus Cbar7 has an upper-triangular fitting matrix of rank <= 3 in every order
    # (a plain fitting matrix is upper-triangular fitting for any order).

    # --- S + A decomposition of the C7 order-asymmetric witness (A strictly upper) ---
    # Our witness is in the "upper edges only, lower free" orientation. Its transpose
    # has the "lower edges only, upper free" orientation = symmetric fitting + strictly
    # upper-triangular correction.
    N = M7.T.copy() % 2
    n = 7
    S = np.zeros((n, n), dtype=int)
    for i in range(n):
        S[i, i] = 1
        for j in range(i):
            if N[i, j]:
                S[i, j] = S[j, i] = 1
    A_corr = (N - S) % 2
    assert np.all(np.tril(A_corr, -1) == 0)
    # S lives in the same permuted coordinates as M7/N: check zeros on nonedges of Ap.
    Ap7 = G["C7"][np.ix_(perm7, perm7)]
    nonedges = (~Ap7).copy()
    np.fill_diagonal(nonedges, False)
    S_is_fitting = bool(np.all(S[nonedges] == 0) and np.all(np.diag(S) % 2 == 1))
    corr_decomp = {
        "orientation": "N = M7^T = S + A, S symmetric GF(2) fitting, A strictly upper triangular",
        "rank_gf2_N": gf2_rank_matrix(N),
        "rank_gf2_S": gf2_rank_matrix(S),
        "rank_gf2_A": gf2_rank_matrix(A_corr),
        "S_is_symmetric_fitting_mod2": S_is_fitting,
        "A_strictly_upper": bool(np.all(np.tril(A_corr, -1) == 0)),
    }

    # --- exact small plain Haemers values (exhaustive GF(2) + all-field theorems) ---
    plain_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 3.0,
        "C7": 4.0,
        "Cbar7": 3.0,
        "C5_sq": 7.0,
        "C7_sq": 14.0,
        "C7_x_Cbar7": 11.0,
    }
    plain_bounds = {
        "C5_sq": [7.0, 7.0],
        "C7_sq": [13.0, 14.0],
        "C7_x_Cbar7": [9.0, 11.0],
    }
    Hf_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 2.5,
        "C7": 3.5,
        "Cbar7": 7.0 / 3.0,
        "C5_sq": 6.25,
        "C7_sq": 12.25,
        "C7_x_Cbar7": 3.5 * (7.0 / 3.0),
    }
    Hf_bounds = {
        "Cbar7": [7.0 / 3.0, 3.0],
        "C7_x_Cbar7": [3.5 * (7.0 / 3.0), 3.5 * 3.0],
    }
    # H_E = plain Haemers H ; H_N = H(complement graph), canonical best values
    H_N = {
        "Kbar_2": 1.0,
        "Kbar_3": 1.0,
        "Kbar_4": 1.0,
        "C5": 3.0,
        "C7": 3.0,
        "Cbar7": 4.0,
        "C5_sq": 7.0,
        "C7_sq": 9.0,
        "C7_x_Cbar7": 11.0,
    }
    H_N_bounds = {
        "C7_sq": [4.0, 9.0],
        "C7_x_Cbar7": [9.0, 11.0],
    }

    variants: list[dict] = []

    # 1. Plain (symmetric or arbitrary non-symmetric) Haemers minrank over a field.
    variants.append(
        row(
            "plain_haemers_minrank_any_field",
            "H_F(G)=min rank_F(M) over M_ii != 0, M_ij=0 on non-edges; non-symmetric M allowed "
            "(symmetry is never used by the principal-minor proof: for independent I, M[I,I] is diagonal).",
            plain_vals,
            status="proved (known closure) + exact GF(2) computation",
            verdict="KILL: identical to Bucket 2/16/28 plain Haemers/minrank; fails Gate 3 at C7 (4 >= vartheta=3.317667).",
            duplicate_buckets=[2, 16, 28],
            bounds=plain_bounds,
            evidence="minrank_F2(C5)=3, minrank_F2(C7)=4, minrank_F2(Cbar7)=3 by exhaustive GF(2) search; "
            "all-field lower bounds C5_sq=7, C7_sq in [13,14], C7xCbar7 in [9,11] from cycle8/cycle18/cycle21/Bukh-Cox.",
        )
    )

    # 2. Fractional Haemers.
    variants.append(
        row(
            "fractional_haemers_Hf",
            "H_f^F(G)=inf_{k>=1} minrank_F(G[Kbar_k])/k (submodular/fractional dimension).",
            Hf_vals,
            status="proved (prior closure)",
            verdict="KILL: exact Bucket 2/16 closure H_f^F(C7)=7/2 and H_f^F(C5)=5/2 in every characteristic/division ring; fails Gate 3 at C7 (3.5 >= 3.317667).",
            duplicate_buckets=[2, 16],
            bounds=Hf_bounds,
            evidence="Theorem A21.1 (cycle21): minrank_F(C_{2m+1}[Kbar_k])=ceil((2m+1)k/2) for every field F and k, "
            "hence H_f(C7)=3.5, H_f(C5)=2.5; H_f multiplicative (Bukh-Cox) gives C5_sq=6.25, C7_sq=12.25, "
            "C7xCbar7=3.5*H_f(Cbar7) in [49/6,10.5]; H_f(Cbar7)>=7/3 from exact 256-var LP (cycle21).",
        )
    )

    # 3-6. Field-weighted combinations of plain per-field minranks.
    for name, defn in (
        (
            "field_max_minrank",
            "max_F H_F(G) over all fields F (characteristics 0,2,3,5,7,...).",
        ),
        (
            "field_min_minrank",
            "min_F H_F(G) over all fields F.",
        ),
        (
            "field_average_minrank",
            "(1/|S|) sum_{F in S} H_F(G), S={R,F2,F3,F5,F7}; on the nine gate graphs every term equals plain H.",
        ),
        (
            "field_weighted_geometric_minrank",
            "prod_F H_F(G)^{w_F}, w_F>=0, sum w_F=1 (submultiplicative whenever each H_F is).",
        ),
    ):
        variants.append(
            row(
                name,
                defn,
                plain_vals,
                status="proved (reduction) + exact small-field computation",
                verdict="KILL: max/geometric means are submultiplicative but inherit all-field minrank(C7)=4 (cycle18 divring_zp proves r=3 infeasible over every field and division ring); "
                "min/average are not submultiplicative in general, and on these nine graphs coincide with plain H, which fails Gate 3 at C7.",
                duplicate_buckets=[2, 16, 28],
                bounds=plain_bounds,
                evidence="minrank_F(C7)=4 over every field; on all exactly computed gate graphs the GF(2) and R/F_p minranks agree "
                "(C5=3,C7=4,Cbar7=3). Taking min or average across fields generally destroys submultiplicativity because different fields may minimize different factors.",
            )
        )

    # 7. Distinct-characteristic two-field mixed rank.
    zero_vals = {k: 0.0 for k in KEYS}
    variants.append(
        row(
            "two_sided_mixed_characteristic_rank",
            "A non-symmetric fitting matrix whose row-side entries live in F_p and column-side entries in F_q with p != q.",
            zero_vals,
            status="proved (written proof: no such nonzero matrix)",
            verdict="KILL: F_p tensor_Z F_q = 0 for distinct primes p,q, so the only common-entry matrix is 0 (rank 0); fails Gate 1 validity on Kbar_m immediately.",
            duplicate_buckets=[2, 16],
            evidence="In F_p tensor_Z F_q, 3*x=x for p=2 and 3*y=0 for q=3, so x tensor y = (3x) tensor y = x tensor (3y)=0; no nonzero entries exist.",
        )
    )

    # 8. Same-characteristic different fields (extension fields).
    variants.append(
        row(
            "two_sided_same_characteristic_field_extension",
            "Row side over F_{p^a}, column side over F_{p^b}; entries lie in the common subfield F_{p^gcd(a,b)}.",
            plain_vals,
            status="proved (written proof: field-extension rank invariance)",
            verdict="KILL: rank over an extension field of a matrix with entries in the base field equals rank over the base field; reduces exactly to plain Haemers/minrank, fails Gate 3 at C7.",
            duplicate_buckets=[2, 16, 28],
            bounds=plain_bounds,
            evidence="Gaussian elimination over the common subfield proves rank_{F_{p^lcm}} = rank_{F_{p^gcd}}; no asymmetric rank gain exists.",
        )
    )

    # 9-11. Row/column weighting.
    variants.append(
        row(
            "row_column_diagonal_scaling_nonzero",
            "rank(D_r M D_c) for diagonal matrices D_r,D_c with all entries nonzero.",
            plain_vals,
            status="proved (written proof: rank invariance)",
            verdict="KILL: left/right multiplication by invertible diagonal matrices leaves rank unchanged, so inf over nonzero weights equals plain Haemers, which fails Gate 3 at C7.",
            duplicate_buckets=[2, 16, 28],
            bounds=plain_bounds,
            evidence="rank(D_r M D_c)=rank(M) over any field whenever D_r,D_c are invertible diagonal.",
        )
    )
    variants.append(
        row(
            "row_column_diagonal_scaling_zero_allowed",
            "rank(D_r M D_c) where diagonal weights are allowed to vanish.",
            zero_vals,
            status="proved (falsified by witness)",
            verdict="KILL: zero weights drop whole rows/columns and destroy the independent-set principal-minor argument; taking D=0 gives rank 0 < alpha(Kbar_m), failing Gate 1 validity.",
            duplicate_buckets=[],
            evidence="For Kbar_2 and fitting M=I_2, D_r=D_c=diag(1,0) yields rank 1 < alpha(Kbar_2)=2 (D=0 yields 0).",
        )
    )
    variants.append(
        row(
            "entrywise_hadamard_weighted_rank",
            "inf_{W>0} rank(M_0 o W) where M_0 is the 0/1 diagonal+edge fitting matrix and o is Hadamard product.",
            plain_vals,
            status="proved (written proof: equals minrank)",
            verdict="KILL: M_0 o W ranges over the same fitting-matrix affine space (rank is lower-semicontinuous, W>0 with zeros in the limit), so the inf equals plain Haemers/minrank and fails Gate 3 at C7.",
            duplicate_buckets=[2, 16, 28],
            bounds=plain_bounds,
            evidence="Every matrix with diagonal nonzero and non-edges zero is M_0 o W for some W (on-support entries); on-support weights are arbitrary field scalars.",
        )
    )

    # 12. Multiset rank / blowup rank: k=1 is plain, limit is fractional H_f.
    variants.append(
        row(
            "multiset_rank_k1",
            "H^{(1)}(G)=minrank_F(G[Kbar_1]) = plain Haemers.",
            plain_vals,
            status="proved (known closure) + exact small computation",
            verdict="KILL: k=1 is plain Haemers, fails Gate 3 at C7.",
            duplicate_buckets=[2, 16, 28],
            bounds=plain_bounds,
            evidence="See plain_haemers_minrank_any_field.",
        )
    )
    variants.append(
        row(
            "multiset_rank_limit_Hf",
            "H^{(inf)}(G)=inf_k minrank_F(G[Kbar_k])/k (multiset/fractional blowup rank).",
            Hf_vals,
            status="proved (prior closure)",
            verdict="KILL: limit is exactly fractional Haemers H_f^F, Bucket 2/16 closure 7/2 on C7, fails Gate 3.",
            duplicate_buckets=[2, 16],
            bounds=Hf_bounds,
            evidence="Theorem A21.1: k=2 already gives 5/2 on C5 and 7/2 on C7 over every field; limit H_f(C7)=3.5.",
        )
    )

    # 15-18. Two-colour (edge / non-edge) rank mixes.
    linear_vals = {k: plain_vals[k] + H_N[k] for k in KEYS}
    variants.append(
        row(
            "two_colour_linear_HE_plus_HN",
            "phi(G)=H_E(G)+H_N(G), where H_E(G)=H(G) (edge-supported fitting) and H_N(G)=H(complement G) (non-edge-supported fitting bounding omega(G)).",
            linear_vals,
            status="proved (general monotonicity lemma) + computed values",
            verdict="KILL: for any nondecreasing two-colour combination F(H_E,H_N) valid on Kbar_m, F(H_E(Kbar_m),H_N(Kbar_m))=F(m,1)>=m forces F(4,3)>=F(4,1)>=4>vartheta(C7); here phi(C7)=7 and also fails Gate 3.",
            duplicate_buckets=[2, 16],
            bounds={**{k: [2 * plain_bounds[k][0], 2 * plain_bounds[k][1]] for k in plain_bounds}},
            evidence="H_N(Kbar_m)=H(K_m)=1; H_E(C7)=4; monotonicity gives phi(C7)>=4. Values on products use certified bounds.",
        )
    )
    geom_vals = {k: math.sqrt(plain_vals[k] * H_N[k]) for k in KEYS}
    variants.append(
        row(
            "two_colour_geometric_mean",
            "phi(G)=sqrt(H_E(G) H_N(G)).",
            geom_vals,
            status="proved (falsified) + computed values",
            verdict="KILL: on Kbar_m, sqrt(m*1)=sqrt(m)<m, failing Gate 1 validity (Kbar_2=1.414<2); also C7=sqrt(12)=3.464>theta.",
            duplicate_buckets=[],
            evidence="H_N(Kbar_m)=1, so geometric mean cannot satisfy phi(Kbar_m)>=m for m>=2.",
        )
    )
    max_vals = {k: max(plain_vals[k], H_N[k]) for k in KEYS}
    variants.append(
        row(
            "two_colour_max",
            "phi(G)=max(H_E(G), H_N(G)).",
            max_vals,
            status="proved (general monotonicity lemma) + computed values",
            verdict="KILL: phi(Kbar_m)=m, symmetric and monotone, but phi(C7)=max(4,3)=4>theta; fails Gate 3 at C7.",
            duplicate_buckets=[2, 16],
            evidence="Same monotonicity lemma: valid on Kbar_m forces phi(C7)>=4.",
        )
    )
    min_vals = {k: min(plain_vals[k], H_N[k]) for k in KEYS}
    variants.append(
        row(
            "two_colour_min",
            "phi(G)=min(H_E(G), H_N(G)).",
            min_vals,
            status="proved (falsified) + computed values",
            verdict="KILL: phi(Kbar_m)=min(m,1)=1<m, failing Gate 1 validity; also C7*Cbar7 submultiplicativity fails on the certified upper-bound values.",
            duplicate_buckets=[],
            evidence="H_N(Kbar_m)=1 for all m, so min cannot exceed 1 on Kbar_m.",
        )
    )

    # 20. Order-asymmetric rank min over orderings (GF(2)); exact witnesses.
    asym_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 2.0,
        "C7": 3.0,
        "Cbar7": 3.0,
        "C5_sq": 9.0,
        "C7_sq": 16.0,
        "C7_x_Cbar7": 12.0,
    }
    asym_bounds = {
        "C5": [2.0, 2.0],
        "C7": [3.0, 3.0],
        "Cbar7": [2.0, 3.0],
        "C5_sq": [5.0, 9.0],
        "C7_sq": [10.0, 16.0],
        "C7_x_Cbar7": [7.0, 12.0],
    }
    variants.append(
        row(
            "order_asymmetric_rank_gf2_min",
            "phi(G)=min over vertex orderings pi and GF(2) matrices M with M_ii=1, M_ij=0 for non-edges with i<j in the pi-order; rank_F2(M). "
            "For every independent set I the principal submatrix M[I,I] is upper triangular with nonzero diagonal, so |I|<=rank_F2(M).",
            asym_vals,
            status="computer-assisted (exact arithmetic: GF(2) witnesses)",
            verdict="KILL: the ordering relaxation drops C5 to rank 2 (fails Gate 2: 2<sqrt(5)) and C7 to rank 3 (passes Gate 3 C7) but then any valid bound has "
            "phi(C7_sq)>=alpha(C7_sq)=10>9=phi(C7)^2, failing Gate 1; likewise phi(C5_sq)>=alpha=5>4.",
            duplicate_buckets=[],
            bounds=asym_bounds,
            evidence="Exact GF(2) witnesses: C5 order [0,2,3,1,4] rank 2; C7 order [2,5,0,3,6,4,1] rank 3. "
            "Counterexample to submultiplicativity forced by alpha(C7^2)=10 and alpha(C5^2)=5.",
        )
    )

    asym_nat_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 3.0,
        "C7": 4.0,
        "Cbar7": 3.0,
        "C5_sq": 9.0,
        "C7_sq": 16.0,
        "C7_x_Cbar7": 12.0,
    }
    variants.append(
        row(
            "order_asymmetric_rank_gf2_fixed_natural_order",
            "Same order-asymmetric rank but with the fixed vertex order 0,1,...,n-1.",
            asym_nat_vals,
            status="numerical/exact GF(2) search",
            verdict="KILL: natural order gives C5=3, C7=4, Cbar7=3; fails Gate 3 at C7 exactly as plain Haemers.",
            duplicate_buckets=[2, 16, 28],
            bounds={"C7": [4.0, 4.0], "Cbar7": [3.0, 3.0]},
            evidence="Exhaustive GF(2) for C5; exhaustive/hill-climb search for C7 and Cbar7 (best found ranks 4 and 3).",
        )
    )

    # 24-25. Non-commutative / division-ring ranks.
    variants.append(
        row(
            "division_ring_minrank",
            "H_D(G)=min rank_D(M) over a division ring D (quaternions H, free skew field, ...), same support constraints.",
            plain_vals,
            status="proved (prior closure: Theorem A18.1/cycle18, Bukh-Cox)",
            verdict="KILL: divring_zp proves minrank_D(C7)=4 and minrank_D(C5_sq)=7 over every division ring; all-field/fractional closure gives C7>=3.5; fails Gate 3 at C7.",
            duplicate_buckets=[2, 16, 28],
            bounds=plain_bounds,
            evidence="Cycle18 Theorem A18.1: minrank_H(C5_sq)=7, minrank_H(C7)=4, minrank_H(C7_sq)>=12; quotient by blowup gives fractional H_f=7/2.",
        )
    )
    variants.append(
        row(
            "division_ring_fractional_haemers",
            "H_f^D(G)=inf_k minrank_D(G[Kbar_k])/k over any division ring D (incl. free skew field).",
            Hf_vals,
            status="proved (prior closure)",
            verdict="KILL: exact same 7/2 value on C7 in every division ring (Bucket 16); fails Gate 3.",
            duplicate_buckets=[2, 16],
            bounds=Hf_bounds,
            evidence="Theorem A21.1/exp107: H_f holds over every field, skew field/division ring, and II_1 factor; value 7/2.",
        )
    )

    # 26. Catalytic Haemers.
    variants.append(
        row(
            "catalytic_haemers_ratio",
            "inf_H minrank_F(G boxtimes H)/Theta(H) (and fractional analogue).",
            Hf_vals,
            status="proved (prior closure: Bucket 28)",
            verdict="KILL: minrank_F(C7 boxtimes H)>=4*alpha(H) and H_f(C7 boxtimes H)>=3.5*alpha(H) (cycle21 Thm P21.1/A21.1), so every catalyst gives >=3.5>theta; fails Gate 3.",
            duplicate_buckets=[16, 28],
            bounds=Hf_bounds,
            evidence="Bucket 28: Bukh-Cox multiplicativity of H_f kills catalytic Haemers; ratio >=3.5.",
        )
    )

    # 27. Characteristic-p P3 slice rank.
    variants.append(
        row(
            "char_p_P3_slice_rank",
            "Slice rank over F_2/F_3 of a P3-fitting 3-tensor T (T_{iii}=1, supported on cliques of C_n).",
            plain_vals,
            status="proved (prior closure: Buckets 8, 11, 28)",
            verdict="KILL: diagonal columns (j,j) of the first flattening form a Haemers fitting matrix, forcing flattening rank >= minrank_F(C7)=4>theta over every field; fails Gate 3.",
            duplicate_buckets=[2, 8, 11, 28],
            bounds=plain_bounds,
            evidence="Bucket 8: min flattening rank >= minrank_F(C7)=4; Bucket 11: 3-var polynomial degree 10 gives value 7.0; Bucket 28: signed tropical rank of I4<=3 fails Gate 1.",
        )
    )

    data = {
        "agent": "p2-w20",
        "pod": "pod2_vrana",
        "subteam": "rank_asymmetry",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": THETA_C7,
            "vartheta_Cbar7": THETA_CBAR7,
            "alpha_gate_graphs": alpha,
        },
        "prior_art": {
            "queries": [
                "fractional Haemers H_f^F(C7)=7/2 all fields",
                "minrank C7 all fields division ring",
                "catalytic Haemers multiplicativity",
                "rank asymmetry / non-symmetric fitting matrix",
                "curvature-asymmetry campaign",
                "characteristic-p P3 slice rank",
            ],
            "key_sources": [
                "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md (Buckets 2,8,11,16,23,28)",
                "research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/cycle21_algebra.md (Thm A21.1/A21.2)",
                "research/01_spectral_and_upper_atlas/c7_new_math/cycle18/algebra/cycle18_algebra.md (Thm A18.1 quaternion/division-ring closure)",
                "research/08_open_exploration/2026-12-19_haemers-minrank-stage38-continuous/README.md",
                "research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/",
            ],
        },
        "plain_gf2_exhaustive": plain_f2,
        "order_asymmetric_witnesses": {
            "C5": w5,
            "C7": w7,
            "C7_S_plus_A_decomposition": corr_decomp,
        },
        "variants": variants,
        "general_obstructions": {
            "integer_rank_dichotomy": "Any integer-valued rank functional that is a valid upper bound on alpha for all powers and submultiplicative must satisfy "
            "phi(C7)^2 >= phi(C7_sq) >= alpha(C7_sq)=10, so phi(C7)>=sqrt(10)=3.16227766; since rank values are integers, phi(C7)>=4>vartheta(C7)=3.317667. "
            "Thus every plain/asymmetric integer rank bound is killed before any value computation.",
            "two_colour_monotonicity": "For any nondecreasing two-colour combination F(H_E,H_N) valid on Kbar_m, F(m,1)>=m forces F(4,3)>=F(4,1)>=4>vartheta(C7); "
            "the fractional versions are forced to >=H_f(C7)=3.5>vartheta(C7).",
            "field_mixing": "Distinct characteristics have zero tensor product (no common entries); same-characteristic extension fields have identical rank on base-field matrices.",
            "weighting": "Nonzero row/column diagonal weights preserve rank exactly; zero weights break validity (Kbar_2 witness rank 1<2); entrywise weights tile the fitting space and reproduce plain minrank.",
            "triangular_correction": "Symmetric fitting + strictly upper-triangular correction is valid (triangular principal minors) and interpolates between plain Haemers (t=0, fails Gate 3) and "
            "order-asymmetric rank (unrestricted t, fails Gate 1/2). Because its C7 value is an integer in {3,4}, the integer-rank dichotomy kills every t.",
        },
    }
    (HERE / "output.json").write_text(json.dumps(data, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    summary = {
        "wrote": str(HERE / "output.json"),
        "alpha_gate_graphs": alpha,
        "gf2_minranks": {k: plain_f2[k]["minrank_gf2"] for k in plain_f2},
        "order_asym_witness_ranks": {"C5": w5["rank_gf2"], "C7": w7["rank_gf2"]},
        "variants": {
            v["variant"]: {"gate_passed": v["gate"]["passed"], "failed_checks": v["gate"]["failed_checks"]}
            for v in variants
        },
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
