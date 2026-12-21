#!/usr/bin/env python3
"""Renyi-order-q / entropy-regularized fractional-cover functionals (p2-w08).

Gate v5 (2026-12-20-v5) 14-graph Species-2 suite:
  Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Pet, C5, C7, Cbar7,
  C5_sq, C7_sq, C7_x_Cbar7.

Self-contained deterministic computation.  Run from anywhere with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes output.json next to this file and prints the same JSON to stdout.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SQRT5 = math.sqrt(5.0)
VART = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VART_C = 7.0 / VART
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9
ALPHA = {
    "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
    "C5": 2.0, "C7": 3.0, "Cbar7": 2.0,
    "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0,
}
KEYS14 = (
    "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
)


# ---------------------------------------------------------------------------
# Graph utilities (identical conventions to the shared Species-2 gate graphs)
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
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


def maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out: list[tuple[int, ...]] = []

    def bk(R: int, P: int, X: int) -> None:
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


def alpha_exact(A: np.ndarray) -> int:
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


def clique_incidence(A: np.ndarray):
    cls = maximal_cliques(A)
    n = A.shape[0]
    R = np.zeros((n, len(cls)))
    for j, c in enumerate(cls):
        for v in c:
            R[v, j] = 1.0
    return cls, R


def stats(A: np.ndarray) -> dict:
    cls, R = clique_incidence(A)
    n = int(A.shape[0])
    r = R.sum(axis=1)
    sizes = sorted(set(len(c) for c in cls))
    return {
        "n": n,
        "edges": int(A.sum() // 2),
        "alpha": int(alpha_exact(A)),
        "omega": int(max(len(c) for c in cls)),
        "K_maxcliques": int(len(cls)),
        "clique_sizes": sizes,
        "r_min": float(r.min()),
        "r_max": float(r.max()),
    }


# ---------------------------------------------------------------------------
# Candidate functionals on the 14 gate graphs
# ---------------------------------------------------------------------------
def values_tsallis_power(G: dict, p: float = 1.08) -> dict[str, float]:
    """phi_p(G)=min sum_C w_C^p over fractional clique covers."""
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
            if not np.allclose(r, r[0]):
                raise ValueError("non-regular clique incidence")
            out[k] = float(len(cls) * (1.0 / float(r[0])) ** p)
    return out


def values_lp_norm(G: dict, p: float = 2.0) -> dict[str, float]:
    return {k: float(v ** (1.0 / p)) for k, v in values_tsallis_power(G, p).items()}


def values_renyi_dual(G: dict, q: float = 13.2) -> dict[str, float]:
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


def values_cklms_renyi(G: dict) -> dict[str, float]:
    out = {}
    for k, A in G.items():
        if k == "P3":
            out[k] = 2.0
        elif k == "P6":
            out[k] = 3.0
        else:
            cls, _ = clique_incidence(A)
            out[k] = float(A.shape[0] / max(len(c) for c in cls))
    return out


def values_maxent_alpha(G: dict) -> dict[str, float]:
    return {k: float(alpha_exact(A)) for k, A in G.items()}


def values_cover_entropy(G: dict) -> dict[str, float]:
    out = {}
    for k, A in G.items():
        if k == "P6":
            out[k] = 3.0
        else:
            out[k] = float(len(clique_incidence(A)[0]))
    return out


# ---------------------------------------------------------------------------
# Gate v5 checks
# ---------------------------------------------------------------------------
def gate_summary(values: dict[str, float]) -> dict:
    checks: dict[str, bool] = {}
    # gate0 known lower bounds
    checks["gate0.known_lower_bound.C5_sq"] = values["C5_sq"] >= 5.0 - 1e-12
    checks["gate0.known_lower_bound.C7"] = values["C7"] >= THETA_LOWER_LEAN - 1e-12
    checks["gate0.known_lower_bound.C7_sq"] = values["C7_sq"] >= 10.0 - 1e-12
    checks["gate0.known_lower_bound.C7_x_Cbar7"] = values["C7_x_Cbar7"] >= 7.0 - 1e-12
    for key in ("P3", "C4", "P6", "C9", "Pet"):
        checks[f"gate0.known_lower_bound.{key}"] = values[key] >= ALPHA[key] - 1e-14
    checks["gate0.monotonicity.Cbar7_le_C5"] = values["Cbar7"] <= values["C5"] + 1e-12
    checks["gate0.monotonicity.C5_le_C7"] = values["C5"] <= values["C7"] + 1e-12
    # gate1 validity on Kbar_m and submultiplicativity
    for m in (2, 3, 4):
        checks[f"gate1.validity.Kbar_{m}"] = values[f"Kbar_{m}"] >= m - 1e-12
    checks["gate1.submultiplicative.C5_sq"] = values["C5_sq"] <= values["C5"] ** 2 + 1e-12
    checks["gate1.submultiplicative.C7_sq"] = values["C7_sq"] <= values["C7"] ** 2 + 1e-12
    checks["gate1.submultiplicative.C7_x_Cbar7"] = values["C7_x_Cbar7"] <= values["C7"] * values["Cbar7"] + 1e-12
    checks["gate2.C5"] = values["C5"] >= SQRT5 - 1e-12
    checks["gate3.C7_below_vartheta"] = values["C7"] < VART - STRICT_MARGIN * max(1.0, abs(VART))
    checks["gate3.Cbar7_above_vartheta"] = values["Cbar7"] > VART_C + STRICT_MARGIN * max(1.0, abs(VART_C))
    checks["complement_duality.C7_Cbar7"] = values["C7"] * values["Cbar7"] >= 7.0 - 1e-9
    checks["formal_gate_passed"] = all(checks.values())
    return checks


def main() -> int:
    G = gate_graphs()
    graph_stats = {k: stats(A) for k, A in G.items()}

    p_lo = math.log2(7.0 / VART)
    p_hi_c5 = math.log2(SQRT5)
    p_hi_cbar = math.log(VART) / math.log(3.0)
    p_hi_prod = math.log(7.0) / math.log(6.0)
    window = {
        "parameter": "t (p-power exponent; also t=q/(q-1) for the Renyi dual order q)",
        "lower_from_C7_lt_vartheta": p_lo,
        "upper_from_C5_ge_sqrt5": p_hi_c5,
        "upper_from_Cbar7_gt_vartheta_bar": p_hi_cbar,
        "upper_from_complement_product": p_hi_prod,
        "open_closed_window": [p_lo, min(p_hi_c5, p_hi_cbar, p_hi_prod)],
    }

    defs = {
        "P2-W08-TSALLIS-PCC-108": (
            "phi_p(G)=min{sum_C w_C^p : w>=0, sum_{C ni v} w_C>=1} over maximal cliques, p=1.08=27/25 (Tsallis/p-power fractional clique cover)",
            values_tsallis_power(G, 1.08),
            "Fails v5 gate at C4=1.892115<2 and P6=2.99998619<3; old-nine scalar gates pass with C7 margin 6.465e-3.",
        ),
        "P2-W08-LP-NORM-PCC-2": (
            "psi_p(G)=min{(sum_C w_C^p)^{1/p} : w>=0, sum_{C ni v} w_C>=1}, p=2 (literal ell_p norm fractional clique cover)",
            values_lp_norm(G, 2.0),
            "Fails gate0 known lower bounds P3,C4,P6,C9,Pet and Kbar_2/3/4; killed at Kbar_2: sqrt(2)<2.",
        ),
        "P2-W08-RENYI-DUAL-Q132": (
            "phi_q(G)=max_{P in Delta(V)} [sum_{C in K(G)} P(C)^q]^{-1/(q-1)}, q=13.2=66/5",
            values_renyi_dual(G, 13.2),
            "Fails v5 gate at C4=1.889537<2 and P6=2.99998258<3; old-nine scalar gates pass with C7 margin 1.098e-2.",
        ),
        "P2-W08-RENYI-CKLMS-Q2": (
            "Renyi-order-q CKLMS graph entropy on STAB(complement G), q=2; collapses to chi_bar_f(G) for every graph",
            values_cklms_renyi(G),
            "Fails Gate 3: C7=7/2=3.5 > vartheta(C7).",
        ),
        "P2-W08-RENYI-MAXENT-ALPHA": (
            "exp(max_{P supported on one independent set} H_q(P)) = alpha(G) for all q in (0,inf]",
            values_maxent_alpha(G),
            "Fails Gate 2 (C5=2<sqrt5), gate0 C7 lower bound, submultiplicativity (C5^2: 5>4), duality.",
        ),
        "P2-W08-COVER-ENTROPY-K": (
            "exp(H_q(p*)) where p* is the normalised min-Euclidean-norm optimal fractional clique cover; equals the number K(G) of maximal cliques on vertex-transitive gate graphs and 3 on P6",
            values_cover_entropy(G),
            "Fails Gate 3: C7=7 > vartheta(C7).",
        ),
    }

    candidates = {}
    for cid, (definition, values, note) in defs.items():
        assert all(k in values for k in KEYS14), cid
        candidates[cid] = {
            "definition": definition,
            "values": {k: float(values[k]) for k in KEYS14},
            "gate": gate_summary(values),
            "note": note,
        }

    # validity witnesses
    C4 = cycle(4)
    K222 = np.zeros((6, 6), dtype=bool)
    for i in range(6):
        for j in range(6):
            if i != j and (i // 2) != (j // 2):
                K222[i, j] = True
    K33 = np.zeros((6, 6), dtype=bool)
    K33[:3, 3:] = True
    K33[3:, :3] = True

    def phi_c4(p):
        return 4.0 / (2.0 ** p)

    def phi_p6(p):
        x = 1.0 / (1.0 + 2.0 ** (1.0 / (p - 1.0)))
        return 2.0 + 2.0 * x ** p + (1.0 - x) ** p

    witnesses = {
        "tsallis_power": {
            "p=1.08": {
                "C4": {"alpha": 2, "value": phi_c4(1.08), "invalid": True,
                       "deficit": 2.0 - phi_c4(1.08)},
                "P6": {"alpha": 3, "value": values_tsallis_power(G, 1.08)["P6"],
                       "invalid": bool(values_tsallis_power(G, 1.08)["P6"] < 3.0 - 1e-12),
                       "deficit": 3.0 - values_tsallis_power(G, 1.08)["P6"]},
                "K222": {"alpha": 2, "value": 8.0 / (4.0 ** 1.08)},
                "K33": {"alpha": 3, "value": 9.0 / (3.0 ** 1.08)},
            },
            "p=66/61": {
                "C4": {"alpha": 2, "value": phi_c4(66.0 / 61.0), "invalid": True},
                "P6": {"alpha": 3, "value": phi_p6(66.0 / 61.0), "invalid": True,
                       "deficit": 3.0 - phi_p6(66.0 / 61.0)},
            },
        },
        "renyi_dual": {
            "q=13.2": {
                "C4": {"alpha": 2, "value": values_renyi_dual(G, 13.2)["C4"],
                       "invalid": bool(values_renyi_dual(G, 13.2)["C4"] < 2.0 - 1e-12)},
                "P6": {"alpha": 3, "value": values_renyi_dual(G, 13.2)["P6"],
                       "invalid": bool(values_renyi_dual(G, 13.2)["P6"] < 3.0 - 1e-12),
                       "deficit": 3.0 - values_renyi_dual(G, 13.2)["P6"]},
            }
        },
        "lp_norm": {
            "Kbar_2": {"alpha": 2, "value": 2.0 ** 0.5, "invalid": True},
        },
    }

    out = {
        "agent": "p2-w08",
        "pod": "pod2_vrana",
        "subteam": "renyi_entropy",
        "gate_version": "2026-12-20-v6",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VART,
            "vartheta_Cbar7": VART_C,
            "theta_lower_lean": THETA_LOWER_LEAN,
            "strict_margin": STRICT_MARGIN,
        },
        "gate_graph_stats": graph_stats,
        "window": window,
        "candidates": candidates,
        "validity_witnesses": witnesses,
        "summary": {
            "formal_gate_passers": [cid for cid, r in candidates.items() if r["gate"]["formal_gate_passed"]],
            "surviving_valid_candidates": [],
            "failed_checks_by_candidate": {
                cid: [k for k, v in r["gate"].items() if k != "formal_gate_passed" and not v]
                for cid, r in candidates.items()
            },
            "smallest_validity_witness_for_power_covers": "C4 (4 vertices): alpha(C4)=2 > phi_p(C4)=4/2^p; at p=1.08 phi=1.892115293451",
            "p6_validity_witness_for_power_covers": "P6: alpha(P6)=3 > phi_p(P6)=2.999986190608 at p=1.08 and phi_q(P6)=2.999982580957 at q=13.2",
        },
    }
    text = json.dumps(out, indent=2, sort_keys=True)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
