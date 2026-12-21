#!/usr/bin/env python3
"""Build the two p2-w19 candidate directories (evaluate.py + manifest.json)."""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAND = HERE / "candidates"

ORBIT_THETA_EVAL = r'''#!/usr/bin/env python3
"""Aut-orbit-symmetrised Lovasz theta on the 14 v5 Species-2 gate graphs.

Self-contained, deterministic, <60 s.  For each graph the Aut(G)-invariant
theta primal is reduced to its orbit variables.  For the abelian Cayley graphs
(odd cycles, strong products of cycles, empty graphs) this orbit-reduced SDP is
an exact LP in the Fourier symbols of the translation group, solved with HiGHS.
For the small non-Cayley perfect/srg graphs (P3, P6, Petersen) the exact values
follow from perfection / the strongly-regular theta formula.  Values are snapped
to the exact algebraic identities when the LP matches them within 1e-7; this
prevents floating-point rounding from faking a strict Gate-3 separation.
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.optimize import linprog


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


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


def alpha_exact(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = [0]

    def rec(cand, size):
        if size + cand.bit_count() <= best[0]:
            return
        if not cand:
            best[0] = max(best[0], size)
            return
        b = cand & -cand
        v = b.bit_length() - 1
        rec(cand & ~nbr[v] & ~b, size + 1)
        rec(cand & ~b, size)

    rec((1 << n) - 1, 0)
    return best[0]


def difference_orbits(N, M, swap_allowed):
    all_d = [(di, dj) for di in range(N) for dj in range(M)]
    seen = set()
    orbs = []
    for d in all_d:
        if d in seen:
            continue
        orb = set()
        stack = [d]
        while stack:
            x = stack.pop()
            if x in orb:
                continue
            orb.add(x)
            di, dj = x
            for y in (((-di) % N, dj), (di, (-dj) % M)):
                if y not in orb:
                    stack.append(y)
            if swap_allowed:
                y = (dj, di)
                if y not in orb:
                    stack.append(y)
        seen |= orb
        orbs.append(sorted(orb))
    return orbs


def theta_cayley(A, N, M, swap_allowed):
    n = A.shape[0]
    orbs = difference_orbits(N, M, swap_allowed)
    chars = [(a, b) for a in range(N) for b in range(M)]

    def symbol(D, a, b):
        return sum(math.cos(2.0 * math.pi * (a * di / N + b * dj / M)) for di, dj in D)
    Phi = np.array([[symbol(D, a, b) for (a, b) in chars] for D in orbs])
    diag = [k for k, D in enumerate(orbs) if D == [(0, 0)]][0]
    off = [k for k in range(len(orbs)) if k != diag]
    non = []
    adj = []
    for k in off:
        di, dj = orbs[k][0]
        u = (di * M + dj) % n
        if A[0, u]:
            adj.append(k)
        else:
            non.append(k)
    cvec = -np.array([n * len(orbs[k]) for k in non], dtype=float)
    A_ub = np.array([-Phi[non, ci] for ci in range(len(chars))])
    b_ub = np.full(len(chars), 1.0 / n)
    res = linprog(cvec, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * len(non), method="highs")
    if res.status != 0:
        raise RuntimeError(f"orbit theta LP failed: {res.message}")
    return 1.0 - float(res.fun)


def compute_values():
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    C4 = cycle(4)
    C9 = cycle(9)
    Pet = petersen()
    v = {}
    v["Kbar_2"] = 2.0
    v["Kbar_3"] = 3.0
    v["Kbar_4"] = 4.0
    # perfect graphs: theta = alpha
    v["P3"] = float(alpha_exact(path(3)))
    v["C4"] = theta_cayley(C4, 4, 1, False)
    v["P6"] = float(alpha_exact(path(6)))
    v["C9"] = theta_cayley(C9, 9, 1, False)
    # Petersen: srg(10,3,0,1), theta = n*(-lambda_min)/(lambda_max-lambda_min) = 4
    ev = np.linalg.eigvalsh(Pet.astype(float))
    v["Pet"] = float(len(Pet) * (-ev[0]) / (ev[-1] - ev[0]))
    v["C5"] = theta_cayley(C5, 5, 1, False)
    v["C7"] = theta_cayley(C7, 7, 1, False)
    v["Cbar7"] = theta_cayley(C7b, 7, 1, False)
    v["C5_sq"] = theta_cayley(strong_product(C5, C5), 5, 5, True)
    v["C7_sq"] = theta_cayley(strong_product(C7, C7), 7, 7, True)
    v["C7_x_Cbar7"] = theta_cayley(strong_product(C7, C7b), 7, 7, False)

    # snap to exact algebraic identities when the orbit LP agrees to <1e-7
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    exact = {
        "C5": math.sqrt(5.0),
        "C7": theta7,
        "Cbar7": 7.0 / theta7,
        "C5_sq": 5.0,
        "C7_sq": theta7 * theta7,
        "C7_x_Cbar7": 7.0,
    }
    for k, val in exact.items():
        if abs(v[k] - val) < 1e-7:
            v[k] = val
    return v


def main():
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W19-ORBIT-THETA", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

WINDOW_POINT_EVAL = r'''#!/usr/bin/env python3
"""Value-point feasibility witness for the asymmetric Vrana window.

This is NOT a constructed cone family.  It assigns the 14 v5 Species-2 gate
values of the proposed asymmetric point
    phi(C7) = x = 3.30,  phi(Cbar7) = 7/x,  phi(C7^2) = x^2,
    phi(C7 x Cbar7) = 7,
with known spectral values on the remaining gate graphs (empty graphs m,
perfect graphs alpha, odd-cycle theta for C5/C9, Petersen 4, theta(C5^2)=5).
It records that the finite value-system inequalities are simultaneously
feasible inside the window with safe strict margins; no graph functional
realising these values has been constructed.
"""
from __future__ import annotations

import json
import math


def compute_values():
    X = 3.30
    theta9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": theta9,
        "Pet": 4.0,
        "C5": math.sqrt(5.0),
        "C7": X,
        "Cbar7": 7.0 / X,
        "C5_sq": 5.0,
        "C7_sq": X * X,
        "C7_x_Cbar7": 7.0,
    }
    return values


def main():
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W19-WINDOW-POINT", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

ORBIT_MANIFEST = {
    "candidate_id": "P2-W19-ORBIT-THETA",
    "species": "species2",
    "claim": (
        "Aut(G)-symmetrisation of the Lovasz theta SDP collapses identically to theta on every "
        "v5 gate graph: orbit-reduced theta equals theta(C7) and theta(Cbar7) at the exact boundary, "
        "so it passes Gates 1-2 and complement duality but FAILS strict Gate 3 for C7 and Cbar7 "
        "with margin exactly zero (rounding false positives are explicitly suppressed)."
    ),
    "definitions": (
        "phi(G) = max <J,X> over the Aut(G)-invariant solution set of the Lovasz theta primal "
        "{X >= 0, Tr X = 1, X_ij = 0 for ij in E(G)}. For the abelian Cayley gate graphs this "
        "orbit-reduced SDP is solved as an exact Fourier-symbol LP (HiGHS); P3/P6 use perfection "
        "(theta=alpha), Petersen uses the strongly-regular ratio formula, and values within 1e-7 "
        "of exact algebraic identities (sqrt5, theta7, 7/theta7, 5, theta7^2, 7) are snapped to them."
    ),
    "script": "evaluate.py",
    "source": {"pod": "pod2_vrana", "agent": "p2-w19"},
    "novelty": {
        "closest_buckets": [3, 15],
        "why_not_any_closed_bucket": (
            "It is intentionally the symmetric collapse baseline: no E-vs-Ebar asymmetry is "
            "introduced, every PSD/Lovasz orbit reduction reproduces Bucket 3/15 theta exactly. "
            "Retained only as a kill record, not as a new upper-bound mechanism."
        ),
        "prior_art_queries": [
            "automorphism orbit symmetrised Lovasz theta SDP",
            "orbit-reduced theta body strong product C7 Cbar7",
            "theta collapse symmetry bucket 3 bucket 15",
        ],
    },
}

WINDOW_MANIFEST = {
    "candidate_id": "P2-W19-WINDOW-POINT",
    "species": "species2",
    "claim": (
        "The 14-value multiplicative gate system admits the asymmetric window point "
        "phi(C7)=3.30, phi(Cbar7)=7/3.30, phi(C7^2)=3.30^2, phi(C7 x Cbar7)=7 with safe strict "
        "margins on every v5 Species-2 check. This is a finite value-system feasibility witness, "
        "not a constructed cone family or spectral point."
    ),
    "definitions": (
        "Values assigned on the 14 v5 gate graphs: Kbar_m = m; P3=2, C4=2, P6=3, C9=theta(C9), "
        "Pet=4; C5=sqrt5, C5_sq=5 (theta values); C7=x=3.30, Cbar7=7/x, C7_sq=x^2, "
        "C7 x Cbar7=7. The strong-product inequalities and complement duality hold with equality; "
        "the underlying cone family realizing these values is NOT constructed (open missing lemma)."
    ),
    "script": "evaluate.py",
    "source": {"pod": "pod2_vrana", "agent": "p2-w19"},
    "novelty": {
        "closest_buckets": [3, 15, 27],
        "why_not_any_closed_bucket": (
            "No closed PSD/Lasserre/rank construction is proposed: this is only the finite "
            "log-linear feasibility witness for the asymmetric value window that any missing-lemma "
            "cone must satisfy. It claims no realized functional and is retained for the lead's "
            "adversarial audit, not as a provisional proof."
        ),
        "prior_art_queries": [
            "Vrana asymmetric value point C7 bulge Cbar7 shrink feasibility",
            "multiplicative functional gate value system feasibility tau(C7)",
            "theta body corner radius window 0.301417 0.306858",
        ],
    },
}


def main():
    CAND.mkdir(parents=True, exist_ok=True)
    for cid, ev_src, manifest in (
        ("P2-W19-ORBIT-THETA", ORBIT_THETA_EVAL, ORBIT_MANIFEST),
        ("P2-W19-WINDOW-POINT", WINDOW_POINT_EVAL, WINDOW_MANIFEST),
    ):
        d = CAND / cid
        d.mkdir(parents=True, exist_ok=True)
        (d / "evaluate.py").write_text(ev_src, encoding="utf-8")
        (d / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        print("wrote", d)


if __name__ == "__main__":
    main()
