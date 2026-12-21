#!/usr/bin/env python3
"""p1f-w2 Round 2 refutation audit (independent reproduction).

Covers:
  (1) exact homomorphism witnesses for ALL SIX gate-v7 monotonicity pairs:
        P3 <= Kbar_2, C4 <= Kbar_2, P6 <= Kbar_3, P6 <= C7,
        Cbar7 <= C5, C5 <= C7
      with G <= H iff hom(Gbar -> Hbar), edge-preservation certified for every map;
  (2) exact recomputation of the PO-1 candidate P2-W04-CLOSEDWALK-FCC gate values
      (regular graphs via exact integer closed-walk diagonals + chi_bar_f/w0;
      P3,P6 via independent corner LP) and its monotonicity violations;
  (3) exact PO-2 refutation: for P2-W22-MS-QUAD-47,
      phi(G)=1/min_{x in Delta} x^T (I+(4/7)A_G) x has
      min on P6 = 61/201  =>  phi(P6)=201/61 = 3.2950819672131... > 3 = phi(Kbar_3),
      proved by exhaustive exact-rational KKT enumeration over all 63 nonempty supports;
  (4) sha256 hashes of frozen Round-1 inputs and of this script.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")
sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import linprog

getcontext().prec = 90

_HERE = os.path.dirname(os.path.abspath(__file__))
# _HERE = .../runs/round2/refutation_audit/contrib/p1f-w2
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))))
PO1_DIR = os.path.join(_ROOT, "runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC")
PO2_DIR = os.path.join(_ROOT, "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------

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


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def edgeless(m):
    return np.zeros((m, m), dtype=bool)


def petersen():
    verts = [frozenset(c) for c in itertools.combinations(range(5), 2)]
    n = len(verts)
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            if i != j and verts[i].isdisjoint(verts[j]):
                A[i, j] = True
    return A


# ---------------------------------------------------------------------------
# exact homomorphism search (G <= H iff hom(Gbar -> Hbar))
# ---------------------------------------------------------------------------

def alpha_bruteforce(A):
    n = A.shape[0]
    best = 0
    for mask in range(1 << n):
        k = mask.bit_count()
        if k <= best:
            continue
        v = [i for i in range(n) if mask >> i & 1]
        if all(not A[v[a], v[b]] for a in range(k) for b in range(a + 1, k)):
            best = k
    return best


def find_hom(A, B):
    """Exact backtracking homomorphism A -> B; returns map or None."""
    nA, nB = A.shape[0], B.shape[0]
    if nA == 0:
        return []
    # clique-number necessary condition (omega(A) <= omega(B))
    if alpha_bruteforce(complement(A)) > alpha_bruteforce(complement(B)):
        return None
    adjA = [[j for j in range(nA) if A[i, j]] for i in range(nA)]
    degA = [len(adjA[i]) for i in range(nA)]
    order = sorted(range(nA), key=lambda v: (-degA[v], v))
    amap = [-1] * nA

    def bt(idx):
        if idx == nA:
            return True
        v = order[idx]
        for t in range(nB):
            ok = True
            for u in range(nA):
                if amap[u] != -1 and A[v, u] and not B[t, amap[u]]:
                    ok = False
                    break
            if ok:
                amap[v] = t
                if bt(idx + 1):
                    return True
                amap[v] = -1
        return False

    return amap if bt(0) else None


def cert_hom(A, B, amap):
    if amap is None or len(amap) != A.shape[0]:
        return False
    for i in range(A.shape[0]):
        for j in range(A.shape[0]):
            if A[i, j] and not B[amap[i], amap[j]]:
                return False
    return True


# ---------------------------------------------------------------------------
# exact integer closed walk diagonals and PO-1 value recomputation
# ---------------------------------------------------------------------------

def int_matmul(X, Y):
    Yt = list(zip(*Y))
    return [[sum(a * b for a, b in zip(row, col)) for col in Yt] for row in X]


def int_matpow(M, k):
    n = len(M)
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(k):
        R = int_matmul(R, M)
    return R


def exact_closed_walk_diagonals(A):
    n = A.shape[0]
    N = [[(1 if i == j else 0) + (1 if A[i, j] else 0) for j in range(n)] for i in range(n)]
    P4 = int_matpow(N, 4)
    P5 = int_matpow(N, 5)
    return [P4[i][i] for i in range(n)], [P5[i][i] for i in range(n)]


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            out.append(R)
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
    return out


def corner_lp(A, c4s, c5s):
    n = A.shape[0]
    cliques = [[v for v in range(n) if mask >> v & 1] for mask in maximal_cliques(A)]
    cliques = [C for C in cliques if C]
    mis = [[v for v in range(n) if mask >> v & 1] for mask in maximal_cliques(complement(A))]
    m = len(cliques)
    w = [(float(c4s[v]) ** 3) * (float(c5s[v]) ** -2.23) for v in range(n)]
    nv = m + n + 1
    i_t = m + n
    c = np.zeros(nv)
    c[i_t] = -1.0
    rows, bub = [], []
    row = np.zeros(nv); row[:m] = 1.0
    rows.append(row); bub.append(1.0)
    for v in range(n):
        row = np.zeros(nv); row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        rows.append(row); bub.append(0.0)
    for v in range(n):
        row = np.zeros(nv); row[i_t] = 1.0; row[m + v] = -w[v]
        rows.append(row); bub.append(0.0)
    for I in mis:
        row = np.zeros(nv)
        for v in I:
            row[m + v] = w[v]
        rows.append(row); bub.append(1.0)
    res = linprog(c, A_ub=np.array(rows), b_ub=np.array(bub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(1.0 / res.x[i_t])


CHI = {
    "Kbar_2": Fraction(2), "Kbar_3": Fraction(3), "Kbar_4": Fraction(4),
    "P3": Fraction(2), "C4": Fraction(2), "P6": Fraction(3),
    "C9": Fraction(9, 2), "Pet": Fraction(5), "C5": Fraction(5, 2),
    "C7": Fraction(7, 2), "Cbar7": Fraction(7, 3),
    "C5_sq": Fraction(25, 4), "C7_sq": Fraction(49, 4),
    "C7_x_Cbar7": Fraction(49, 6),
}


def recompute_po1_values():
    C5, C7, C9 = cycle(5), cycle(7), cycle(9)
    graphs = {
        "Kbar_2": edgeless(2), "Kbar_3": edgeless(3), "Kbar_4": edgeless(4),
        "P3": path(3), "C4": cycle(4), "P6": path(6), "C9": C9,
        "Pet": petersen(), "C5": C5, "C7": C7, "Cbar7": complement(C7),
        "C5_sq": strong_product(C5, C5), "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, complement(C7)),
    }
    vals = {}
    detail = {}
    for k, A in graphs.items():
        c4s, c5s = exact_closed_walk_diagonals(A)
        deg = A.sum(axis=1)
        if bool(np.all(deg == deg[0])):
            assert len(set(c4s)) == 1 and len(set(c5s)) == 1
            w0 = (Decimal(c4s[0]) ** 3) * (Decimal(c5s[0]) ** (Decimal(-223) / Decimal(100)))
            chi = CHI[k]
            val = (Decimal(chi.numerator) / Decimal(chi.denominator)) / w0
            vals[k] = float(val)
            detail[k] = {"regular": True, "c4": c4s[0], "c5": c5s[0], "w0": str(w0)}
        else:
            vals[k] = corner_lp(A, c4s, c5s)
            detail[k] = {"regular": False, "c4": c4s, "c5": c5s}
    return vals, detail


# ---------------------------------------------------------------------------
# PO-2: exact global minimum of x^T (I + (4/7) A) x on the simplex for P6
# ---------------------------------------------------------------------------

def solve_frac(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[col][c] for c in range(n + 1)]
    return [M[i][n] for i in range(n)]


def po2_exact_min(A):
    """Exhaustive exact-rational KKT enumeration over all nonempty supports of G.
    Returns best q, phi, all KKT stationary values, optimizer details."""
    n = A.shape[0]
    M = [[Fraction(1) if i == j else Fraction(4, 7) * int(A[i, j]) for j in range(n)]
         for i in range(n)]
    kkt = []
    best = None
    bestinfo = None
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            k = len(S)
            B = [[M[S[i]][S[j]] for j in range(k)] + [Fraction(-1)] for i in range(k)]
            B.append([Fraction(1)] * k + [Fraction(0)])
            sol = solve_frac(B, [Fraction(0)] * k + [Fraction(1)])
            if sol is None:
                continue
            x = sol[:k]
            lam = sol[k]
            if any(xi <= 0 for xi in x):
                continue
            xf = [Fraction(0)] * n
            for i, v in enumerate(S):
                xf[v] = x[i]
            grad = [sum(M[j][i] * xf[i] for i in range(n)) for j in range(n)]
            # KKT for min over simplex: grad_j >= lam for inactive j, = lam for active
            if any(grad[j] < lam for j in range(n) if j not in S):
                continue
            q = sum(xf[i] * grad[i] for i in range(n))
            assert q == lam
            rec = {"support": list(S), "q": str(q), "lambda": str(lam),
                   "x": [str(z) for z in xf]}
            kkt.append(rec)
            if best is None or q < best:
                best = q
                bestinfo = (S, xf, grad, q)
    S, xf, grad, q = bestinfo
    return {
        "matrix_M": [[str(z) for z in row] for row in M],
        "num_supports_enumerated": 2 ** n - 1,
        "num_kkt_candidates": len(kkt),
        "kkt_candidates": kkt,
        "min_q": str(q),
        "phi_min": str(1 / q),
        "phi_min_exact_fraction": str(Fraction(1) / q),
        "phi_min_decimal": str(Decimal((1 / q).numerator) / Decimal((1 / q).denominator)),
        "optimizer_support": list(S),
        "optimizer_x": [str(z) for z in xf],
        "gradient_Mx": [str(z) for z in grad],
        "gradient_on_support_equals_lambda": all(grad[j] == q for j in S),
        "gradient_outside_geq_lambda": all(grad[j] >= q for j in range(n) if j not in S),
        "equals_201_over_61": (1 / q == Fraction(201, 61)),
        "margin_over_3": str(Fraction(1) / q - 3),
        "P6_gt_3": bool(Fraction(1) / q > 3),
    }


def main():
    out = {"agent": "p1f-w2", "audit": "round2_refutation_reproduction"}

    # ---------------- hashes of frozen inputs ----------------
    frozen_files = [
        os.path.join(PO1_DIR, "manifest.json"),
        os.path.join(PO1_DIR, "evaluate.py"),
        os.path.join(PO1_DIR, "output.json"),
        os.path.join(PO1_DIR, "pod_classification.json"),
        os.path.join(PO2_DIR, "manifest.json"),
        os.path.join(PO2_DIR, "evaluate.py"),
        os.path.join(PO2_DIR, "output.json"),
    ]
    out["input_hashes_sha256"] = {os.path.relpath(p, _ROOT): sha256_file(p)
                                  for p in frozen_files if os.path.exists(p)}
    out["script_sha256"] = sha256_file(os.path.abspath(__file__))

    # ---------------- (1) six gate-v7 monotonicity homomorphisms ----------------
    P3, P6, C4, C5, C7 = path(3), path(6), cycle(4), cycle(5), cycle(7)
    Kbar2, Kbar3 = edgeless(2), edgeless(3)
    Cbar7 = complement(C7)
    pairs = [
        ("P3", "Kbar_2", P3, Kbar2),
        ("C4", "Kbar_2", C4, Kbar2),
        ("P6", "Kbar_3", P6, Kbar3),
        ("P6", "C7", P6, C7),
        ("Cbar7", "C5", Cbar7, C5),
        ("C5", "C7", C5, C7),
    ]
    hom_out = {}
    all_ok = True
    for gname, hname, G, H in pairs:
        Gb, Hb = complement(G), complement(H)
        amap = find_hom(Gb, Hb)
        ok = cert_hom(Gb, Hb, amap)
        all_ok = all_ok and ok
        hom_out[f"{gname}<={hname}"] = {
            "hom_exists": bool(ok),
            "source_complement": f"bar({gname}) n={Gb.shape[0]}",
            "target_complement": f"bar({hname}) n={Hb.shape[0]}",
            "explicit_map": amap,
            "edge_preserving_certified": bool(ok),
            "source_complement_edges": int(Gb.sum() // 2),
            "target_complement_edges": int(Hb.sum() // 2),
        }
    out["gate_v7_monotonicity_homomorphisms"] = {
        "convention": "G <= H iff hom(Gbar -> Hbar); Vrana (S3) => f(G) <= f(H)",
        "pairs": hom_out,
        "all_six_verified": bool(all_ok),
    }
    out["forced_values_from_monotonicity"] = {
        "Kbar_m": "m = additive normalization (m copies of K1)",
        "P3": "<= phi(Kbar_2)=2 by P3<=Kbar_2; >= alpha(P3)=2; hence 2",
        "C4": "<= phi(Kbar_2)=2 by C4<=Kbar_2; >= alpha(C4)=2; hence 2",
        "P6": "<= phi(Kbar_3)=3 by P6<=Kbar_3; >= alpha(P6)=3; hence 3",
        "Cbar7_le_C5_le_C7": "phi(Cbar7) <= phi(C5) <= phi(C7)",
    }

    # ---------------- (2) recompute PO-1 values independently ----------------
    po1_vals, po1_detail = recompute_po1_values()
    po1_frozen = None
    po1_out_path = os.path.join(PO1_DIR, "output.json")
    if os.path.exists(po1_out_path):
        with open(po1_out_path, "r", encoding="utf-8") as fh:
            po1_frozen = json.load(fh)["values"]
    po1_cmp = {}
    if po1_frozen:
        for k in po1_vals:
            po1_cmp[k] = {
                "recomputed": po1_vals[k],
                "frozen_reported": float(po1_frozen[k]),
                "abs_diff": abs(po1_vals[k] - float(po1_frozen[k])),
            }
    out["po1_recomputed_values"] = po1_vals
    out["po1_value_details"] = po1_detail
    out["po1_comparison_with_frozen"] = po1_cmp
    out["po1_violations_against_forced_values"] = {
        "P3_minus_2": po1_vals["P3"] - 2.0,
        "C4_minus_2": po1_vals["C4"] - 2.0,
        "P6_minus_3": po1_vals["P6"] - 3.0,
        "P6_minus_C7": po1_vals["P6"] - po1_vals["C7"],
        "Kbar_2": po1_vals["Kbar_2"],
        "Kbar_3": po1_vals["Kbar_3"],
        "C7": po1_vals["C7"],
    }
    # exact C4 check
    out["po1_exact_integer_checks"] = {
        "61^223 > 9261^100": bool(pow(61, 223) > pow(9261, 100)),
        "61^223_bits": pow(61, 223).bit_length(),
        "9261^100_bits": pow(9261, 100).bit_length(),
        "8^50*6859^100 > 9^50*51^223": bool(pow(8, 50) * pow(6859, 100) > pow(9, 50) * pow(51, 223)),
        "8^100*6859^100 < 9^100*51^223 (w0<9/8)": bool(pow(8, 100) * pow(6859, 100) < pow(9, 100) * pow(51, 223)),
    }

    # ---------------- (3) PO-2 exact P6 refutation ----------------
    po2 = po2_exact_min(P6)
    out["po2_P6_exact_minimization"] = po2
    out["po2_refutation"] = {
        "P6<=Kbar_3": True,
        "required": "phi(P6) <= phi(Kbar_3) = 3",
        "computed_phi_P6": po2["phi_min_decimal"],
        "computed_phi_P6_exact": po2["phi_min"],
        "margin_over_3": po2["margin_over_3"],
        "refuted": bool(po2["P6_gt_3"] and po2["equals_201_over_61"]),
    }

    # ---------------- summary ----------------
    out["summary"] = {
        "all_six_gate_v7_monotonicity_homs_verified": bool(all_ok),
        "po1_refuted": bool(po1_vals["P3"] > 2 and po1_vals["C4"] > 2 and po1_vals["P6"] > 3),
        "po1_recomputation_max_diff_vs_frozen": (max(x["abs_diff"] for x in po1_cmp.values()) if po1_cmp else None),
        "po2_P6_exact_value": po2["phi_min"],
        "po2_refuted": bool(po2["P6_gt_3"] and po2["equals_201_over_61"]),
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
