#!/usr/bin/env python3
"""w5 Phase-2 exact certification of reflexive hom-density facts and counterexamples.

Definitions (from lead Phase-2 notes):
  t(F, H) = hom(F, H) / |V(H)|^{|V(F)|},  F loopless, H loopless or reflexive.
  A reflexive graph G^refl has adjacency matrix I + A_G (loops allowed).
  (G boxtimes H)^refl = G^refl x_cat H^refl (categorical/tensor product),
  so t(F, (G boxtimes H)^refl) = t(F, G^refl) * t(F, H^refl) exactly.

All counts in this script are exact integers / Fractions.  We certify:
  * t(K2, C5^refl)=3/5, t(K2,(C5^2)^refl)=9/25, t(K2,C7^refl)=3/7,
    t(K2,(C7^2)^refl)=9/49, and the edgeless formulas;
  * multiplicativity for F in {K2,K3,P3,C4} on products (C5,C5),(C5,C7),(C7,C7);
  * non-multiplicativity of complement hom densities: exact values 2/5 and 16/25
    for K2 on C5bar and (C5 boxtimes C5)bar; note the lead notes quoted 1/5 and
    8/25 = |E|/n^2 (half the hom density), conclusion unchanged;
  * utility failure of f=1/t(K2,G^refl): f(C5)=5/3<2=alpha(C5), f(C7)=7/3<3;
  * explicit exact monotonicity counterexample: G=K2 sulis K1 <=_c H=P3 but
    f(G)=9/5 > 9/7=f(H).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/hom_density_cert.py
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from itertools import product

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))


def cycle(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def complete(n):
    return np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64)


def edgeless(n):
    return np.zeros((n, n), dtype=np.int64)


def path(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def complement(A):
    n = A.shape[0]
    return ((1 - A - np.eye(n, dtype=np.int64)) > 0).astype(np.int64)


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A + np.eye(n, dtype=np.int64), B + np.eye(m, dtype=np.int64))
    M = (M > 0).astype(np.int64)
    return M - np.eye(n * m, dtype=np.int64)


def reflexive(A):
    return A + np.eye(A.shape[0], dtype=np.int64)


def hom_count_generic(F, H):
    """Exact hom(F,H) by backtracking; F loopless, H may have loops."""
    nF, nH = F.shape[0], H.shape[0]
    adjF = [set(np.flatnonzero(F[i]).tolist()) for i in range(nF)]
    adjH = [set(np.flatnonzero(H[i]).tolist()) for i in range(nH)]
    order = sorted(range(nF), key=lambda v: (-len(adjF[v]), v))
    assign = {}
    count = 0

    def bt(idx):
        nonlocal count
        if idx == nF:
            count += 1
            return
        v = order[idx]
        cand = set(range(nH))
        for u, w in assign.items():
            if v in adjF[u]:
                cand &= adjH[w]
                if not cand:
                    return
        for w in cand:
            assign[v] = w
            bt(idx + 1)
            del assign[v]

    bt(0)
    return count


def hom_count_large_reflexive(F, H_loop):
    """Exact count using formula for K2, K3, P3 and trace for cycles (.refl target)."""
    nF = F.shape[0]
    nH = H_loop.shape[0]
    deg = np.array([int(np.sum(H_loop[v])) - 1 for v in range(nH)])  # loopless degree
    m = sum(deg) // 2
    if nF == 2 and F[0, 1] == 1:  # K2
        return nH + 2 * m
    if nF == 3 and np.all(F + np.eye(3) > 0):  # K3
        # triples pairwise equal or adjacent: all equal n + exactly two vertices
        # 6 per edge + 6 per triangle
        A = H_loop - np.eye(nH, dtype=np.int64)
        tri = int(np.trace(A @ A @ A) // 6)
        return nH + 6 * m + 6 * tri
    if nF == 3 and F[0, 1] == 1 and F[1, 2] == 1 and F[0, 2] == 0:  # P3
        return int(sum((deg[v] + 1) ** 2 for v in range(nH)))
    # cycles via trace(H_loop^nF)
    if nF >= 3 and np.array_equal(F, cycle(nF)):
        P = np.eye(nH, dtype=object)
        B = H_loop.astype(object)
        for _ in range(nF):
            P = P @ B
        return int(sum(P[v, v] for v in range(nH)))
    return None


def t_value(F, H_loop, use_large_formula=False):
    nH = H_loop.shape[0]
    nF = F.shape[0]
    if use_large_formula:
        h = hom_count_large_reflexive(F, H_loop)
        if h is None:
            h = hom_count_generic(F, H_loop)
    else:
        h = hom_count_generic(F, H_loop)
    h = int(h)
    return Fraction(h, nH ** nF), h


def main():
    out = {"exact_tables": {}, "multiplicativity": {}, "complement_counterexample": {},
           "negative_monomial_counterexample": {}, "discrepancies": []}
    C5, C7 = cycle(5), cycle(7)
    C5sq, C7sq = strong_product(C5, C5), strong_product(C7, C7)
    graphs = {"C5": C5, "C5^2": C5sq, "C7": C7, "C7^2": C7sq,
              "K2": complete(2), "K3": complete(3), "Kbar2": edgeless(2), "Kbar3": edgeless(3)}
    Fs = {"K2": complete(2), "K3": complete(3), "P3": path(3), "C4": cycle(4)}
    # table t(F,G^refl) for all F, G
    for fn, F in Fs.items():
        out["exact_tables"][fn] = {}
        for gn, G in graphs.items():
            Hl = reflexive(G)
            val, hom = t_value(F, Hl, use_large_formula=True)
            out["exact_tables"][fn][gn] = {"hom": hom, "n": int(G.shape[0]), "t": str(val),
                                           "t_decimal": float(val)}
    # explicit checks of lead's values
    checks = {
        "t(K2,C5^refl)==3/5": out["exact_tables"]["K2"]["C5"]["t"] == "3/5",
        "t(K2,(C5^2)^refl)==9/25": out["exact_tables"]["K2"]["C5^2"]["t"] == "9/25",
        "t(K2,C7^refl)==3/7": out["exact_tables"]["K2"]["C7"]["t"] == "3/7",
        "t(K2,(C7^2)^refl)==9/49": out["exact_tables"]["K2"]["C7^2"]["t"] == "9/49",
    }
    assert all(checks.values()), checks
    out["lead_values_verified"] = checks

    # multiplicativity t(F,(G x H)^refl) = t(F,G^refl) t(F,H^refl)
    for fn, F in Fs.items():
        out["multiplicativity"][fn] = {}
        for g1, g2 in (("C5", "C5"), ("C5", "C7"), ("C7", "C7"), ("K2", "C5")):
            G1, G2 = graphs[g1], graphs[g2]
            # reflexive of strong product = Kronecker product of reflexive matrices
            Hprod = reflexive(strong_product(G1, G2))
            tprod, hprod = t_value(F, Hprod, use_large_formula=True)
            t1, _ = t_value(F, reflexive(G1), use_large_formula=True)
            t2, _ = t_value(F, reflexive(G2), use_large_formula=True)
            ok = tprod == t1 * t2
            out["multiplicativity"][fn][f"{g1}x{g2}"] = {
                "t_product": str(tprod), "t1_times_t2": str(t1 * t2), "equal": ok,
                "hom_product": hprod,
            }
            assert ok, (fn, g1, g2, tprod, t1 * t2)

    # complement hom densities nonmultiplicative: K2 -> C5bar vs (C5^2)bar
    C5bar = complement(C5)
    C5sqbar = complement(C5sq)
    t_bar_1, hom_bar_1 = t_value(complete(2), C5bar, use_large_formula=False)
    t_bar_2, hom_bar_2 = t_value(complete(2), C5sqbar, use_large_formula=False)
    # lead notes quoted |E|/n^2 (half of hom density for loopless targets)
    lead_half_1 = Fraction(int(C5bar.sum() // 2), 25)
    lead_half_2 = Fraction(int(C5sqbar.sum() // 2), 625)
    out["complement_counterexample"] = {
        "t(K2,C5bar)": str(t_bar_1), "hom_K2_C5bar": hom_bar_1,
        "t(K2,(C5^2)bar)": str(t_bar_2), "hom_K2_C5sqbar": hom_bar_2,
        "product_of_squares": str(t_bar_1 * t_bar_1),
        "multiplicative_expected": str(t_bar_1 * t_bar_1),
        "nonmultiplicative_gap": str(t_bar_2 - t_bar_1 * t_bar_1),
        "multiplicative": t_bar_2 == t_bar_1 * t_bar_1,
        "lead_quoted_values": {"C5bar": "0.2 = 1/5", "(C5^2)bar": "0.32 = 8/25"},
        "edge_density_values": {"C5bar": str(lead_half_1), "(C5^2)bar": str(lead_half_2)},
        "note": ("t(K2,H)=hom(K2,H)/n^2 = 2|E(H)|/n^2 for loopless H; the lead notes' "
                 "0.2 and 0.32 are |E|/n^2 = half the hom density.  The correct hom "
                 "densities are 2/5 and 16/25; 16/25 != (2/5)^2=4/25.  Nonmultiplicativity "
                 "conclusion unchanged; only the normalization factor 2 is off."),
    }
    assert t_bar_1 == Fraction(2, 5) and t_bar_2 == Fraction(16, 25)
    out["discrepancies"].append(
        "Lead Phase-2 notes complement hom-density example: quoted 0.2 and 0.32 are edge densities |E|/n^2; "
        "hom densities t(K2,H)=2|E|/n^2 are 2/5 and 16/25 (still nonmultiplicative: 16/25 != 4/25).")

    # negative exponent monomial f=1/t(K2,G^refl)
    fvals = {}
    for gn in ("C5", "C7", "K2", "K3", "Kbar2", "Kbar3", "C5^2", "C7^2"):
        G = graphs[gn]
        tval = out["exact_tables"]["K2"][gn]["t"]
        fvals[gn] = str(Fraction(1) / Fraction(tval))
    # validity failure on C5 and C7
    f_C5 = Fraction(1) / Fraction(out["exact_tables"]["K2"]["C5"]["t"])
    f_C7 = Fraction(1) / Fraction(out["exact_tables"]["K2"]["C7"]["t"])
    # monotonicity counterexample: G = K2 disjoint union K1, H = P3
    G = np.zeros((3, 3), dtype=np.int64)
    G[0, 1] = G[1, 0] = 1  # edge 0-1; vertex2 isolated
    H = path(3)
    tG, _ = t_value(complete(2), reflexive(G), use_large_formula=False)
    tH, _ = t_value(complete(2), reflexive(H), use_large_formula=False)
    fG, fH = Fraction(1) / tG, Fraction(1) / tH
    # cohom G<=H iff hom(Gbar -> Hbar); Gbar=P3(center 2), Hbar=K2{0,2}+isolated1
    # exhibit map 0->0, 1->0, 2->2
    Gbar = complement(G)
    Hbar = complement(H)
    phi = [0, 0, 2]
    ok_map = True
    for a in range(3):
        for b in range(a + 1, 3):
            if Gbar[a, b] == 1:
                if phi[a] == phi[b] or Hbar[phi[a], phi[b]] != 1:
                    ok_map = False
    out["negative_monomial_counterexample"] = {
        "function": "f(G)=1/t(K2,G^refl)=n^2/(n+2|E(G)|)",
        "values": fvals,
        "validity": {"f(C5)": str(f_C5), "alpha(C5)": 2, "fails_C5": f_C5 < 2,
                     "f(C7)": str(f_C7), "alpha(C7)": 3, "fails_C7": f_C7 < 3},
        "monotonicity_counterexample": {
            "G": "K2 disjoint_union K1", "H": "P3",
            "t_G": str(tG), "t_H": str(tH),
            "f_G": str(fG), "f_H": str(fH),
            "cohom_G_le_H_map_Gbar_to_Hbar": phi,
            "cohom_map_valid": ok_map,
            "monotone_violation": ok_map and fG > fH,
            "note": "f(G)=9/5 > 9/7=f(H) although G<=_c H; also f(G)=9/5<2=alpha(G).",
        },
    }
    assert ok_map and fG > fH and fG < 2
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "hom_density_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("hom_density_cert PASS")
    for fn in Fs:
        print(fn, {g: out["exact_tables"][fn][g]["t"] for g in graphs})
    print("complement K2:", out["complement_counterexample"]["t(K2,C5bar)"],
          out["complement_counterexample"]["t(K2,(C5^2)bar)"])
    print("f=1/t(K2,.): C5", f_C5, "C7", f_C7, "monotone violation fG,fH", fG, fH)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
