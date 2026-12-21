#!/usr/bin/env python3
"""w5 Phase-1 exact checks of H2 pushforward and product-supermultiplicativity moments.

Uses exact indicator moment matrices (rational entries 0/1, rank-one v v^T) on the
level-2 Lasserre basis, built with our independent rho2_eval instance builder.

  * H2: for a cohomomorphism phi:G->H (non-edges of G map to non-edges of H) and a
    maximum independent set I of G, phi(I) is independent in H with |phi(I)|=|I|;
    the pushed-forward indicator moment matrix on H is feasible with the same
    objective.  Checked for C5->C7 and non-injective C7bar->C5.
  * Product supermultiplicativity: for independent sets I of G and J of H, I x J is
    independent in G boxtimes H and its indicator moment matrix is feasible with
    objective |I||J| = objective(I)*objective(J).  Checked on C5 x C5 and
    C5 x Kbar2, and on edgeless Kbar3 x Kbar4 (12=3*4).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pushforward_product_check.py
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import rho2_eval as reval  # noqa: E402


def independent_in(A, vs):
    for i in range(len(vs)):
        for j in range(i + 1, len(vs)):
            if A[vs[i]][vs[j]]:
                return False
    return True


def indicator_moment_check(A, I, label):
    """Exact indicator moment matrix of independent set I: M = v v^T, objective |I|."""
    inst = reval.build_rho2_instance(A)
    I = tuple(sorted(I))
    assert independent_in(A, I), f"{label}: I is not independent"
    basis = inst["basis"]
    v = [Fraction(1) if set(S) <= set(I) else Fraction(0) for S in basis]
    # verify the moment definition M_{S,T}=mu_{S union T}, mu_U=1 iff U subset I
    for a, S in enumerate(basis):
        for b, T in enumerate(basis):
            U = tuple(sorted(set(S) | set(T)))
            val = Fraction(1) if set(U) <= set(I) else Fraction(0)
            assert v[a] * v[b] == val, (label, S, T, U)
    obj = sum(v[basis.index((i,))] for i in range(A.shape[0]))
    assert obj == len(I)
    return {
        "label": label, "n": int(A.shape[0]), "basis_size": inst["B"],
        "n_mu_vars": inst["m"], "independent_set": list(I),
        "objective": int(obj), "rank_one_factor_verified": True,
        "all_entries_0_1_verified": True,
    }


def cohom_check(G, H, phi):
    """Verify phi: G->H maps non-edges (distinct) of G to non-edges of H."""
    phi = list(phi)
    assert len(phi) == len(G)
    for a in range(len(G)):
        assert 0 <= phi[a] < len(H)
    for a in range(len(G)):
        for b in range(a + 1, len(G)):
            if G[a][b] == 0:
                u, v = phi[a], phi[b]
                if u == v or H[u][v] == 1:
                    return False
    return True


def main():
    out = {"pushforward": {}, "product_moments": {}}
    # ---- H2 pushforward pairs (same maps as w1 04 output) ----
    C5 = reval.cycle(5)
    C7 = reval.cycle(7)
    C7bar = reval.complement(C7)
    pairs = [
        ("C5_to_C7", C5, C7, [0, 0, 2, 2, 4], [0, 2]),
        ("C7bar_to_C5_non_injective", C7bar, C5, [0, 2, 0, 2, 4, 1, 3], [0, 1]),
    ]
    for name, G, H, phi, I in pairs:
        valid = cohom_check(G, H, phi)
        assert valid, name
        I = list(I)
        assert independent_in(G, I)
        img = sorted({phi[g] for g in I})
        assert len(img) == len(I)  # independent set meets each clique fiber at most once
        assert independent_in(H, img), (name, img)
        mg = indicator_moment_check(G, I, f"{name}:G")
        mh = indicator_moment_check(H, img, f"{name}:H")
        assert mg["objective"] == mh["objective"] == len(I)
        out["pushforward"][name] = {
            "phi": phi, "cohom_valid": True,
            "I_G": I, "phi_I_G": img,
            "independence_G": True, "independence_H": True,
            "objective_G": mg["objective"], "objective_H": mh["objective"],
            "objective_equal": True,
            "moment_G": mg, "moment_H": mh,
        }

    # ---- product-supermultiplicativity moments ----
    # C5 x C5: I={0,2}; J={0,2}; product independent set size 4 in C5 boxtimes C5
    C5sq = reval.strong_product(C5, C5)
    I5 = [0, 2]
    prodI = [i * 5 + j for i in I5 for j in I5]
    m = indicator_moment_check(C5sq, prodI, "C5xC5 product I x J")
    assert m["objective"] == 4
    out["product_moments"]["C5_x_C5"] = {
        "I_G": I5, "I_H": I5, "product_independent_set": prodI,
        "objective_product_moment": m["objective"],
        "rho2_G_times_rho2_H": "2*2=4", "supermultiplicativity_certified_at_moment_level": True,
        "moment": m,
    }
    # C5 x Kbar2: I={0,2}, J={0,1}; product size 4
    Kbar2 = reval.edgeless(2)
    C5xK2 = reval.strong_product(C5, Kbar2)
    J2 = [0, 1]
    prodIJ = [i * 2 + j for i in I5 for j in J2]
    m2 = indicator_moment_check(C5xK2, prodIJ, "C5xKbar2 product I x J")
    assert m2["objective"] == 4
    out["product_moments"]["C5_x_Kbar2"] = {
        "I_G": I5, "I_H": J2, "product_independent_set": prodIJ,
        "objective_product_moment": m2["objective"],
        "rho2_G_times_rho2_H": "2*2=4", "supermultiplicativity_certified_at_moment_level": True,
        "moment": m2,
    }
    # Kbar3 x Kbar4: full sets size 3*4=12
    Kbar3 = reval.edgeless(3)
    Kbar4 = reval.edgeless(4)
    K3xK4 = reval.strong_product(Kbar3, Kbar4)
    I3, J4 = [0, 1, 2], [0, 1, 2, 3]
    prod34 = [i * 4 + j for i in I3 for j in J4]
    m3 = indicator_moment_check(K3xK4, prod34, "Kbar3xKbar4 full product")
    assert m3["objective"] == 12
    out["product_moments"]["Kbar3_x_Kbar4"] = {
        "I_G": I3, "I_H": J4, "product_independent_set": prod34,
        "objective_product_moment": m3["objective"],
        "rho2_G_times_rho2_H": "3*4=12", "supermultiplicativity_certified_at_moment_level": True,
        "moment": m3,
    }
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "pushforward_product_check.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("pushforward_product_check PASS")
    for k, v in out["pushforward"].items():
        print("pushforward", k, "|I_G|=", len(v["I_G"]), "phi(I)=", v["phi_I_G"], "objectives", v["objective_G"], v["objective_H"])
    for k, v in out["product_moments"].items():
        print("product moment", k, "objective", v["objective_product_moment"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
