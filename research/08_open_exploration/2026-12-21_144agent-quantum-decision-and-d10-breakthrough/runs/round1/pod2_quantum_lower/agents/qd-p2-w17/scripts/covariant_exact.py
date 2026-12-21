#!/usr/bin/env python3
"""Exact Boolean tests of candidate Weyl-covariant POVM families over Q(zeta7).

Families
--------
A. Full Weyl-orbit family (49 sites per message):
       beta_i^u = (1/49) D_u P_i D_u^H,   rho = I_7 / 7,
   for rank-one stabilizer projectors P_i (and general rank-one projectors
   over K).  Completeness holds identically for any trace-one P_i because
   sum_{u in G} D_u P D_u^H = 7 Tr(P) I_7.  Orthogonality is checked
   exactly; it forces P_i P_j = 0 at each site, so m > 7 is immediately
   impossible in r=7 (exact rank obstruction recorded).
B. Translated affine-line support family:
       H = <(a,b)> (size 7), P = |v><v| / <v,v>,
       beta_i^{g_i + h} = (1/7) D_h P D_h^H,   rho = T_H(P) = (1/7) sum_h D_h P D_h^H,
   supported on 7-site cosets g_i + H.  rho is independent of the coset.
   For H = <(1,0)> (rows), cosets with pairwise cyclic y-distance >= 2 are
   pairwise non-confusable, giving exact m=1,2,3 controls (r=7).
C. Independent-set / classical control:
       rho = I_r/r, beta_i^{s_i} = rho for sites s_i pairwise non-confusable.
   Exact m=10 control (r=2) recovered from an independent set in C7 strong C7.
"""
from __future__ import annotations

import json
import os
import time

from zeta7 import (
    K, mat_zero, mat_identity, mat_mul, mat_adjoint, mat_add, mat_scale,
    mat_equal, mat_is_hermitian, mat_trace, outer, psd_check,
)
from weyl7 import (
    DIM, weyl_dense, weyl_action, stabilizer_projector, line_directions,
    all_stabilizer_projectors, check_weyl_relations, check_stabilizer_projectors,
)
from exact_povm import (
    NV, VERT, verify_ensemble_exact, confusable, zero_matrix,
)


def conjugate_weyl(P, a, b):
    """Exact D_{a,b} P D_{a,b}^H using the monomial action of D (O(r^2))."""
    a %= DIM
    b %= DIM
    n = len(P)
    out = [[K.zero() for _ in range(n)] for _ in range(n)]
    perm = []
    phase = []
    for j in range(n):
        row, coef = weyl_action(a, b, j)
        perm.append(row)
        phase.append(coef)
    for i in range(n):
        pi = perm[i]
        ci = phase[i]
        Pi = P[i]
        Oi = out[pi]
        for j in range(n):
            if not Pi[j].is_zero():
                Oi[perm[j]] = Oi[perm[j]] + ci * Pi[j] * phase[j].conj()
    return out


def rho_identity_over_dim(d=DIM):
    rho = zero_matrix(d)
    c = K.__class__  # unused
    from fractions import Fraction
    inv = K(Fraction(1, d))
    for i in range(d):
        rho[i][i] = inv
    return rho


def full_orbit_ensemble(projectors, weight=None):
    """beta_i^u = weight * D_u P_i D_u^H, rho = I_7/7 (rank-one P_i)."""
    from fractions import Fraction
    m = len(projectors)
    r = len(projectors[0])
    if weight is None:
        weight = K(Fraction(1, 49))
    rho = zero_matrix(r)
    inv7 = K(Fraction(1, 7))
    for i in range(r):
        rho[i][i] = inv7
    betas = []
    for i in range(m):
        row = []
        P = projectors[i]
        for u in range(NV):
            x, y = VERT[u]
            Q = conjugate_weyl(P, x, y)
            row.append(mat_scale(weight, Q))
        betas.append(row)
    return rho, betas


def twirl_line(P, a, b):
    """T_H(P) = (1/7) sum_{m=0}^6 D_{ma,mb} P D_{ma,mb}^H."""
    from fractions import Fraction
    n = len(P)
    S = [[K.zero() for _ in range(n)] for _ in range(n)]
    for m in range(DIM):
        Q = conjugate_weyl(P, (m * a) % DIM, (m * b) % DIM)
        for i in range(n):
            for j in range(n):
                S[i][j] = S[i][j] + Q[i][j]
    inv7 = K(Fraction(1, 7))
    return [[inv7 * x for x in row] for row in S]


def line_support_ensemble(v, a, b, cosets):
    """Translated line-support family.

    v: length-7 vector over K (not necessarily normalised; P is normalised by
    <v,v>).  H = <(a,b)>; cosets: list of affine shifts g_i (tuples in Z7^2).
    Site set of message i: {g_i + m(a,b) mod 7 : m=0..6}, effect at that site
    is (1/7) D_{m(a,b)} P D_{m(a,b)}^H, all other sites zero.
    """
    from fractions import Fraction
    assert len(v) == DIM
    nv2 = sum((x * x.conj() for x in v), K.zero())
    assert nv2.is_real() and nv2.sign() > 0
    invn = nv2.inv()
    P = [[v[i] * v[j].conj() * invn for j in range(DIM)] for i in range(DIM)]
    rho = twirl_line(P, a, b)
    inv7 = K(Fraction(1, 7))
    betas = []
    for g in cosets:
        gx, gy = g
        row = [zero_matrix(DIM) for _ in range(NV)]
        for m in range(DIM):
            ux = (gx + m * a) % DIM
            uy = (gy + m * b) % DIM
            u = 7 * ux + uy
            Q = conjugate_weyl(P, (m * a) % DIM, (m * b) % DIM)
            row[u] = mat_scale(inv7, Q)
        betas.append(row)
    return rho, betas


def independent_set_code(points, r=2):
    """rho=I_r/r; message i supported at site s_i with beta_i^{s_i}=rho.

    Exact pass iff points are pairwise non-confusable.
    """
    from fractions import Fraction
    rho = zero_matrix(r)
    invr = K(Fraction(1, r))
    for i in range(r):
        rho[i][i] = invr
    betas = []
    for (x, y) in points:
        u = 7 * x + y
        row = [zero_matrix(r) for _ in range(NV)]
        row[u] = [[rho[i][j] for j in range(r)] for i in range(r)]
        betas.append(row)
    return rho, betas


def independent_set_m10():
    """A 10-point independent set of C7 strong C7 (prior campaign's set)."""
    return [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3),
            (5, 6), (6, 4)]


def run_all(outdir):
    os.makedirs(outdir, exist_ok=True)
    report = {"field": "Q(zeta7)", "tests": {}}
    t_start = time.time()

    # Exact Weyl-matrix and stabilizer-projector audit (Boolean exact).
    report["exact_weyl_matrix_audit"] = check_weyl_relations()
    report["exact_stabilizer_projector_audit"] = check_stabilizer_projectors()

    # ---- reference stable family: stabilizer projectors ----
    P = all_stabilizer_projectors()
    keys_sorted = sorted(P.keys())
    # pick one projector from each of the 8 lines
    one_per_line = [P[(a, b, 0)] for (a, b) in line_directions()]

    tests = report["tests"]

    def record(name, rho, betas, meta=None, check_cross=True):
        t0 = time.time()
        rep = verify_ensemble_exact(rho, betas,
                                    stop_on_first_cross=check_cross)
        rep["elapsed_s"] = time.time() - t0
        if meta:
            rep["candidate_meta"] = meta
        tests[name] = rep
        print(f"[{name}] exact_pass={rep['exact_pass']} "
              f"cross_ok={rep['cross_zero_exact']} "
              f"nonzero={rep['cross_nonzero_count']} "
              f"t={rep['elapsed_s']:.2f}s", flush=True)
        return rep

    # ---- A1: full Weyl orbit, m=1 (exact cyclotomic control) ----
    rho, betas = full_orbit_ensemble([P[(1, 0, 0)]])
    record("A1_full_orbit_m1_stabilizer", rho, betas,
           {"family": "full_weyl_orbit", "m": 1, "r": 7,
            "projectors": ["P_(1,0;0)"]})

    # ---- A2: full Weyl orbit, m=7, one stabilizer basis ----
    rho, betas = full_orbit_ensemble([P[(1, 0, j)] for j in range(7)])
    record("A2_full_orbit_m7_one_stabilizer_basis", rho, betas,
           {"family": "full_weyl_orbit", "m": 7, "r": 7,
            "projectors": [f"P_(1,0;{j})" for j in range(7)]})

    # ---- A3: full Weyl orbit, m=8, one projector per line ----
    rho, betas = full_orbit_ensemble(one_per_line)
    record("A3_full_orbit_m8_one_per_line", rho, betas,
           {"family": "full_weyl_orbit", "m": 8, "r": 7,
            "projectors": [f"P_({a},{b};0)" for (a, b) in line_directions()]})

    # ---- A4: full Weyl orbit, m=11, mixed stabilizer projectors ----
    # choose a deterministic list of 11 stabilizer projectors spanning lines
    sel_keys = []
    for idx in range(11):
        sel_keys.append(keys_sorted[(idx * 5) % len(keys_sorted)])
    proj11 = [P[k] for k in sel_keys]
    rho, betas = full_orbit_ensemble(proj11)
    record("A4_full_orbit_m11_mixed_stabilizers", rho, betas,
           {"family": "full_weyl_orbit", "m": 11, "r": 7,
            "projectors": [str(list(k)) for k in sel_keys],
            "note": "rank obstruction: at a fixed site the 11 rank-one "
                    "effects cannot be pairwise orthogonal in C^7"})

    # ---- A5: full Weyl orbit, m=11, generic exact rank-one vectors ----
    # a non-stabilizer vector over K: v = (1, z, z^2, 0, 0, 0, 0), normalised
    z = K.z()
    v = [K.one(), z, z * z, K.zero(), K.zero(), K.zero(), K.zero()]
    nv2 = sum((x * x.conj() for x in v), K.zero())
    Pv = [[v[i] * v[j].conj() / nv2 for j in range(7)] for i in range(7)]
    # conjugate Pv by D_{a,b} for 11 different (a,b)
    shifts11 = [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2),
                (3, 0), (0, 3), (3, 1)]
    proj11v = [conjugate_weyl(Pv, a, b) for (a, b) in shifts11]
    rho, betas = full_orbit_ensemble(proj11v)
    record("A5_full_orbit_m11_generic_rank1", rho, betas,
           {"family": "full_weyl_orbit", "m": 11, "r": 7,
            "base_vector": v[0].to_str() + ",z,z^2,0,0,0,0",
            "note": "again 11 rank-one effects per site in dimension 7"})

    # ---- B: translated line-support family, H=<(1,0)> (rows) ----
    # normalized rank-one P from v=(1,1,0,...); rho=T_H(P) full-rank (or rank?)
    v = [K.one(), K.one()] + [K.zero()] * 5
    cosets = [(0, 0), (0, 2), (0, 4)]
    for m in (1, 2, 3):
        rho, betas = line_support_ensemble(v, 1, 0, cosets[:m])
        record(f"B{m}_line_support_rows_m{m}", rho, betas,
               {"family": "translated_line_support", "H": [1, 0],
                "m": m, "r": 7, "cosets": [list(g) for g in cosets[:m]],
                "base_vector": "e0+e1 normalised",
                "rho_rank_ldl": psd_check(rho)["rank"],
                "rho_trace": mat_trace(rho).to_str()})

    # ---- B-bad: adjacent rows (confusable) fail exactly ----
    rho, betas = line_support_ensemble(v, 1, 0, [(0, 0), (0, 1)])
    record("Bbad_line_support_adjacent_rows_m2", rho, betas,
           {"family": "translated_line_support", "H": [1, 0], "m": 2,
            "r": 7, "cosets": [[0, 0], [0, 1]],
            "note": "adjacent rows contain same-column confusable pairs; "
                    "effects at those sites are equal rank-one projectors"})

    # ---- B with H=<(1,1)> and non-stabilizer generic v, subsets ----
    # choose cosets separated enough?  Here cosets are diagonal lines;
    # sites u = g + m(1,1); test m=1 and m=2 candidates exactly.
    rho, betas = line_support_ensemble(v, 1, 1, [(0, 0)])
    record("B4_line_support_diagonal_m1", rho, betas,
           {"family": "translated_line_support", "H": [1, 1], "m": 1,
            "r": 7, "cosets": [[0, 0]]})
    # two cosets g=(0,0),(0,2): diagonal lines in different parallel classes;
    # check exact outcome honestly
    rho, betas = line_support_ensemble(v, 1, 1, [(0, 0), (0, 2)])
    record("B5_line_support_diagonal_m2", rho, betas,
           {"family": "translated_line_support", "H": [1, 1], "m": 2,
            "r": 7, "cosets": [[0, 0], [0, 2]]})

    # ---- C: independent-set classical controls ----
    iset = independent_set_m10()
    rho, betas = independent_set_code(iset, r=2)
    record("C1_classical_independent_set_m10_r2", rho, betas,
           {"family": "independent_set_classical", "m": 10, "r": 2,
            "points": [list(p) for p in iset]})
    # add a confusable 11th point on purpose -> must fail
    iset_bad = iset + [(0, 1)]
    rho, betas = independent_set_code(iset_bad, r=2)
    record("C2_classical_independent_set_m11_bad", rho, betas,
           {"family": "independent_set_classical", "m": 11, "r": 2,
            "points": [list(p) for p in iset_bad],
            "note": "intentional confusable extra point; must fail"})

    report["elapsed_s"] = time.time() - t_start
    report["summary"] = {
        "weyl_matrix_checks_all_true": all(report["exact_weyl_matrix_audit"].values()),
        "weyl_matrix_checks": report["exact_weyl_matrix_audit"],
        "stabilizer_projectors_all_ok": bool(report["exact_stabilizer_projector_audit"]["all_ok"]),
        "stabilizer_projector_n": report["exact_stabilizer_projector_audit"]["n_projectors"],
        "n_tests": len(tests),
        "passed": [k for k, v in tests.items() if v["exact_pass"]],
        "failed": [k for k, v in tests.items() if not v["exact_pass"]],
        "any_exact_m11_pass": any(
            k.startswith("A4") or k.startswith("A5") for k in tests
            if tests[k]["exact_pass"]),
    }
    out = os.path.join(outdir, "covariant_exact_report.json")
    with open(out, "w") as f:
        json.dump(report, f, indent=2, default=str)
    print("wrote", out, flush=True)
    return report


if __name__ == "__main__":
    import sys
    outdir = sys.argv[1] if len(sys.argv) > 1 else "../outputs"
    run_all(outdir)
