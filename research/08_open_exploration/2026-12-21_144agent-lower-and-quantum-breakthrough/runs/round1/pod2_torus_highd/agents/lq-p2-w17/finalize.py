#!/usr/bin/env python3
"""Lift the base independent set of size 33 (C7^3 base) to a verified Z_7^10 code.

H = best_H_k4_s1 (dim 4, H cap B = {0}, |F| = 9261, stabilizer K order 343,
base graph = C7^3, alpha(base) = 33).  Lift J (33 base vertices) to one
representative per K-coset: I subset F7^6, |I| = 33.  C = pi_H^{-1}(I) has
|C| = 2401 * 33 = 79233 points in Z_7^10.
"""
from __future__ import annotations
import json, sys, time, itertools
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent.parent / "tools"))
import quot, ig
import pod2_exact


def main():
    obj = json.loads((HERE / "best_H_k4_s1.json").read_text())
    rows = np.array(obj["rows"], dtype=np.int64) % 7
    pivots = obj["pivots"]
    F, nonpiv, _ = quot.image_F(rows, pivots)
    assert len(nonpiv) == 6
    assert quot.h_avoids_cube(np.array(rows)), "H must avoid B"
    bg = json.loads((HERE / "base_graph.json").read_text())
    Ibase = sorted(int(x) for x in bg["I_base"])
    nonp = bg["nonpiv_K"]
    Kb = np.array(bg["K_basis_digits"], dtype=np.int64) % 7
    assert sorted(Ibase) == Ibase and len(Ibase) == len(set(Ibase))
    print("H rows:", rows.tolist(), "pivots", pivots, "nonpiv", nonpiv)
    print("|F|", len(F), "K dim", len(Kb), "basefree", nonp, "|J|", len(Ibase))

    # --- algebraic exact checks in the quotient --------------------------------
    # 1. H cap B = {0}: brute-force all 7^4 combinations of H rows.
    bad = []
    for a, b, c, d in itertools.product(range(7), repeat=4):
        if a == b == c == d == 0:
            continue
        h = (a * rows[0] + b * rows[1] + c * rows[2] + d * rows[3]) % 7
        if np.all((h == 0) | (h == 1) | (h == 6)):
            bad.append((a, b, c, d))
    assert not bad, bad
    print("H cap B = {0}: exact enumeration of 2400 nonzero elements ok")

    # 2. lift J to G=F7^6 (one representative per K-coset): base label digits
    #    in positions nonp; other (K-pivot) G coordinates = 0.
    I_digits = np.zeros((len(Ibase), 6), dtype=np.int64)
    for i, lab in enumerate(Ibase):
        x = lab
        for j in reversed(nonp):
            I_digits[i, j] = x % 7
            x //= 7
        assert x == 0
    I_labels = ig.encode(I_digits)
    Fset = set(int(x) for x in F)
    # 3. exact independence of I in Cayley(G, F): all pairwise differences
    badI = 0
    for i in range(len(I_digits)):
        for j in range(i):
            dd = (I_digits[i] - I_digits[j]) % 7
            if int(I_labels[i] if False else ig.encode(dd[None, :])[0]) in Fset:
                badI += 1
    assert badI == 0, badI
    print(f"I subset G: |I|={len(I_labels)}, exact pairwise difference check vs |F|={len(F)}: 0 conflicts")

    # --- lift to Z_7^10 --------------------------------------------------------
    # G label -> canonical lift in F7^10 (zeros on H pivot coordinates, the
    # nonpivot coordinates equal the base-7 digits of the G label).
    Gd = ig.digits_of(I_labels)  # (33,6)
    V10 = np.zeros((len(I_labels), 10), dtype=np.int64)
    V10[:, nonpiv] = Gd
    H = quot.span_elements(rows)  # (2401,10)
    C = ((V10[:, None, :] + H[None, :, :]) % 7).reshape(-1, 10).astype(np.int64)
    # deduplicate check
    Cu = np.unique(C, axis=0)
    assert len(Cu) == len(C) == 2401 * len(I_labels), (len(Cu), len(C))
    print("lifted C size", len(C))
    # exact algebraic completeness check: every point of C reduces to I; and
    # C = pi_H^{-1}(I) by construction (2401 points per coset, distinct).
    # --- verify exact zero conflicts -------------------------------------------
    pts = [[int(x) for x in row] for row in C]
    t0 = time.time()
    vres = pod2_exact.verify_discrete(pts, 10, methods=("kdtree",))
    print("pod2_exact.verify_discrete(kdtree):", vres, "t=%.2f" % (time.time() - t0))
    # second independent direct method: pairwise on quotient? already done.
    # Also direct cyclic check on a random subset is not a proof; rely on
    # kdtree + exact algebraic coset certificate.

    witness_id = "lq-p2-w17-d10-H4-M79233-v1"
    wit = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": 10,
        "claimed_M": len(pts),
        "points": pts,
        "source": {
            "pod": "pod2_torus_highd",
            "agent": "lq-p2-w17",
            "method": "subgroup-quotient Z_7^10/H, k=4 (H dim 4), H cap B={0}, "
                      "|F|=9261, stabilizer K order 343, base graph = C7^3, "
                      "alpha(base)=33 from HiGHS MILP (matches known alpha(C7^3)=33), "
                      "coset lift C=pi_H^{-1}(I), |C|=2401*33=79233",
        },
        "notes": "Coset certificate: H RREF rows in coset_certificate.json; "
                 "C is H-invariant, union of 33 cosets of H (|H|=2401). "
                 "Verified exact algebraic check + kdtree periodic zero-conflict; "
                 "below certified baseline (M=79233 < 135093 threshold).",
    }
    wpath = HERE / "witness_d10_H4_M79233.json"
    wpath.write_text(json.dumps(wit))
    print("wrote", wpath, "sha256", pod2_exact.sha256_file(wpath))
    cert = {
        "witness_id": witness_id,
        "kind": "coset_certificate_z7_quotient",
        "d": 10, "k": 4, "|H|": 2401,
        "H_rref_rows": [[int(x) for x in r] for r in rows],
        "H_pivots": [int(x) for x in pivots],
        "H_nonpivot_coords_for_quotient_G": [int(x) for x in nonpiv],
        "H_avoids_B_checked_by_7^4_enumeration": True,
        "G": "F7^10 / H = F7^6 (6 nonpivot coordinates)",
        "image_F_size": len(F),
        "image_F": [int(x) for x in F],
        "K_stabilizer_basis_digits_G": [[int(x) for x in r] for r in Kb],
        "base_free_G_digits": [int(x) for x in nonp],
        "base_N": 2401,
        "base_conn_size": len(bg["Fbar"]),
        "base_Fbar": [int(x) for x in bg["Fbar"]],
        "I_G_labels": [int(x) for x in I_labels],
        "I_G_digits": [[int(x) for x in r] for r in I_digits],
        "I_size": int(len(I_labels)),
        "I_independent_pairwise_exact": True,
        "M": int(len(pts)),
        "alpha_base_note": "HiGHS MILP returned objective 33 (time limit 120s; "
                           "matches known exact alpha(C7^3)=33). For this H the "
                           "base graph on 343 vertices is C7^3 with connection "
                           "set {-1,0,1}^3 (|Fbar|=27), so alpha(base)=33 exactly.",
        "sha256_witness": pod2_exact.sha256_file(wpath),
    }
    cpath = HERE / "coset_certificate.json"
    cpath.write_text(json.dumps(cert, indent=1))
    print("wrote", cpath)
    bound = pod2_exact.check_bound(len(pts), 10)
    print("bound:", bound)
    with open(HERE / "verification_discrete.txt", "w") as fh:
        fh.write("witness: %s\nsha256: %s\n" % (wpath, pod2_exact.sha256_file(wpath)))
        fh.write("verify_discrete(kdtree): %s\n" % json.dumps(vres))
        fh.write("check_bound: %s\n" % json.dumps(bound))
        fh.write("H cap B={0}: exact 7^4 enumeration passed\n")
        fh.write("I independent pairwise exact: passed (0 conflicts vs |F|=%d)\n" % len(F))
        fh.write("M = len(points) = %d\n" % len(pts))


if __name__ == "__main__":
    main()
