#!/usr/bin/env python3
"""Small deterministic demonstration of exact_rational_linalg certificates.

Run from this directory with the pinned interpreter:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        demo_exact_rational_linalg.py

The script prints exact rational certificates/witnesses only (no timing, no
floats, no filesystem access) and asserts every displayed identity.
"""

from fractions import Fraction

import exact_rational_linalg as era


def svec(values):
    return "[" + ", ".join(era.fraction_to_str(v) for v in values) + "]"


def smat(rows):
    return "[" + ", ".join("[" + ", ".join(era.fraction_to_str(v) for v in row) + "]" for row in rows) + "]"


def main():
    print("EXACT RATIONAL LINEAR ALGEBRA DEMO")

    # 1. RREF, rank, nullspace, and T A = R.
    a = [[1, 2, 3], [2, 4, 6], [1, 0, 1]]
    r, pivots, t = era.rref_with_transform(a)
    assert era.mat_mul(t, a) == r
    ns = era.nullspace(a)
    for v in ns:
        assert era.mat_vec_mul(a, v) == [0, 0, 0]
    print("rref= " + smat(r))
    print("pivots= " + str(pivots) + " rank= " + str(era.rank(a)))
    print("nullspace_basis= " + " ".join(svec(v) for v in ns))

    # 2. Two independent determinant algorithms.
    d = [[2, -1, 3], [0, 5, 4], [1, 2, -2]]
    det_gauss = era.determinant(d)
    det_bareiss = era.bareiss_determinant(d)
    assert det_gauss == det_bareiss
    print("determinant= " + era.fraction_to_str(det_gauss) + " bareiss_equal= True")

    # 3. Exact PSD certificate Y = L diag(D) L^T with D >= 0.
    y = [[4, 2], [2, 5]]
    psd = era.ldlt_psd(y)
    assert psd["is_psd"] is True
    report = era.assert_ldlt_psd(y, psd["L"], psd["D"])
    print("psd_Y= " + smat(y))
    print("psd_L= " + smat(psd["L"]))
    print("psd_D= " + svec(psd["D"]))
    print(
        "psd_check_ok= "
        + str(report["ok"])
        + " reconstruction_exact= "
        + str(report["reconstruction_exact"])
        + " max_abs_error= "
        + era.fraction_to_str(report["max_abs_reconstruction_error"])
    )

    # 4. Non-PSD zero-diagonal matrix: explicit negative direction witness.
    z = [[0, 1], [1, 0]]
    bad = era.ldlt_psd(z)
    assert bad["is_psd"] is False
    assert bad["quadratic_value"] < 0
    print("nonpsd_Z= " + smat(z))
    print("nonpsd_reason= " + bad["reason"])
    print("nonpsd_witness_v= " + svec(bad["negative_direction"]))
    print("nonpsd_vT_Z_v= " + era.fraction_to_str(bad["quadratic_value"]))

    # 5. General symmetric congruence on a singular/indefinite zero-diagonal matrix.
    m = [[0, 1, 0], [1, 0, 0], [0, 0, -1]]
    cong = era.congruence_diagonalize(m)
    assert era.mat_mul(era.mat_mul(era.transpose(cong["C"]), m), cong["C"]) == [
        [cong["D"][i] if i == j else Fraction(0) for j in range(3)] for i in range(3)
    ]
    gen = era.ldlt_congruence(m)
    gen_report = era.check_ldlt_factorization(m, gen["L"], gen["D"], require_nonnegative=False)
    assert gen_report["ok"] is True
    print("congruence_M= " + smat(m))
    print("congruence_inertia= " + str(cong["inertia"]))
    print("congruence_D= " + svec(cong["D"]))
    print("ldlt_general_L= " + smat(gen["L"]))
    print("ldlt_general_D= " + svec(gen["D"]))
    print(
        "ldlt_general_exact= "
        + str(gen_report["ok"])
        + " psd_check_rejected= "
        + str(not era.check_ldlt_psd(m, gen["L"], gen["D"])["ok"])
    )

    # 6. Tamper detection on a PSD LDL^T certificate.
    tampered_l = [row[:] for row in psd["L"]]
    tampered_l[1][0] += Fraction(1, 1000)
    tamper = era.check_ldlt_psd(y, tampered_l, psd["D"])
    assert tamper["ok"] is False
    print(
        "tampered_L_check_ok= "
        + str(tamper["ok"])
        + " reconstruction_exact= "
        + str(tamper["reconstruction_exact"])
        + " max_abs_error= "
        + era.fraction_to_str(tamper["max_abs_reconstruction_error"])
    )

    print("DEMO COMPLETED ALL ASSERTIONS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
