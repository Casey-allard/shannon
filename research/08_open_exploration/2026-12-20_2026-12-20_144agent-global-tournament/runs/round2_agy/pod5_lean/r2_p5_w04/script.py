#!/usr/bin/env python3
"""Verify the 39-vertex independent set in C_13^{boxtimes 2} and generate the
exact integer sum-of-squares + diagonally-dominant certificate proving
theta(C_13) <= 129/20, killing P2-W15-THETA-REFLECT-T097.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path
import numpy as np

N = 13


def dist13(a: int, b: int) -> int:
    d = (a - b) % N
    return min(d, N - d)


def verify_witness39() -> dict:
    # S = { (r, (2*r + 4*j) % 13) : r in 0..12, j in 0..2 }
    # Equivalently, 3 cosets of the subgroup <(1, 2)> in Z_13 x Z_13
    # shifted by (0, 0), (0, 4), (0, 8).
    pts = [(r, (2 * r + 4 * j) % N) for r in range(N) for j in range(3)]
    pts_sorted = sorted(pts)
    assert len(pts) == 39
    assert len(set(pts)) == 39

    conflicts = 0
    for i in range(len(pts_sorted)):
        for j in range(i + 1, len(pts_sorted)):
            if dist13(pts_sorted[i][0], pts_sorted[j][0]) <= 1 and dist13(
                pts_sorted[i][1], pts_sorted[j][1]
            ) <= 1:
                conflicts += 1
    assert conflicts == 0

    # Check exact characterization: y - 2*x mod 13 in {0, 4, 8}
    pts_char = sorted(
        (x, y) for x in range(N) for y in range(N) if (y - 2 * x) % N in (0, 4, 8)
    )
    assert pts_char == pts_sorted

    # Also verify maximality in C_13^2? Optional check:
    uncovered = 0
    for x in range(N):
        for y in range(N):
            if (x, y) in pts_sorted:
                continue
            if all(dist13(x, px) > 1 or dist13(y, py) > 1 for px, py in pts_sorted):
                uncovered += 1

    # Verify C_13 single-copy max independent set is 6
    max_c13 = 0
    for mask in range(1 << N):
        ok = True
        for i in range(N):
            if (mask >> i) & 1 and (mask >> ((i + 1) % N)) & 1:
                ok = False
                break
        if ok:
            cnt = mask.bit_count()
            if cnt > max_c13:
                max_c13 = cnt
    assert max_c13 == 6

    return {
        "n": N,
        "alpha_c13_exact": max_c13,
        "witness_size": len(pts_sorted),
        "conflicts": conflicts,
        "uncovered_vertices": uncovered,
        "is_maximal": uncovered == 0,
        "witness_coords": pts_sorted,
        "witness_flat_indices": [x * N + y for x, y in pts_sorted],
    }


def build_psd_certificate() -> dict:
    # Dual matrix for theta(C_13) <= u with u = 129/20 = 6.45, y = 33/10 = 3.30:
    #   M = u I - J + y A_{C_13}
    # Multiply by 20 to clear denominators:
    #   M20 = 129 I - 20 J + 66 A_{C_13}
    #   diag = 109, adj = 46, non-adj = -20.
    u = Fraction(129, 20)
    y = Fraction(33, 10)
    M20 = [[-20 for _ in range(N)] for _ in range(N)]
    for i in range(N):
        M20[i][i] = 109
        M20[i][(i + 1) % N] = 46
        M20[i][(i - 1) % N] = 46

    # Check exact eigenvalues
    eigs = [
        float(u) - (N if k == 0 else 0.0) + 2.0 * float(y) * math.cos(2.0 * math.pi * k / N)
        for k in range(N)
    ]
    assert min(eigs) > 0.0

    # Integer SOS + strictly diagonally dominant remainder certificate:
    #   S^2 * M20 = B^T B + R,  with S = 100, S^2 = 10000
    #   so 200000 * M = B^T B + R.
    S = 100
    eps = 0.8
    M20_np = np.array(M20, dtype=float)
    L = np.linalg.cholesky(M20_np - eps * np.eye(N))
    B = np.round(S * L.T).astype(int)
    B_list = [[int(B[i, j]) for j in range(N)] for i in range(N)]

    # Exact Python-int computation of R = S^2 * M20 - B^T B
    K = S * S
    R = [[0 for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            btb = sum(B_list[k][i] * B_list[k][j] for k in range(N))
            R[i][j] = K * M20[i][j] - btb

    # Verify exact symmetry and strict diagonal dominance
    for i in range(N):
        for j in range(N):
            assert R[i][j] == R[j][i], f"R not symmetric at ({i},{j})"
    margins = [R[i][i] - sum(abs(R[i][j]) for j in range(N) if j != i) for i in range(N)]
    assert min(margins) > 0, f"R not strictly DD: min margin {min(margins)}"

    # Exact T097 refutation inequality:
    #   phi_T097(C_13) = theta(C_13)^0.97 * (13 / theta(C_13))^0.03
    #                  = 13^0.03 * theta(C_13)^0.94
    #   phi_T097(C_13)^100 = 13^3 * theta(C_13)^94 <= 13^3 * (129/20)^94 < 39^50.
    lhs = (13 ** 3) * (u.numerator ** 94)
    rhs = (39 ** 50) * (u.denominator ** 94)
    assert lhs < rhs

    # Also compute exact float references
    c13 = math.cos(math.pi / N)
    theta13 = N * c13 / (1.0 + c13)
    theta13_bar = N / theta13
    phi_t097 = (theta13 ** 0.97) * (theta13_bar ** 0.03)
    assert phi_t097 < math.sqrt(39.0)

    return {
        "u": str(u),
        "y": str(y),
        "scale_M": 20,
        "scale_S": S,
        "total_scale": 20 * K,
        "min_eig_M": min(eigs),
        "min_eig_M20": 20.0 * min(eigs),
        "R_dd_margins": margins,
        "min_R_dd_margin": min(margins),
        "max_abs_B": max(abs(x) for row in B_list for x in row),
        "max_abs_R": max(abs(x) for row in R for x in row),
        "B": B_list,
        "R": R,
        "exact_nat_check": {
            "inequality": "13^3 * 129^94 < 39^50 * 20^94",
            "holds": lhs < rhs,
            "lhs_digits": len(str(lhs)),
            "rhs_digits": len(str(rhs)),
            "ratio_float": float(Fraction(lhs, rhs)),
        },
        "float_reference": {
            "theta_C13": theta13,
            "theta_Cbar13": theta13_bar,
            "phi_T097_C13": phi_t097,
            "phi_T097_C13_sq": phi_t097 ** 2,
            "sqrt_39": math.sqrt(39.0),
            "gap_phi": math.sqrt(39.0) - phi_t097,
            "gap_sq": 39.0 - phi_t097 ** 2,
            "alpha_C13_sq_ref": 36,
        },
    }


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    witness = verify_witness39()
    cert = build_psd_certificate()
    result = {
        "agent": "r2_p5_w04",
        "pod": "pod5_lean",
        "target_killed": "P2-W15-THETA-REFLECT-T097",
        "witness": witness,
        "theta_c13_upper_cert": cert,
    }
    out_path = out_dir / "output.json"
    out_path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Wrote {out_path}")
    print(
        f"witness39: size={witness['witness_size']}, conflicts={witness['conflicts']}, "
        f"maximal={witness['is_maximal']}, alpha(C13)={witness['alpha_c13_exact']}"
    )
    print(
        f"cert: u={cert['u']}, y={cert['y']}, min_R_dd_margin={cert['min_R_dd_margin']}, "
        f"max|B|={cert['max_abs_B']}, max|R|={cert['max_abs_R']}"
    )
    print(
        f"T097: phi(C13)={cert['float_reference']['phi_T097_C13']:.12f} < "
        f"sqrt(39)={cert['float_reference']['sqrt_39']:.12f} "
        f"(13^3*129^94 < 39^50*20^94: {cert['exact_nat_check']['holds']})"
    )


if __name__ == "__main__":
    main()
