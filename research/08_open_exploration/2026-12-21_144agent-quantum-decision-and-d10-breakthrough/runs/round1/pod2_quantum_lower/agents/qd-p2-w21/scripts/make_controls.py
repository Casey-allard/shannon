#!/usr/bin/env python3
"""Build synthetic positive/negative controls for the manifest-generator tests.

All arrays are saved under this worker's outputs/tests/ only.
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs", "tests")
os.makedirs(OUT, exist_ok=True)

# Known classical m=10 code (independent set in C7 strong-square).
INDEP = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]


def confusable(a, b):
    dx = abs(a[0] - b[0]); dy = abs(a[1] - b[1])
    return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1


assert len(INDEP) == 10
assert all(not confusable(a, b) for i, a in enumerate(INDEP) for b in INDEP[i + 1:])


def main():
    # 1. classical m=10 rank-1 control in canonical xy order (u = 7x + y)
    eff = np.zeros((10, 49, 1, 1), dtype=np.complex128)
    for i, (x, y) in enumerate(INDEP):
        eff[i, x * 7 + y, 0, 0] = 1.0
    rho = np.array([[1.0]], dtype=np.complex128)
    np.savez(os.path.join(OUT, "control_m10_classical.npz"), rho=rho, effects=eff)

    # same control with the vertex axis permuted to yx order (u = 7y + x)
    eff_yx = np.zeros_like(eff)
    for u in range(49):
        x, y = u % 7, u // 7  # site [x,y] for yx index u
        u_xy = x * 7 + y
        eff_yx[:, u] = eff[:, u_xy]
    np.savez(os.path.join(OUT, "control_m10_classical_yx.npz"), rho=rho, effects=eff_yx)

    # 2. rank-2 m=2 control (from shared verifier selftest construction)
    eff2 = np.zeros((2, 49, 2, 2), dtype=np.complex128)
    p0 = 0 * 7 + 0
    p3 = 3 * 7 + 3
    proj0 = np.array([[1.0, 0.0], [0.0, 0.0]]) / 2.0
    proj1 = np.array([[0.0, 0.0], [0.0, 1.0]]) / 2.0
    eff2[0, p0] = proj0
    eff2[0, p3] = proj1
    eff2[1, p0] = proj1
    eff2[1, p3] = proj0
    rho2 = np.eye(2, dtype=np.complex128) / 2.0
    np.savez(os.path.join(OUT, "control_m2_rank2.npz"), rho=rho2, effects=eff2)

    # 3. planted feasible rank-1 m=2 control on two non-confusable sites
    eff3 = np.zeros((2, 49, 1, 1), dtype=np.complex128)
    eff3[0, p0, 0, 0] = 1.0
    eff3[1, p3, 0, 0] = 1.0
    np.savez(os.path.join(OUT, "control_m2_rank1_planted.npz"), rho=rho, effects=eff3)
    print("wrote controls to", OUT)


if __name__ == "__main__":
    main()
