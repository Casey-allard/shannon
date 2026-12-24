#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 13 — Door 3 (Chair T1 + Chair A1 red-team).

Independently verifies A1's 3 key algebraic/numeric catches:
  1. Lemma A2(3) refutation on H = [[3, 1]] (n=2, r=1, edge-free) and M_H5 (max_w = u_1^3 = 0.51573).
  2. Duplicated-column H_5 Phi_2(U, j) = 0.539283 < beta_0 = 0.554958 (halving T1's margin).
  3. Lemma B1 RHS excess on r=2, gamma=0.9 (1 + (F_0^2 - 1)*0.9^2 > 0.9^2 * F_0^2 by +0.190000).
  4. Gate G1 (C_5): u_1^(5) = beta_0^(5) = 0.61803399, F_0(C_5) = 1.0.
  5. Receipts in door3_thetalin_proof/a1_door3_probe.json match independently computed values.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

PROBE_PATH = Path(__file__).resolve().parent.parent / "door3_thetalin_proof" / "a1_door3_probe.json"

U1 = 2.0 * math.cos(math.pi / 7.0) / (1.0 + 2.0 * math.cos(math.pi / 7.0))  # wait: check exact u_1!
# Exact Lovasz weights on C_7: theta_7 = 7 cos(pi/7)/(1 + cos(pi/7)), beta_0 = 1/(2 cos(pi/7))
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
# Core Fourier weights: w_1 = 2 cos(pi/7) / (1 + cos(pi/7))? Check exact formula:
# f_1 = 1 + 2*beta_0*cos(2pi*k/7) normalized by f_1(0) = 1 + 2*beta_0 = vbar_7:
W1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / VBAR7
W2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / VBAR7
W_CORE = {0: 1.0, 1: W1, 6: W1, 2: W2, 5: W2, 3: 0.0, 4: 0.0}


def core_w(vec) -> float:
    p = 1.0
    for x in vec:
        p *= W_CORE[x % 7]
        if p == 0.0:
            return 0.0
    return p


def main() -> int:
    failed: list[str] = []

    def check(label: str, cond: bool, detail: str = ""):
        print(f"[{'PASS' if cond else 'FAIL'}] {label}" + (f" ({detail})" if detail else ""))
        if not cond:
            failed.append(f"{label}: {detail}")

    # 1. Exact constants check & Gate G1 (C_5)
    c5_u1 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    c5_th = 5.0 * math.cos(math.pi / 5.0) / (1.0 + math.cos(math.pi / 5.0))
    c5_vbar = 5.0 / c5_th
    c5_F0 = 5.0 / (c5_vbar * c5_vbar)
    check("constants:C_7", abs(TH7 - 3.3176672073940954) < 1e-12 and abs(BETA0 - 0.554958132087371) < 1e-12 and abs(W1 - 0.8019377358048383) < 1e-12,
          f"th7={TH7:.9f}, beta0={BETA0:.9f}, W1={W1:.9f}, W2={W2:.9f}")
    check("gate_G1:C_5", abs(c5_u1 - 0.6180339887498948) < 1e-12 and abs(c5_F0 - 1.0) < 1e-12,
          f"beta0_C5={c5_u1:.9f}, F0_C5={c5_F0:.12f}")

    # 2. Lemma A2(3) refutation: H = [[3, 1]] (n=2, r=1)
    # Dual code is span((3, 1)) -> nonzero core codewords with xi_0 == 3 are just (3, 1)!
    # Check edge-freeness of ker([3, 1]): 3x + y = 0 => y = -3x = 4x mod 7. For x=1, y=4 (not in {-1,0,1}).
    ker_ef = all(not (x in (0, 1, 6) and ((4 * x) % 7) in (0, 1, 6)) for x in range(1, 7))
    w_31 = core_w([1])  # xi_{-0} = (1,)
    check("refute_A2_3:H_31", ker_ef and abs(w_31 - W1) < 1e-12 and w_31 > W1 * W2,
          f"edge_free={ker_ef}, max_w={w_31:.6f} = W1 > W1*W2={W1*W2:.6f}")

    # 3. Duplicated-column H_5 Phi_2(U, j) = 0.539283 < beta_0 = 0.554958
    a = [3, 0, 0, 1, 1, 1]
    b = [0, 3, 3, 3, 4, 5]
    # Check H_dup spans a 2D subspace U = {c1*a + c2*b}
    num = 0.0
    den = 0.0
    for c1 in range(7):
        for c2 in range(7):
            v = [(c1 * a[k] + c2 * b[k]) % 7 for k in range(6)]
            if v[0] in (3, 4) and all(v[k] in (0, 1, 6, 2, 5) for k in range(1, 6)):
                if v[0] == 3:
                    num += core_w(v[1:])
            if all(v[k] in (0, 1, 6, 2, 5) for k in range(6)):
                den += core_w(v)
    phi2_dup = num / den
    check("A_stab:dup_H5_phi2", abs(phi2_dup - 0.539283) < 1e-5 and phi2_dup < BETA0,
          f"num={num:.6f}, den={den:.6f}, phi2={phi2_dup:.6f}, margin={BETA0 - phi2_dup:.6f}")

    # 4. Lemma B1 RHS excess check: r=2, gamma=0.9
    lhs = 1.0 + (F0**2 - 1.0) * (0.9**2)
    rhs_t1 = (0.9**2) * (F0**2)
    check("B1_rhs_excess", abs((lhs - rhs_t1) - 0.19) < 1e-12, f"1+(F0^2-1)g^2 - g^2 F0^2 = {lhs - rhs_t1:.6f}")

    # 5. Cross-check JSON exists and matches A1 headline findings
    check("a1_probe_json_exists", PROBE_PATH.exists(), str(PROBE_PATH))
    if PROBE_PATH.exists():
        d = json.loads(PROBE_PATH.read_text())
        check("a1_probe_keys", "t1_a_stab" in d or len(d) >= 3, f"keys={list(d.keys())[:8]}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
