#!/usr/bin/env python3
"""Exact-rational checks of the conic primal/dual sign conventions used in
SEMANTICS_PROOF.md (agent qd-p1-w13, Pod 1).

Everything decisive is Fraction arithmetic; no floats decide any sign.
Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/farkas_conventions_check.py
Writes only outputs/farkas_conventions_check.json (relative to this dir).
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "outputs"


def frac(x):
    return Fraction(x)


class Q2:
    """Exact a + b*sqrt(2), a,b in Q (only used for the svec identity check)."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __eq__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return self.a == o.a and self.b == o.b

    def __repr__(self):
        return f"Q2({self.a},{self.b})"


def check_nonneg_farkas_infeasible():
    """System x>=1, x<=0 in CLARABEL form A x + s = b, s in R_+^2.

    Constraint c1: x - 1 >= 0  -> A row -1, b=-1, slack = b - A x = x-1.
    Constraint c2: -x >= 0     -> A row +1, b=0,  slack = b - A x = -x.
    Farkas z=(1,1) in dual cone R_+^2: A^T z = 0, b^T z = -1 < 0.
    """
    A = [[-1], [1]]
    b = [-1, 0]
    z = [1, 1]
    # A^T z and b^T z exactly
    Atz = [sum(A[r][j] * z[r] for r in range(2)) for j in range(1)]
    btz = sum(b[r] * z[r] for r in range(2))
    # For any x: z^T (b - A x) = -1 identically
    # coefficient of x: -sum_r z_r A_r0
    coeff_x = -sum(z[r] * A[r][0] for r in range(2))
    const = sum(z[r] * b[r] for r in range(2))
    ok = (Atz == [0]) and (btz < 0) and (coeff_x == 0) and (const == -1)
    return {
        "name": "nonneg-cone Farkas infeasibility",
        "A": A, "b": b, "z": z,
        "A^T z": Atz, "b^T z": btz,
        "identity z^T(b-Ax)": f"{coeff_x}*x + ({const})",
        "passed": ok,
        "proves": "no x satisfies both x-1>=0 and -x>=0; assumption-free",
    }


def check_psd_maxp_dual_sign():
    """Tiny PSD bound example with the sign identity of the note.

    Primal: max p(x)=x subject to M(x) = [[1+x,0],[0,1-x]] >= 0.
    Constraints equivalent to -1 <= x <= 1.  Optimum x*=1.
    M0 = I, M1 = diag(1,-1).  svec (row-major upper triangle with sqrt2
    off-diagonal scaling) gives svec(M0)=(1,0,1), svec(M1)=(1,0,-1).
    CLARABEL-type row: A_psd = -svec(M1) = (-1,0,1), b_psd=svec(M0).
    Dual slack-matrix Y = diag(0,1) >= 0, i.e. z=svec(Y)=(0,0,1).
    Stationarity A^T z = e_p: -<Y,M1> = -(0*1 + 1*(-1)) = 1.
    D = b^T z = <Y,M0> = 0*1 + 1*1 = 1.
    For feasible x: D - p(x) = 1 - x = Tr(Y M(x)) = z^T svec(M(x)) >= 0.
    """
    M0 = [[1, 0], [0, 1]]
    M1 = [[1, 0], [0, -1]]
    Y = [[0, 0], [0, 1]]
    svecM0 = [1, 0, 1]
    svecM1 = [1, 0, -1]
    A_psd = [-v for v in svecM1]
    b_psd = svecM0
    svecY = [0, 0, 1]
    Atz = sum(A_psd[k] * svecY[k] for k in range(3))
    D = sum(b_psd[k] * svecY[k] for k in range(3))
    # Check identity for several rational x values (all feasible & infeasible).
    samples = []
    for x in [Fraction(-1), Fraction(0), Fraction(1), Fraction(1, 3), Fraction(-2), Fraction(2)]:
        Mx = [[M0[i][j] + x * M1[i][j] for j in range(2)] for i in range(2)]
        trYM = sum(Y[i][j] * Mx[i][j] for i in range(2) for j in range(2))
        # svec(M(x)) = svecM0 + x svecM1
        svecMx = [svecM0[k] + x * svecM1[k] for k in range(3)]
        zTs = sum(svecY[k] * svecMx[k] for k in range(3))
        psd = (Mx[0][0] >= 0 and Mx[1][1] >= 0 and Mx[0][0] * Mx[1][1] - Mx[0][1] * Mx[1][0] >= 0)
        samples.append({
            "x": str(x), "feasible_PSD": psd,
            "D_minus_p": str(D - x), "Tr(YM)": str(trYM),
            "z_svecM": str(zTs),
            "identity_holds": (D - x == trYM == zTs),
            "bound_holds_if_feasible": (not psd) or (x <= D),
        })
    ok = (Atz == 1) and (D == 1) and all(s["identity_holds"] for s in samples) \
        and all(s["bound_holds_if_feasible"] for s in samples)
    return {
        "name": "PSD max-p duality sign (Y>=0, A^T z = e_p, D=b^T z)",
        "M0": M0, "M1": M1, "Y": Y,
        "svecY": svecY, "A_psd": A_psd, "b_psd": b_psd,
        "A^T z": Atz, "D": D,
        "samples": samples, "passed": ok,
        "proves": "x <= D = 1 for every feasible x; equality at x=1",
    }


def check_psd_zero_bound_toy():
    """Tiny model where x=0 is feasible and the useful (exclusion) bound is D=0.

    max x s.t. M(x)=diag(1+x,1-x) >= 0 and x <= 0.
    Inequality row in Gx<=h form: G=[1], h=[0].
    Certificate: Y=0 (PSD), lambda=1 >= 0.
    Stationarity: e_p = G^T lambda - <Y, M1> = 1 - 0 = 1.  D = lambda*h +
    <Y,M0> = 0.  Identity: D - p(x) = lambda*(h-Gx) + Tr(Y M(x)) = -x >=0 on
    {x<=0}.  This certifies p(x)=x <= 0, i.e. no feasible point with p>0.
    (D<0 is impossible here because x=0 is feasible: 0=p(0)<=D.)
    """
    lam = Fraction(1)
    Y = [[0, 0], [0, 0]]
    D = lam * 0 + 0
    Atz = lam * 1 - 0
    samples = []
    for x in [Fraction(-3, 2), Fraction(-1), Fraction(0), Fraction(1, 2), Fraction(1)]:
        feasible = (-1 <= x <= 1) and (x <= 0)
        Dmpx = D - x
        rhs = lam * (0 - x) + 0
        samples.append({"x": str(x), "feasible": feasible,
                        "D_minus_p": str(Dmpx), "lambda*(h-Gx)+Tr(YM)": str(rhs),
                        "identity_holds": Dmpx == rhs,
                        "bound_holds_if_feasible": (not feasible) or (x <= D)})
    ok = (Atz == 1) and (D == 0) and all(s["identity_holds"] for s in samples) \
        and all(s["bound_holds_if_feasible"] for s in samples)
    return {
        "name": "D=0 exclusion toy (x=0 feasible, no p>0 point)",
        "lambda": str(lam), "Y": Y, "A^T z": str(Atz), "D": str(D),
        "samples": samples, "passed": ok,
        "proves": "p(x)<=D=0 on the feasible set; no feasible point has p>0",
    }


def check_svec_identity():
    """Exact Q(sqrt2) check that svec pairing equals matrix trace pairing.

    svec(M) = (M11, sqrt2*M12, M22) for 2x2 symmetric M.
    For Z,M rational symmetric: svec(Z)^T svec(M) = Tr(ZM).
    And reconstruction Z_ii=z_ii, Z_ij=z_ij/sqrt2 gives the same pairing.
    """
    Z = [[Fraction(2), Fraction(-1, 3)], [Fraction(-1, 3), Fraction(5, 7)]]
    M = [[Fraction(3, 2), Fraction(4, 5)], [Fraction(4, 5), Fraction(-2, 9)]]
    def svec(W):
        return [Q2(W[0][0]), Q2(0, W[0][1]), Q2(W[1][1])]  # sqrt2 * offdiag
    z = svec(Z)
    m = svec(M)
    pairing = Q2(0)
    for i in range(3):
        pairing = pairing + z[i] * m[i]
    tr = sum(Z[i][j] * M[i][j] for i in range(2) for j in range(2))
    # reconstruct the off-diagonal matrix entry: z[1] = sqrt2 * Z12, so
    # Z12 = z[1]/sqrt2 = z[1] * (sqrt2/2) = z[1] * Q2(0, 1/2).
    Zr12 = z[1] * Q2(0, Fraction(1, 2))
    ok = (pairing == Q2(tr)) and (pairing.b == 0) and (Zr12 == Q2(Z[0][1]))
    return {
        "name": "svec scaling identity",
        "svecZ": [str(x) for x in [(z[0].a, z[0].b), (z[1].a, z[1].b), (z[2].a, z[2].b)]],
        "pairing": str((pairing.a, pairing.b)),
        "Tr(ZM)": str(tr),
        "reconstructed_Z12": str((Zr12.a, Zr12.b)),
        "passed": bool(ok),
        "proves": "z^T svec(M) = Tr(Z M) with Z_ij=z_ij/sqrt(2) for i!=j",
    }


def main():
    checks = [
        check_nonneg_farkas_infeasible(),
        check_psd_maxp_dual_sign(),
        check_psd_zero_bound_toy(),
        check_svec_identity(),
    ]
    all_ok = all(c["passed"] for c in checks)
    result = {
        "agent": "qd-p1-w13",
        "purpose": "exact-rational sign/convention checks for SEMANTICS_PROOF.md",
        "arithmetic": "fractions.Fraction (+ Q(sqrt2) only for the svec identity)",
        "all_passed": all_ok,
        "checks": checks,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "farkas_conventions_check.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    for c in checks:
        print(f"[{'PASS' if c['passed'] else 'FAIL'}] {c['name']}")
    print("all_passed =", all_ok)
    if not all_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
