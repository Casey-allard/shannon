#!/usr/bin/env python3
"""Exact minimum rank of F2 group-circulant fitting matrices for Q_H.

F2[Z7^2] splits as F2 x F8^16 (16 Frobenius orbits of size3 of nonzero
characters).  Multiplication by f has F2-rank 1_{fhat(0)!=0} + 3*#(nonzero
size-3 orbits).  With f(0)=1 and f supported on S0 (26 free bits) we enumerate
all subsets of <=3 nonzero orbits and solve the corresponding F2 linear
systems, certifying whether rank <=10 is possible.
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from qh_common import S0  # noqa: E402

# F8 = F2[a]/(a^3+a+1); encode element bits b0+b1 a+b2 a^2
MOD = 0b1011  # x^3+x+1


def mul8(x, y):
    r = 0
    for i in range(3):
        if (y >> i) & 1:
            r ^= x << i
    for i in range(4, 2, -1):
        if (r >> i) & 1:
            r ^= MOD << (i - 3)
    return r & 7


POW = [1] * 7
for i in range(1, 7):
    POW[i] = mul8(POW[i - 1], 2)  # a=2, order7


def f2_rank_solve(M, b):
    """Return (consistent, rank) for M x = b over F2; M,b numpy uint8."""
    A = np.array(M, dtype=np.uint8).copy()
    rhs = np.array(b, dtype=np.uint8).copy()
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c]:
                piv = i; break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        rhs[[r, piv]] = rhs[[piv, r]]
        # eliminate all other rows
        rows = np.where(A[:, c])[0]
        rows = rows[rows != r]
        if len(rows):
            A[rows] ^= A[r]
            rhs[rows] ^= rhs[r]
        r += 1
    # inconsistent row 0=1?
    if np.any((A[:, :].sum(axis=1) == 0) & (rhs == 1)):
        return False, r
    return True, r


def f2_solve(M, b):
    """Return a particular F2 solution or None."""
    A = np.array(M, dtype=np.uint8).copy()
    rhs = np.array(b, dtype=np.uint8).copy()
    m, n = A.shape
    pivcols = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c]:
                piv = i; break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        rhs[[r, piv]] = rhs[[piv, r]]
        rows = np.where(A[:, c])[0]
        rows = rows[rows != r]
        if len(rows):
            A[rows] ^= A[r]
            rhs[rows] ^= rhs[r]
        pivcols.append(c)
        r += 1
    if np.any((A.sum(axis=1) == 0) & (rhs == 1)):
        return None
    x = np.zeros(n, dtype=np.uint8)
    for i, c in enumerate(pivcols):
        x[c] = rhs[i]
    return x


def main():
    S = sorted(S0((1, 2, 3)) - {(0, 0)})  # 26 vars; f(0,0)=1 fixed
    nv = len(S)
    chars = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0)]
    # Frobenius orbits under (a,b)->2(a,b)
    seen = set(); orbits = []
    for a, b in chars:
        if (a, b) in seen:
            continue
        orb = {(a, b)}
        cur = (a, b)
        while True:
            nxt = ((2 * cur[0]) % 7, (2 * cur[1]) % 7)
            if nxt in orb:
                break
            orb.add(nxt)
            cur = nxt
        orb = frozenset(orb)
        seen |= orb
        orbits.append(tuple(sorted(orb)))
    orbits = sorted(orbits, key=lambda o: o[0])
    assert len(orbits) == 16
    # For each orbit representative, build 3x26 F2 linear map for fhat values
    # fhat(chi) = sum_s f_s chi(s); contribution of f(0,0)=1 is constant 1.
    rows = []  # each row (orbit_idx, bit_idx, coeffs, const)
    orbit_rows = []
    for oi, orb in enumerate(orbits):
        a, b = orb[0]
        # coefficients in F8 for each variable
        coeff = [POW[(a * s[0] + b * s[1]) % 7] for s in S]
        # value = 1 + sum f_s coeff_s
        # build 3 bit equations: for bit q, sum_s f_s * bit(coeff_s,q) = (1 + bit(value, q))? value=0 -> bit(1 + sum)=0 -> sum = bit(1)=1 for q=0 only.
        mat = np.zeros((3, nv), dtype=np.uint8)
        rhs = np.zeros(3, dtype=np.uint8)
        for s_i, c in enumerate(coeff):
            for q in range(3):
                if (c >> q) & 1:
                    mat[q, s_i] = 1
        # 1 + sum=0 => sum=1: in F8 element 1 has bit0=1
        rhs[0] = 1
        orbit_rows.append((oi, mat, rhs))
    # Also constraint on trivial character fhat(0)=1+sum_s f_s: bit value either 0 or1.
    triv_coeff = np.ones((1, nv), dtype=np.uint8)
    # enumerate subsets of allowed nonzero orbits of size k<=3
    findings = {}
    for k in range(0, 4):
        feasible = []
        for allow in itertools.combinations(range(16), k):
            allow_set = set(allow)
            mats = []
            rhss = []
            for oi in range(16):
                if oi not in allow_set:
                    _, mat, rhs = orbit_rows[oi]
                    mats.append(mat); rhss.append(rhs)
            M = np.vstack(mats) if mats else np.zeros((0, nv), dtype=np.uint8)
            bb = np.concatenate(rhss) if rhss else np.zeros(0, dtype=np.uint8)
            # try trivial fourier value t=0 or1: 1+sum f_s = t => sum f_s = 1+t
            for t in (0, 1):
                const = (1 + t) % 2
                MM = np.vstack([M, np.ones((1, nv), dtype=np.uint8)])
                BBB = np.concatenate([bb, np.array([const], dtype=np.uint8)])
                xsol = f2_solve(MM, BBB)
                if xsol is not None:
                    # actual F2 rank: trivial character (dim1) + 3 per nonzero
                    # Frobenius orbit of size3 with nonzero Fourier value.
                    triv_val = 1 ^ int(xsol.sum() % 2)
                    vals = []
                    for oi in range(16):
                        aa, bb2 = orbits[oi][0]
                        val = 1  # f(0,0)=1 contribution
                        for si, s in enumerate(S):
                            if xsol[si]:
                                val ^= POW[(aa * s[0] + bb2 * s[1]) % 7]
                        vals.append(int(val))
                    nz = sum(1 for val in vals if val != 0)
                    actual_rank = (1 if triv_val else 0) + 3 * nz
                    feasible.append({"allowed_orbits": list(allow), "trivial": t,
                                     "rank_bound_from_allowed": (1 if t else 0) + 3 * k,
                                     "actual_rank": int(actual_rank),
                                     "actual_nonzero_size3_orbits": int(nz),
                                     "fourier_values_on_orbits": vals})
        findings[k] = feasible
        print("k", k, "feasible count", len(feasible),
              [{"allowed": f["allowed_orbits"], "t": f["trivial"],
                "actual_rank": f["actual_rank"], "nz": f["actual_nonzero_size3_orbits"]}
               for f in feasible[:4]], flush=True)
    # Note: rank of fhat trivial nonzero is1, and each nonzero size3 orbit rank3.
    out = {"nvars": nv, "n_orbits": len(orbits), "orbits": [list(o) for o in orbits],
           "findings_by_allowed_k": {str(k): v for k, v in findings.items()},
           "min_rank_candidate": min([min([x["actual_rank"] for x in v], default=999)
                                      for v in findings.values()]),
           "note": "actual_rank computed from the solved f (trivial dim1 + 3 per nonzero Frobenius orbit); allowing k orbits does not force all k nonzero."}
    (OUT / "07_qh_f2_circulant.json").write_text(json.dumps(out, indent=2))
    print("min rank over F2 group-circulant (k<=3):", out["min_rank_candidate"], flush=True)


if __name__ == "__main__":
    main()
