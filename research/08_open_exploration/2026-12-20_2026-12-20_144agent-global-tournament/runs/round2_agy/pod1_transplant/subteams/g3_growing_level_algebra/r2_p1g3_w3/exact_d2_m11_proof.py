#!/opt/homebrew/opt/python@3.15/bin/python3
"""Standalone ZERO-FLOAT exact Q(rho) proof that the commutative Schur-ring
integrality program on C_7^{boxtimes 2}:
    n_0 = M,  n_edge = 0,  n_k in Z_{>=0},  sum n_k = M^2,  S_m = (Q^(2) n)_m >= 0
has ZERO solutions at M = 11 (proving alpha(C_7^{boxtimes 2}) <= 10 without
rank, submodularity, SDP, or even the parity condition n_k in 2 Z_{>=0}!),
while containing the real C_7^{boxtimes 2} M = 10 independent set as a
positive control.

Uses strictly Python stdlib fractions.Fraction in Q(rho), rho = 2*cos(pi/7),
rho^3 - rho^2 - 2*rho + 1 = 0. Zero floating-point arithmetic is used in any
proof decision!
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

OUT = Path(__file__).parent / "exact_d2_m11_output.json"

ZERO: tuple[Fraction, Fraction, Fraction] = (Fraction(0), Fraction(0), Fraction(0))
ONE: tuple[Fraction, Fraction, Fraction] = (Fraction(1), Fraction(0), Fraction(0))
RHO: tuple[Fraction, Fraction, Fraction] = (Fraction(0), Fraction(1), Fraction(0))


def build_rho_interval(bisections: int = 40) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure of rho = 2*cos(pi/7), the largest root of
    f(x) = x^3 - x^2 - 2x + 1."""
    def f(x: Fraction) -> Fraction:
        return x * x * x - x * x - 2 * x + 1

    lo = Fraction(18019377358, 10**10)
    hi = Fraction(18019377359, 10**10)
    assert f(lo) < 0 < f(hi)
    # Also confirm f(1) < 0, f(0) > 0, f(-2) < 0 so there is only 1 root in (1, 2).
    assert f(Fraction(-2)) < 0 < f(Fraction(0)) and f(Fraction(1)) < 0 < f(Fraction(2))
    for _ in range(bisections):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert f(lo) < 0 < f(hi)
    return lo, hi


def qadd(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def qsub(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def qmul(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    """Multiply in Q[x]/(x^3 - x^2 - 2x + 1): x^3 = -1 + 2x + x^2, x^4 = -1 + x + 3x^2."""
    c = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            c[i + j] += a[i] * b[j]
    return (c[0] - c[3] - c[4], c[1] + 2 * c[3] + c[4], c[2] + c[3] + 3 * c[4])


def qpow(a: tuple[Fraction, Fraction, Fraction], e: int) -> tuple[Fraction, Fraction, Fraction]:
    res = ONE
    for _ in range(e):
        res = qmul(res, a)
    return res


def qinv(a: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    """Exact multiplicative inverse in Q(rho) via extended Euclidean algorithm."""
    def trim(p: list[Fraction]) -> list[Fraction]:
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        return p

    def divmod_p(u: list[Fraction], v: list[Fraction]) -> tuple[list[Fraction], list[Fraction]]:
        u, v = trim(list(u)), trim(list(v))
        q = [Fraction(0)] * max(1, len(u) - len(v) + 1)
        while len(u) >= len(v) and u != [Fraction(0)]:
            deg = len(u) - len(v)
            coef = u[-1] / v[-1]
            q[deg] = coef
            for i in range(len(v)):
                u[deg + i] -= coef * v[i]
            u = trim(u)
        return trim(q), u

    def mul_p(u: list[Fraction], v: list[Fraction]) -> list[Fraction]:
        r = [Fraction(0)] * (len(u) + len(v) - 1)
        for i, ai in enumerate(u):
            for j, bj in enumerate(v):
                r[i + j] += ai * bj
        return trim(r)

    def sub_p(u: list[Fraction], v: list[Fraction]) -> list[Fraction]:
        m = max(len(u), len(v))
        return trim([(u[i] if i < len(u) else Fraction(0)) - (v[i] if i < len(v) else Fraction(0)) for i in range(m)])

    r0 = [Fraction(1), Fraction(-2), Fraction(-1), Fraction(1)]
    r1 = trim(list(a))
    t0, t1 = [Fraction(0)], [Fraction(1)]
    while r1 != [Fraction(0)]:
        q, r2 = divmod_p(r0, r1)
        r0, r1 = r1, r2
        t0, t1 = t1, sub_p(t0, mul_p(q, t1))
    assert len(r0) == 1 and r0[0] != 0
    s = [c / r0[0] for c in t0]
    s += [Fraction(0)] * (3 - len(s))
    res = (s[0], s[1], s[2])
    assert qmul(a, res) == ONE
    return res


def qbound(
    a: tuple[Fraction, Fraction, Fraction],
    lo_r: Fraction,
    hi_r: Fraction,
) -> tuple[Fraction, Fraction]:
    """Sound exact rational interval [lo, hi] containing a(rho) for rho in [lo_r, hi_r]."""
    if a[2] == 0:
        v1 = a[0] + a[1] * lo_r
        v2 = a[0] + a[1] * hi_r
        return (v1, v2) if v1 <= v2 else (v2, v1)
    v1 = a[0] + a[1] * lo_r + a[2] * lo_r * lo_r
    v2 = a[0] + a[1] * hi_r + a[2] * hi_r * hi_r
    vx = -a[1] / (2 * a[2])
    if lo_r < vx < hi_r:
        vv = a[0] + a[1] * vx + a[2] * vx * vx
        return min(v1, v2, vv), max(v1, v2, vv)
    return min(v1, v2), max(v1, v2)


def lee_dist7(x: int) -> int:
    r = x % 7
    return min(r, 7 - r)


def orbit_size(k: tuple[int, int, int, int]) -> int:
    num = math.factorial(sum(k))
    den = 1
    deg = 1
    for j, kj in enumerate(k):
        den *= math.factorial(kj)
        if j > 0:
            deg *= 2 ** kj
    return (num // den) * deg


def orbits_d2() -> list[tuple[int, int, int, int]]:
    res = []
    for k0 in range(3):
        for k1 in range(3 - k0):
            for k2 in range(3 - k0 - k1):
                res.append((k0, k1, k2, 2 - k0 - k1 - k2))
    return res


def main() -> None:
    lo_r, hi_r = build_rho_interval(40)
    orbs = orbits_d2()
    sizes = [orbit_size(k) for k in orbs]
    N_orb = len(orbs)
    assert N_orb == 10 and sum(sizes) == 49

    # Exact P^(1) of C_7 in Q(rho)
    two = (Fraction(2), Fraction(0), Fraction(0))
    c1 = (Fraction(-2), Fraction(0), Fraction(1))     # 2cos(2pi/7) = rho^2 - 2
    c2 = (Fraction(1), Fraction(1), Fraction(-1))     # 2cos(4pi/7) = 1 + rho - rho^2
    c3 = (Fraction(0), Fraction(-1), Fraction(0))     # 2cos(6pi/7) = -rho
    P1 = [
        [ONE, two, two, two],
        [ONE, c1, c2, c3],
        [ONE, c2, c3, c1],
        [ONE, c3, c1, c2],
    ]

    # Exact Q^(2)[m, k] = (v_m / v_k) * P^(2)[m, k] in Q(rho)
    Q2: list[list[tuple[Fraction, Fraction, Fraction]]] = [[ZERO] * N_orb for _ in range(N_orb)]
    for mi, m in enumerate(orbs):
        poly: dict[tuple[int, int, int, int], tuple[Fraction, Fraction, Fraction]] = {(0, 0, 0, 0): ONE}
        for i in range(4):
            for _ in range(m[i]):
                np2: dict[tuple[int, int, int, int], tuple[Fraction, Fraction, Fraction]] = {}
                for exp, cf in poly.items():
                    for j in range(4):
                        e2 = list(exp)
                        e2[j] += 1
                        key = (e2[0], e2[1], e2[2], e2[3])
                        np2[key] = qadd(np2.get(key, ZERO), qmul(cf, P1[i][j]))
                poly = np2
        for ki, k in enumerate(orbs):
            sc = Fraction(sizes[mi], sizes[ki])
            val = poly.get(k, ZERO)
            Q2[mi][ki] = (val[0] * sc, val[1] * sc, val[2] * sc)

    idx_0 = orbs.index((2, 0, 0, 0))
    free_idxs = [i for i, k in enumerate(orbs) if i != idx_0 and not (k[2] == 0 and k[3] == 0)]
    bge1_idxs = [i for i, m in enumerate(orbs) if m != (2, 0, 0, 0) and m[3] == 0]
    keep = [i for i in bge1_idxs if i != orbs.index((0, 0, 2, 0))]
    p1 = [orbs[i] for i in free_idxs].index((0, 0, 0, 2))
    p2 = [orbs[i] for i in free_idxs].index((0, 0, 1, 1))
    cols5 = [j for j in range(7) if j not in (p1, p2)]

    # Exact Gauss-Jordan inversion of 5x5 block M5 over Q(rho)
    aug = []
    for r_i, mi in enumerate(keep):
        aug.append([Q2[mi][free_idxs[c]] for c in cols5] + [ONE if j == r_i else ZERO for j in range(5)])
    aug.append([ONE] * 5 + [ONE if j == 4 else ZERO for j in range(5)])
    for i in range(5):
        piv = qinv(aug[i][i])
        aug[i] = [qmul(piv, x) for x in aug[i]]
        for r in range(5):
            if r != i and aug[r][i] != ZERO:
                f = aug[r][i]
                aug[r] = [qsub(aug[r][c], qmul(f, aug[i][c])) for c in range(10)]
    M5_inv = [aug[r][5:] for r in range(5)]

    # Verify M5 * M5_inv == I_5 exactly in Q(rho)
    M5 = [[Q2[keep[r]][free_idxs[c]] for c in cols5] for r in range(4)] + [[ONE] * 5]
    for r in range(5):
        for c in range(5):
            acc = ZERO
            for k in range(5):
                acc = qadd(acc, qmul(M5[r][k], M5_inv[k][c]))
            assert acc == (ONE if r == c else ZERO)

    # Exact Lovasz eigenvalues of N = I + (1/rho) A_{C_7} in Q(rho)
    rho_inv = qinv(RHO)
    lam1 = [
        qadd(ONE, qmul(rho_inv, two)),
        qadd(ONE, qmul(rho_inv, c1)),
        qadd(ONE, qmul(rho_inv, c2)),
        ZERO,
    ]
    lam_m = [
        qmul(qmul(qpow(lam1[0], m[0]), qpow(lam1[1], m[1])), qmul(qpow(lam1[2], m[2]), qpow(lam1[3], m[3])))
        for m in orbs
    ]

    # Exact algebraic identity in Q(rho): sum_{m in bge1} lam_m * Q2[m, k] == -lam_0 for all k in free
    neg_lam0 = (-lam_m[idx_0][0], -lam_m[idx_0][1], -lam_m[idx_0][2])
    for fi in free_idxs:
        s = ZERO
        for mi in bge1_idxs:
            s = qadd(s, qmul(lam_m[mi], Q2[mi][fi]))
        assert s == neg_lam0

    def exact_enclosure_check(M: int) -> dict:
        ts = M * M - M
        lov_rhs = qsub((Fraction(49 * M), Fraction(0), Fraction(0)), tuple(Fraction(M * M) * x for x in lam_m[idx_0]))
        rhs_lo, rhs_hi = qbound(lov_rhs, lo_r, hi_r)
        assert rhs_lo > 0
        s_ubs = []
        for mi in keep:
            l_lo, _ = qbound(lam_m[mi], lo_r, hi_r)
            assert l_lo > 0
            s_ubs.append(rhs_hi / l_lo)

        M5_lo = [[qbound(M5_inv[r][c], lo_r, hi_r)[0] for c in range(5)] for r in range(5)]
        M5_hi = [[qbound(M5_inv[r][c], lo_r, hi_r)[1] for c in range(5)] for r in range(5)]
        c0 = [ZERO] * 5
        c1v = [ZERO] * 5
        c2v = [ZERO] * 5
        for r in range(5):
            for i in range(4):
                mi = keep[i]
                mv = (Fraction(-M * sizes[mi]), Fraction(0), Fraction(0))
                c0[r] = qadd(c0[r], qmul(M5_inv[r][i], mv))
                c1v[r] = qsub(c1v[r], qmul(M5_inv[r][i], Q2[mi][free_idxs[p1]]))
                c2v[r] = qsub(c2v[r], qmul(M5_inv[r][i], Q2[mi][free_idxs[p2]]))
            c0[r] = qadd(c0[r], qmul(M5_inv[r][4], (Fraction(ts), Fraction(0), Fraction(0))))
            c1v[r] = qsub(c1v[r], M5_inv[r][4])
            c2v[r] = qsub(c2v[r], M5_inv[r][4])
        c0_b = [qbound(x, lo_r, hi_r) for x in c0]
        c1_b = [qbound(x, lo_r, hi_r) for x in c1v]
        c2_b = [qbound(x, lo_r, hi_r) for x in c2v]
        d_lo = [Fraction(0)] * 5
        d_hi = [Fraction(0)] * 5
        for r in range(5):
            for i in range(4):
                if M5_hi[r][i] > 0:
                    d_hi[r] += M5_hi[r][i] * s_ubs[i]
                if M5_lo[r][i] < 0:
                    d_lo[r] += M5_lo[r][i] * s_ubs[i]

        surviving_boxes = 0
        total_pairs = 0
        for np1 in range(ts + 1):
            for np2 in range(ts - np1 + 1):
                total_pairs += 1
                ok = True
                for r in range(5):
                    lo = c0_b[r][0] + c1_b[r][0] * np1 + c2_b[r][0] * np2 + d_lo[r]
                    hi = c0_b[r][1] + c1_b[r][1] * np1 + c2_b[r][1] * np2 + d_hi[r]
                    if max(0, math.ceil(lo)) > min(ts, math.floor(hi)):
                        ok = False
                        break
                if ok:
                    surviving_boxes += 1
        return {
            "M": M,
            "target_sum": ts,
            "total_simplex_pairs": total_pairs,
            "surviving_integer_boxes": surviving_boxes,
            "lov_rhs_interval": [float(rhs_lo), float(rhs_hi)],
            "s_ubs_keep_order": [float(x) for x in s_ubs],
            "_bounds_fn": lambda np1, np2: [
                (
                    c0_b[r][0] + c1_b[r][0] * np1 + c2_b[r][0] * np2 + d_lo[r],
                    c0_b[r][1] + c1_b[r][1] * np1 + c2_b[r][1] * np2 + d_hi[r],
                )
                for r in range(5)
            ],
        }

    m11_res = exact_enclosure_check(11)
    assert m11_res["surviving_integer_boxes"] == 0
    m11_out = {k: v for k, v in m11_res.items() if not k.startswith("_")}

    # Positive control: exact C_7^{boxtimes 2} M=10 independent set MUST satisfy the exact enclosure!
    pts = list(itertools.product(range(7), repeat=2))
    adj = [0] * 49
    for i in range(49):
        for j in range(i + 1, 49):
            if ((pts[i][0] - pts[j][0]) % 7 in (0, 1, 6)) and ((pts[i][1] - pts[j][1]) % 7 in (0, 1, 6)):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    found: list[int] = []
    def find10(cand: int, chosen: list[int]) -> bool:
        if len(chosen) == 10:
            found.extend(chosen)
            return True
        if len(chosen) + cand.bit_count() < 10:
            return False
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            chosen.append(v)
            if find10(cand & ~lsb & ~adj[v], chosen):
                return True
            chosen.pop()
            cand &= ~lsb
        return False
    assert find10(((1 << 49) - 1) & ~1 & ~adj[0], [0])
    verts10 = [pts[i] for i in found]
    orb_idx = {k: i for i, k in enumerate(orbs)}
    n10 = [0] * N_orb
    for x in verts10:
        for y in verts10:
            h = [0] * 4
            for c in range(2):
                h[lee_dist7(x[c] - y[c])] += 1
            n10[orb_idx[(h[0], h[1], h[2], h[3])]] += 1
    assert sum(n10) == 100 and n10[idx_0] == 10
    v7_10 = [n10[fi] for fi in free_idxs]
    m10_res = exact_enclosure_check(10)
    bnds10 = m10_res["_bounds_fn"](v7_10[p1], v7_10[p2])
    for r, orig_j in enumerate(cols5):
        assert bnds10[r][0] <= Fraction(v7_10[orig_j]) <= bnds10[r][1]
    # Also verify all 10 exact Q(rho) S_m >= 0 for n10
    for mi in range(N_orb):
        acc = ZERO
        for ki in range(N_orb):
            if n10[ki]:
                acc = qadd(acc, tuple(Fraction(n10[ki]) * x for x in Q2[mi][ki]))
        lo_s, _ = qbound(acc, lo_r, hi_r)
        assert lo_s >= 0

    out = {
        "theorem": "No non-negative integer vector n in Z_{>=0}^7 (edge orbits 0, n_0=11, sum n_k = 121) satisfies Q^(2) n >= 0 in Z[rho], proving alpha(C_7^{boxtimes 2}) <= 10 purely from the commutative Schur-ring integrality program (zero rank, zero submodularity, zero SDP, zero even-parity assumption).",
        "status": "computer-assisted (exact arithmetic)",
        "rho_interval_digits": 22,
        "free_orbits": [list(orbs[i]) for i in free_idxs],
        "keep_bge1_orbits": [list(orbs[i]) for i in keep],
        "dropped_bge1_orbit": [0, 0, 2, 0],
        "param_orbits": [list(orbs[free_idxs[p1]]), list(orbs[free_idxs[p2]])],
        "exact_lovasz_identity_verified": "7/7 free columns match -lam_0 identically in Q(rho)",
        "exact_M5_inverse_verified": "M5 @ M5_inv == I_5 identically in Q(rho)",
        "M11_result": m11_out,
        "M10_positive_control": {
            "real_independent_set_size": 10,
            "v7_10": v7_10,
            "strictly_inside_exact_enclosure": True,
            "all_10_exact_S_m_nonneg": True,
            "M10_surviving_integer_boxes": m10_res["surviving_integer_boxes"],
        },
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"EXACT PROOF PASSED: M=11 surviving_boxes={m11_out['surviving_integer_boxes']}/6216; M=10 positive control PASSED (surviving_boxes={m10_res['surviving_integer_boxes']}).")


if __name__ == "__main__":
    main()
