#!/usr/bin/env python3
"""Independent exact integer arithmetic cross-check for DiscreteParsevalZ7.lean.

Verifies over Z[zeta_7] = Z[z] / (1 + z + z^2 + z^3 + z^4 + z^5 + z^6) (zero floats
except for the explicit real-valued Galois caveat note):
1. Cyclotomic sum = 0 and 1D character orthogonality sum_{x in Z_7} w^{kx} = 7 * delta_{k,0}.
2. Exact x3 (mod 7) bijection between Cbar_7 closed neighborhood {0,2,3,4,5} and B_0^1.
3. Exact Galois-closure counts on Z_7^d for d=1..4 (proving d=1 and d=2 have 0 surviving
   modes, and d=3 is the first dimension with surviving modes: 8 lines = 48 modes).
4. Exact B_0^3-avoidance, marginal balance (= 7), and Parseval split (2401 + 14406 = 16807)
   for the hyperplane u_0 + 2*u_1 + 3*u_2 = 0 in Z_7^3.
5. Explicit real-valued caveat on Z_7^1 showing dft(x, 1) = dft(x, 2) = 0 does NOT force
   dft(x, 3) = 0 when x is irrational (Galois closure requires Z/Q values).
"""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path


def z7_add(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x + y for x, y in zip(a, b))


def z7_mul(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    t = [0] * 11
    for i in range(6):
        for j in range(6):
            t[i + j] += a[i] * b[j]
    s = [t[i] + (t[i + 7] if i + 7 < 11 else 0) for i in range(7)]
    return tuple(s[i] - s[6] for i in range(6))


def z7_conj(a: tuple[int, ...]) -> tuple[int, ...]:
    c0, c1, c2, c3, c4, c5 = a
    return (c0 - c1, -c1, c5 - c1, c4 - c1, c3 - c1, c2 - c1)


def z7_abs_sq(a: tuple[int, ...]) -> tuple[int, ...]:
    return z7_mul(a, z7_conj(a))


def z7_embed(n: int) -> tuple[int, ...]:
    return (n, 0, 0, 0, 0, 0)


ZERO = (0, 0, 0, 0, 0, 0)


def w(k: int) -> tuple[int, ...]:
    k %= 7
    if k == 6:
        return (-1, -1, -1, -1, -1, -1)
    v = [0] * 6
    v[k] = 1
    return tuple(v)


def in_b0_coord(c: int) -> bool:
    return (c % 7) not in (3, 4)


def in_b0(chi: tuple[int, ...]) -> bool:
    return all(in_b0_coord(c) for c in chi)


def dft_int(d: int, fn) -> dict[tuple[int, ...], tuple[int, ...]]:
    domain = list(itertools.product(range(7), repeat=d))
    support = [(u, fn(u)) for u in domain if fn(u) != 0]
    out = {}
    for chi in domain:
        acc = ZERO
        for u, v in support:
            dot = sum(a * b for a, b in zip(chi, u)) % 7
            acc = z7_add(acc, tuple(v * c for c in z7_conj(w(dot))))
        out[chi] = acc
    return out


def marginal(d: int, fn, chi: tuple[int, ...]) -> list[int]:
    m = [0] * 7
    for u in itertools.product(range(7), repeat=d):
        v = fn(u)
        if v != 0:
            dot = sum(a * b for a, b in zip(chi, u)) % 7
            m[dot] += v
    return m


def galois_stats(d: int) -> dict:
    total = 7**d
    b0_count = 5**d
    a0_count = total - b0_count
    galois_killed = 0
    galois_surviving = 0
    surviving_lines = []
    for chi in itertools.product(range(7), repeat=d):
        if all(c == 0 for c in chi):
            continue
        hits_b0 = any(in_b0(tuple((k * c) % 7 for c in chi)) for k in range(1, 7))
        if hits_b0:
            galois_killed += 1
        else:
            galois_surviving += 1
            if d == 3 and chi[0] == 1:
                surviving_lines.append(list(chi))
    assert 1 + galois_killed + galois_surviving == total
    entry = {
        "d": d,
        "total_modes": total,
        "B0_count": b0_count,
        "A0_count": a0_count,
        "nonzero_modes": total - 1,
        "galois_killed_by_B0": galois_killed,
        "galois_surviving": galois_surviving,
    }
    if d == 3:
        entry["surviving_lines_normalized"] = surviving_lines
    return entry


def main() -> None:
    # 1. Cyclotomic sum & 1D character orthogonality
    cyc_sum = ZERO
    for x in range(7):
        cyc_sum = z7_add(cyc_sum, w(x))
    assert cyc_sum == ZERO

    for k in range(7):
        s = ZERO
        for x in range(7):
            s = z7_add(s, w(k * x))
        assert s == (z7_embed(7) if k == 0 else ZERO)

    # 2. x3 bijection between Cbar_7 closed neighborhood and B_0^1
    cbar7_nbr = [x for x in range(7) if x not in (1, 6)]
    mapped_b0 = sorted((3 * x) % 7 for x in cbar7_nbr)
    assert mapped_b0 == [0, 1, 2, 5, 6]

    # 3. Mode counts for d=1..4
    stats = [galois_stats(d) for d in (1, 2, 3, 4)]
    assert stats[0]["galois_surviving"] == 0
    assert stats[1]["galois_surviving"] == 0
    assert stats[2]["galois_surviving"] == 48
    assert len(stats[2]["surviving_lines_normalized"]) == 8

    # 4. d=3 hyperplane witness u_0 + 2*u_1 + 3*u_2 = 0
    fn = lambda u: 1 if (u[0] + 2 * u[1] + 3 * u[2]) % 7 == 0 else 0
    hat = dft_int(3, fn)
    size = sum(fn(u) for u in itertools.product(range(7), repeat=3))
    b0_violations = 0
    all_b0_marginals_eq_7 = True
    non_b0_parseval = ZERO
    full_parseval = ZERO
    nonzero_support = []
    for chi, val in hat.items():
        sq = z7_abs_sq(val)
        full_parseval = z7_add(full_parseval, sq)
        if val != ZERO and any(c != 0 for c in chi):
            nonzero_support.append(list(chi))
        if in_b0(chi):
            if any(c != 0 for c in chi):
                if val != ZERO:
                    b0_violations += 1
                if marginal(3, fn, chi) != [7] * 7:
                    all_b0_marginals_eq_7 = False
        else:
            non_b0_parseval = z7_add(non_b0_parseval, sq)
    assert size == 49
    assert b0_violations == 0
    assert all_b0_marginals_eq_7
    assert full_parseval == z7_embed(343 * 49)
    assert non_b0_parseval == z7_embed(343 * 49 - 49 * 49)
    assert len(nonzero_support) == 6

    # 5. Real-valued caveat on Z_7^1:
    # x(u) = (1 + 2*cos(6*pi*u/7)) / 7 satisfies sum x = 1, x_hat(1)=x_hat(2)=0,
    # yet |x_hat(3)| = |x_hat(4)| = 1 != 0.
    xs = [(1.0 + 2.0 * math.cos(6.0 * math.pi * u / 7.0)) / 7.0 for u in range(7)]
    dft_real = []
    for k in range(7):
        re = sum(xs[u] * math.cos(-2.0 * math.pi * k * u / 7.0) for u in range(7))
        im = sum(xs[u] * math.sin(-2.0 * math.pi * k * u / 7.0) for u in range(7))
        dft_real.append(math.hypot(re, im))
    assert abs(dft_real[0] - 1.0) < 1e-12
    assert max(dft_real[1], dft_real[2], dft_real[5], dft_real[6]) < 1e-12
    assert abs(dft_real[3] - 1.0) < 1e-12
    assert abs(dft_real[4] - 1.0) < 1e-12

    result = {
        "cyclotomic_sum_zero": True,
        "char_orthog_1d_exact": True,
        "times3_cbar7_nbr_to_B0": {"cbar7_nbr": cbar7_nbr, "mapped_B0": mapped_b0},
        "mode_counts_by_dim": stats,
        "d3_witness": {
            "hyperplane": "u0 + 2*u1 + 3*u2 = 0 mod 7",
            "size": size,
            "b0_nonzero_violations": b0_violations,
            "all_b0_marginals_eq_7": all_b0_marginals_eq_7,
            "dc_sq": size * size,
            "non_b0_parseval_exact": list(non_b0_parseval),
            "full_parseval_exact": list(full_parseval),
            "nonzero_non_dc_support": nonzero_support,
        },
        "real_valued_galois_caveat": {
            "d": 1,
            "function": "x(u) = (1 + 2*cos(6*pi*u/7)) / 7",
            "dft_magnitudes": [round(v, 15) for v in dft_real],
            "note": "B_0^1 = {0,1,2,5,6} vanishes over R while modes 3,4 have |xhat|=1.0 (Galois closure holds over Z/Q, not R).",
        },
    }

    out_path = Path(__file__).with_name("output.json")
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
