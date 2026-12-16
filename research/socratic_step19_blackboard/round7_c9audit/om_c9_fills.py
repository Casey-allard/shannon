"""Seat Omega, round 7: C9 per-target fills with CORRECTED piece floors.

Claim checked: the r7_tight_fill section-18 'smallest integral fill' (target C9^2 from
powers 0:6, 1:9, 3:63, 4:27) violates the floor theta(part) > alpha(part) >= 2; and what the
smallest admissible fills are once the corrected floors are imposed.

Per target C9^{(j)} receiving N_k vertices from source power k (exact, independent code):
  (F) sum_k N_k 9^{-k} y^k == y^j  (mod m9),  m9 = y^3+27y^2-81y-243
  (B) chi_f budget: sum_k N_k / 2^k <= (9/2)^j
  (P) part floors (each part S from power k>=1 has theta(S)=|S|(th/9)^k irrational, so
      S is not a clique and not perfect: theta(S) > alpha(S) >= max(2, ceil(|S| (4/9)^k)));
      k=1 parts are whole C9's (proper induced subgraphs of C9 are perfect) -> N_1 in 9Z.
  OLD floor (section 18): |S| >= ceil((9/th)^k).
Supports of size 3,4 for j=2..6 (k<=j+6), size 5 for j=2,3 (k<=j+5).
"""
import itertools
import math
from fractions import Fraction as Fr
import mpmath as mp
import functools
print = functools.partial(print, flush=True)

mp.mp.dps = 50
th = mp.mpf(9) * mp.cos(mp.pi / 9) / (1 + mp.cos(mp.pi / 9))

def red(k):
    # y^k mod m9 as integer coefficients (c0,c1,c2)
    v = [1, 0, 0]
    for _ in range(k):
        c0, c1, c2 = v
        # y*v = c0 y + c1 y^2 + c2 y^3 ; y^3 = -27y^2 + 81y + 243
        v = [243 * c2, c0 + 81 * c2, c1 - 27 * c2]
    return v

def single_part_ok(n, k):
    if k == 0:
        return n == 1
    if k == 1:
        return n == 9
    th_part = n * (th / 9) ** k
    alpha_lb = max(2, math.ceil(Fr(n * 4**k, 9**k)))
    return th_part > alpha_lb and n <= 9**k

def new_floor(k):
    if k == 0:
        return 1
    if k == 1:
        return 9
    n = 1
    while not single_part_ok(n, k):
        n += 1
    return n

def old_floor(k):
    return int(mp.ceil((9 / th) ** k))

KMAX = 12
NEWF = {k: new_floor(k) for k in range(KMAX + 1)}
OLDF = {k: old_floor(k) for k in range(KMAX + 1)}
print("floors k: old(ceil thbar^k) / new(min valid single part):")
print("  " + ", ".join(f"{k}:{OLDF[k]}/{NEWF[k]}" for k in range(KMAX + 1)))

def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))

def solve3(M, b):
    d = det3(M)
    if d == 0:
        return None
    sol = []
    for c in range(3):
        Mc = [row[:] for row in M]
        for r in range(3):
            Mc[r][c] = b[r]
        sol.append(Fr(det3(Mc), d))
    return sol

from sympy.ntheory.modular import solve_congruence

def lin_cong(a, c, D):
    """solutions x of a x == c (mod D) as (r, m) or None"""
    D = abs(D)
    a %= D; c %= D
    g = math.gcd(a, D)
    if c % g:
        return None
    m = D // g
    if m == 1:
        return (0, 1)
    return ((c // g) * pow(a // g, -1, m) % m, m)

def line_solve(cols, rhs, ks, floors, budget, fixed):
    """ks: 4 powers (first = parameter). fixed: dict of already-fixed coords (with their col
    contributions already subtracted in rhs). Returns best (total, cost, N) or None."""
    k0, rest = ks[0], ks[1:]
    M = [[cols[k][r] for k in rest] for r in range(3)]
    D = det3(M)
    if D == 0:
        return None
    # v_i(n) = (P_i - n Q_i)/D  via Cramer with rhs b - n*col0
    P, Q = [], []
    for c in range(3):
        Mc = [row[:] for row in M]
        for r in range(3): Mc[r][c] = rhs[r]
        P.append(det3(Mc))
        Mc = [row[:] for row in M]
        for r in range(3): Mc[r][c] = cols[k0][r]
        Q.append(det3(Mc))
    congs = []
    for i in range(3):
        sol = lin_cong(Q[i], P[i], D)  # P - nQ == 0 mod D  <=> nQ == P
        if sol is None:
            return None
        congs.append(sol)
    if k0 == 1:
        congs.append((0, 9))
    cr = solve_congruence(*[c for c in congs if c[1] > 1]) if any(c[1] > 1 for c in congs) else (0, 1)
    if cr is None:
        return None
    r, m = int(cr[0]), int(cr[1])
    lo, hi = Fr(floors[k0]), Fr(budget * 2 ** k0)
    # coordinate i: (P_i - n Q_i)/D >= f_i
    for i, k in enumerate(rest):
        f = floors[k]
        # (P - nQ)/D >= f  <=>  -n Q/D >= f - P/D
        a = Fr(-Q[i], D); b = Fr(f) - Fr(P[i], D)
        if a > 0: lo = max(lo, b / a)
        elif a < 0: hi = min(hi, b / a)
        elif b > 0: return None
    # budget: n/2^k0 + sum (P-nQ)/(D 2^k) <= budget
    a = Fr(1, 2 ** k0) - sum(Fr(Q[i], D * 2 ** k) for i, k in enumerate(rest))
    b = budget - sum(Fr(P[i], D * 2 ** k) for i, k in enumerate(rest))
    if a > 0: hi = min(hi, b / a)
    elif a < 0: lo = max(lo, b / a)
    elif b < 0: return None
    if lo > hi:
        return None
    # first AP element >= lo, last <= hi
    n_lo = math.ceil(lo); n_lo += (r - n_lo) % m
    n_hi = math.floor(hi); n_hi -= (n_hi - r) % m
    if n_lo > n_hi:
        return None
    best = None
    for n in (n_lo, n_hi):
        N = dict(fixed); N[k0] = n
        for i, k in enumerate(rest):
            N[k] = (P[i] - n * Q[i]) // D
        tot = sum(N.values()); cost = sum(Fr(v, 2 ** k) for k, v in N.items())
        if best is None or tot < best[0]:
            best = (tot, cost, tuple(sorted(N.items())))
    return best

def search(j, kmax, sizes, floors):
    K = kmax
    cols = {k: [x * 9 ** (K - k) for x in red(k)] for k in range(K + 1)}
    rhs = [x * 9 ** K for x in red(j)]
    budget = Fr(9, 2) ** j
    found = []
    for s in sizes:
        for supp in itertools.combinations(range(K + 1), s):
            if supp == (j,) * s:
                continue
            if s == 3:
                M = [[cols[k][r] for k in supp] for r in range(3)]
                sol = solve3(M, rhs)
                if sol is None or any(x.denominator != 1 for x in sol):
                    continue
                N = {k: int(x) for k, x in zip(supp, sol)}
                if any(v < floors[k] or (k == 1 and v % 9) for k, v in N.items()):
                    continue
                cost = sum(Fr(v, 2 ** k) for k, v in N.items())
                if cost <= budget and any(k != j for k in N):
                    found.append((sum(N.values()), cost, tuple(sorted(N.items()))))
            elif s == 4:
                b = line_solve(cols, rhs, supp, floors, budget, {})
                if b: found.append(b)
            elif s == 5:
                k1 = supp[0]
                step = 9 if k1 == 1 else 1
                for n1 in range(max(floors[k1], 9 if k1 == 1 else 0), int(budget * 2 ** k1) + 1, step):
                    rhs1 = [rhs[r] - n1 * cols[k1][r] for r in range(3)]
                    b = line_solve(cols, rhs1, supp[1:], floors, budget - Fr(n1, 2 ** k1), {k1: n1})
                    if b:
                        found.append(b)  # b already includes the fixed coordinate n1
    found.sort()
    return found

# sanity: the section-18 fill satisfies (F) and (B) but violates the new floor at k=4
s18 = {0: 6, 1: 9, 3: 63, 4: 27}
lhs = [sum(Fr(v, 9 ** k) * red(k)[r] for k, v in s18.items()) for r in range(3)]
print("section-18 fill satisfies (F):", lhs == [Fr(x) for x in red(2)],
      "| budget", float(sum(Fr(v, 2**k) for k, v in s18.items())), "<= 20.25",
      "| k=4 part theta =", mp.nstr(27 * (th / 9) ** 4, 8), "(needs > 2; omega(C9^4)=16 < 27)")
assert lhs == [Fr(x) for x in red(2)] and NEWF[4] > 27

for j in range(2, 7):
    sizes = (3, 4, 5) if j <= 3 else (3, 4)
    kmax = j + 5 if j <= 3 else j + 6
    for label, fl in (("OLD", OLDF), ("NEW", NEWF)):
        res = search(j, kmax, sizes, fl)
        print(f"j={j} {label} floors (supp<= {max(sizes)}, k<={kmax}): {len(res)} fills; smallest 4:")
        for tot, cost, N in res[:4]:
            print(f"   total={tot} budget={float(cost):.4f}/{float(Fr(9,2)**j):.4f} N={dict(N)}"
                  f" single-part-valid={[single_part_ok(v,k) for k,v in N]}")
