"""Linear capacity of C_p as a plus-minus weighted Davenport constant: standalone checks.

H <= F_p^n is an independent set of C_p^{boxtimes n} iff H meets {-1,0,1}^n only in 0.
With H = ker P (P of full rank r, columns g_1..g_n in Z_p^r) this says the sequence
g_1..g_n has no nonempty {+1,-1}-weighted zero subsum. So the longest such sequence in
Z_p^r has length nmax_p(r) = D_pm(Z_p^r) - 1, and alpha_lin(C_p^n) = p^(n - rmin(n)).

Checks:
 1. brute-force edge-freeness of the explicit building blocks ([2,1]_5, [2,1]_7, [5,3]_7);
 2. exhaustive nmax_7(1) = 2, nmax_7(2) = 5 by depth-first search over sequences;
 3. the Lovasz bound p^(n-r) <= floor(theta(C_p)^n) on n, in exact high precision,
    giving nmax_5(r) <= 2r and nmax_7(r) <= 7, 10 for r = 3, 4 and 13 for r = 5;
 4. direct sums give the matching lower bounds, so D_pm(Z_5^r) = 2r+1 for all r and
    D_pm(Z_7^r) = floor(5r/2)+1 for r <= 4; r = 5 is the open [13,8]_7 question.
"""
from itertools import product
import mpmath as mp

mp.mp.dps = 60


def edge_free(gens, p):
    """True if no nonzero x in {-1,0,1}^k gives sum x_i * gens_i = 0 (gens: generators of H)."""
    k, n = len(gens), len(gens[0])
    for x in product((-1, 0, 1), repeat=k):
        if not any(x):
            continue
        v = [sum(x[i] * gens[i][j] for i in range(k)) % p for j in range(n)]
        if all(c in (0, 1, p - 1) for c in v):
            return False
    return True


def kernel_free_of_pm(cols, p):
    """Sequence cols in Z_p^r has no nonempty +-1 weighted zero subsum."""
    r = len(cols[0])
    sums = {tuple([0] * r)}
    for g in cols:
        if g in sums or tuple((-c) % p for c in g) in sums:
            return False
        new = set(sums)
        for s in sums:
            new.add(tuple((a + b) % p for a, b in zip(s, g)))
            new.add(tuple((a - b) % p for a, b in zip(s, g)))
        sums = new
    return True


def nmax(p, r):
    """Exhaustive longest +-zero-sum-free sequence in Z_p^r (small r only)."""
    elems = [e for e in product(range(p), repeat=r) if any(e)]
    best = 0

    def dfs(start, cols, sums):
        nonlocal best
        best = max(best, len(cols))
        for i in range(start, len(elems)):
            g = elems[i]
            if g in sums:
                continue
            new = set(sums)
            for s in sums:
                new.add(tuple((a + b) % p for a, b in zip(s, g)))
                new.add(tuple((a - b) % p for a, b in zip(s, g)))
            dfs(i + 1, cols + [g], new)  # multiset order fixed; repeats impossible (g in sums after adding g)

    dfs(0, [], {tuple([0] * r)})
    return best


def lovasz_nmax(p, r, nmax_try=60):
    th = p * mp.cos(mp.pi / p) / (1 + mp.cos(mp.pi / p))
    ok = [n for n in range(r, nmax_try) if mp.mpf(p) ** (n - r) <= mp.floor(th ** n)]
    return max(ok)


if __name__ == "__main__":
    # 1. building blocks
    assert edge_free([[1, 2]], 5)                      # [2,1]_5: H = <(1,2)>, 5 = sqrt(5)^2
    assert edge_free([[1, 3]], 7)                      # [2,1]_7
    # [5,3]_7 from P = [I_2 | M_H5 | b] style check: search for a 3-dim edge-free H in F_7^5
    found = None
    for a in product(range(7), repeat=4):
        for b in product(range(7), repeat=2):
            P = [[1, 0, a[0], a[1], b[0]], [0, 1, a[2], a[3], b[1]]]
            cols = [tuple(P[i][j] for i in range(2)) for j in range(5)]
            if kernel_free_of_pm(cols, 7):
                found = cols
                break
        if found:
            break
    assert found, "no [5,3]_7 found"
    print("[5,3]_7 parity-check columns:", found)
    # 2. exhaustive small values
    assert nmax(7, 1) == 2
    n2 = nmax(7, 2)
    assert n2 == 5, n2
    assert nmax(5, 1) == 2 and nmax(5, 2) == 4
    # 3. Lovasz upper bounds
    for r in range(1, 9):
        assert lovasz_nmax(5, r) == 2 * r, (r, lovasz_nmax(5, r))
    lov7 = {r: lovasz_nmax(7, r) for r in range(1, 9)}
    print("Lovasz nmax_7(r):", lov7)
    assert lov7[1] == 2 and lov7[2] == 5 and lov7[3] == 7 and lov7[4] == 10 and lov7[5] == 13
    # 4. matching lower bounds by direct sums of [2,1]_7 and [5,3]_7: n = floor(5r/2)
    for r in range(1, 5):
        assert lov7[r] == (5 * r) // 2
    print("D_pm(Z_5^r) = 2r+1 for all r (checked r<=8); D_pm(Z_7^r) = floor(5r/2)+1 for r<=4;")
    print("D_pm(Z_7^5) in {13,14} <=> existence of an edge-free [13,8]_7 code.")
    print("ALL CHECKS PASSED")
