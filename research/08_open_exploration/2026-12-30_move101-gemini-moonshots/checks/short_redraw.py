from collections import defaultdict
from fractions import Fraction
from itertools import product
import math


def mod7_diff(a, b):
    d = (a - b) % 7
    return d - 7 if d > 3 else d


def is_closed_neighbor(x, y):
    return all(abs(mod7_diff(a, b)) <= 1 for a, b in zip(x, y))


def hamming(x, y):
    return sum(a != b for a, b in zip(x, y))


def box_intersection(words):
    """All E in Z_7^n such that E in (w + {0,1}^n) for every w in words."""
    n = len(words[0])
    coord_sets = []
    for i in range(n):
        common = set.intersection(*({w[i], (w[i] + 1) % 7} for w in words))
        if not common:
            return ()
        coord_sets.append(tuple(sorted(common)))
    return tuple(product(*coord_sets))


def verify_pool(name, pool):
    pool = tuple(pool)
    n = len(pool[0])
    m = len(pool)
    unif = Fraction(1, m)

    # Closed neighborhoods and max degree Delta
    nbrs = {x: [y for y in pool if is_closed_neighbor(x, y)] for x in pool}
    delta = max(len(v) for v in nbrs.values())

    # Joint law P(X, Y): uniform on N[x] if regular, else symmetric Metropolis fill
    p_xy = {}
    for x in pool:
        deg = len(nbrs[x])
        for y in nbrs[x]:
            if y == x:
                p_y_given_x = Fraction(delta - deg + 1, delta)
            else:
                p_y_given_x = Fraction(1, delta)
            p_xy[(x, y)] = unif * p_y_given_x

    # Joint law P(X, Y, E) with E uniform on (X+{0,1}^n) cap (Y+{0,1}^n)
    by_xe = defaultdict(list)
    p_xe = defaultdict(Fraction)
    for (x, y), prob in p_xy.items():
        inter = box_intersection((x, y))
        assert len(inter) == 1 << (n - hamming(x, y))
        w = prob / len(inter)
        for e in inter:
            by_xe[(x, e)].append((y, w))
            p_xe[(x, e)] += w

    # Posterior redraw Y' ~ P(Y | X, E) independent of Y given (X, E)
    p_yy = defaultdict(Fraction)
    p_y_marg = defaultdict(Fraction)
    p_yp_marg = defaultdict(Fraction)
    p_xyyp = defaultdict(Fraction)
    p_xyype = defaultdict(Fraction)

    for (x, e), y_list in by_xe.items():
        denom = p_xe[(x, e)]
        for y, w_y in y_list:
            for yp, w_yp in y_list:
                p = w_y * (w_yp / denom)
                p_yy[(y, yp)] += p
                p_y_marg[y] += p
                p_yp_marg[yp] += p
                p_xyyp[(x, y, yp)] += p
                p_xyype[(x, y, yp, e)] += p

    # 1. Verify (Y, Y') symmetry and uniform marginals
    assert sum(p_yy.values()) == 1
    for (y, yp), p in p_yy.items():
        assert p == p_yy[(yp, y)], f"{name}: asymmetry at {(y, yp)}"
        assert is_closed_neighbor(y, yp), f"{name}: non-neighbor {(y, yp)}"
    for x in pool:
        assert p_y_marg[x] == unif, f"{name}: bad Y marginal at {x}"
        assert p_yp_marg[x] == unif, f"{name}: bad Y' marginal at {x}"

    # 2. Verify union identity (#forced == half sum of distances) & support bound
    exp_half_sum = Fraction(0)
    exp_log2_support = Fraction(0)
    for (x, y, yp), p in p_xyyp.items():
        d_sum = hamming(x, y) + hamming(x, yp) + hamming(y, yp)
        assert d_sum % 2 == 0
        half_sum = d_sum // 2

        forced = sum(not (a == b == c) for a, b, c in zip(x, y, yp))
        assert forced == half_sum, f"{name}: forced={forced} != half_sum={half_sum}"

        possible_e = box_intersection((x, y, yp))
        assert len(possible_e) == (1 << (n - half_sum))

        exp_half_sum += p * half_sum
        exp_log2_support += p * (n - half_sum)

    # 3. Entropy lower step: H(E | X, Y, Y') <= E[log2 |possible E|] == n - E[half_sum]
    h_e_given_xyyp = 0.0
    for (x, y, yp, e), p in p_xyype.items():
        cond = float(p / p_xyyp[(x, y, yp)])
        if cond > 0.0:
            h_e_given_xyyp -= float(p) * math.log2(cond)
    rhs = float(n - exp_half_sum)
    assert exp_log2_support == n - exp_half_sum
    assert h_e_given_xyyp <= rhs + 1e-12, f"{name}: H={h_e_given_xyyp} > {rhs}"

    max_diam = max(hamming(y, yp) for (y, yp), p in p_yy.items() if p > 0)
    return {
        "name": name,
        "size": m,
        "delta": delta,
        "E_half_sum": exp_half_sum,
        "H_bound_bits": n - exp_half_sum,
        "H_actual_bits": h_e_given_xyyp,
        "max_diam": max_diam,
    }


def main():
    # All 127 nonempty subsets of C_7 (n = 1)
    n1_count = 0
    for mask in range(1, 1 << 7):
        pool = [(i,) for i in range(7) if (mask >> i) & 1]
        verify_pool(f"C7_mask_{mask}", pool)
        n1_count += 1
    print(f"n=1: verified all {n1_count} nonempty C7 subsets.")

    # Representative C_7^2 (n = 2) pools
    pools_n2 = {
        "binary_square": [(a, b) for a in (0, 1) for b in (0, 1)],
        "full_square": [(a, b) for a in range(7) for b in range(7)],
        "offsets": [(a % 7, b % 7) for a in (-1, 0, 1) for b in (-1, 0, 1)],
        "diagonal": [(t, t) for t in range(7)],
        "one_hot": [(0, 0), (1, 0), (0, 1)],
    }
    for name, pool in pools_n2.items():
        res = verify_pool(name, pool)
        print(
            f"n=2 {name:14s} |A|={res['size']:2d} Delta={res['delta']} "
            f"E[half_sum]={res['E_half_sum']} "
            f"H={res['H_actual_bits']:.6f} <= {float(res['H_bound_bits']):.6f} "
            f"max_diam={res['max_diam']}"
        )

    # Confirm sharp one-hot diameter: d_H((1,0), (0,1)) = 2 = n, |possible E| = 1
    x, y, yp = (0, 0), (1, 0), (0, 1)
    inter = box_intersection((x, y, yp))
    half_sum = (hamming(x, y) + hamming(x, yp) + hamming(y, yp)) // 2
    assert hamming(y, yp) == 2 and half_sum == 2 and inter == ((1, 1),)
    print("Confirmed sharp one-hot diameter: d_H(Y,Y')=2, forced=2, |possible E|=1.")


if __name__ == "__main__":
    main()
