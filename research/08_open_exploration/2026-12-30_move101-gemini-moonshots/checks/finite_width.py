from fractions import Fraction
from itertools import combinations, product
import math


def is_separated(code, q):
    for i in range(len(code)):
        x = code[i]
        for j in range(i + 1, len(code)):
            y = code[j]
            if all((a - b) % q in (0, 1, q - 1) for a, b in zip(x, y)):
                return False
    return True


def build_trie(words):
    root = {}
    for w in words:
        node = root
        for ch in w:
            node = node.setdefault(ch, {})
        node[None] = node.get(None, 0) + 1
    return root


def dp_best_subtree(node, m, K):
    if None in node:
        w = node[None]
        return [0] + [w] * K
    children = [dp_best_subtree(child, m, K) for k, child in node.items() if k is not None]
    best = [0] * (K + 1)
    r = min(m, len(children))
    for subset in combinations(children, r):
        cur = [0] * (K + 1)
        for ch_dp in subset:
            nxt = [0] * (K + 1)
            for k1 in range(K + 1):
                v1 = cur[k1]
                for k2 in range(K - k1 + 1):
                    v = v1 + ch_dp[k2]
                    if v > nxt[k1 + k2]:
                        nxt[k1 + k2] = v
            cur = nxt
        for k in range(K + 1):
            if cur[k] > best[k]:
                best[k] = cur[k]
    return best


def sorted_multiplicities(words):
    counts = {}
    for w in words:
        counts[w] = counts.get(w, 0) + 1
    return sorted(counts.values(), reverse=True)


def check_pruning_bounds(name, words, q, m, K_list):
    trie = build_trie(words)
    mults = sorted_multiplicities(words)
    total = sum(mults)
    a_m = math.log(m) / math.log(q)
    print(f"PRUNING {name}: q={q} m={m} words={total} distinct={len(mults)} mults={mults}")
    for K in K_list:
        dp = dp_best_subtree(trie, m, K)
        B = dp[K]
        # Numerical power checks (a_m = log(m)/log(q) is irrational for (q,m)=(7,3),(5,2))
        pointwise_lhs = max(w * min(K, (i + 1) ** a_m) for i, w in enumerate(mults))
        sum_denom = sum(1.0 / min(K, (i + 1) ** a_m) for i in range(len(mults)))
        sum_bound = total / sum_denom
        # Exact rational sanity bound: B >= sum of top min(K, m**L) weights is not always valid for general tries,
        # but exact rational upper bound B <= sum(mults[:K]) always holds.
        top_k_rational = sum(mults[:K])
        assert B + 1e-12 >= min(K, total ** a_m)
        assert B <= top_k_rational
        assert B + 1e-12 >= pointwise_lhs, (B, pointwise_lhs)
        assert B + 1e-12 >= sum_bound, (B, sum_bound)
        print(
            f"  K={K}: exact_DP_B={B} <= topK_exact={top_k_rational} | "
            f"num_power_pointwise={pointwise_lhs:.4f} num_power_sum={sum_bound:.4f}"
        )


def check_hit_formula(name, code, q, m, D, t, K, edge_only=False):
    assert is_separated(code, q), f"{name} not separated"
    n = len(code[0])
    M = len(code)
    assert Fraction(m, 1) * D == Fraction(q, 1)
    if edge_only:
        sets = [frozenset((u, (u + 1) % q)) for u in range(q)]
    else:
        sets = [frozenset(s) for s in combinations(range(q), m)]

    # Exact uniform average of accepted fraction |C_t| / M over all Phase-1 choices
    total_acc = 0
    best_suffixes = []
    num_choices = 0
    for choice in product(sets, repeat=t):
        num_choices += 1
        suffixes = [w[t:] for w in code if all(w[i] in choice[i] for i in range(t))]
        total_acc += len(suffixes)
        if len(suffixes) > len(best_suffixes):
            best_suffixes = suffixes

    avg_frac = Fraction(total_acc, num_choices * M)
    expected_frac = Fraction(m, q) ** t
    assert avg_frac == expected_frac, (avg_frac, expected_frac)

    # Exact DP on best Phase-1 accepted suffix multiset (may have repeated suffixes)
    trie = build_trie(best_suffixes)
    B = dp_best_subtree(trie, m, K)[K]
    assert B + 1e-12 >= min(K, len(best_suffixes) ** (math.log(m) / math.log(q)))
    V_hit = Fraction(B, M) * (D ** n)
    assert V_hit == Fraction(B * q**n, M * m**n)
    distinct_suf = len(set(best_suffixes))
    print(
        f"HIT {name}: q={q} n={n} M={M} m={m} D={D} t={t} K={K} edge_only={edge_only} | "
        f"avg_frac={avg_frac} (uniform={expected_frac}) | "
        f"best_|C_t|={len(best_suffixes)} distinct_suf={distinct_suf} B={B} V_hit={V_hit} ({float(V_hit):.4f})"
    )


def check_reverse_intervals():
    for x, lower, upper in [('2', 6930, 6932), ('7', 19454, 19463),
                            ('3.25', 11783, 11790), ('3.3', 11936, 11947),
                            ('3.32', 11990, 12008)]:
        u = (Fraction(x) - 1) / (Fraction(x) + 1)
        partial = 2 * sum(u**i / i for i in range(1, 60, 2))
        error = 2 * u**61 / (61 * (1 - u**2))
        assert Fraction(lower, 10000) < partial < partial + error < Fraction(upper, 10000)
    assert 282 * 11947 + 336 * 4100 - 246 * 19454 < 0
    assert 328 * 11947 < 1000 * 3919
    assert 11936 + 4100 - 12008 == 4028


def check_list_three():
    x = Fraction(901, 1000)
    assert 8*x**3 - 4*x**2 - 4*x + 1 > 0
    assert (3*x/(1+x))**2000 < 3**641
    assert 7**16000 * 1000**16000 < 3257**16000 * 2**(13*1359)


def main():
    check_list_three()
    check_reverse_intervals()
    # 1. Ternary multiplicity-weighted pruning checks with repeated suffixes on q=7, m=3
    repeated_1 = [
        (0, 0), (0, 0), (0, 0),
        (0, 1), (0, 1),
        (1, 0), (1, 0),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 0),
    ]
    check_pruning_bounds("C7_repeated_depth2", repeated_1, q=7, m=3, K_list=[1, 2, 3, 4, 6])

    repeated_2 = (
        [(0, 2, 4)] * 5
        + [(0, 2, 6)] * 3
        + [(1, 1, 1)] * 4
        + [(2, 0, 0)] * 2
        + [(3, 0, 0)] * 2
        + [(4, 0, 0)] * 2
        + [(5, 0, 0)] * 1
        + [(6, 0, 0)] * 1
    )
    check_pruning_bounds("C7_repeated_depth3", repeated_2, q=7, m=3, K_list=[1, 2, 3, 5])

    # 2. C7 finite hit formula (D = 7/3, m = 3 triples) on small separated codes
    c7_indep2 = [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)]
    check_hit_formula("C7_indep2_M9", c7_indep2, q=7, m=3, D=Fraction(7, 3), t=1, K=2)

    c7_cyc2 = [(i, (2 * i) % 7) for i in range(7)]
    check_hit_formula("C7_cyc2_M7", c7_cyc2, q=7, m=3, D=Fraction(7, 3), t=1, K=2)

    c7_prod3 = [(i, (2 * i) % 7, c) for i in range(7) for c in (0, 2, 4)]
    check_hit_formula("C7_prod3_M21", c7_prod3, q=7, m=3, D=Fraction(7, 3), t=1, K=3)

    # 3. C5 D = 5/2 pair control (m = 2, both all-pairs and edge-only)
    c5_shannon2 = [(i, (2 * i) % 5) for i in range(5)]
    check_hit_formula("C5_shannon2_M5_edges", c5_shannon2, q=5, m=2, D=Fraction(5, 2), t=1, K=2, edge_only=True)
    check_hit_formula("C5_shannon2_M5_pairs", c5_shannon2, q=5, m=2, D=Fraction(5, 2), t=1, K=2, edge_only=False)

    c5_prod3 = [(i, (2 * i) % 5, c) for i in range(5) for c in (0, 2)]
    check_hit_formula("C5_prod3_M10_edges", c5_prod3, q=5, m=2, D=Fraction(5, 2), t=1, K=2, edge_only=True)
    check_hit_formula("C5_prod3_M10_pairs", c5_prod3, q=5, m=2, D=Fraction(5, 2), t=1, K=2, edge_only=False)


if __name__ == "__main__":
    main()
