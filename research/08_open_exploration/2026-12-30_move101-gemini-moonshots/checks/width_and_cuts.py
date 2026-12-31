from fractions import Fraction
from itertools import product
import math


def cycle_params(m):
    """Return Lovasz theta T and P=I+uA weight u for odd cycle C_m."""
    c = math.cos(math.pi / m)
    theta = (m * c) / (1.0 + c)
    u = 1.0 / (2.0 * c)
    return theta, u


def is_confusable(a, b, m):
    d = (a - b) % m
    return d == 0 or d == 1 or d == m - 1


def kernel_entry(a, b, m, z):
    """Entry K_z(a, b) for K_z = (1-z)J + z*T*(I + u*A) on C_m."""
    theta, u = cycle_params(m)
    d = (a - b) % m
    if d == 0:
        return (1.0 - z) + z * theta
    if d == 1 or d == m - 1:
        return (1.0 - z) + z * theta * u
    return 1.0 - z


def verify_binary_pruning_and_wagers():
    """Exact decompositions and wagers with numerical fractional-power checks."""
    a = math.log(2.0) / math.log(7.0)

    # 1. Exact convex decomposition of decreasing probability vectors on 7 letters
    sample_counts = [
        (7, 0, 0, 0, 0, 0, 0),
        (4, 3, 0, 0, 0, 0, 0),
        (5, 4, 3, 2, 1, 1, 1),
        (10, 6, 6, 3, 2, 1, 0),
        (1, 1, 1, 1, 1, 1, 1),
    ]
    for counts in sample_counts:
        total = sum(counts)
        p = [Fraction(c, total) for c in counts]
        assert all(p[i] >= p[i + 1] >= 0 for i in range(6))
        p_ext = p + [Fraction(0)]
        weights = [Fraction(i + 1) * (p_ext[i] - p_ext[i + 1]) for i in range(7)]
        assert all(w >= 0 for w in weights)
        assert sum(weights) == Fraction(1)
        # Reconstruct p from uniform initial segments u^(i)
        reconstructed = [Fraction(0)] * 7
        for i, w in enumerate(weights):
            seg_len = i + 1
            for j in range(seg_len):
                reconstructed[j] += w * Fraction(1, seg_len)
        assert reconstructed == p
        # Check N_1^a + N_2^a >= N^a
        assert (counts[0] ** a) + (counts[1] ** a) + 1e-12 >= (total ** a)

    # 2. Check binary subtree leaf count >= N^a on an explicit length-2 trie over Z_7
    words = [(i, j) for i in range(7) for j in range((i % 4) + 2)]
    by_prefix = {}
    for w0, w1 in words:
        by_prefix.setdefault(w0, []).append(w1)
    # At each prefix keep at most 2 children; at root keep 2 largest prefixes
    child_caps = sorted((min(2, len(v)) for v in by_prefix.values()), reverse=True)
    binary_leaves = sum(child_caps[:2])
    assert binary_leaves + 1e-12 >= len(words) ** a

    # 3. Exact rational width wagers: bet D on 1 or 2 letters, mean 1, 0 <= f <= D
    for D in (Fraction(5, 2), Fraction(3, 1), Fraction(16, 5)):
        assert Fraction(1) < D and 2 * D < Fraction(7)
        for k in (1, 2):
            rem = (Fraction(7) - k * D) / Fraction(7 - k)
            f = [D] * k + [rem] * (7 - k)
            assert all(Fraction(0) <= val <= D for val in f)
            assert sum(f) / Fraction(7) == Fraction(1)
            # Uniform cyclic translation has exact mean 1
            for base_letter in range(7):
                mean_shifted = sum(f[(base_letter + s) % 7] for s in range(7)) / Fraction(7)
                assert mean_shifted == Fraction(1)


def verify_component_obstruction_c7():
    """Explicit component and all-orders obstruction at C_7, z = 1/2."""
    m = 7
    z = 0.5
    theta, u = cycle_params(m)
    D = (1.0 - z) + z * theta
    b = (1.0 - z) + z * theta * u

    # Check K_z row sum = 7 and PSD via DFT eigenvalues on C_7
    row = [kernel_entry(0, j, m, z) for j in range(m)]
    assert abs(sum(row) - 7.0) < 1e-12
    for k in range(m):
        eig = sum(row[j] * math.cos(2.0 * math.pi * k * j / m) for j in range(m))
        assert eig >= -1e-12

    # Separated length-2 base of size 5 on C_7: {(i, 2i mod 7) : 0 <= i < 5}
    base = [(i, (2 * i) % 7) for i in range(5)]
    for x, y in product(base, repeat=2):
        if x != y:
            assert not (is_confusable(x[0], y[0], 7) and is_confusable(x[1], y[1], 7))
    R = math.sqrt(len(base))
    assert D < R < theta

    # Biased single-letter law w = (1 - eps) U + eps * delta_0
    eps = 0.05
    w = [(1.0 - eps) / 7.0 + (eps if i == 0 else 0.0) for i in range(7)]
    assert abs(sum(w) - 1.0) < 1e-12

    g = sum(
        w[i] * w[j] * kernel_entry(i, j, 7, z)
        for i in range(7)
        for j in range(7)
        if is_confusable(i, j, 7)
    )
    e = sum(w[i] * w[j] * kernel_entry(i, j, 7, z) for i in range(7) for j in range(7))
    h = (D * D) * sum(wi * wi for wi in w)
    l_block = (D / R) ** 2

    assert abs(e - (1.0 + eps * eps * (D - 1.0))) < 1e-12
    assert g < 1.0 and h < 1.0 and l_block < 1.0 and e > 1.0

    # All-orders obstruction on one-pair (x, 2x): every nonempty subset has
    # max conditional confusable K-sum < 1
    pair_law = {(x, (2 * x) % 7): w[x] for x in range(7)}
    for subset in ((0,), (1,), (0, 1)):
        max_cond = 0.0
        for x_pair in pair_law:
            cond = 0.0
            for y_pair, py in pair_law.items():
                if all(is_confusable(x_pair[s], y_pair[s], 7) for s in subset):
                    prod_k = 1.0
                    for s in subset:
                        prod_k *= kernel_entry(x_pair[s], y_pair[s], 7, z)
                    cond += py * prod_k
            if cond > max_cond:
                max_cond = cond
        assert max_cond < 1.0


def verify_erasure_identity_and_thresholds():
    """Exact erasure identity, W <= G_A <= log F_A, and distinct thresholds r_2 < r_*."""
    # Length-2 separated base of size 3 on C_7, depth m=2 translated tree (n=4, 9 leaves)
    d = 2
    m_blocks = 2
    n = d * m_blocks
    base = [(0, 0), (2, 0), (4, 0)]
    child_shifts = [(0, 0), (1, 3), (2, 5)]
    leaves = []
    for idx, b1 in enumerate(base):
        s0, s1 = child_shifts[idx]
        for b2 in base:
            leaves.append((b1[0], b1[1], (b2[0] + s0) % 7, (b2[1] + s1) % 7))
    assert len(leaves) == 9
    # Verify pairwise separation of all leaves
    for x, y in product(leaves, repeat=2):
        if x != y:
            assert any(not is_confusable(x[i], y[i], 7) for i in range(n))

    R = math.sqrt(len(base))
    B = math.log(7.0 / 2.0)
    r_star = math.log(R) / B
    r_2 = (R - 1.0) / 2.5
    assert 0.0 < r_2 < r_star < 1.0

    # Compute exact G_A and F_A for every mask A subset of {0, 1, 2, 3}
    G = {}
    F = {}
    for mask_bits in product((0, 1), repeat=n):
        A = tuple(i for i, bit in enumerate(mask_bits) if bit)
        k = len(A)
        dist = {}
        weight = 1.0 / (len(leaves) * (1 << k))
        for leaf in leaves:
            for noise in product((0, 1), repeat=k):
                obs = tuple((leaf[A[j]] + noise[j]) % 7 for j in range(k))
                dist[obs] = dist.get(obs, 0.0) + weight
        assert abs(sum(dist.values()) - 1.0) < 1e-12
        F_A = (7.0 ** k) * sum(p * p for p in dist.values())
        G_A = sum(p * math.log((7.0 ** k) * p) for p in dist.values() if p > 0.0)
        F[mask_bits] = F_A
        G[mask_bits] = G_A

        # Check W <= G_A <= log F_A
        W = max(
            B * sum(mask_bits[:t]) - t * math.log(R)
            for t in range(0, n + 1, d)
        )
        assert W <= G_A + 1e-12
        assert G_A <= math.log(F_A) + 1e-12

    # Full reveal identity: G_{[n]} = n * (B - log R)
    assert abs(G[(1,) * n] - n * (B - math.log(R))) < 1e-12

    # Check erasure derivative identity and bit-overlap kernel identity at several r
    for r in (0.2, 0.5, 0.8):
        # Exact derivative of f_n(r) = sum_A r^|A| (1-r)^(n-|A|) G_A
        df_poly = 0.0
        mean_F = 0.0
        for mask_bits, G_A in G.items():
            k = sum(mask_bits)
            prob = (r ** k) * ((1.0 - r) ** (n - k))
            mean_F += prob * F[mask_bits]
            term = 0.0
            if k > 0:
                term += k * (r ** (k - 1)) * ((1.0 - r) ** (n - k))
            if k < n:
                term -= (n - k) * (r ** k) * ((1.0 - r) ** (n - k - 1))
            df_poly += term * G_A

        # Conditional entropy formula: sum_i E_{A_{-i}}[log 7 - H(Y_i | Y_{A_{-i}})]
        df_cond = 0.0
        for i in range(n):
            for other in product((0, 1), repeat=n - 1):
                k_other = sum(other)
                prob = (r ** k_other) * ((1.0 - r) ** (n - 1 - k_other))
                m0 = other[:i] + (0,) + other[i:]
                m1 = other[:i] + (1,) + other[i:]
                df_cond += prob * (G[m1] - G[m0])
        assert abs(df_poly - df_cond) < 1e-12

        # Bit-overlap kernel expectation E_A[F_A] = p^T K_bit(r)^{otimes n} p
        def k_bit(a, b):
            diff = (a - b) % 7
            if diff == 0:
                return (1.0 - r) + 3.5 * r
            if diff == 1 or diff == 6:
                return (1.0 - r) + 1.75 * r
            return 1.0 - r

        energy_bit = 0.0
        inv_m2 = 1.0 / (len(leaves) * len(leaves))
        for x in leaves:
            for y in leaves:
                prod_val = 1.0
                for j in range(n):
                    prod_val *= k_bit(x[j], y[j])
                energy_bit += inv_m2 * prod_val
        assert abs(mean_F - energy_bit) < 1e-12


def verify_word_dependent_cuts(m, words, z=0.5):
    """Verify mask expectation and genuine word-dependent cut sum <= 2*L*E on C_m."""
    n = len(words[0])
    num_words = len(words)
    p = 1.0 / num_words
    theta, u = cycle_params(m)
    D = (1.0 - z) + z * theta
    b = (1.0 - z) + z * theta * u
    v = (z * theta * u) / b
    rho = math.sqrt(z * v) + math.sqrt((1.0 - z) * (1.0 - v))
    L = math.ceil(math.log(9.0) / (-math.log(rho)))

    # Direct energy E = p^T K_z^{otimes n} p
    E = 0.0
    for x in words:
        for y in words:
            prod_k = 1.0
            for i in range(n):
                prod_k *= kernel_entry(x[i], y[i], m, z)
            E += p * p * prod_k

    # Verify E equals exact average over all 2^n masks of p^T H_S p
    E_mask = 0.0
    for mask in product((0, 1), repeat=n):
        k = sum(mask)
        prob = (z ** k) * ((1.0 - z) ** (n - k))
        quad = 0.0
        for x in words:
            for y in words:
                prod_h = 1.0
                for i in range(n):
                    if mask[i]:
                        diff = (x[i] - y[i]) % m
                        if diff == 0:
                            prod_h *= theta
                        elif diff == 1 or diff == m - 1:
                            prod_h *= theta * u
                        else:
                            prod_h = 0.0
                            break
                quad += p * p * prod_h
        E_mask += prob * quad
    assert abs(E - E_mask) < 1e-11

    # Genuine word-dependent coordinate order: cyclic shift by word[0] mod n
    orders = {
        w: tuple((w[0] + s) % n for s in range(n))
        for w in words
    }
    assert len({orders[w][:1] for w in words}) > 1

    cut_sum = 0.0
    for t in range(n + 1):
        c_t = 0.0
        for x in words:
            ix = frozenset(orders[x][:t])
            for y in words:
                if frozenset(orders[y][:t]) != ix:
                    continue
                if all(is_confusable(x[i], y[i], m) for i in ix):
                    prod_k = 1.0
                    for i in ix:
                        prod_k *= kernel_entry(x[i], y[i], m, z)
                    c_t += p * p * prod_k
        cut_sum += c_t

    assert cut_sum <= 2.0 * L * E + 1e-12


if __name__ == "__main__":
    verify_binary_pruning_and_wagers()
    verify_component_obstruction_c7()
    verify_erasure_identity_and_thresholds()
    verify_word_dependent_cuts(
        5,
        [(i, (2 * i) % 5, (j + i * i) % 5, (2 * j) % 5)
         for i, j in product(range(5), repeat=2)],
    )
    verify_word_dependent_cuts(
        7,
        [(i, (2 * i) % 7, (3 * i) % 7) for i in range(7)],
    )
    print("PASS: binary pruning, width wagers, C7 component obstruction, erasure identity/thresholds, and word-dependent cuts on C5 and C7")
