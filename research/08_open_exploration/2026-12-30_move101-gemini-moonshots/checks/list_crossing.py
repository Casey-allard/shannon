from fractions import Fraction
import itertools


def rdown(x: Fraction, bits: int) -> Fraction:
    return Fraction((x.numerator << bits) // x.denominator, 1 << bits)


def rup(x: Fraction, bits: int) -> Fraction:
    return Fraction(-((-x.numerator << bits) // x.denominator), 1 << bits)


def atanh_pos_iv(z: Fraction, terms: int = 24, bits: int = 96):
    assert 0 <= z < 1
    if z == 0:
        return Fraction(0), Fraction(0)
    z_lo = rdown(z, bits)
    z_hi = rup(z, bits)
    z2_lo = rdown(z_lo * z_lo, bits)
    z2_hi = rup(z_hi * z_hi, bits)
    assert z2_hi < 1
    p_lo, p_hi = z_lo, z_hi
    s_lo, s_hi = Fraction(0), Fraction(0)
    for n in range(terms):
        d = 2 * n + 1
        s_lo = rdown(s_lo + p_lo / d, bits)
        s_hi = rup(s_hi + p_hi / d, bits)
        p_lo = rdown(p_lo * z2_lo, bits)
        p_hi = rup(p_hi * z2_hi, bits)
    rem = rup(p_hi / ((2 * terms + 1) * (1 - z2_hi)), bits)
    return s_lo, rup(s_hi + rem, bits)


def atanh_iv(z: Fraction, terms: int = 24, bits: int = 96):
    if z >= 0:
        return atanh_pos_iv(z, terms, bits)
    lo, hi = atanh_pos_iv(-z, terms, bits)
    return -hi, -lo


def log_small_iv(m: Fraction, terms: int = 24, bits: int = 96):
    # Requires m in [2/3, 4/3] so |z| <= 1/5
    z = (m - 1) / (m + 1)
    lo, hi = atanh_iv(z, terms, bits)
    return 2 * lo, 2 * hi


def log2_iv(terms: int = 24, bits: int = 96):
    # 2 = (4/3)^2 * (9/8), with z = 1/7 and z = 1/17
    a_lo, a_hi = log_small_iv(Fraction(4, 3), terms, bits)
    b_lo, b_hi = log_small_iv(Fraction(9, 8), terms, bits)
    return rdown(2 * a_lo + b_lo, bits), rup(2 * a_hi + b_hi, bits)


LN2_LO, LN2_HI = log2_iv()


def log_iv(r: Fraction, terms: int = 24, bits: int = 96):
    assert r > 0
    k = r.numerator.bit_length() - r.denominator.bit_length()
    if k >= 0:
        m = Fraction(r.numerator, r.denominator << k)
    else:
        m = Fraction(r.numerator << (-k), r.denominator)
    while m >= Fraction(4, 3):
        m /= 2
        k += 1
    while m < Fraction(2, 3):
        m *= 2
        k -= 1
    m_lo = rdown(m, bits)
    m_hi = rup(m, bits)
    lm_lo, _ = log_small_iv(m_lo, terms, bits)
    _, lm_hi = log_small_iv(m_hi, terms, bits)
    if k >= 0:
        lo = rdown(k * LN2_LO + lm_lo, bits)
        hi = rup(k * LN2_HI + lm_hi, bits)
    else:
        lo = rdown(k * LN2_HI + lm_lo, bits)
        hi = rup(k * LN2_LO + lm_hi, bits)
    return lo, hi


def exp_iv(y_lo: Fraction, y_hi: Fraction, bits: int = 96):
    # Valid for y_lo, y_hi >= 0
    assert 0 <= y_lo <= y_hi
    s = 4
    scale = 1 << s
    u_lo = rdown(y_lo / scale, bits)
    u_hi = rup(y_hi / scale, bits)
    assert u_hi <= Fraction(1, 2)
    N = 28
    e_lo, e_hi = Fraction(1), Fraction(1)
    t_lo, t_hi = Fraction(1), Fraction(1)
    for n in range(1, N):
        t_lo = rdown(t_lo * u_lo / n, bits)
        t_hi = rup(t_hi * u_hi / n, bits)
        e_lo = rdown(e_lo + t_lo, bits)
        e_hi = rup(e_hi + t_hi, bits)
    rem = rup(2 * t_hi * u_hi / N, bits)
    e_hi = rup(e_hi + rem, bits)
    for _ in range(s):
        e_lo = rdown(e_lo * e_lo, bits)
        e_hi = rup(e_hi * e_hi, bits)
    return e_lo, e_hi


def bisect_cos_pi_7(bits: int = 90):
    def f(x: Fraction) -> Fraction:
        return ((8 * x - 4) * x - 4) * x + 1

    lo, hi = Fraction(90, 100), Fraction(91, 100)
    assert f(lo) < 0 < f(hi)
    # f'(x) = 24x^2 - 8x - 4 > 0 on [0.90, 0.91]
    assert 24 * lo * lo - 8 * hi - 4 > 0
    for _ in range(bits):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return rdown(lo, bits), rup(hi, bits)


def p_exact(q: int, j: int) -> Fraction:
    c2 = q * (q - 1) // 2
    c3 = q * (q - 1) * (q - 2) // 6
    num = q + c2 * (2**j - 2) + c3 * (3**j - 3 * (2**j) + 3)
    return Fraction(num, q**j)


def check_pj_exhaustive():
    for q in (5, 7):
        for j in range(1, 6):
            good = sum(1 for tup in itertools.product(range(q), repeat=j) if len(set(tup)) <= 3)
            exh = Fraction(good, q**j)
            ie = p_exact(q, j)
            assert exh == ie, f"Mismatch at q={q}, j={j}: {exh} != {ie}"


def check_nonsplitting_and_tree():
    # Verify nonsplitting probability p_{j_u}^d and exact tree expectation E[N_k(A)]
    q = 5
    B0 = (0, 2)  # separated base code in C_5^1, size B=2, d=1
    for ju in (1, 2, 3, 4):
        good = sum(1 for shifts in itertools.product(range(q), repeat=ju) if len(set(shifts)) <= 3)
        assert Fraction(good, q**ju) == p_exact(q, ju)

    # Depth m0=2 translated tree over B0 in Z_5^1: 3 internal nodes (root, child0, child1)
    # Leaves are indexed by (a, b) in {0, 1}^2; word = (B0[a] + s_root, B0[b] + s_child[a]) mod 5
    for k in (2, 3):
        total_compat = 0
        for s_root, s0, s1 in itertools.product(range(q), repeat=3):
            s_child = (s0, s1)
            words = [((B0[a] + s_root) % q, (B0[b] + s_child[a]) % q) for a in (0, 1) for b in (0, 1)]
            for tup in itertools.permutations(words, k):
                if len({w[0] for w in tup}) <= 3 and len({w[1] for w in tup}) <= 3:
                    total_compat += 1
        exact_E = Fraction(total_compat, q**3)
        # Since d=1, m0=2, k<=3, every coordinate has <=3 distinct values automatically (p_k=1)
        assert exact_E == Fraction(len(list(itertools.permutations(range(4), k))), 1)

    # k=4 on the same m0=2 tree: coord 0 has 2 distinct values (<=3), coord 1 has 4 words
    # grouped into 2 parents with 2 children each: (B0[0]+s0, B0[1]+s0, B0[0]+s1, B0[1]+s1) mod 5.
    total_compat_4 = 0
    for s_root, s0, s1 in itertools.product(range(q), repeat=3):
        s_child = (s0, s1)
        words = [((B0[a] + s_root) % q, (B0[b] + s_child[a]) % q) for a in (0, 1) for b in (0, 1)]
        if len({w[0] for w in words}) <= 3 and len({w[1] for w in words}) <= 3:
            total_compat_4 += 24  # 4! ordered 4-tuples
    exact_E4 = Fraction(total_compat_4, q**3)
    # 4! = 24; coord 1 has <=3 distinct values iff {0+s0, 2+s0} and {0+s1, 2+s1} overlap (3/5 of pairs)
    assert exact_E4 == Fraction(24 * 3, 5)
    return exact_E4


def fmt_iv(lo: Fraction, hi: Fraction, digits: int = 12) -> str:
    scale = 10**digits
    a = (lo.numerator * scale) // lo.denominator
    b = -((-hi.numerator * scale) // hi.denominator)
    return f"[{a // scale}.{a % scale:0{digits}d}, {b // scale}.{b % scale:0{digits}d}]"


def main():
    check_pj_exhaustive()
    e4 = check_nonsplitting_and_tree()

    bits = 96
    x_lo, x_hi = bisect_cos_pi_7(90)
    T_lo = rdown(7 * x_lo / (1 + x_lo), bits)
    T_hi = rup(7 * x_hi / (1 + x_hi), bits)
    D = Fraction(7, 3)

    # T / D = 3x / (1 + x)
    td_lo = rdown(3 * x_lo / (1 + x_lo), bits)
    td_hi = rup(3 * x_hi / (1 + x_hi), bits)

    ln_td_lo, _ = log_iv(td_lo, bits=bits)
    _, ln_td_hi = log_iv(td_hi, bits=bits)
    ln3_lo, ln3_hi = log_iv(Fraction(3), bits=bits)
    ln7_lo, ln7_hi = log_iv(Fraction(7), bits=bits)

    lam_lo = rdown(ln_td_lo / ln3_hi, bits)
    lam_hi = rup(ln_td_hi / ln3_lo, bits)
    assert 0 < lam_lo < lam_hi < 1

    target = Fraction(3258858884021, 10**12)
    ln_tgt_lo, ln_tgt_hi = log_iv(target, bits=bits)
    ln_T_lo, _ = log_iv(T_lo, bits=bits)
    _, ln_T_hi = log_iv(T_hi, bits=bits)

    # Plateau lower bound factor: D / C(7,3) = (7/3) / 35 = 1/15
    ln_plat_lo, ln_plat_hi = log_iv(Fraction(1, 15), bits=bits)  # negative

    phi_102_iv = None
    phi_103_iv = None
    for L in range(1, 104):
        p = p_exact(7, L + 1)
        lp_lo, lp_hi = log_iv(p, bits=bits)
        # -ln(p) in [-lp_hi, -lp_lo], both >= 0
        neg_lp_lo = max(Fraction(0), -lp_hi)
        neg_lp_hi = max(Fraction(0), -lp_lo)

        log_phi_lo = rdown(lam_lo * ln7_lo + (1 - lam_hi) * neg_lp_lo / L, bits)
        log_phi_hi = rup(lam_hi * ln7_hi + (1 - lam_lo) * neg_lp_hi / L, bits)

        # Verify Phi_7(L) < T and Phi_7(L) > T * (D / C(7,3))^((1-lam)/L)
        assert log_phi_hi < ln_T_lo, f"Upper bound failed at L={L}"
        plat_hi = rup(ln_T_hi + (1 - lam_hi) * ln_plat_hi / L, bits)
        assert log_phi_lo > plat_hi, f"Plateau lower bound failed at L={L}"

        if L <= 102:
            assert log_phi_hi < ln_tgt_lo, f"Expected Phi_7({L}) < target"
        else:
            assert log_phi_lo > ln_tgt_hi, f"Expected Phi_7({L}) > target"

        if L == 102:
            phi_102_iv = exp_iv(log_phi_lo, log_phi_hi, bits=bits)
        elif L == 103:
            phi_103_iv = exp_iv(log_phi_lo, log_phi_hi, bits=bits)

    assert phi_102_iv[1] < target < phi_103_iv[0]

    # Replace one suffix cycle by a path per k total coordinates.
    # Compare to the reported lower rate, not to the unknown capacity.
    for k, endpoint, larger in ((4415, 1, True), (4416, 0, False)):
        lhs = Fraction(7, 2) * target ** (k - 1)
        rhs = phi_103_iv[endpoint] ** k
        assert lhs > rhs if larger else lhs < rhs
    print("Path density comparison at L=103: 1/4415 sufficient, 1/4416 inconclusive")
    print("p_j exhaustive (q=5,7, j=1..5): OK")
    print(f"nonsplitting & m0=2 tree check: OK (E[N_4(A)] = {e4})")
    print(f"cos(pi/7) in {fmt_iv(x_lo, x_hi, 14)}")
    print(f"T = theta(C_7) in {fmt_iv(T_lo, T_hi, 14)}")
    print(f"lambda in {fmt_iv(lam_lo, lam_hi, 14)}")
    print(f"Phi_7(102) in {fmt_iv(*phi_102_iv, 14)} < 3.258858884021")
    print(f"Phi_7(103) in {fmt_iv(*phi_103_iv, 14)} > 3.258858884021")
    print("All L=1..102 < target < Phi_7(103) and plateau bounds: CERTIFIED")


if __name__ == "__main__":
    main()
