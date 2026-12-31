from fractions import Fraction
from itertools import product


def one_letter_score(m: int, f: tuple[int, ...], z: int) -> Fraction:
    total = Fraction(0)
    for x in range(m):
        bx = Fraction(4 ** (f[x] != 0) + 4 ** (f[(x + 1) % m] != 1), 2)
        total += Fraction(1) / (bx ** z)
    return total


def rise_count(m: int, f: tuple[int, ...]) -> int:
    return sum(1 for x in range(m) if f[x] == 0 and f[(x + 1) % m] == 1)


def rise_formula(m: int, r: int, z: int) -> Fraction:
    return r * (Fraction(1) + Fraction(1, 4 ** z)) + (m - 2 * r) * (Fraction(2, 5) ** z)


def check_one_letter(m: int, zs: tuple[int, ...]) -> dict[int, Fraction]:
    alpha1 = m // 2
    phi1: dict[int, Fraction] = {}
    all_decoders = list(product((0, 1), repeat=m))
    for z in zs:
        best = Fraction(0)
        for f in all_decoders:
            score = one_letter_score(m, f, z)
            r = rise_count(m, f)
            assert score == rise_formula(m, r, z)
            if score > best:
                best = score
        expected = rise_formula(m, alpha1, z)
        assert best == expected
        upper = alpha1 * (Fraction(1) + Fraction(1, 2 ** (z - 1)))
        assert Fraction(alpha1) <= best <= upper
        phi1[z] = best
    return phi1


def verify_code_and_build_decoder(
    m: int, code: list[tuple[int, int]]
) -> dict[tuple[int, int], tuple[int, int]]:
    # Check pairwise independence in C_m^{\boxtimes 2} and disjointness of 2x2 boxes.
    n = len(code)
    for i in range(n):
        x0, x1 = code[i]
        for j in range(i + 1, n):
            y0, y1 = code[j]
            d0 = min((x0 - y0) % m, (y0 - x0) % m)
            d1 = min((x1 - y1) % m, (y1 - x1) % m)
            assert max(d0, d1) >= 2

    decoder: dict[tuple[int, int], tuple[int, int]] = {}
    for x0, x1 in code:
        for u0, u1 in product((0, 1), repeat=2):
            e = ((x0 + u0) % m, (x1 + u1) % m)
            assert e not in decoder
            decoder[e] = (u0, u1)
    for e in product(range(m), repeat=2):
        decoder.setdefault(e, (0, 0))
    return decoder


def two_letter_score(
    m: int, decoder: dict[tuple[int, int], tuple[int, int]], z: int
) -> Fraction:
    total = Fraction(0)
    for x0, x1 in product(range(m), repeat=2):
        s = 0
        for u0, u1 in product((0, 1), repeat=2):
            b0, b1 = decoder[((x0 + u0) % m, (x1 + u1) % m)]
            dh = (b0 != u0) + (b1 != u1)
            s += 4 ** dh
        bx = Fraction(s, 4)
        total += Fraction(1) / (bx ** z)
    return total


def main() -> None:
    zs = (2, 4, 8)
    phi1_c5 = check_one_letter(5, zs)
    phi1_c7 = check_one_letter(7, zs)

    # C5^2 diagonal code of size 5
    c5_diag = [(t, (2 * t) % 5) for t in range(5)]
    dec_c5 = verify_code_and_build_decoder(5, c5_diag)
    score_c5_z4 = two_letter_score(5, dec_c5, 4)
    assert score_c5_z4 > Fraction(len(c5_diag))
    assert score_c5_z4 > phi1_c5[4] ** 2
    assert score_c5_z4 <= len(c5_diag) * (Fraction(1) + Fraction(1, 2 ** 3)) ** 2

    # C7^2 independent set of size 10
    c7_ten = [
        (0, 0),
        (0, 2),
        (1, 4),
        (2, 6),
        (2, 1),
        (3, 3),
        (4, 5),
        (4, 0),
        (5, 2),
        (6, 4),
    ]
    dec_c7 = verify_code_and_build_decoder(7, c7_ten)
    score_c7_z4 = two_letter_score(7, dec_c7, 4)
    assert score_c7_z4 > Fraction(len(c7_ten))
    assert score_c7_z4 > phi1_c7[4] ** 2
    assert score_c7_z4 <= len(c7_ten) * (Fraction(1) + Fraction(1, 2 ** 3)) ** 2

    for z in zs:
        print(f"C5 Phi_1({z}) = {phi1_c5[z]} (~{float(phi1_c5[z]):.8f})")
        print(f"C7 Phi_1({z}) = {phi1_c7[z]} (~{float(phi1_c7[z]):.8f})")
    print(
        f"C5^2 diag z=4: {score_c5_z4} (~{float(score_c5_z4):.8f}) > "
        f"Phi_1(4)^2 = {phi1_c5[4] ** 2} (~{float(phi1_c5[4] ** 2):.8f})"
    )
    print(
        f"C7^2 10-code z=4: {score_c7_z4} (~{float(score_c7_z4):.8f}) > "
        f"Phi_1(4)^2 = {phi1_c7[4] ** 2} (~{float(phi1_c7[4] ** 2):.8f})"
    )


if __name__ == "__main__":
    main()
