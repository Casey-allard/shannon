"""Exhaustive finite checks for TRIANGULAR_COLORS.md."""
from itertools import product


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def cyc_dist(a, b, q):
    d = abs(a - b)
    return min(d, q - d)


def check_cycle_separated(pts, q, label):
    pts = list(pts)
    n = len(pts)
    for i in range(n):
        u = pts[i]
        for j in range(i + 1, n):
            v = pts[j]
            check(
                any(cyc_dist(a, b, q) >= 2 for a, b in zip(u, v)),
                f"{label}: {u} and {v} are not cycle-separated mod {q}",
            )


def switched_color(x, y, z, m):
    c0, c1, c2 = x & 1, y & 1, z & 1
    if y == 0 and (z == 0 or z == m):
        c0 ^= 1
    if y == m and (x == 0 or x == m):
        c2 ^= 1
    return (c0, c1, c2)


def switched_class_code(cls, q):
    m = q - 1
    evens_pos = range(2, m + 1, 2)
    evens_low = range(0, m - 1, 2)
    odds = range(1, m, 2)

    if cls == (0, 0, 0):
        code = {
            (x, y, z)
            for x, y, z in product(evens_pos, repeat=3)
            if not ((y == m and z == m) or (x == m and y == m))
        }
        code.add((0, m, 1))
        code.update((x, 0, m) for x in range(1, m - 2, 2))
        code.add((m - 1, 0, 0))
        code.update((m, m, z) for z in range(3, m, 2))
        return code

    c0, c1, c2 = cls
    xs = odds if c0 else evens_pos
    ys = odds if c1 else (evens_low if cls == (0, 0, 1) else evens_pos)
    zs = odds if c2 else evens_pos
    return set(product(xs, ys, zs))


def test_switched_pq3():
    for q in (5, 7):
        m = q - 1
        b = m // 2

        for x, y, z in product(range(m), repeat=3):
            colors = {
                switched_color(x + dx, y + dy, z + dz, m)
                for dx, dy, dz in product((0, 1), repeat=3)
            }
            check(
                len(colors) == 8,
                f"q={q}: cube at {(x, y, z)} not rainbow ({len(colors)} colors)",
            )

        for cls in product((0, 1), repeat=3):
            code = switched_class_code(cls, q)
            expected = b**3 + 1 if cls == (0, 0, 0) else b**3
            check(
                len(code) == expected,
                f"q={q}, cls={cls}: expected {expected}, got {len(code)}",
            )
            for pt in code:
                check(
                    switched_color(*pt, m) == cls,
                    f"q={q}, cls={cls}: {pt} has color {switched_color(*pt, m)}",
                )
            check_cycle_separated(code, q, f"q={q} cls={cls}")


def vec_parity(v):
    return tuple(x & 1 for x in v)


def vec_g(v):
    return tuple((x >> 1) & 1 for x in v)


def vec_xor(a, b):
    return tuple(x ^ y for x, y in zip(a, b))


def test_triangular_decoder():
    cases = [
        (5, 2, {(i, (2 * i) % 5) for i in range(5)}),
        (7, 1, {(0,), (2,), (4,)}),
    ]
    for q, d, base_a in cases:
        check_cycle_separated(base_a, q, f"base A (q={q})")

        inv_state = {}
        shifts = {}
        for v in product((0, 1), repeat=d):
            shifted = {tuple((a[i] + v[i]) % q for i in range(d)) for a in base_a}
            for pt in shifted:
                check(pt not in inv_state, f"q={q}: overlapping shift at {pt}")
                inv_state[pt] = v
            shifts[v] = shifted

        zero = (0,) * d

        def color(x1, x2, x3):
            f2 = inv_state.get(x2, zero)
            return (
                vec_xor(vec_parity(x1), f2),
                vec_xor(vec_parity(x2), vec_g(x3)),
                vec_parity(x3),
            )

        for c1, c2, c3 in product(product((0, 1), repeat=d), repeat=3):
            code = []
            for x1 in base_a:
                s = vec_xor(vec_parity(x1), c1)
                for x2 in shifts[s]:
                    mid = vec_xor(vec_parity(x2), c2)
                    x3 = tuple(c3[i] + 2 * mid[i] for i in range(d))
                    check(all(0 <= t < q for t in x3), f"q={q}: x3 out of range {x3}")
                    check(
                        color(x1, x2, x3) == (c1, c2, c3),
                        f"q={q}: wrong color for {(x1, x2, x3)}",
                    )
                    code.append(x1 + x2 + x3)
            check(
                len(code) == len(base_a) ** 2,
                f"q={q}, c={(c1, c2, c3)}: expected {len(base_a) ** 2}, got {len(code)}",
            )
            check_cycle_separated(code, q, f"q={q} c={(c1, c2, c3)}")

        total_colors = 1 << (3 * d)
        bits = list(product((0, 1), repeat=d))
        for u1, u2, u3 in product(product(range(q - 1), repeat=d), repeat=3):
            seen = set()
            for d1 in bits:
                x1 = tuple(u1[i] + d1[i] for i in range(d))
                for d2 in bits:
                    x2 = tuple(u2[i] + d2[i] for i in range(d))
                    for d3 in bits:
                        x3 = tuple(u3[i] + d3[i] for i in range(d))
                        seen.add(color(x1, x2, x3))
            check(
                len(seen) == total_colors,
                f"q={q}: cube at {(u1, u2, u3)} not rainbow ({len(seen)}/{total_colors})",
            )


def run_all():
    test_switched_pq3()
    test_triangular_decoder()


if __name__ == "__main__":
    run_all()
    print("Switched and triangular colors on C5 and C7 passed.")
