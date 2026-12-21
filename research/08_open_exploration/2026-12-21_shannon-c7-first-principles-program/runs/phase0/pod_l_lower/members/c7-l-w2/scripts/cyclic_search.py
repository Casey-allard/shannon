#!/usr/bin/env python3
"""Search cyclic/power constructions S = {1, alpha, ..., alpha^{n-1}} in F_7^m.

alpha is a root of a monic irreducible f of degree m over F_7, so F_7[alpha]
is the field F_{7^m} and the F_7-vector space has dimension m.
S is dissociated iff no nonzero polynomial with coefficients in {-1,0,1}
of degree <= n-1 is divisible by f.
"""
import sys, json, argparse, itertools
P = 7


def poly_mod(a, f, p=P):
    """Remainder of a mod f; a, f lists low->high, f monic."""
    a = a[:]
    d = len(f) - 1
    while len(a) - 1 >= d and any(a):
        while a and a[-1] == 0:
            a.pop()
        if len(a) - 1 < d:
            break
        coef = a[-1]
        shift = len(a) - 1 - d
        for i in range(d + 1):
            a[shift + i] = (a[shift + i] - coef * f[i]) % p
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_mul(a, b, f, p=P):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] = (r[i + j] + x * y) % p
    return poly_mod(r, f, p)


def poly_powmod(base, e, f, p=P):
    res = [1]
    b = poly_mod(base[:], f, p)
    while e:
        if e & 1:
            res = poly_mul(res, b, f, p)
        b = poly_mul(b, b, f, p)
        e >>= 1
    return res


def is_irreducible(f, m, p=P):
    """Rabin test for degree m monic f over F_p."""
    if m == 1:
        return True
    # x^{p^m} - x mod f == 0 and for each prime q | m, gcd(x^{p^{m/q}} - x, f)=1
    x = [0, 1]
    xp = poly_powmod(x, p ** m, f, p)
    if xp != [0, 1]:
        return False
    # prime divisors of m
    mm = m
    primes = []
    d = 2
    while d * d <= mm:
        if mm % d == 0:
            primes.append(d)
            while mm % d == 0:
                mm //= d
        d += 1
    if mm > 1:
        primes.append(mm)
    for q in primes:
        g = poly_powmod(x, p ** (m // q), f, p)
        # gcd(g - x, f)
        h = g[:]
        while len(h) < 2:
            h.append(0)
        h[1] = (h[1] - 1) % p
        # polynomial gcd
        a = poly_mod(h, f[:], p)
        b = f[:]
        while a:
            # b mod a
            a2 = a[:]
            b2 = b[:]
            # generic remainder
            while len(b2) >= len(a2) and any(b2):
                coef = b2[-1] * pow(a2[-1], -1, p) % p
                sh = len(b2) - len(a2)
                for i in range(len(a2)):
                    b2[sh + i] = (b2[sh + i] - coef * a2[i]) % p
                while b2 and b2[-1] == 0:
                    b2.pop()
            a, b = b2, a2
            if not a:
                break
        # b is gcd; if deg>0 fail
        if len(b) > 1:
            return False
    return True


def powers_of_t(f, n, m):
    """Vectors (as ints base 7) of 1, t, ..., t^{n-1} mod f."""
    t = [0, 1]
    vecs = []
    cur = [1]
    for k in range(n):
        # pad to length m
        c = cur + [0] * (m - len(cur))
        v = sum(c[j] * (P ** j) for j in range(m))
        vecs.append(v)
        cur = poly_mul(cur, t, f, P)
    return vecs


def is_dissociated(vecs, m):
    sums = {0}
    # translation table built lazily
    N = P ** m
    for v in vecs:
        # shift by v, coordinates base 7
        new = set()
        for s in sums:
            x = s
            y = v
            out = 0
            pw = 1
            for _ in range(m):
                out += ((x % P + y % P) % P) * pw
                x //= P
                y //= P
                pw *= P
            if out in sums:
                return False
            new.add(out)
        sums |= new
    return len(sums) == (1 << len(vecs))


def enumerate_monic(m):
    # coefficients c[0..m-1], leading 1
    for coefs in itertools.product(range(P), repeat=m):
        # require constant nonzero (else t divides -> reducible for m>1)
        if coefs[0] == 0:
            continue
        yield list(coefs) + [1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--all-irred", action="store_true")
    args = ap.parse_args()
    m, n = args.m, args.n
    found = []
    tested = 0
    for f in enumerate_monic(m):
        if not is_irreducible(f, m):
            continue
        tested += 1
        vecs = powers_of_t(f, n, m)
        if is_dissociated(vecs, m):
            found.append({"f": f, "vectors_int": vecs})
            print("FOUND", f, vecs, flush=True)
            if not args.all_irred:
                break
    out = {"m": m, "n": n, "irreducible_tested": tested,
           "found": found}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
