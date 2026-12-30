"""Joint logarithms at degrees 3 and 5 from line pair counts."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial

from cubic_inventory import (D, Z, Path, json, norm, prime, product, rank,
                             sha256, weight)


def logs(h):
    inv = pow(sum(h), -1, 7)
    mean = sum(j*x for j, x in enumerate(h))*inv % 7

    def m(i):
        return sum((j-mean)**i*x for j, x in enumerate(h))*inv % 7

    return m(3)*6 % 7, (m(5)-3*m(2)*m(3)) % 7


@lru_cache(None)
def jacobi(p):
    m = (p-1)//7
    z = next(pow(a, m, p) for a in range(2, p) if pow(a, m, p) != 1)
    u = {a: -(-1)**((7-a)*m)*comb(a*m, (7-a)*m) % p for a in (4, 5, 6)}
    h = [(sum(u[a]*(pow(z, -a*j, p)-pow(z, -6*a, p)) for a in u)
          *pow(7, -1, p)+p//2) % p-p//2 for j in Z]
    c, q = logs(h)
    assert c*c % 7 == weight(p)**2 % 7
    return z, h, c, q


def split(g, p, e):
    z, _, c, q = jacobi(p)
    count = 0
    for a in (1, 2, 3):
        root, modulus = pow(z, a, p), p
        for _ in range(e):
            if sum(x*pow(root, j, modulus) for j, x in enumerate(g)) % modulus:
                break
            count += 1
            yield a**3*c % 7, -a*q % 7
            modulus *= p
            root = (root-(root**7-1)*pow(7*root**6, -1, modulus)) % modulus
    assert count == e


def factors(N):
    assert N > 0
    p = 2
    while N > 1:
        if p*p > N:
            p = N
        while N % p == 0:
            yield p
            N //= p
        p += 1


def inventory(g, N):
    S = {(0, 0)}
    for p, e in Counter(factors(N)).items():
        if p % 7 == 1:
            terms = list(split(g, p, e))
        elif p % 7 in (2, 4):
            assert e % 3 == 0
            terms = [(weight(p), 0)]*(e//3)
        else:
            assert p % 7 in (3, 5, 6)
            continue
        for a, b in terms:
            S = {((x+t*a) % 7, (y+t*b) % 7) for x, y in S for t in (-1, 1)}
    return S


def check():
    verified = 0
    for p in range(29, 5000, 7):
        if prime(p):
            z, h, _, _ = jacobi(p)
            labels = {pow(z, a, p): a for a in Z}
            counts = Counter(labels[pow(x*(1-x), (p-1)//7, p)] for x in range(2, p))
            assert h == [counts[j]-counts[6] for j in Z]
            verified += 1
    print("Jacobi sums", verified)
    total = automatic = strict = 0
    for M in range(1, 11):
        if M == 7:
            continue
        observed = {}
        for x in combinations_with_replacement(Z, M):
            if sum(x) % 7:
                continue
            h = [x.count(i) for i in Z]
            g = tuple(sum(t*h[j-i] for j, t in enumerate(h)) for i in Z)
            # Independently recover the actual two coefficients by series.
            # Direct exponential coefficients, with the mean zero.
            a = [sum(h[j]*j**i for j in Z)*pow(M*factorial(i), -1, 7) % 7
                 for i in range(6)]
            observed.setdefault(g, (norm(h), set()))[1].add((a[3], (a[5]-a[2]*a[3]) % 7))
        if M == 6:
            witnesses = observed
        for g, (N, S) in observed.items():
            expected = inventory(g, N)
            total += 1
            assert S <= expected
            strict += S != expected
            if 6*(7*g[0]-M*M) < (M+7)**2:
                assert S == expected
                automatic += 1
    print("Powers, automatic, strict", total, automatic, strict)
    for g, values in [((8, 5, 4, 5, 5, 4, 5), {(3, 6), (4, 1)}),
                      ((8, 4, 5, 5, 5, 5, 4), {(3, 5), (4, 2)})]:
        assert witnesses[g] == (29, values)
        print("Norm 29", sorted(values))


def seed():
    path = Path(__file__).resolve().parents[4]/"external/c7_proof_bundle/certificates/witness_k5_367.json"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == "942f3cbea98a100596b1b5a23ad547b44b45bc07ac5ce3802cc0b716029497ce"
    C = json.loads(raw)["words"]
    V, W = [], []
    for i in range(D):
        for tail in product(Z, repeat=D-i-1):
            v = (0,)*i+(1,)+tail
            h = [0]*7
            for x in C:
                h[sum(a*b for a, b in zip(v, x)) % 7] += 1
            N = norm(h)
            if all(p % 7 in (3, 5, 6) for p in factors(N)):
                assert logs(h) == (0, 0)
                V.append(v)
            if prime(N) and logs(h)[0]:
                W.append(v)
    result = len(V), rank(V, 2), len(W), rank(W, 5)
    assert result == (17, 15, 969, 126)
    print("Seed counts and ranks", result)


if __name__ == "__main__":
    check()
    seed()
