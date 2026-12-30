"""Exact rational norm test and zero-cubic ranks. No CAS required."""
from functools import lru_cache
from prime_lines import (D, Z, Path, combinations_with_replacement, full_rank,
                         isqrt, json, norm, np, prime, prod, product, sha256)


@lru_cache(None)
def weight(p):
    f = 1 if p % 7 == 1 else 3
    for b in range(1, isqrt(4*p//7)+1):
        a = isqrt(4*p-7*b*b)
        if a*a+7*b*b == 4*p:
            return f*b*pow(3*a, -1, 7) % 7
    raise AssertionError(p)


def inventory(N, M):
    """For feasible powers. Exact for signed histograms."""
    assert N > 0 and N % 7 and M % 7
    S = {0}
    p = 2
    active = 0
    while N > 1:
        if p*p > N:
            p = N
        e = 0
        while N % p == 0:
            e += 1
            N //= p
        if e and p % 7 in (1, 2, 4):
            f = 1 if p % 7 == 1 else 3
            assert e % f == 0
            w = weight(p)
            for _ in range(e//f):
                active += int(w != 0)
                S = {(s+t) % 7 for s in S for t in (w, -w)}
        p += 1
    assert len(S) >= min(7, active+1)
    assert (len({s*s % 7 for s in S}) == 1) == (active <= 1)
    return {6*M*s % 7 for s in S}


def small():
    tested = automatic = extended = 0
    smaller = {}
    for M in range(1, 14):
        if M % 7 == 0:
            continue
        observed = {}
        for x in combinations_with_replacement(Z, M):
            if sum(x) % 7:
                continue
            h = [x.count(i) for i in Z]
            B = tuple(sum(t*h[j-i] for j, t in enumerate(h)) for i in range(4))
            observed.setdefault(B, (norm(h), set()))[1].add(sum(i**3 for i in x) % 7)
        for B, (N, S) in observed.items():
            expected = inventory(N, M)
            assert S <= expected
            # Adding one to every bin preserves N and the centered cubic.
            if M < 7:
                smaller[M, B] = (expected, S)
            elif 6*(7*B[0]-M*M) < (M+7)**2:
                key = M-7, tuple(t-2*M+7 for t in B)
                if key in smaller:
                    predicted, original = smaller[key]
                    assert S == predicted
                    extended += int(S != original)
            tested += 1
            if 6*(7*B[0]-M*M) < (M+7)**2:
                assert S == expected
                automatic += 1
    print("Strict positivity exclusions verified by shifting", extended)
    print("Small powers, automatic positivity", tested, automatic)


def rank(V, d):
    terms = list(combinations_with_replacement(range(D), d))
    A = np.array([[prod(v[i] for i in t) % 7 for t in terms] for v in V])
    k = 0
    for col in A.T:
        if any(col[k:]):
            j = k+np.argmax(col[k:])
            A[[k, j]] = A[[j, k]]
            A[k] = A[k]*pow(int(col[k]), -1, 7) % 7
            A[k+1:] = (A[k+1:]-col[k+1:, None]*A[k]) % 7
            k += 1
    return k


def seed():
    path = Path(__file__).resolve().parents[4]/"external/c7_proof_bundle/certificates/witness_k5_367.json"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == "942f3cbea98a100596b1b5a23ad547b44b45bc07ac5ce3802cc0b716029497ce"
    C = json.loads(raw)["words"]
    mean = tuple(sum(col)*pow(len(C), -1, 7) % 7 for col in zip(*C))
    zero, nonzero = [], []
    forced = 0
    for i in range(D):
        for tail in product(Z, repeat=D-i-1):
            v = (0,)*i+(1,)+tail
            h = [0]*7
            for x in C:
                h[sum(a*(b-c) for a, b, c in zip(v, x, mean)) % 7] += 1
            N = norm(h)
            cubic = sum(j**3*t for j, t in enumerate(h)) % 7
            S = inventory(N, len(C))
            assert cubic in S
            forced += int(len(S) <= 2)
            if prime(N):
                assert S == {cubic, -cubic % 7}
                (nonzero if cubic else zero).append(v)
    ranks = [rank(zero, j) for j in (1, 2, 3)]
    assert (len(zero), len(nonzero), ranks) == (125, 969, [5, 15, 34])
    full_rank(nonzero)
    print("Prime zero/nonzero, ranks, signed square forced", len(zero), len(nonzero), ranks, forced)


if __name__ == "__main__":
    small()
    seed()
