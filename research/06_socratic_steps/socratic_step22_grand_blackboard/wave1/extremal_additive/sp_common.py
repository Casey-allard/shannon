#!/usr/bin/env python3
"""Field arithmetic in F_{7^d} and loading the exact C7 witnesses."""
import json, os

Q = 7
SIT = '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive'
CERT = '/home/callard/shannon/external/c7_proof_bundle/certificates'
WIT = {2: CERT + '/witness_k2_10.json', 3: CERT + '/witness_k3_33.json',
       4: CERT + '/witness_k4_108.json', 5: CERT + '/witness_k5_367.json'}

# ---------- polynomial arithmetic mod 7 ----------
def pmul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: c[i+j] = (c[i+j] + x*y) % Q
    return c

def pmod(a, m):
    a = list(a)
    dm = len(m)-1
    # m monic
    while len(a)-1 >= dm:
        c = a[-1] % Q
        if c:
            sh = len(a)-1-dm
            for i in range(dm+1):
                a[sh+i] = (a[sh+i] - c*m[i]) % Q
        a.pop()
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a if a else [0]

def ppowmod(a, e, m):
    res = [1]; base = pmod(a, m)
    while e:
        if e & 1: res = pmod(pmul(res, base), m)
        base = pmod(pmul(base, base), m)
        e >>= 1
    return res

def pgcd(a, b):
    a, b = list(a), list(b)
    while any(b):
        a, b = b, pmod(a, b) if len(a) >= len(b) else pmod(a, b)
    # normalize monic
    if not any(a): return [0]
    inv = pow(a[-1], -1, Q)
    return [(x*inv) % Q for x in a]

def is_irreducible_rabin(f):
    d = len(f)-1
    # Rabin: f squarefree, x^{q^d}=x mod f, gcd(x^{q^{d/l}}-x,f)=1
    # first squarefree check via gcd(f, f')
    df = [(i*f[i]) % Q for i in range(1, len(f))]
    if len(pgcd(f, df)) > 1: return False
    x = [0, 1]
    # x^{q^d} mod f
    xp = ppowmod(x, Q**d, f)
    if xp != x: return False
    # prime divisors of d
    dd = d; primes = []
    p = 2
    while p*p <= dd:
        if dd % p == 0:
            primes.append(p)
            while dd % p == 0: dd //= p
        p += 1
    if dd > 1: primes.append(dd)
    for r in primes:
        g = ppowmod(x, Q**(d//r), f)
        # x^{q^{d/r}} - x
        h = g[:] 
        if len(h) < 2: h += [0]*(2-len(h))
        h[1] = (h[1]-1) % Q
        if len(pgcd(f, h)) > 1: return False
    return True

def find_irreducible(d):
    # prefer monic: x^d + ... ; search small coefficients
    import itertools
    # try x^d - a with smallest a, then general
    for a in range(1, Q):
        f = [0]*d + [1]; f[0] = (-a) % Q
        if is_irreducible_rabin(f): return f
    for coeffs in itertools.product(range(Q), repeat=d):
        f = list(coeffs) + [1]
        if is_irreducible_rabin(f): return f
    raise RuntimeError('no irreducible')

# ---------- F_{7^d} arithmetic, elements = d-tuples ----------
class Field:
    def __init__(self, d):
        self.d = d
        self.mod = find_irreducible(d)
        # table for multiplication: key (a_idx,b_idx) -> idx
        self.N = Q**d
        self._mul = None
        # base-7 integer <-> tuple; tuple order = polynomial basis x^0..x^{d-1}
    def idx(self, t):
        v = 0; m = 1
        for x in t: v += (x % Q)*m; m *= Q
        return v
    def tup(self, i):
        t = []
        for _ in range(self.d): t.append(i % Q); i //= Q
        return tuple(t)
    def add_idx(self, i, j):
        # precompute via tuple conversion (called many times -> cache tuple)
        return self._addif(i, j)
    def build(self):
        d, N = self.d, self.N
        self.T = [self.tup(i) for i in range(N)]
        self.add_tab = [[0]*N for _ in range(N)] if N <= 343 else None
        if N <= 343:
            for i in range(N):
                ti = self.T[i]
                for j in range(N):
                    tj = self.T[j]
                    self.add_tab[i][j] = self.idx([(a+b) % Q for a, b in zip(ti, tj)])
        self.mul_tab = [[0]*N for _ in range(N)] if N <= 343 else None
        if N <= 343:
            for i in range(N):
                for j in range(N):
                    ai = list(self.T[i]); bj = list(self.T[j])
                    c = pmul(ai, bj)
                    r = pmod(c, self.mod) if c else [0]
                    r = r + [0]*(d-len(r))
                    self.mul_tab[i][j] = self.idx(r)
        return self
    def mul(self, i, j):
        if self.mul_tab is not None: return self.mul_tab[i][j]
        c = pmul(list(self.T[i]), list(self.T[j]))
        r = pmod(c, self.mod); r = r + [0]*(self.d-len(r))
        return self.idx(r)
    def add(self, i, j):
        if self.add_tab is not None: return self.add_tab[i][j]
        return self.idx([(a+b) % Q for a, b in zip(self.T[i], self.T[j])])

def load_words(d):
    J = json.load(open(WIT[d]))
    return [tuple(w) for w in J['words']]

def word_indices(d):
    w = load_words(d)
    return [sum(x*7**i for i, x in enumerate(v)) for v in w]

def indep_ok(words, d):
    bad = 0
    for i in range(len(words)):
        for j in range(i+1, len(words)):
            if all(min((words[i][k]-words[j][k]) % 7, (words[j][k]-words[i][k]) % 7) <= 1 for k in range(d)): bad += 1
    return bad
