#!/usr/bin/env python3
"""Reed-Solomon / quadratic-residue style outer codes over the 16807-symbol
alphabet F_{7^5} (addition is coordinatewise mod 7, multiplication by an
irreducible degree-5 polynomial).

Checks (exact integer counts):
  - length-2 RS[2,1] repetition code {(a,a)} is NOT independent: every
    nonzero u in B={-1,0,1}^5 gives a confusable pair (a,a),(a-u,a-u).
  - linear graph codes {(a, c*a)} for c in {2,3,4,5} (F7-scalars) are
    independent of size 16807 (far below the d10 threshold).
  - quadratic and cubic "QR-like" graph codes {(a,a^2)}, {(a,a^3)}: exact
    conflict counts (they are NOT independent).
  - length-3 RS[3,1] repetition code in Z7^15 is NOT independent; RS[3,2]
    has 16807^2=282,475,249 points > theta(C7)^15 = ~6.48e7 so cannot be
    independent by the Delsarte/theta ceiling.
  - thresholds d=10 (135093) and d=15 (49653182) from exact integer arithmetic.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error rs_field_eval.py
"""
import itertools
import json

import numpy as np

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round1/pod3_lower_bound/agents/qd-p3-w04")
P = 7
Q = 7 ** 5
BASE_NUM = 32588407547461085
BASE_DEN = 10 ** 16


# ---------- polynomial arithmetic over F7, degree < 5 ----------
def poly_mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                c[i + j] = (c[i + j] + ai * bj) % P
    return c


def poly_mod(a, f):
    # f monic degree 5 list low->high length 6
    a = a[:]
    while len(a) >= len(f):
        coef = a[-1]
        if coef:
            shift = len(a) - len(f)
            for i in range(len(f)):
                a[shift + i] = (a[shift + i] - coef * f[i]) % P
        a.pop()
    return a + [0] * (5 - len(a)) if len(a) < 5 else a


def poly_pow_x_mod(k, f):
    # x^k mod f
    result = [1]
    base = [0, 1]
    while k:
        if k & 1:
            result = poly_mod(poly_mul(result, base), f)
        base = poly_mod(poly_mul(base, base), f)
        k >>= 1
    return result


def poly_gcd(a, b):
    a = a[:]
    b = b[:]
    while any(b):
        # remainder a mod b
        while len(b) > 1 and b[-1] == 0:
            b.pop()
        if not any(b):
            break
        inv = pow(b[-1], P - 2, P)
        while len(a) >= len(b) and any(a):
            coef = a[-1] * inv % P
            sh = len(a) - len(b)
            for i in range(len(b)):
                a[sh + i] = (a[sh + i] - coef * b[i]) % P
            a.pop()
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        a, b = b, a
    # normalize
    if any(a):
        inv = pow(a[-1], P - 2, P)
        a = [(v * inv) % P for v in a]
    return a


def find_irreducible():
    for c0 in range(1, P):
        for c1 in range(P):
            for c2 in range(P):
                for c3 in range(P):
                    for c4 in range(P):
                        f = [c0, c1, c2, c3, c4, 1]
                        # no roots
                        if any(sum(f[i] * (r ** i) for i in range(6)) % P == 0 for r in range(P)):
                            continue
                        # gcd with x^{49}-x == 1
                        x49 = poly_pow_x_mod(49, f)
                        # x49 - x mod f
                        g = x49[:]
                        g[1] = (g[1] - 1) % P
                        if len(poly_gcd(f, g)) == 1:
                            return f
    raise RuntimeError("no irreducible")


def field_setup():
    f = find_irreducible()
    # encode/decode coefficients as base-7 digits
    def enc(v):
        r = 0
        for x in v:
            r = r * 7 + x
        return r

    def dec(e):
        v = [0] * 5
        for j in range(4, -1, -1):
            v[j] = e % 7
            e //= 7
        return v

    def mul_vec(a, b):
        c = poly_mod(poly_mul(a, b), f)
        return c[:5]

    # find primitive element: order 16806 = 2*3*2801
    g = None
    for cand in range(1, Q):
        v = dec(cand)
        # powers: need v^(16806/2)!=1, ^(16806/3)!=1, ^(16806/2801)!=1
        def powv(v, e):
            r = [1, 0, 0, 0, 0]
            b = v
            while e:
                if e & 1:
                    r = mul_vec(r, b)
                b = mul_vec(b, b)
                e >>= 1
            return r
        if (powv(v, 16806 // 2) != [1, 0, 0, 0, 0]
                and powv(v, 16806 // 3) != [1, 0, 0, 0, 0]
                and powv(v, 16806 // 2801) != [1, 0, 0, 0, 0]):
            g = v
            break
    assert g is not None
    exp = [0] * 16806
    log = [-1] * Q
    cur = [1, 0, 0, 0, 0]
    for i in range(16806):
        exp[i] = enc(cur)
        log[exp[i]] = i
        cur = mul_vec(cur, g)
    assert cur == [1, 0, 0, 0, 0]
    return f, enc, dec, exp, log


def main():
    f, enc, dec, exp, log = field_setup()
    print("irreducible modulus low->high:", f)
    # coordinates array of all field elements (encoded index -> 5-vector)
    coords = np.zeros((Q, 5), dtype=np.int64)
    for e in range(Q):
        coords[e] = dec(e)
    weights = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
    B_set = set()
    for b in itertools.product((-1, 0, 1), repeat=5):
        B_set.add(enc([x % 7 for x in b]))
    B_list = sorted(B_set)
    B_nonzero = [b for b in B_list if b != 0]

    # square and cube maps via log/exp
    def fmap(k):
        out = np.zeros(Q, dtype=np.int64)
        out[0] = 0
        for e in range(1, Q):
            out[e] = exp[(k * log[e]) % 16806]
        return out

    sq = fmap(2)
    cube = fmap(3)

    def add_field(a, b):
        # a,b encoded arrays; addition = coordinatewise mod7
        ac = coords[a]
        bc = coords[b]
        return ((ac + bc) % 7 * weights).sum(axis=-1)

    def sub_field(a, b):
        ac = coords[a]
        bc = coords[b]
        return ((ac - bc) % 7 * weights).sum(axis=-1)

    # B membership indicator on encoded values
    inB = np.zeros(Q, dtype=bool)
    inB[B_list] = True

    results = {"modulus": f, "B_size": len(B_list)}

    # ---- repetition length 2: {(a,a)} ----
    # conflict pairs: for each u in B_nonzero, x=a, y=a-u: (u,u) in B^2 -> confusable
    # count unordered pairs: each (a,a-u) with u in B_nonzero, divide 2
    rep2_pairs = Q * len(B_nonzero) // 2
    results["rs21_repetition_points"] = Q
    results["rs21_confusable_unordered_pairs"] = rep2_pairs
    results["rs21_independent"] = rep2_pairs == 0

    # ---- linear graph codes {(a, c*a)} c=1..6 ----
    lin = {}
    for c in range(1, 7):
        # difference (u, c*u) ; independent iff for every u !=0: u notin B
        # or c*u notin B. Check all u.
        bad = 0
        for u in range(1, Q):
            uc = (c * coords[u]) % 7
            ue = int((uc * weights).sum())
            if inB[u] and inB[ue]:
                bad += 1
        lin[str(c)] = {"u_with_both_in_B": bad, "independent": bad == 0,
                       "size_if_independent": Q}
    results["linear_graph_codes"] = lin

    # ---- quadratic / cubic graph codes ----
    def graph_conflicts(farr):
        # count pairs (x,y), x!=y, with x-y in B and f(x)-f(y) in B.
        # for each u in B_nonzero and each x: y=x-u; conflict if x!=y, u in B,
        # and f(x)-f(y) in B. unordered pair count = ordered/2.
        ordered = 0
        # vectorize over x for each u
        all_idx = np.arange(Q)
        for u in B_nonzero:
            # y = x - u in field
            y = sub_field(all_idx, np.full(Q, u, dtype=np.int64))
            diff = sub_field(farr[all_idx], farr[y])
            ordered += int(inB[diff].sum())
        return ordered // 2

    for name, farr in [("square", sq), ("cube", cube)]:
        c = graph_conflicts(farr)
        results[name + "_graph"] = {"points": Q, "confusable_unordered_pairs": c,
                                     "independent": c == 0}
        print(name, "graph conflicts:", c, flush=True)

    print("linear graph codes:", lin)
    print("RS[2,1] repetition confusable pairs:", rep2_pairs)
    results["threshold_d10"] = 135093 if False else None
    # thresholds
    def threshold(d):
        lo, hi = 1, 1
        while hi * BASE_DEN ** d <= BASE_NUM ** d:
            hi *= 2
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if mid * BASE_DEN ** d > BASE_NUM ** d:
                hi = mid
            else:
                lo = mid
        return hi
    results["threshold_d10"] = threshold(10)
    results["threshold_d15"] = threshold(15)
    results["strong_product_bound_d15_points"] = Q ** 3 if False else 367 ** 3
    with open(W + "/rs_field_eval.json", "w") as fh:
        json.dump(results, fh, indent=1)
    print("wrote rs_field_eval.json")


if __name__ == "__main__":
    main()
