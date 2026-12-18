#!/usr/bin/env python3
"""F15 red-team checks (self-contained; run from anywhere).

Quick mode (default):
  * all 64 labelled 4-vertex patterns occur in C7^2 and C7^3;
  * explicit rank-4 sentence separates C7^3 from C7^2.
Full mode (--full, ~4 min):
  * exact q-round Hintikka/EF type recursion: C7^2 ==_3 C7^3, C7^2 !=_4 C7^3,
    C7 ==_2 C7^2, C7 !=_3 C7^2.
"""
import itertools, sys, time

def build(n):
    V = list(itertools.product(range(7), repeat=n))
    def adj(u, v):
        if u == v: return False
        return all((a - b) % 7 in (0, 1, 6) for a, b in zip(u, v))
    Hs = []
    for signs in itertools.product((1, -1), repeat=n):
        for perm in itertools.permutations(range(n)):
            Hs.append((signs, perm))
    def htrans(h, v):
        signs, perm = h
        return tuple((signs[i] * v[perm[i]]) % 7 for i in range(n))
    def canon(seq):
        if not seq: return ()
        a0 = seq[0]
        norm = [tuple((x[i] - a0[i]) % 7 for i in range(n)) for x in seq]
        best = None
        for h in Hs:
            t = tuple(htrans(h, v) for v in norm)
            if best is None or t < best: best = t
        return best
    def atom(seq):
        code, p = 0, 1
        for i in range(len(seq)):
            for j in range(i + 1, len(seq)):
                if seq[i] == seq[j]: d = 2
                elif adj(seq[i], seq[j]): d = 1
                else: d = 0
                code += d * p; p *= 3
        return code
    return V, adj, canon, atom

def pattern_count(n):
    V, adj, canon, atom = build(n)
    zero = (0,) * n
    nz = [v for v in V if v != zero]
    seen = set()
    for a in nz:
        for b in nz:
            if b == a: continue
            for c in nz:
                if c == a or c == b: continue
                seen.add(atom((zero, a, b, c)))
    return len(seen)

def separator_count(n):
    # rank-4 sentence: exists pairwise adjacent x,y,z such that
    # (i) every w has relation vector in {0,1}^3 u {(2,1,1),(1,2,1),(1,1,2)}
    # (ii) every one of the eight 0/1 relation vectors occurs for some w
    V, adj, canon, atom = build(n)
    nbr = {u: set(v for v in V if adj(u, v)) for u in V}
    A = {(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)}
    A |= {(2, 1, 1), (1, 2, 1), (1, 1, 2)}
    cnt = 0
    for x in V:
        for y in nbr[x]:
            for z in nbr[x] & nbr[y]:
                if z == y: continue
                seen = set(); ok = True
                for w in V:
                    if w == x: r = (2, 1, 1)
                    elif w == y: r = (1, 2, 1)
                    elif w == z: r = (1, 1, 2)
                    else: r = (int(w in nbr[x]), int(w in nbr[y]), int(w in nbr[z]))
                    if r not in A: ok = False; break
                    seen.add(r)
                if ok and seen == A: cnt += 1
    return cnt

def ef_equal(n1, n2, q):
    # T_0 comparison: q-round EF type of the empty tuple, computed by the
    # standard back-and-forth recursion on q-types (Frozensets = no counting).
    def root(n):
        V, adj, canon, atom = build(n)
        memo = {}
        def typ(seq):
            t = len(seq); key = (t, canon(seq))
            if key in memo: return memo[key]
            if t == q: val = ('a', atom(seq))
            else: val = frozenset(typ(canon(seq + (x,))) for x in V)
            memo[key] = val; return val
        return typ(())
    return root(n1) == root(n2)

def main():
    print("labelled 4-vertex patterns: C7^2 =", pattern_count(2), "/64; C7^3 =", pattern_count(3), "/64")
    print("explicit rank-4 separator witness count: C7^2 =", separator_count(2), "; C7^3 =", separator_count(3))
    if "--full" in sys.argv:
        t0 = time.time()
        print("EF q=2 C7 vs C7^2 equal:", ef_equal(1, 2, 2), flush=True)
        print("EF q=3 C7 vs C7^2 equal:", ef_equal(1, 2, 3), flush=True)
        print("EF q=3 C7^2 vs C7^3 equal:", ef_equal(2, 3, 3), flush=True)
        print("EF q=4 C7^2 vs C7^3 equal:", ef_equal(2, 3, 4), "elapsed", round(time.time() - t0, 1), flush=True)

if __name__ == "__main__":
    main()
