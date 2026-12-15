"""r3 constructor c03: free block languages K = B* (beta B*)* over Q with beta from a block set S
(blocks = glued light strings; every inter-block gap open).  Validity at all lengths via
synchronous product BFS on (pos-in-block automaton states).  Growth c solves sum_beta w(beta) c^-|beta| = 1 - 37/c.
SA over block subsets (blocks of length <= Lmax), maximising c.
usage: c03_block_lang.py Lmax iters seed [vh_start_only]
"""
import sys, math, random, itertools

WQ = [37, 19, 8, 8, 26]
LIGHT = [1, 2, 3, 4]


def conf(a, b):
    return a == b or (a - b) % 5 in (1, 4)


def build(blocks):
    # automaton: state 0 = between blocks (open, accepting). block b at offset i -> state id
    trans = {0: []}  # state -> list of (letter, next)
    sid = 1
    trie = {}
    # use trie to keep it deterministic
    root = {}
    for b in blocks:
        node = root
        for ch in b:
            node = node.setdefault(ch, {})
        node["$"] = True
    # number trie nodes
    ids = {}
    def number(node, key):
        nonlocal sid
        ids[key] = node
    # BFS numbering
    states = {0: root}
    stack = [(0, root)]
    delta = {}
    acc = {0: True}
    nid = 1
    while stack:
        s, node = stack.pop()
        for ch, child in node.items():
            if ch == "$": continue
            if "$" in child and len(child) == 1:
                delta[(s, ch)] = [0]
            else:
                t = nid; nid += 1
                states[t] = child; acc[t] = False
                delta[(s, ch)] = [t] + ([0] if "$" in child else [])
                stack.append((t, child))
    return nid, delta


def valid(blocks):
    n, delta = build(blocks)
    # nondeterministic: from a trie node, letter may lead to child or (if a block ends) back to 0
    def steps(s):
        out = []
        if s == 0: out.append((0, 0))  # B loop
        for l in LIGHT:
            for t in delta.get((s, l), []):
                out.append((l, t))
        return out
    # d: 0 same letters & same parse, 1 letters differ, 2 same letters but parse differs (ambiguity)
    st = [(0, 0, 0)]; seen = {(0, 0, 0)}
    while st:
        q, r, d = st.pop()
        if d and q == 0 and r == 0:
            return False  # conflict (d=1) or ambiguous parse (d=2): reject both
        for a, q2 in steps(q):
            for b, r2 in steps(r):
                if not conf(a, b): continue
                if d == 1 or a != b: d2 = 1
                elif d == 2 or q2 != r2: d2 = 2
                else: d2 = 0
                k = (q2, r2, d2)
                if k not in seen:
                    seen.add(k); st.append(k)
    return True


def growth(blocks):
    def f(c):
        return sum(math.prod(WQ[x] for x in b) * c ** (-len(b)) for b in blocks) - (1 - 37 / c)
    lo, hi = 37.0001, 200.0
    if f(lo) < 0: return 37.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return lo


def main():
    Lmax = int(sys.argv[1]); iters = int(sys.argv[2]); seed = int(sys.argv[3])
    vhs = len(sys.argv) > 4 and sys.argv[4] == "1"
    rng = random.Random(seed)
    cand = [b for k in range(1, Lmax + 1) for b in itertools.product(LIGHT, repeat=k)]
    if vhs: cand = [b for b in cand if b[0] in (2, 3)]
    cur = []; cg = 37.0; best = (37.0, [])
    for it in range(iters):
        T = 0.3 * (1 - it / iters) + 1e-3
        nxt = cur[:]
        if nxt and rng.random() < 0.4:
            nxt.pop(rng.randrange(len(nxt)))
        if rng.random() < 0.8:
            b = rng.choice(cand)
            if b not in nxt: nxt.append(b)
        if not valid(nxt): continue
        g = growth(nxt)
        if g >= cg or rng.random() < math.exp((g - cg) / T):
            cur, cg = nxt, g
            if g > best[0] + 1e-12:
                best = (g, nxt[:])
    L = "BAVHD"
    print("Lmax", Lmax, "seed", seed, "best", best[0], ["".join(L[x] for x in b) for b in best[1]])


if __name__ == "__main__":
    main()
