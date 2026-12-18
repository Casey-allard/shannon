"""Event/gap automata: a word = sequence of light events (Lovasz light pairs or V/H singles) separated by
filler gaps; the filler letter (B or N) in a gap is a function f(prev_event_type, next_event_type), the filler
inside an open pair is g(pair_type).  Local search over (event set, f, g) maximizing the growth rate
subject to automaton soundness.  usage: p03_gap_rules.py iters seed"""
import sys, random, math, itertools
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from auto import sound
from hlib import W, LET, from_str

ALLTYPES = ["AV", "VD", "HA", "DH", "AH", "VA", "HD", "DV", "V", "H", "A", "D"]


def build(types, f, g):
    """types: list of event strings; f: dict (p,n)->letter (p in types+['S'], n in types+['E']);
    g: dict pair-type -> letter. returns K, edges, starts, accepts"""
    P = types + ["S"]; Nx = types + ["E"]
    sid = {}
    for p in P:
        for n in Nx:
            sid[("I", p, n)] = len(sid)
    for t in types:
        if len(t) == 2:
            sid[("O", t)] = len(sid)
    edges = []
    for p in P:
        for n in Nx:
            s = sid[("I", p, n)]
            edges.append((s, f[(p, n)], s))
            if n == "E":
                continue
            a = LET.index(n[0])
            targets = [sid[("I", n, n2)] for n2 in Nx]
            if len(n) == 1:
                for t2 in targets:
                    edges.append((s, a, t2))
            else:
                o = sid[("O", n)]
                edges.append((s, a, o))
    for t in types:
        if len(t) == 2:
            o = sid[("O", t)]
            edges.append((o, g[t], o))
            b = LET.index(t[1])
            for n2 in Nx:
                edges.append((o, b, sid[("I", t, n2)]))
    starts = [sid[("I", "S", n)] for n in Nx]
    acc = [sid[("I", p, "E")] for p in P]
    return len(sid), edges, starts, acc


def growth(K, edges):
    M = np.zeros((K, K))
    for s, a, t in edges:
        M[s, t] += W[a]
    return max(abs(np.linalg.eigvals(M)))


if __name__ == "__main__":
    iters = int(sys.argv[1]); random.seed(int(sys.argv[2]))
    B, N = 0, 5
    types = ["AV", "VD", "HA", "DH"]
    def rnd_state(types):
        f = {(p, n): random.choice([B, N]) for p in types + ["S"] for n in types + ["E"]}
        g = {t: random.choice([B, N]) for t in types if len(t) == 2}
        return f, g
    f = {(p, n): N for p in types + ["S"] for n in types + ["E"]}
    g = {t: N for t in types}
    K, E, S0, F = build(types, f, g)
    assert sound(K, E, S0, F)
    cur = (types, f, g); cg = growth(K, E); best = (cg, cur)
    print("start", cg)
    for it in range(iters):
        T = 1.0 * (1 - it / iters) + 1e-3
        types, f, g = cur
        types2, f2, g2 = list(types), dict(f), dict(g)
        r = random.random()
        if r < 0.15:
            t = random.choice(ALLTYPES)
            if t in types2 and len(types2) > 1:
                types2.remove(t)
            elif t not in types2:
                types2.append(t)
            # complete f,g with default N / keep
            f2 = {(p, n): f.get((p, n), random.choice([B, N])) for p in types2 + ["S"] for n in types2 + ["E"]}
            g2 = {t: g.get(t, random.choice([B, N])) for t in types2 if len(t) == 2}
        elif r < 0.85:
            k = random.choice(list(f2)); f2[k] = B + N - f2[k]
        else:
            if g2:
                k = random.choice(list(g2)); g2[k] = B + N - g2[k]
        K, E, S0, F = build(types2, f2, g2)
        if not sound(K, E, S0, F):
            continue
        gr = growth(K, E)
        if gr >= cg or random.random() < math.exp((gr - cg) / T):
            cur, cg = (types2, f2, g2), gr
            if gr > best[0] + 1e-9:
                best = (gr, cur)
                print(f"it {it} best {gr:.6f} types {types2}", flush=True)
    gr, (types, f, g) = best
    print("BEST", gr, types)
    print("f:", {f"{p}>{n}": LET[v] for (p, n), v in f.items()})
    print("g:", {t: LET[v] for t, v in g.items()})
