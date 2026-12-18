#!/usr/bin/env python3
"""Auxiliary-graph and complement-sacrifice checks for Theta(C7).

Standard library + numpy only.  Graphs are stored as Python-int bitset rows.
Run from repo root:
    python3 research/08_open_exploration/2026-12-18_founding_lab/checks/gadgets/gadget_checks.py summary
    python3 research/.../gadget_checks.py heuristic c7xg27
    python3 research/.../gadget_checks.py emit c7xg27
"""
from __future__ import annotations
import argparse, json, math, random, subprocess, sys, time
from pathlib import Path
from itertools import combinations

HERE = Path(__file__).resolve().parent
OUT = HERE / "generated"
OUT.mkdir(exist_ok=True)


def masks_from_pairs(n, pairs):
    A = [0] * n
    for u, v in pairs:
        if u == v:
            raise ValueError("loop")
        A[u] |= 1 << v
        A[v] |= 1 << u
    return A


def cycle(q):
    return masks_from_pairs(q, [(i, (i + 1) % q) for i in range(q)])


def complement(A, n=None):
    n = len(A) if n is None else n
    full = (1 << n) - 1
    return [full & ~A[i] & ~(1 << i) for i in range(n)]


def strong_product(A, B):
    na, nb = len(A), len(B)
    n = na * nb
    out = [0] * n
    # adjacency in strong product: every coordinate equal or adjacent, at least one adjacent
    for i in range(na):
        na_i = A[i] | (1 << i)
        for j in range(nb):
            nb_j = B[j] | (1 << j)
            row = 0
            for i2 in range(na):
                if not ((na_i >> i2) & 1):
                    continue
                base = i2 * nb
                # bits j2 in nb_j
                x = nb_j
                while x:
                    lsb = x & -x
                    j2 = lsb.bit_length() - 1
                    row |= 1 << (base + j2)
                    x ^= lsb
            v = i * nb + j
            out[v] = row & ~(1 << v)
    return out


def complete(m):
    return [(1 << m) - 1 & ~(1 << i) for i in range(m)]


def kneser(n, k):
    sets = list(combinations(range(n), k))
    A = [0] * len(sets)
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            if not (set(sets[i]) & set(sets[j])):
                A[i] |= 1 << j
                A[j] |= 1 << i
    return A, sets


def build_g27():
    """The 27 lines / SRG(27,10,1,5); same construction as calibration_suite.py."""
    verts = ([('a', i) for i in range(6)] + [('b', i) for i in range(6)]
             + [('c', i, j) for i in range(6) for j in range(i + 1, 6)])
    assert len(verts) == 27

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == 'a' and tv == 'a':
            return False
        if tu == 'b' and tv == 'b':
            return False
        if (tu == 'a' and tv == 'b') or (tu == 'b' and tv == 'a'):
            return u[1] != v[1]
        if tu in ('a', 'b') and tv == 'c':
            return u[1] in (v[1], v[2])
        if tu == 'c' and tv in ('a', 'b'):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = [0] * 27
    for i in range(27):
        for j in range(i + 1, 27):
            if intersect(verts[i], verts[j]):
                A[i] |= 1 << j
                A[j] |= 1 << i
    # verify SRG(27,10,1,5)
    for i in range(27):
        assert A[i].bit_count() == 10
        assert A[i] & (1 << i) == 0
    for i in range(27):
        for j in range(i + 1, 27):
            common = (A[i] & A[j]).bit_count()
            assert common == (1 if (A[i] >> j) & 1 else 5)
    return A, verts


def graph(name):
    c5, c7 = cycle(5), cycle(7)
    if name == 'c5':
        return c5
    if name == 'c7':
        return c7
    if name == 'c7bar':
        return complement(c7)
    if name == 'c5sq':
        return strong_product(c5, c5)
    if name == 'c7sq':
        return strong_product(c7, c7)
    if name == 'c7barsq':
        return strong_product(complement(c7), complement(c7))
    if name == 'g27':
        return build_g27()[0]
    if name == 'c7xc5':
        return strong_product(c7, c5)
    if name == 'c7xc7bar':
        return strong_product(c7, complement(c7))
    if name == 'c7xg27':
        return strong_product(c7, build_g27()[0])
    if name.startswith('c7xkm'):
        m = int(name[len('c7xkm'):])
        return strong_product(c7, complete(m))
    if name.startswith('kneser'):
        # e.g. kneser_5_2
        _, n_, k_ = name.split('_')
        return kneser(int(n_), int(k_))[0]
    if name.startswith('c7xkneser'):
        _, n_, k_ = name.split('_')
        return strong_product(c7, kneser(int(n_), int(k_))[0])
    raise KeyError(name)


def verify_independent(A, S):
    S = list(S)
    if len(set(S)) != len(S):
        return False
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if (A[S[i]] >> S[j]) & 1:
                return False
    return True


def greedy_mis(A, rng, randomize=True):
    n = len(A)
    cand = (1 << n) - 1
    S = []
    while cand:
        # choose a candidate with low degree in the remaining graph (tiny random tie break)
        best_v, best_key = None, None
        x = cand
        while x:
            lsb = x & -x
            v = lsb.bit_length() - 1
            deg = (A[v] & cand).bit_count()
            key = deg * 1000 + (rng.randrange(1000) if randomize else 0)
            if best_key is None or key < best_key:
                best_key, best_v = key, v
            x ^= lsb
        v = best_v
        S.append(v)
        cand &= ~(A[v] | (1 << v))
    return S


def improve_mis(A, S, rng, tries=200):
    """1-remove / greedy-add local search."""
    n = len(A)
    full = (1 << n) - 1
    S = list(S)
    Sset = set(S)
    for _ in range(tries):
        improved = False
        # try remove one element then greedily add in its place
        order = list(S)
        rng.shuffle(order)
        for rem in order:
            rest = [x for x in S if x != rem]
            blocked = 0
            for x in rest:
                blocked |= A[x] | (1 << x)
            free = full & ~blocked
            # greedily fill from free, preferring low degree in free
            add = []
            while free:
                best_v, best_d = None, None
                x = free
                while x:
                    lsb = x & -x
                    v = lsb.bit_length() - 1
                    d = (A[v] & free).bit_count()
                    if best_d is None or d < best_d:
                        best_v, best_d = v, d
                    x ^= lsb
                v = best_v
                add.append(v)
                free &= ~(A[v] | (1 << v))
            if len(rest) + len(add) > len(S):
                S = rest + add
                improved = True
                break
        if not improved:
            # random perturbation: drop 2 random elements then refill
            if len(S) >= 2 and rng.random() < 0.5:
                drop = set(rng.sample(S, 2))
                rest = [x for x in S if x not in drop]
                blocked = 0
                for x in rest:
                    blocked |= A[x] | (1 << x)
                free = full & ~blocked
                while free:
                    x = free
                    vs = []
                    while x:
                        lsb = x & -x
                        vs.append(lsb.bit_length() - 1)
                        x ^= lsb
                    v = rng.choice(vs)
                    rest.append(v)
                    free &= ~(A[v] | (1 << v))
                S = rest
            else:
                break
    return S


def heuristic(name, restarts=300, seed=20261217):
    A = graph(name)
    n = len(A)
    rng = random.Random(seed)
    best = []
    t0 = time.time()
    for r in range(restarts):
        S = greedy_mis(A, rng, randomize=(r > 0))
        S = improve_mis(A, S, rng, tries=80)
        if len(S) > len(best):
            best = S
            print(f"[{name}] restart {r}: alpha>={len(best)} ({time.time()-t0:.2f}s)", flush=True)
    assert verify_independent(A, best)
    print(json.dumps({"graph": name, "n": n, "ground_edges": sum(x.bit_count() for x in A)//2,
                      "heuristic_alpha_lb": len(best), "witness": sorted(best), "seed": seed}))
    return best


def emit_edges(name, seed_witness=None):
    A = graph(name)
    n = len(A)
    path = OUT / f"{name}.edgelist"
    m = 0
    with open(path, "w") as f:
        lines = []
        for i in range(n):
            x = A[i] & ~((1 << (i + 1)) - 1)
            while x:
                lsb = x & -x
                j = lsb.bit_length() - 1
                lines.append(f"{i} {j}")
                x ^= lsb
                m += 1
        f.write(f"{n} {m}\n")
        f.write("\n".join(lines) + "\n")
    seedfile = None
    if seed_witness:
        seedfile = OUT / f"{name}.seed"
        with open(seedfile, "w") as f:
            f.write(str(len(seed_witness)) + "\n")
            f.write(" ".join(map(str, seed_witness)) + "\n")
    return path, seedfile


def theta_summary():
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    th7c = 7.0 / th7
    th5 = math.sqrt(5.0)
    out = {
        "theta_C7": th7,
        "theta_C7bar": th7c,
        "theta_C7_times_theta_C7bar": th7 * th7c,
        "theta_C5": th5,
        "theta_C7_times_theta_C5": th7 * th5,
        "theta_G27": 9.0,
        "W32_window": [th7c, th5],
        "7_over_sqrt5": 7.0 / th5,
        "Theta_lower_C7": 3.2588407547461085,
        "window_compatible_C7_interval_with_phibar_sqrt5": [7.0 / th5, th7],
        "theta_binomials": {
            "KG(5,2)": math.comb(4, 1),
            "KG(6,2)": math.comb(5, 1),
            "KG(7,2)": math.comb(6, 1),
            "KG(7,3)": math.comb(6, 2),
            "KG(8,2)": math.comb(7, 1),
            "KG(8,3)": math.comb(7, 2),
        },
    }
    out["theta_C5_exact_square"] = th5 * th5
    out["theta_C7_exact_cubic_check"] = th7**3 + 7*th7**2 - 49*th7 + 49
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["summary", "heuristic", "emit"])
    ap.add_argument("name", nargs="?", default="c7xg27")
    ap.add_argument("--restarts", type=int, default=200)
    args = ap.parse_args()
    if args.cmd == "summary":
        print(json.dumps(theta_summary(), indent=2))
        # calibration checks on graph builders
        G, _ = build_g27()
        assert len(G) == 27
        print("G27 SRG(27,10,1,5) verified; theta=9 by SRG spectrum.")
        for nm, expect in [("c5", 2), ("c7", 3), ("c5sq", 5), ("c7sq", 10)]:
            A = graph(nm)
            print(nm, "n=", len(A), "edges=", sum(x.bit_count() for x in A)//2, "expected alpha=", expect)
        return
    if args.cmd == "heuristic":
        heuristic(args.name, restarts=args.restarts)
        return
    if args.cmd == "emit":
        w = heuristic(args.name, restarts=50) if False else None
        path, _ = emit_edges(args.name, w)
        print(path)
        return


if __name__ == "__main__":
    main()
