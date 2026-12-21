#!/usr/bin/env python3
"""c7-t-w1 (Phase 1): verify the three maximal 77-support sound families on C7.

Uses Stage-34 Thm 34-T2.1 exact twin-partition criterion for graph-universal
boxtimes-sound support families S of closed-neighbourhood patterns on s=3 modes.
Outputs ../outputs/verify_77.json and ../outputs/verify_77.log
"""
import sys, os, json, itertools, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")

N = 7
PAIRS = [(0, 1), (0, 2), (1, 2)]   # bits 1,2,4 respectively

def adj(a, b):
    return a == b or (a - b) % N in (1, N - 1)

def pattern(t):
    m = 0
    for idx, (i, j) in enumerate(PAIRS):
        if adj(t[i], t[j]):
            m |= 1 << idx
    return m

def partitions_of_3():
    # all set partitions of {0,1,2}
    yield [[0], [1], [2]]
    yield [[0, 1], [2]]
    yield [[0, 2], [1]]
    yield [[1, 2], [0]]
    yield [[0, 1, 2]]  # diagonal partition (excluded: non-diagonal only)

def is_twin_compatible(mask, blocks):
    # every block is a clique in mask and its vertices are true closed-neighborhood twins
    for B in blocks:
        B = list(B)
        for ii in range(len(B)):
            for jj in range(ii + 1, len(B)):
                a, b = B[ii], B[jj]
                idx = PAIRS.index((min(a, b), max(a, b)))
                if not ((mask >> idx) & 1):
                    return False
                for k in range(3):
                    if k == a or k == b:
                        continue
                    e_ak = (mask >> PAIRS.index((min(a, k), max(a, k)))) & 1
                    e_bk = (mask >> PAIRS.index((min(b, k), max(b, k)))) & 1
                    if e_ak != e_bk:
                        return False
    return True

def crossmask(blocks, blk_index):
    # edges between block blk_index and all other blocks
    out = 0
    B = blocks[blk_index]
    for c, C in enumerate(blocks):
        if c == blk_index: continue
        for a in B:
            for b in C:
                out |= 1 << PAIRS.index((min(a, b), max(a, b)))
    return out

def sound_by_twin_criterion(S):
    """S: iterable of integer masks (support family = exact allowed patterns)."""
    S = set(S)
    if 7 not in S:
        return False
    for blocks in partitions_of_3():
        if len(blocks) == 1:
            continue  # diagonal partition
        S_pi = [m for m in S if is_twin_compatible(m, blocks)]
        inter = 7
        for m in S_pi:
            inter &= m
        # need at least one cross-block edge in intersection
        ok = False
        for bi in range(len(blocks)):
            if inter & crossmask(blocks, bi):
                ok = True; break
        if not ok:
            return False
    return True

def support_of(S):
    return [t for t in itertools.product(range(N), repeat=3) if pattern(t) in set(S)]

def main():
    out = {}
    # all families containing K3 (mask 7)
    others = [m for m in range(8) if m != 7]
    sound = []
    for r in range(len(others) + 1):
        for comb in itertools.combinations(others, r):
            S = frozenset((7,) + comb)
            if sound_by_twin_criterion(S):
                sound.append(S)
    maximal = [tuple(sorted(S)) for S in sound if not any(S < T for T in sound)]
    maximal.sort()
    out["sound_subsets_containing_K3_count"] = len(sound)
    out["sound_subsets_containing_K3"] = sorted([tuple(sorted(S)) for S in sound])
    out["maximal_sound_families"] = maximal
    out["counts"] = {}
    pattern_counts = {}
    for t in itertools.product(range(N), repeat=3):
        pattern_counts[pattern(t)] = pattern_counts.get(pattern(t), 0) + 1
    out["pattern_counts_over_all_343_triples"] = {str(k): v for k, v in sorted(pattern_counts.items())}
    for S in maximal:
        sup = support_of(S)
        sup_set = set(sup)
        K3 = [t for t in sup if pattern(t) == 7 and len(set(t)) == 1 or (pattern(t) == 7 and len(set(t)) == 2)]
        clique = [t for t in sup if all(adj(t[i], t[j]) for i in range(3) for j in range(i + 1, 3))]
        nonclique = [t for t in sup if t not in clique]
        # non-clique means contains a non-adjacent distinct pair
        nonclique_real = [t for t in sup if any(not adj(t[i], t[j]) for i in range(3) for j in range(i + 1, 3))]
        out["counts"][str(S)] = {
            "support_size": len(sup),
            "clique_supported": len(clique),
            "nonclique": len(nonclique_real),
            "by_pattern": {str(m): sum(1 for t in sup if pattern(t) == m) for m in S},
            "all_diagonal_present": all(tuple([v] * 3) in sup_set for v in range(N)),
            "sample_nonclique": nonclique_real[:6],
        }
    # (3,5,7) etc naming
    fam_set = [tuple(S) for S in maximal]
    # mode-permutation isomorphisms: compute which permutation maps support patterns
    # permutation acts on coordinates (t0,t1,t2); find the permutation mapping one family support to another.
    def permute_support(S, perm):
        # perm maps old coordinates to new? define new tuple t' with t'[perm[i]]=t[i]? just use action on pair indices
        res = set()
        for t in support_of(S):
            tp = [None, None, None]
            for i in range(3):
                tp[perm[i]] = t[i]
            res.add(tuple(tp))
        return res
    perms = {
        "id": (0, 1, 2), "swap01": (1, 0, 2), "swap02": (2, 1, 0),
        "swap12": (0, 2, 1), "cycle012": (1, 2, 0), "cycle021": (2, 0, 1),
    }
    iso = {}
    for A in fam_set:
        for B in fam_set:
            iso[str((A, B))] = [name for name, p in perms.items() if permute_support(A, p) == set(support_of(B))]
    out["mode_permutation_isomorphisms"] = iso

    # explicit all-ones 77 tensors: exact flattening ranks and cut-integral diagnostics
    import lib_exact as L
    # import phase0-ish helpers from verify_core? It lives in phase0 dir; replicate minimal Gaussian cut integral
    def flatten_rank(T, S, dim=7, d=3):
        legs = tuple(S); rest = tuple(i for i in range(d) if i not in legs)
        rows = list(itertools.product(range(dim), repeat=len(legs)))
        cols = list(itertools.product(range(dim), repeat=len(rest)))
        rp = {r: i for i, r in enumerate(rows)}; cp = {c: j for j, c in enumerate(cols)}
        from fractions import Fraction
        M = [[Fraction(0)] * len(cols) for _ in rows]
        for idx, val in T.items():
            M[rp[tuple(idx[i] for i in legs)]][cp[tuple(idx[i] for i in rest)]] += Fraction(val)
        return L.rank_Q(M)
    from fractions import Fraction
    tens = {}
    for S in maximal:
        T = {t: Fraction(1) for t in support_of(S)}
        ranks = {str(c): flatten_rank(T, c) for c in [(0,), (1,), (2,)]}
        tens[str(S)] = {"nnz": len(T), "ranks": ranks}
    out["all_ones_tensors"] = tens
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "verify_77.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("sound count", len(sound), "maximal", maximal)
    for k, v in out["counts"].items():
        print(k, v["support_size"], v["clique_supported"], v["nonclique"], v["by_pattern"])
    print("isomorphisms:")
    for k, v in iso.items():
        if v: print("  ", k, v)
    print("all-ones ranks", tens)

if __name__ == "__main__":
    main()
