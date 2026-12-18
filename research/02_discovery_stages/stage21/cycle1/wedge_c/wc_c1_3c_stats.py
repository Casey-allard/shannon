#!/usr/bin/env python3
"""Stage 21 C1 Wedge C 3C: quantify non-extendable independent 32-sets of C_7^3 reachable by
2-out/1-in swaps from 33-sets (raw counts, no Aut canonicalisation), and check the d=3 analogue:
in C_7^2 every 9-IS extends to a 10-IS? (Stage 16 used all 81,095 9-sets explicitly.)
Output: wc_c1_3c_stats.json
"""
import itertools, json, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import importlib.util
spec = importlib.util.spec_from_file_location("m32", __file__.rsplit("/", 1)[0] + "/wc_c1_3c_max32.py")
m32 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m32)


def nonext_swaps(S, NB, extenders):
    Sset = set(S); out = set(); ext = 0
    for a, b in itertools.combinations(S, 2):
        common = set(NB[a]) & set(NB[b])
        rest = Sset - {a, b}
        for c in common:
            if c in Sset or any(u in rest for u in NB[c]):
                continue
            T = frozenset(rest | {c})
            if extenders(sorted(T)):
                ext += 1
            else:
                out.add(T)
    return out, ext


def c7_2_check():
    N = 7
    V = list(itertools.product(range(N), repeat=2)); idx = {v: i for i, v in enumerate(V)}
    OFF = [o for o in itertools.product((-1, 0, 1), repeat=2) if any(o)]
    NB = [set(idx[((v[0] + o[0]) % N, (v[1] + o[1]) % N)] for o in OFF) for v in V]
    # enumerate all independent sets of size 9 and 10 by simple backtracking
    cnt = {9: 0, 10: 0}; nonext9 = 0
    def rec(start, cur, blocked):
        nonlocal nonext9
        k = len(cur)
        if k in cnt:
            cnt[k] += 1
            if k == 9:
                bl = set(cur)
                for x in cur: bl |= NB[x]
                if len(bl) == 49:
                    nonext9 += 1
        if k == 10:
            return
        for v in range(start, 49):
            if v in blocked:
                continue
            rec(v + 1, cur + [v], blocked | NB[v] | {v})
    rec(0, [], set())
    return {"|I9|": cnt[9], "|I10|": cnt[10], "nonextendable_9_sets": nonext9}


def main():
    sets33 = []
    for seed in range(4):
        S = m32.find_33(seed, forbid=sets33)
        if S: sets33.append(S)
    per = []
    for S in sets33:
        ne, ext = nonext_swaps(S, m32.NB, m32.extenders)
        per.append({"distinct_nonextendable_32": len(ne), "extendable_swap_results": ext})
        print(per[-1], flush=True)
    d2 = c7_2_check()
    print("C7^2:", d2)
    json.dump({"per_33_set_swaps": per, "C7^2_9_vs_10": d2}, open(__file__.replace(".py", ".json"), "w"), indent=1)


if __name__ == "__main__":
    main()
