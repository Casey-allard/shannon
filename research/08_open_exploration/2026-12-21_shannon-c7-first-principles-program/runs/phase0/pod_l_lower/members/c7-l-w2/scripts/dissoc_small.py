#!/usr/bin/env python3
r"""Exact search for maximal dissociated sets in F_7^m.

A set S = {c_1,...,c_n} subset F_7^m is dissociated if no nonzero
x in {-1,0,1}^n satisfies sum x_i c_i = 0, equivalently all 2^n subset
sums of S are distinct.

D_7(m) = max size of a dissociated set in F_7^m.
L_n = max dim of a linear subspace H <= F_7^n avoiding {-1,0,1}^n \ {0}.
Relationship: L_n = n - min{m : D_7(m) >= n}.
"""
import sys, json, argparse
from itertools import product

P = 7


def add_tables(m):
    N = P ** m
    digits = []
    for x in range(N):
        d = []
        t = x
        for _ in range(m):
            d.append(t % P)
            t //= P
        digits.append(tuple(d))
    tbl = []
    for v in range(N):
        dv = digits[v]
        tbl.append([sum(((digits[s][j] + dv[j]) % P) * (P ** j) for j in range(m))
                    for s in range(N)])
    return digits, tbl


def search_exact(m, target, fixed, max_nodes=None, verbose=False):
    """Find a dissociated set of size `target` in F_7^m containing `fixed`.

    Searches extras in lexicographic order by integer encoding; fixed must be
    contained in the final set. Returns witness list or None.
    Returns (witness, nodes, exhausted_flag).
    """
    N = P ** m
    digits, tbl = add_tables(m)
    sums = {0}
    for v in fixed:
        shifted = {tbl[v][s] for s in sums}
        assert not (shifted & sums), "fixed set not dissociated"
        sums |= shifted
    need = target - len(fixed)
    nodes = [0]
    witness = []

    # candidates sorted by integer code; extras restricted to code >= previous
    candidates = list(range(N))

    def dfs(sums, start_idx, depth, chosen):
        nodes[0] += 1
        if max_nodes is not None and nodes[0] > max_nodes:
            return False
        if depth == need:
            return True
        # collect all valid candidates at this node
        valid = []
        for idx in range(start_idx, N):
            v = candidates[idx]
            # test shifted sums disjoint from sums
            ok = True
            for s in sums:
                if tbl[v][s] in sums:
                    ok = False
                    break
            if ok:
                valid.append((idx, v))
        if verbose:
            print(f"  depth {depth}: nodes={nodes[0]} |sums|={len(sums)} valid={len(valid)}", flush=True)
        for idx, v in valid:
            shifted = {tbl[v][s] for s in sums}
            newsums = sums | shifted
            chosen.append(v)
            if dfs(newsums, idx + 1, depth + 1, chosen):
                return True
            chosen.pop()
        return False

    ok = dfs(sums, 0, 0, witness)
    if ok:
        return sorted(fixed + witness), nodes[0], True
    return None, nodes[0], (max_nodes is None or nodes[0] <= max_nodes)


def check(witness, m):
    N = P ** m
    digits, tbl = add_tables(m)
    sums = {0}
    for v in witness:
        shifted = {tbl[v][s] for s in sums}
        if shifted & sums:
            return False
        sums |= shifted
    return len(sums) == 2 ** len(witness)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--max-nodes", type=int, default=None)
    args = ap.parse_args()
    m, n = args.m, args.n
    # standard basis e_0,...,e_{m-1}
    fixed = [P ** j for j in range(m)]
    assert n >= m
    wit, nodes, exhausted = search_exact(m, n, fixed, args.max_nodes)
    out = {"m": m, "n": n, "nodes": nodes, "exhausted": exhausted,
           "found": wit is not None, "witness": wit}
    if wit is not None:
        out["verified"] = check(wit, m)
    print(json.dumps(out))


if __name__ == "__main__":
    main()
