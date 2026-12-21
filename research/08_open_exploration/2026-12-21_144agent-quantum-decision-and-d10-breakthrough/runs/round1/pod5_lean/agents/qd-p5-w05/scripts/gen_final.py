"""Assemble the standalone Lean certificate qd-p5-w05.lean for the d=6 M=1120 pack.

Reads seeds/d6_M1120.json (via the campaign root derived from this file),
independently verifies in Python that it is a conflict-free 1120-point subset
of Z_7^6, and writes:
  - qd-p5-w05.lean (proof body + generated depth-3 prefix trie + main theorem)
  - outputs/candidate_counts.json (structural candidate ledger)
"""
import hashlib
import json
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.abspath(os.path.join(HERE, ".."))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "../../../../../.."))
SEED = os.path.join(CAMPAIGN, "seeds", "d6_M1120.json")
OUT_LEAN = os.path.join(AGENT, "qd-p5-w05.lean")
OUT_COUNTS = os.path.join(AGENT, "outputs", "candidate_counts.json")


def cyc(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


def enc3(a, b, c):
    return a + 16 * b + 256 * c


def main():
    with open(SEED, "rb") as f:
        raw = f.read()
    seed_sha = hashlib.sha256(raw).hexdigest()
    data = json.loads(raw.decode("utf-8"))
    pts = [tuple(int(x) for x in p) for p in data["points"]]
    assert data["d"] == 6 and data["claimed_M"] == 1120 and len(pts) == 1120
    assert all(0 <= x <= 6 for p in pts for x in p)
    assert len(set(pts)) == 1120

    # independent exact Python conflict check (direct cyclic coordinate method)
    bad_pairs = 0
    naive_pairs = 0
    for i in range(len(pts)):
        xi = pts[i]
        for j in range(i + 1, len(pts)):
            naive_pairs += 1
            yj = pts[j]
            if all(cyc(xi[k], yj[k]) < 2 for k in range(6)):
                bad_pairs += 1
    assert naive_pairs == 626640
    assert bad_pairs == 0

    # prefix candidate counts for k = 1..5 (natural coordinate order)
    cand = {}
    for k in range(1, 6):
        buckets = defaultdict(int)
        for p in pts:
            buckets[p[:k]] += 1
        keys = list(buckets)
        same = sum(v * (v - 1) // 2 for v in buckets.values())
        cross = 0
        for ai in range(len(keys)):
            a = keys[ai]
            ca = buckets[a]
            for bi in range(ai + 1, len(keys)):
                b = keys[bi]
                if all(cyc(u, v) < 2 for u, v in zip(a, b)):
                    cross += ca * buckets[b]
        cand[str(k)] = {
            "nonempty_buckets": len(keys),
            "max_bucket": max(buckets.values()),
            "same_bucket_pairs": same,
            "close_cross_bucket_pairs": cross,
            "candidate_pairs": same + cross,
        }

    # depth-3 trie leaves: prefix (x0,x1,x2), suffix code enc3(x3,x4,x5)
    leaves = defaultdict(list)
    for p in pts:
        leaves[(p[0], p[1], p[2])].append(enc3(p[3], p[4], p[5]))
    for k in leaves:
        leaves[k].sort()
    assert len(leaves) == 334
    assert sum(len(v) for v in leaves.values()) == 1120
    assert max(len(v) for v in leaves.values()) == 8
    leaf_pairs = sum(len(v) * (len(v) - 1) // 2 for v in leaves.values())
    cross_pairs = 0
    keys = sorted(leaves)
    for ai in range(len(keys)):
        a = keys[ai]
        for bi in range(ai + 1, len(keys)):
            b = keys[bi]
            if all(cyc(u, v) < 2 for u, v in zip(a, b)):
                cross_pairs += len(leaves[a]) * len(leaves[b])
    assert leaf_pairs == 1676 and cross_pairs == 45996
    assert leaf_pairs + cross_pairs == 47672

    # expected leaf pairs enumerated by the trie checker (same recursion as Lean)
    trie_pairs = 0
    # direct simulation of the Lean recursion on the actual literal data
    children = {}
    for a in range(7):
        for b in range(7):
            for c in range(7):
                children[(a, b, c)] = leaves.get((a, b, c), [])
    internal_calls = {"same": 0, "cross": 0}

    def rec_cross(depth, prefix1, prefix2):
        nonlocal trie_pairs
        internal_calls["cross"] += 1
        if depth == 3:
            l1 = children[tuple(prefix1)]
            l2 = children[tuple(prefix2)]
            trie_pairs += len(l1) * len(l2)
            return
        for u in range(7):
            for dv in (0, 1, 6):
                v = (u + dv) % 7
                rec_cross(depth + 1, prefix1 + [u], prefix2 + [v])

    def rec_same(depth, prefix):
        nonlocal trie_pairs
        internal_calls["same"] += 1
        if depth == 3:
            l = children[tuple(prefix)]
            trie_pairs += len(l) * (len(l) - 1) // 2
            return
        for v in range(7):
            rec_same(depth + 1, prefix + [v])
        for u in range(7):
            rec_cross(depth + 1, prefix + [u], prefix + [(u + 1) % 7])

    rec_same(0, [])
    assert trie_pairs == 47672, trie_pairs

    counts = {
        "seed": "seeds/d6_M1120.json",
        "seed_sha256": seed_sha,
        "d": 6,
        "M": 1120,
        "python_direct_conflicts": bad_pairs,
        "python_direct_pairs_checked": naive_pairs,
        "python_duplicates": 1120 - len(set(pts)),
        "prefix_k": cand,
        "depth3_trie": {
            "nonempty_leaves": len(leaves),
            "max_leaf_size": max(len(v) for v in leaves.values()),
            "same_leaf_pairs": leaf_pairs,
            "close_cross_leaf_pairs": cross_pairs,
            "leaf_pair_checks_total": trie_pairs,
            "reduction_factor_vs_naive": round(naive_pairs / trie_pairs, 3),
            "internal_same_calls": internal_calls["same"],
            "internal_cross_calls": internal_calls["cross"],
            "note": "leaf pairs are the close3 (3-coordinate suffix) checks; trie internal calls are separate",
        },
    }
    os.makedirs(os.path.dirname(OUT_COUNTS), exist_ok=True)
    with open(OUT_COUNTS, "w") as f:
        json.dump(counts, f, indent=1, sort_keys=True)
        f.write("\n")

    # ---- build Lean data ----
    L = []
    L.append("def trie : Fin 7 → Fin 7 → Fin 7 → List Nat :=")
    L.append("  fun a =>")
    L.append("    match a.val with")
    for a in range(7):
        L.append("    | %d =>" % a)
        L.append("      fun b =>")
        L.append("        match b.val with")
        for b in range(7):
            cs = [(c, leaves[(a, b, c)]) for c in range(7) if leaves.get((a, b, c))]
            L.append("        | %d =>" % b)
            L.append("          fun c =>")
            L.append("            match c.val with")
            if cs:
                for c, lst in cs:
                    L.append("            | %d => [%s]" % (c, ", ".join(str(x) for x in lst)))
                L.append("            | _ => []")
            else:
                L.append("            | _ => []")
        L.append("        | _ => fun _ => []")
    L.append("    | _ => fun _ _ => []")
    L.append("")
    trie_def = "\n".join(L)

    with open(os.path.join(HERE, "proof_body.lean")) as f:
        body = f.read()
    with open(os.path.join(HERE, "ending.lean")) as f:
        ending = f.read()

    full = body.rstrip() + "\n\n/-! ## Literal depth-3 prefix trie for the d6 M=1120 witness -/\n\n" + trie_def + "\n" + ending
    with open(OUT_LEAN, "w") as f:
        f.write(full)
    print("wrote", OUT_LEAN, "lines", full.count("\n"))
    print("wrote", OUT_COUNTS)


if __name__ == "__main__":
    main()
