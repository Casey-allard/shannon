#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact recursive prefix-trie traversal work for a discrete_z7 witness.

Mirrors the Lean checker `qdTreeSelf`/`qdTreePair` on full depth k=d:
  * every node compares all unordered sibling child-key pairs (qdTreeChildPairs)
  * every close pair of distinct nodes at depth t compares all child-key pairs
    (qdTreePair)
  * a pair is 'close' at depth t iff its t-coordinate prefixes have cyclic
    digit distance < 2 in every coordinate.
This script computes, level by level, the exact number of digit comparisons
and the number of reached close node pairs, WITHOUT enumerating all 3^k
neighbour prefixes.  It also reports prefix bucket counts at each depth.
"""
import argparse, json, sys, time
from collections import defaultdict

CLOSE = [[min((a-b) % 7, (b-a) % 7) < 2 for b in range(7)] for a in range(7)]

def load_points(path):
    with open(path) as f:
        obj = json.load(f)
    pts = [tuple(int(x) for x in row) for row in obj["points"]]
    d = int(obj.get("d", len(pts[0])))
    return pts, d

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pair-warn", type=int, default=5_000_000,
                    help="diagnostic: stop generating deeper levels above this many close pairs")
    args = ap.parse_args()
    pts, d = load_points(args.witness)
    M = len(pts)
    # levels[t]: dict prefix_code (base 7, low digits = coordinates 0..t-1 as
    # high-to-low? use code = sum_{i<t} x_i * 7^(t-1-i)) -> bitmask children
    levels = [defaultdict(int) for _ in range(d + 1)]
    for pt in pts:
        code = 0
        for t in range(d):
            levels[t][code] |= 1 << pt[t]
            code = code * 7 + pt[t]
        levels[d][code] |= 0  # ensure leaf exists
    nodes = [len(l) for l in levels]
    bits = [ [a for a in range(7) if (m >> a) & 1] for m in range(128) ]
    close_pairs = []  # list of (a,b), a<b, codes at current depth
    report = []
    t0 = time.time()
    stopped_at = None
    for t in range(d + 1):
        # depth t nodes
        # sibling child-key comparisons at this level (children of depth-t nodes)
        if t == d:
            sibling_comps = 0
            cross_comps = 0
        else:
            sibling_comps = sum(len(bits[m]) * (len(bits[m]) - 1) // 2 for m in levels[t].values())
            cross_comps = 0
            close_distinct_parent_pairs = 0
        # report current depth close pairs and comps done at previous step
        row = {
            "depth": t,
            "nonempty_prefix_nodes": nodes[t],
            "close_distinct_node_pairs": len(close_pairs),
        }
        if t == 0:
            row["digit_comparisons_at_level"] = sibling_comps
            row["sibling_key_comparisons"] = sibling_comps
            row["cross_key_comparisons"] = 0
        else:
            # comps at depth t were generated from parent depth t-1 below
            row["digit_comparisons_at_level"] = report[-1].pop("_next_level_comps")
            row["sibling_key_comparisons"] = report[-1].pop("_next_sibling")
            row["cross_key_comparisons"] = report[-1].pop("_next_cross")
        if t < d:
            # count cross comps for close parent pairs at depth t
            cross_comps = 0
            for a, b in close_pairs:
                cross_comps += len(bits[levels[t][a]]) * len(bits[levels[t][b]])
            next_comps = sibling_comps + cross_comps
            row["_next_level_comps"] = next_comps
            row["_next_sibling"] = sibling_comps
            row["_next_cross"] = cross_comps
        report.append(row)
        print(json.dumps({k: v for k, v in row.items() if not k.startswith("_")}), flush=True)
        if t == d:
            break
        # generate close pairs at depth t+1
        new_pairs = []
        # sibling pairs with close digits
        for code, mask in levels[t].items():
            digs = bits[mask]
            for ii in range(len(digs)):
                x = digs[ii]
                for jj in range(ii + 1, len(digs)):
                    y = digs[jj]
                    if CLOSE[x][y]:
                        new_pairs.append((code * 7 + x, code * 7 + y))
        # cross pairs from close parent pairs
        for a, b in close_pairs:
            da = bits[levels[t][a]]
            db = bits[levels[t][b]]
            base_a = a * 7
            base_b = b * 7
            for x in da:
                cx = CLOSE[x]
                for y in db:
                    if cx[y]:
                        new_pairs.append((base_a + x, base_b + y))
        close_pairs = new_pairs
        print(f"  generated depth {t+1} close pairs: {len(close_pairs)}  elapsed={time.time()-t0:.1f}s", flush=True)
        if len(close_pairs) > args.pair_warn:
            stopped_at = t + 1
            print(f"  STOPT diagnostic: close pair count {len(close_pairs)} > {args.pair_warn}", flush=True)
            break
    out = {
        "witness": args.witness, "d": d, "M": M,
        "nodes_per_depth": nodes,
        "levels": report,
        "stopped_at_depth": stopped_at,
        "elapsed_seconds": time.time() - t0,
    }
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")

if __name__ == "__main__":
    main()
