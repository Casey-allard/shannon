"""Generate a scoped Lean instantiation of the Round-1 prefix-bucket format.

Usage: python3 -B build_scoped.py --n 32 --k 7 --out scoped.lean [--stats-out stats.json]
Reads the d10 M=134753 witness read-only from Round 1 Pod 3 output.
"""
import argparse, hashlib, itertools, json, time
from collections import Counter

CR = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
WITNESS = CR + "/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
R1_SOURCE = CR + "/runs/round1/pod5_lean/agents/qd-p5-w11/qd-p5-w11.lean"

def pt_helper(d):
    lines = [f"def p5Pt{d} (" + " ".join(f"a{i}" for i in range(d)) + f" : Nat) : Z7Point {d} :=", "  fun i =>"]
    for i in range(d - 1):
        kw = "if" if i == 0 else "else if"
        lines.append(f"    {kw} i.val = {i} then p5Z7 a{i}")
    lines.append(f"    else p5Z7 a{d-1}")
    return "\n".join(lines) + "\n"

def key_helper(k):
    lines = [f"def p5Key{k} (" + " ".join(f"a{i}" for i in range(k)) + f" : Nat) : Fin {k} → Fin 7 :=", "  fun i =>"]
    for i in range(k - 1):
        kw = "if" if i == 0 else "else if"
        lines.append(f"    {kw} i.val = {i} then p5Z7 a{i}")
    lines.append(f"    else p5Z7 a{k-1}")
    return "\n".join(lines) + "\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=32)
    ap.add_argument("--k", type=int, default=7)
    ap.add_argument("--out", required=True)
    ap.add_argument("--generic-prefix-out", default=None)
    ap.add_argument("--stats-out", default=None)
    ap.add_argument("--include-prints", action="store_true")
    args = ap.parse_args()
    d = 10
    with open(WITNESS, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    obj = json.loads(raw)
    pts_all = obj["points"]
    P = pts_all[:args.n]
    k = args.k
    order, groups = [], {}
    for p in P:
        key = tuple(p[:k])
        if key not in groups:
            order.append(key); groups[key] = []
        groups[key].append(p)
    flat = [p for key in order for p in groups[key]]
    # exact stats
    sizes = [len(groups[key]) for key in order]
    same = sum(s * (s - 1) // 2 for s in sizes)
    cdp = 0; cross = 0
    for i in range(len(order)):
        for j in range(i + 1, len(order)):
            a, b = order[i], order[j]
            if all((a[t] - b[t]) % 7 in (0, 1, 6) for t in range(k)):
                cdp += 1; cross += len(groups[a]) * len(groups[b])
    stats = dict(n=len(flat), k=k, B=len(order), max_bucket=max(sizes),
                 same_pairs=same, close_distinct_bucket_pairs=cdp,
                 cross_pairs=cross, candidate_pairs=same + cross,
                 total_pairs=len(flat) * (len(flat) - 1) // 2,
                 witness_sha256=sha)
    print(json.dumps(stats))
    with open(R1_SOURCE) as f:
        lines = f.readlines()
    generic = "".join(lines[:758])
    def pt_lit(p): return f"p5Pt{d} " + " ".join(str(x) for x in p)
    def key_lit(key): return f"p5Key{k} " + " ".join(str(x) for x in key)
    out = [generic]
    out.append(f"/-! ## Scoped d10 instantiation from witness d10 M=134753, N={len(flat)}, k={k} -/\n")
    out.append(pt_helper(d))
    out.append(key_helper(k))
    out.append(f"def scopedPoints : List (Z7Point {d}) :=\n  [ " + "\n  , ".join(pt_lit(p) for p in flat) + " ]\n")
    bt = []
    for key in order:
        g = groups[key]
        bt.append("  ⟨" + key_lit(key) + ", [ " + ", ".join(pt_lit(p) for p in g) + " ]⟩")
    out.append(f"def scopedBuckets : List (Bucket {d} {k}) :=\n  [\n" + "\n  , ".join(bt) + "\n  ]\n")
    out.append(f"theorem scoped_check : p5CertCheck {d} {k} scopedPoints scopedBuckets = true := by decide\n")
    out.append(f"theorem scoped_packing : p5Z7Packing {d} scopedPoints :=\n  p5CertCheck_sound {d} {k} scopedPoints scopedBuckets scoped_check\n")
    out.append(f"theorem scoped_length : scopedPoints.length = {len(flat)} := by decide\n")
    out.append(f"theorem scoped_exists : ∃ S : List (Z7Point {d}), p5Z7Packing {d} S ∧ S.length = {len(flat)} :=\n  ⟨scopedPoints, scoped_packing, scoped_length⟩\n")
    out.append("\nend Pod5\n")
    with open(args.out, "w") as f:
        f.write("".join(out))
    if args.generic_prefix_out:
        with open(args.generic_prefix_out, "w") as f:
            f.write(generic)
    if args.stats_out:
        with open(args.stats_out, "w") as f:
            json.dump(stats, f, indent=2)
            f.write("\n")

if __name__ == "__main__":
    main()
