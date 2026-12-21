import json, hashlib, itertools, sys, time
from collections import Counter

WITNESS = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"

def load():
    with open(WITNESS, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    obj = json.loads(raw)
    pts = obj["points"]
    return obj, pts, sha

def cyc_ok(a, b, n=7):
    d = (a - b) % n
    return d <= 1 or d >= n - 1

def analyze(pts, d, k):
    # bucket counts using tuple key (slow but exact)
    buckets = Counter(tuple(p[:k]) for p in pts)
    B = len(buckets)
    sizes = list(buckets.values())
    max_size = max(sizes)
    same_pairs = sum(s * (s - 1) // 2 for s in sizes)
    # neighbor offsets in {-1,0,1}^k mod 7
    offsets = list(itertools.product((-1 % 7, 0, 1), repeat=k))
    # ordered close pairs weighted (includes self-key pairs)
    ordered = 0
    close_distinct_pairs = 0
    for off in offsets:
        for key, w in buckets.items():
            nb = tuple((key[i] + off[i]) % 7 for i in range(k))
            w2 = buckets.get(nb)
            if w2 is not None:
                ordered += w * w2
                close_distinct_pairs += 1
    cross_pairs = (ordered - sum(s * s for s in sizes)) // 2
    close_distinct = (close_distinct_pairs - B) // 2
    return dict(k=k, B=B, max_bucket=max_size,
                avg_bucket=round(len(pts) / B, 4),
                same_pairs=same_pairs,
                close_distinct_bucket_pairs=close_distinct,
                cross_pairs=cross_pairs,
                candidate_pairs=same_pairs + cross_pairs,
                total_pairs=len(pts) * (len(pts) - 1) // 2,
                reduction=round((len(pts) * (len(pts) - 1) // 2) / max(1, same_pairs + cross_pairs), 3),
                scan_B2=B * B)

def main():
    t0 = time.time()
    obj, pts, sha = load()
    M = len(pts); d = obj["d"]
    print("sha256", sha)
    print("witness_id", obj.get("witness_id"), "kind", obj.get("kind"))
    print("d", d, "M", M, "claimed_M", obj.get("claimed_M"))
    # validate basic
    assert d == 10 and M == 134753
    assert all(len(p) == d and all(0 <= x < 7 for x in p) for p in pts)
    print("points_dedup", len(set(map(tuple, pts))), "validated", round(time.time()-t0, 2), "s")
    results = []
    for k in range(1, 7):
        tk = time.time()
        r = analyze(pts, d, k)
        r["elapsed_s"] = round(time.time() - tk, 2)
        results.append(r)
        print(json.dumps(r), flush=True)
    with open("bucket_stats.json", "w") as f:
        json.dump({"witness_sha256": sha, "d": d, "M": M, "results": results}, f, indent=2)
    print("done", round(time.time()-t0, 2), "s")

if __name__ == "__main__":
    main()
