"""Phase-5 w2 extra ansatz: partial ordered/unordered 4-block partitions
(each block nonempty disjoint subset of vertices; unused vertices mapped to 0)
covering coordinate+block combinations. Scans A=B for all 1050 unordered
partial 4-block partitions across 3 mode-pair choices, on remaining candidates,
plus random distinct ordered partial partition pairs A,B.
"""
import sys, os, json, itertools, time, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import phase5_exact_scan as P5
N = 7
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))

def gen_partial_partitions():
    """Unordered 4 nonempty disjoint blocks on subsets of {0..6} (unused allowed)."""
    out = []
    def rec(v, blocks, used):
        if v == N:
            if len(blocks) == 4:
                out.append([list(b) for b in blocks])
            return
        for b in blocks:
            b.append(v); rec(v + 1, blocks, used | 1); b.pop()
        if len(blocks) < 4:
            blocks.append([v]); rec(v + 1, blocks, used | 1); blocks.pop()
        # unused vertex
        rec(v + 1, blocks, used)
    rec(0, [], 0)
    return out

def main():
    t0 = time.time()
    with open(os.path.join(OUT, "phase5_exact_scan.json")) as f:
        base = json.load(f)
    remaining = set(base["summary"]["no_exact_cert"])
    cands = P5.load_candidates()
    pparts = gen_partial_partitions()
    print("partial partitions", len(pparts), "remaining", len(remaining), flush=True)
    out = {"candidates": [], "partial_partition_count": len(pparts)}
    rng = random.Random(77)
    mode_pairs = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]
    for c in cands:
        if c["name"] not in remaining:
            continue
        O = c["O"]
        T = {tuple(t): 1 for t in O}
        for v in range(N): T[(v, v, v)] = 1
        block_cert = None
        for (p, q, r) in mode_pairs:
            for blocks in pparts:
                rows = P5.blocks_to_rows(blocks)
                C = P5.check_linear(T, rows, rows, p, q, r)
                if C is not None:
                    block_cert = {"mode_pair": [p, q, r], "blocks": blocks,
                                  "A_rows": rows, "B_rows": rows,
                                  "C_rows": [[str(x) for x in row] for row in C]}
                    break
            if block_cert is not None:
                break
        rand_cert = None
        for _ in range(300):
            ba = pparts[rng.randrange(len(pparts))]
            bb = pparts[rng.randrange(len(pparts))]
            perm = list(range(4)); rng.shuffle(perm)
            rowsA = P5.blocks_to_rows(ba)
            rb = P5.blocks_to_rows(bb)
            rowsB = [rb[perm[i]] for i in range(4)]
            p, q, r = mode_pairs[rng.randrange(3)]
            C = P5.check_linear(T, rowsA, rowsB, p, q, r)
            if C is not None:
                rand_cert = {"mode_pair": [p, q, r], "blocksA": ba,
                             "blocksB": [bb[perm[i]] for i in range(4)],
                             "A_rows": rowsA, "B_rows": rowsB,
                             "C_rows": [[str(x) for x in row] for row in C]}
                break
        exact = bool(block_cert or rand_cert)
        rec = {"name": c["name"], "size": c["size"], "ranks": c["ranks"], "O": O,
               "partial_A=B_block_certificate": block_cert,
               "random_partial_AB_certificate": rand_cert,
               "random_partial_AB_pairs_tested": 300,
               "exact_certificate_found": exact}
        out["candidates"].append(rec)
        print(c["name"], "partial A=B", block_cert is not None,
              "rand partial AB", rand_cert is not None,
              "t", round(time.time() - t0, 1), flush=True)
    out["summary"] = {"exact_cert_count": sum(1 for r in out["candidates"] if r["exact_certificate_found"]),
                      "no_exact_cert": [r["name"] for r in out["candidates"] if not r["exact_certificate_found"]]}
    out["timing"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "phase5_partial_partitions.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote phase5_partial_partitions.json", out["summary"], out["timing"])

if __name__ == "__main__":
    main()
