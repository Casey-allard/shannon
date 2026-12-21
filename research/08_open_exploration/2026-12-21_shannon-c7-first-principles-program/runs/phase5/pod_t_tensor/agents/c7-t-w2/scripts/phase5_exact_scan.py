"""Phase-5 w2: corrected exact ansatz screen for remaining hard candidates.

BUG FIX from phase 4: eval_M now iterates over BLOCK VERTEX INDICES, not 0/1
entries of row vectors.  Scans:
  * exact coordinate 4-subsets W (A=B=C coordinate selection);
  * exhaustive unordered 4-block partitions of the 7 vertices (S(7,4)=350) for
    each choice of two modes sharing the same block-indicator map (A=B in any
    mode pair), solving the third map C linearly over Q;
  * randomized general distinct ordered partitions A,B with C solved linearly.
All accepted certificates are verified exactly over Q and persisted.
"""
import sys, os, json, itertools, time, random
sys.dont_write_bytecode = True
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))
RUNS = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
N = 7
PRIME = 101

# ---------------- exact linear algebra ----------------
def solve_mod(M, rhs, p):
    a = [row[:] + [rhs[i] % p] for i, row in enumerate(M)]
    rows = len(a); cols = len(M[0]); r = 0; piv = []
    for c in range(cols):
        pr = None
        for i in range(r, rows):
            if a[i][c] % p:
                pr = i; break
        if pr is None: continue
        a[r], a[pr] = a[pr], a[r]
        inv = pow(a[r][c] % p, p - 2, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(rows):
            if i != r and a[i][c] % p:
                f = a[i][c]
                a[i] = [(a[i][j] - f * a[r][j]) % p for j in range(cols + 1)]
        piv.append(c); r += 1
        if r == rows: break
    for i in range(r, rows):
        if all(a[i][j] % p == 0 for j in range(cols)) and a[i][cols] % p != 0:
            return None
    x = [0] * cols
    for i, c in enumerate(piv):
        x[c] = a[i][cols] % p
    return x

def solve_Q(M, rhs):
    rows = len(M); cols = len(M[0])
    A = [[Fraction(x) for x in row] + [Fraction(rhs[i])] for i, row in enumerate(M)]
    r = 0; piv = []
    for c in range(cols):
        pr = None
        for i in range(r, rows):
            if A[i][c] != 0:
                pr = i; break
        if pr is None: continue
        A[r], A[pr] = A[pr], A[r]
        pv = A[r][c]
        for j in range(c, cols + 1):
            A[r][j] /= pv
        for i in range(rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                for j in range(c, cols + 1):
                    A[i][j] -= f * A[r][j]
        piv.append(c); r += 1
        if r == rows: break
    for i in range(r, rows):
        if all(A[i][j] == 0 for j in range(cols)) and A[i][cols] != 0:
            return None
    x = [Fraction(0)] * cols
    for i, c in enumerate(piv):
        x[c] = A[i][cols]
    return x

# ---------------- partitions / rows ----------------
def gen_partitions():
    """Unordered set partitions of {0..6} into 4 nonempty blocks: S(7,4)=350."""
    out = []
    def rec(v, blocks):
        if v == N:
            if len(blocks) == 4:
                out.append([list(b) for b in blocks])
            return
        for b in blocks:
            b.append(v); rec(v + 1, blocks); b.pop()
        if len(blocks) < 4:
            blocks.append([v]); rec(v + 1, blocks); blocks.pop()
    rec(0, [])
    return out

def blocks_to_rows(blocks):
    return [[1 if v in blocks[a] else 0 for v in range(N)] for a in range(4)]

def rows_to_blocks(rows):
    return [[v for v in range(N) if rows[a][v]] for a in range(4)]

def eval_M(T, rowsA, rowsB, p, q, r):
    """T dict; rowsA rows for mode p, rowsB for mode q, output index k in mode r."""
    A = rows_to_blocks(rowsA); B = rows_to_blocks(rowsB)
    M = [[0] * N for _ in range(16)]
    for a in range(4):
        for b in range(4):
            row = M[a * 4 + b]
            for i in A[a]:
                for j in B[b]:
                    for k in range(N):
                        tup = [0, 0, 0]; tup[p] = i; tup[q] = j; tup[r] = k
                        v = T.get(tuple(tup), 0)
                        if v:
                            row[k] += v
    return M

def check_linear(T, rowsA, rowsB, p, q, r, verify=True):
    """Return (rowsC as Fractions) if (A_p x B_q x C_r) T = <4> exactly."""
    M = eval_M(T, rowsA, rowsB, p, q, r)
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        if solve_mod(M, rhs, PRIME) is None:
            return None
    C = []
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        x = solve_Q(M, rhs)
        if x is None:
            return None
        C.append(x)
    if verify:
        # verify by contraction
        A = rowsA; B = rowsB
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    val = Fraction(0)
                    for i in range(N):
                        if not A[a][i]: continue
                        for j in range(N):
                            if not B[b][j]: continue
                            for k in range(N):
                                tup = [0, 0, 0]; tup[p] = i; tup[q] = j; tup[r] = k
                                tv = T.get(tuple(tup), 0)
                                if tv and C[c][k]:
                                    val += tv * A[a][i] * B[b][j] * C[c][k]
                    if val != (1 if a == b == c else 0):
                        return None
    return C

def coord_check(T):
    certs = []
    for W in itertools.combinations(range(N), 4):
        ok = True
        Ws = set(W)
        for (i, j, k), v in T.items():
            if v and i in Ws and j in Ws and k in Ws and not (i == j == k):
                ok = False; break
        if ok:
            rows = [[1 if v == W[a] else 0 for v in range(N)] for a in range(4)]
            certs.append(list(W))
    return certs

# ---------------- candidates ----------------
def load_candidates():
    RUNS = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
    AG2 = os.path.join(RUNS, "phase2", "pod_t_tensor", "agents")
    AG4 = os.path.join(RUNS, "phase4", "pod_t_tensor", "agents")
    with open(os.path.join(AG2, "c7-t-w4", "outputs", "escape_search_p3.json")) as f:
        p3 = json.load(f)
    with open(os.path.join(AG2, "c7-t-w4", "outputs", "escape77_milp.json")) as f:
        e77 = json.load(f)
    with open(os.path.join(RUNS, "phase1", "pod_t_tensor", "agents", "c7-t-w2",
                           "outputs", "phase1_invariants.json")) as f:
        p1 = json.load(f)
    with open(os.path.join(AG4, "c7-t-w4", "outputs", "phase4_summary.json")) as f:
        p4s = json.load(f)
    cands = []
    for i in [6, 8, 9, 10, 11, 13, 15]:
        r = p3["rank_drop_records"][i]
        cands.append({"name": f"P3rec{i}", "O": r["O"], "ranks": r["ranks_tuple"], "size": r["size"]})
    for i in [0, 2, 6, 7, 10, 11, 13, 16, 17, 24, 28]:
        s = e77["supports"][i]
        cands.append({"name": f"E77_{i}", "O": s["O"], "ranks": s["ranks_tuple"], "size": s["size"]})
    cands.append({"name": "F567_O34_allones", "O": p1["567"]["O34"], "ranks": [7, 5, 7], "size": 41})
    # locate coordblock candidate
    cb = None
    if isinstance(p4s, dict):
        sh = p4s.get("special_hard_candidate")
        if sh and sh.get("name") == "coordblock_p3_23_ones":
            cb = sh
    if cb is None:
        # fallback search recursively
        def find(o):
            if isinstance(o, dict):
                if o.get("name") == "coordblock_p3_23_ones": return o
                for v in o.values():
                    z = find(v)
                    if z: return z
            elif isinstance(o, list):
                for v in o:
                    z = find(v)
                    if z: return z
            return None
        cb = find(p4s)
    if cb is not None:
        cands.append({"name": "coordblock_p3_23_ones", "O": cb["O"],
                      "ranks": cb.get("exact_ranks", [7, 7, 7]), "size": 14})
    return cands

def main():
    t0 = time.time()
    cands = load_candidates()
    parts = gen_partitions()
    print("candidates", len(cands), "partitions", len(parts), flush=True)
    out = {"candidates": [], "summary": {}}
    mode_pairs = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]
    rng = random.Random(31)
    newexact = 0
    for ci, c in enumerate(cands):
        O = c["O"]
        T = {tuple(t): 1 for t in O}
        for v in range(N): T[(v, v, v)] = 1
        coord = coord_check(T)
        block_cert = None
        # exhaustive A=B block partitions for each choice of shared mode pair
        for (p, q, r) in mode_pairs:
            for blocks in parts:
                rows = blocks_to_rows(blocks)
                C = check_linear(T, rows, rows, p, q, r)
                if C is not None:
                    block_cert = {"mode_pair": [p, q, r], "blocks": blocks,
                                  "A_rows": rows, "B_rows": rows,
                                  "C_rows": [[str(x) for x in row] for row in C]}
                    break
            if block_cert is not None:
                break
        # random general distinct A,B partitions, ordered with all 3 mode placements
        rand_cert = None
        rng_pairs = 80
        for _ in range(rng_pairs):
            ba = parts[rng.randrange(len(parts))]
            bb = parts[rng.randrange(len(parts))]
            # random row labeling of B relative to A
            perm = list(range(4)); rng.shuffle(perm)
            rowsA = blocks_to_rows(ba)
            rowsB = blocks_to_rows(bb)
            rowsB = [rowsB[perm[i]] for i in range(4)]
            p, q, r = mode_pairs[rng.randrange(3)]
            C = check_linear(T, rowsA, rowsB, p, q, r)
            if C is not None:
                rand_cert = {"mode_pair": [p, q, r], "blocksA": ba, "blocksB_perm": [bb[perm[i]] for i in range(4)],
                             "A_rows": rowsA, "B_rows": rowsB,
                             "C_rows": [[str(x) for x in row] for row in C]}
                break
        exact = bool(coord or block_cert or rand_cert)
        if exact: newexact += 1
        rec = {"name": c["name"], "size": c["size"], "ranks": c["ranks"],
               "O": O, "coordinate_W": coord,
               "A=B_block_certificate": block_cert,
               "random_AB_certificate": rand_cert,
               "random_AB_pairs_tested": rng_pairs,
               "exact_certificate_found": exact}
        out["candidates"].append(rec)
        print(ci + 1, c["name"], "coord", coord, "block", block_cert is not None,
              "rand", rand_cert is not None, "t", round(time.time() - t0, 1), flush=True)
    out["summary"] = {"total": len(cands),
                      "exact_cert_count": newexact,
                      "no_exact_cert": [r["name"] for r in out["candidates"] if not r["exact_certificate_found"]]}
    out["timing"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "phase5_exact_scan.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote phase5_exact_scan.json", out["summary"], out["timing"])

if __name__ == "__main__":
    main()
