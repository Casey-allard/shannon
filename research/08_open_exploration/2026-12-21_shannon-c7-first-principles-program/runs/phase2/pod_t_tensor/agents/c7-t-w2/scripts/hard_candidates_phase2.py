"""Phase-2 w2: diagnostics and generalized block-ansatz search on w4 hard sparse supports."""
import sys, os, json, itertools, time, random
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import least_squares
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from block_ansatz_scan import solve_mod, solve_Q_matrix
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))
N = 7
AG = os.path.abspath(os.path.join(HERE, "..", ".."))

def adj(a, b):
    return a == b or (a - b) % N in (1, N - 1)

def mask(t):
    return sum((1 << i) for i, (a, b) in enumerate([(0, 1), (0, 2), (1, 2)]) if adj(t[a], t[b]))

def ls_residual(O, tries=1):
    S = set(tuple(t) for t in O) | {(v, v, v) for v in range(N)}
    T = np.zeros((N, N, N))
    for t in S: T[t] = 1.0
    # scan mode permutations preserving support to detect symmetry
    best = 1e9
    rng = np.random.default_rng(VAR_SEED)
    def resid(x):
        A = x[:28].reshape(4, 7); B = x[28:56].reshape(4, 7); C = x[56:].reshape(4, 7)
        Tp = np.einsum('ijk,ai,bj,ck->abc', T, A, B, C, optimize=True)
        return np.array([Tp[a, b, c] - (1.0 if a == b == c else 0.0)
                         for a in range(4) for b in range(4) for c in range(4)])
    for _ in range(tries):
        sol = least_squares(resid, rng.normal(size=84), method='trf', max_nfev=900,
                            xtol=1e-13, ftol=1e-13, gtol=1e-13)
        best = min(best, float(np.max(np.abs(sol.fun))))
    return best

def blocks_to_rows(blocks):
    return [[1 if v in blocks[a] else 0 for v in range(N)] for a in range(4)]

def eval_M(T, rowsA, rowsB):
    M = [[0] * N for _ in range(16)]
    for a, sa in enumerate(rowsA):
        for b, sb in enumerate(rowsB):
            row = M[a * 4 + b]
            for x in sa:
                for y in sb:
                    for k in range(N):
                        v = T.get((x, y, k), 0)
                        if v: row[k] += v
    return M

def try_AB(T, rowsA, rowsB, prime=101):
    M = eval_M(T, rowsA, rowsB)
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        if solve_mod(M, rhs, prime) is None:
            return None
    # exact rational solve
    C = []
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        x = solve_Q_matrix(M, rhs)
        if x is None: return None
        C.append(x)
    # verify by direct contraction
    for a in range(4):
        for b in range(4):
            for c in range(4):
                val = Fraction(0)
                for x in rowsA[a]:
                    for y in rowsB[b]:
                        for k in range(N):
                            tv = T.get((x, y, k), 0)
                            if tv and C[c][k]:
                                val += tv * C[c][k]
                if val != (1 if a == b == c else 0):
                    return None
    return C

def random_partition(rng):
    # random surjection 7->4
    while True:
        a = [rng.randrange(4) for _ in range(N)]
        if len(set(a)) == 4:
            blocks = [[] for _ in range(4)]
            for v, b in enumerate(a): blocks[b].append(v)
            return blocks

def main():
    with open(os.path.join(AG, "c7-t-w4", "outputs", "escape_search_p3.json")) as f:
        p3d = json.load(f)
    with open(os.path.join(AG, "c7-t-w4", "outputs", "escape77_milp.json")) as f:
        e77d = json.load(f)
    # hard lists
    hard = []
    for i, r in enumerate(p3d["rank_drop_records"]):
        if not r.get("coord_cert_allones") and r.get("block_cert_Q_ok") is not True:
            hard.append(("P3", i, r["size"], r["ranks_tuple"], r["O"]))
    for i, s in enumerate(e77d["supports"]):
        if not s.get("coord_cert") and s.get("block_cert_Q_ok") is not True:
            hard.append(("77", i, s["size"], s["ranks_tuple"], s["O"]))
    print("hard candidates:", len(hard), flush=True)
    out = {"hard_count": len(hard), "candidates": []}
    rng = random.Random(17)
    t0 = time.time()
    found_any = 0
    for typ, idx, size, ranks, O in hard:
        T = {tuple(t): 1 for t in O}
        for v in range(N): T[(v, v, v)] = 1
        resid = ls_residual(O, tries=1)
        cert = None
        # try random general A,B partition pairs (not necessarily equal)
        for tr in range(350):
            bA = random_partition(rng); bB = random_partition(rng)
            rA = blocks_to_rows(bA); rB = blocks_to_rows(bB)
            C = try_AB(T, rA, rB)
            if C is not None:
                cert = {"blocksA": bA, "blocksB": bB,
                        "A_rows": rA, "B_rows": rB,
                        "C_rows": [[str(x) for x in row] for row in C]}
                found_any += 1
                break
        rec = {"type": typ, "index": idx, "size": size, "ranks_tuple": ranks,
               "O": O, "ls_D4_residual": resid,
               "general_AB_partition_certificate": cert,
               "searched_random_AB_pairs": 350 if cert is None else tr + 1}
        out["candidates"].append(rec)
        print(typ, idx, "size", size, "ranks", ranks, "LS", "%.2e" % resid,
              "cert", cert is not None, "time", round(time.time() - t0, 1), flush=True)
    out["found_general_AB_partition_certs"] = found_any
    out["timing"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "hard_candidates_phase2.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote hard_candidates_phase2.json found", found_any, "time", out["timing"])

if __name__ == "__main__":
    import __main__
    VAR_SEED = 11
    main()
