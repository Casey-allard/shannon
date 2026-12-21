"""Phase-4 w2: complete screening of the 26 hard P3/77 sparse candidates.

For each candidate all-ones tensor on diag + O:
  * exact coordinate-projection D4 certificate check (all 35 4-subsets);
  * exhaustive A=B ordered 4-block partition ansatz (all 8400 partitions, C solved linearly over Q);
  * randomized general distinct A,B ordered-partition pairs (C solved linearly over Q);
  * LS residual of unrestricted map equations (diagnostic).
Results are persisted per candidate.
"""
import sys, os, json, itertools, time, random
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import least_squares
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))
RUNS = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
AG = os.path.join(RUNS, "phase2", "pod_t_tensor", "agents")
sys.path.insert(0, os.path.join(AG, "c7-t-w2", "scripts"))
from block_ansatz_scan import solve_mod, solve_Q_matrix
N = 7
PRIME = 101

def blocks_from_assignment(assign):
    blocks = [[], [], [], []]
    for v, b in enumerate(assign):
        blocks[b].append(v)
    return blocks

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
                        if v:
                            row[k] += v
    return M

def check_linear(T, rowsA, rowsB, do_exact=True):
    M = eval_M(T, rowsA, rowsB)
    # modular consistency for all four target rows
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        if solve_mod(M, rhs, PRIME) is None:
            return None
    if not do_exact:
        return True
    C = []
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        x = solve_Q_matrix(M, rhs)
        if x is None:
            return None
        C.append(x)
    # exact verification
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

def coord_check(T):
    """Return list of 4-subsets W with T|_W diagonal nonzero."""
    good = []
    for W in itertools.combinations(range(N), 4):
        Ws = set(W); ok = True
        for (i, j, k), v in T.items():
            if v and i in Ws and j in Ws and k in Ws and not (i == j == k):
                ok = False; break
        if ok:
            good.append(list(W))
    return good

def ls_residual(O, tries=1, seed=11):
    S = set(tuple(t) for t in O) | {(v, v, v) for v in range(N)}
    T = np.zeros((N, N, N))
    for t in S: T[t] = 1.0
    def resid(x):
        A = x[:28].reshape(4, 7); B = x[28:56].reshape(4, 7); C = x[56:].reshape(4, 7)
        Tp = np.einsum('ijk,ai,bj,ck->abc', T, A, B, C, optimize=True)
        return np.array([Tp[a, b, c] - (1.0 if a == b == c else 0.0)
                         for a in range(4) for b in range(4) for c in range(4)])
    rng = np.random.default_rng(seed)
    best = 1e9
    for _ in range(tries):
        sol = least_squares(resid, rng.normal(size=84), method='trf', max_nfev=700,
                            xtol=1e-13, ftol=1e-13, gtol=1e-13)
        best = min(best, float(np.max(np.abs(sol.fun))))
    return best

def load_hard():
    with open(os.path.join(AG, "c7-t-w4", "outputs", "escape_search_p3.json")) as f:
        p3 = json.load(f)
    with open(os.path.join(AG, "c7-t-w4", "outputs", "escape77_milp.json")) as f:
        e77 = json.load(f)
    hard = []
    for i, r in enumerate(p3["rank_drop_records"]):
        if not r.get("coord_cert_allones") and r.get("block_cert_Q_ok") is not True:
            hard.append({"type": "P3", "index": i, "size": r["size"],
                         "ranks_tuple": r["ranks_tuple"], "O": r["O"]})
    for i, s in enumerate(e77["supports"]):
        if not s.get("coord_cert") and s.get("block_cert_Q_ok") is not True:
            hard.append({"type": "77", "index": i, "size": s["size"],
                         "ranks_tuple": s["ranks_tuple"], "O": s["O"]})
    return hard

def main():
    t0 = time.time()
    hard = load_hard()
    parts = [a for a in itertools.product(range(4), repeat=N) if len(set(a)) == 4]
    print("hard", len(hard), "partitions", len(parts), flush=True)
    rng = random.Random(23)
    out = {"hard_count": len(hard), "candidates": [], "timing": None}
    ncoord = nblock = nrand = 0
    for ci, rec in enumerate(hard):
        O = rec["O"]
        T = {tuple(t): 1 for t in O}
        for v in range(N): T[(v, v, v)] = 1
        coord = coord_check(T)
        if coord: ncoord += 1
        found_block = None; found_rand = None
        # exhaustive A=B partitions
        for assign in parts:
            blocks = blocks_from_assignment(assign)
            rows = blocks_to_rows(blocks)
            C = check_linear(T, rows, rows, do_exact=True)
            if C is not None:
                found_block = {"assignment": list(assign), "blocks": blocks,
                               "A_rows": rows, "B_rows": rows,
                               "C_rows": [[str(x) for x in row] for row in C]}
                nblock += 1
                break
        # random distinct A,B partition pairs (60)
        for tr in range(60):
            aA = parts[rng.randrange(len(parts))]
            aB = parts[rng.randrange(len(parts))]
            rA = blocks_to_rows(blocks_from_assignment(aA))
            rB = blocks_to_rows(blocks_from_assignment(aB))
            C = check_linear(T, rA, rB, do_exact=True)
            if C is not None:
                found_rand = {"assignmentA": list(aA), "assignmentB": list(aB),
                              "A_rows": rA, "B_rows": rB,
                              "C_rows": [[str(x) for x in row] for row in C]}
                nrand += 1
                break
        resid = ls_residual(O, tries=1, seed=11 + ci)
        rec2 = dict(rec)
        rec2.update({"coordinate_W": coord,
                     "block_AB_certificate": found_block,
                     "random_AB_partition_certificate": found_rand,
                     "random_AB_pairs_tested": 60,
                     "ls_D4_residual": resid,
                     "exact_certificate_found": bool(found_block or found_rand or coord)})
        out["candidates"].append(rec2)
        print(ci + 1, rec["type"], rec["index"], "size", rec["size"], "ranks", rec["ranks_tuple"],
              "coord", len(coord), "block", found_block is not None, "rand", found_rand is not None,
              "LS", "%.2e" % resid, "t", round(time.time() - t0, 1), flush=True)
    out["summary"] = {"total": len(hard), "coordinate_cert": ncoord,
                      "block_AB_cert": nblock, "random_AB_cert": nrand,
                      "no_exact_cert": len(hard) - sum(1 for r in out["candidates"] if r["exact_certificate_found"])}
    out["timing"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "hard_screen_phase4.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote hard_screen_phase4.json", out["summary"], out["timing"])

if __name__ == "__main__":
    main()
