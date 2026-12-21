"""Phase-2 w2: exhaustive A=B ordered-block-partition ansatz for O34/all-ones tensors.

For a 0/1 partition matrix A (4x7, rows indicator of ordered partition of 7 vertices)
and C (4x7), (A x A x C) T = <4> is linear in C: for each c in 0..3 solve
  sum_k M[(a,b),k] C[c,k] = delta_{a=b=c},  M[(a,b),k]=sum_{i in A_a,j in A_b} T[i,j,k].
We scan all 4^7-onto = 8400 ordered partitions exactly (modular consistency filter,
then exact rational solve/verification). Also include arbitrary A/B partition pairs
tried greedily if time allows.
"""
import sys, os, json, itertools, time
sys.dont_write_bytecode = True
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))
N = 7

def solve_mod(M, rhs, p):
    """Solve linear system M x = rhs over F_p; return solution list or None."""
    a = [row[:] + [rhs[i] % p] for i, row in enumerate(M)]
    rows = len(a); cols = len(M[0])
    piv_cols = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if a[i][c] % p:
                piv = i; break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c] % p, p - 2, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(rows):
            if i != r and a[i][c] % p:
                f = a[i][c]
                a[i] = [(a[i][j] - f * a[r][j]) % p for j in range(cols + 1)]
        piv_cols.append(c)
        r += 1
        if r == rows:
            break
    # check consistency of zero rows
    for i in range(r, rows):
        if all(a[i][j] % p == 0 for j in range(cols)) and a[i][cols] % p != 0:
            return None
    x = [0] * cols
    for i, c in enumerate(piv_cols):
        x[c] = a[i][cols] % p
    return x

def solve_Q_matrix(M, rhs):
    """Exact solve square/overdetermined full-rank system over Q. returns list or None."""
    rows = len(M); cols = len(M[0])
    A = [[Fraction(x) for x in row] + [Fraction(rhs[i])] for i, row in enumerate(M)]
    piv_cols = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i; break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        for j in range(c, cols + 1):
            A[r][j] /= pv
        for i in range(rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                for j in range(c, cols + 1):
                    A[i][j] -= f * A[r][j]
        piv_cols.append(c); r += 1
        if r == rows:
            break
    for i in range(r, rows):
        if all(A[i][j] == 0 for j in range(cols)) and A[i][cols] != 0:
            return None
    x = [Fraction(0)] * cols
    for i, c in enumerate(piv_cols):
        x[c] = A[i][cols]
    return x

def blocks_from_assignment(assign):
    blocks = [[] for _ in range(4)]
    for v, b in enumerate(assign):
        blocks[b].append(v)
    return blocks

def check_partition(T, blocks, prime=101):
    # T dict tuple->int/float; build M[(a,b),k]
    M = [[0] * N for _ in range(16)]
    for a in range(4):
        for b in range(4):
            row = M[a * 4 + b]
            for i in blocks[a]:
                for j in blocks[b]:
                    for k in range(N):
                        v = T.get((i, j, k), 0)
                        if v:
                            row[k] += int(v)
    sols = []
    for c in range(4):
        rhs = [0] * 16
        rhs[c * 4 + c] = 1
        x = solve_mod(M, rhs, prime)
        if x is None:
            return None
        sols.append(x)
    # exact rational solve
    C = []
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        x = solve_Q_matrix(M, rhs)
        if x is None:
            return None
        C.append(x)
    # verify exactly
    for a in range(4):
        for b in range(4):
            for c in range(4):
                val = Fraction(0)
                for i in blocks[a]:
                    for j in blocks[b]:
                        for k in range(N):
                            t = T.get((i, j, k), 0)
                            if t:
                                val += int(t) * C[c][k]
                target = Fraction(1) if a == b == c else Fraction(0)
                if val != target:
                    return None
    return C

def main():
    p0 = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "phase1",
                                      "pod_t_tensor", "agents", "c7-t-w2", "outputs",
                                      "phase1_invariants.json"))
    with open(p0) as f:
        d = json.load(f)
    t0 = time.time()
    out = {}
    # precompute all onto assignments (ordered partitions)
    parts = [a for a in itertools.product(range(4), repeat=N) if len(set(a)) == 4]
    print("ordered partitions:", len(parts), flush=True)
    for fam in ["357", "367", "567"]:
        S = [tuple(t) for t in d[fam]["O34"]] + [(v, v, v) for v in range(N)]
        T = {t: 1 for t in S}
        found = None
        for idx, assign in enumerate(parts):
            blocks = blocks_from_assignment(assign)
            C = check_partition(T, blocks)
            if C is not None:
                found = {"assignment": list(assign), "blocks": blocks,
                         "A_rows": [[1 if v in blocks[a] else 0 for v in range(N)] for a in range(4)],
                         "C_rows": [[str(x) for x in row] for row in C]}
                print(fam, "FOUND partition", blocks, "at", idx, flush=True)
                break
            if idx % 2000 == 0:
                print(fam, "scanned", idx, "time", round(time.time() - t0, 1), flush=True)
        out[fam] = {"found": found is not None, "certificate": found,
                    "scanned": idx + 1 if found else len(parts)}
    # lead O7 test
    O7 = [(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]
    S7 = O7 + [(v, v, v) for v in range(N)]
    T7 = {t: 1 for t in S7}
    blocks7 = [[0, 1, 2, 5], [3], [4], [6]]
    C7 = check_partition(T7, blocks7)
    out["lead_O7_check"] = {"found": C7 is not None,
                            "C_rows": [[str(x) for x in row] for row in C7] if C7 else None}
    print("lead O7 check:", C7 is not None, flush=True)
    out["timing"] = round(time.time() - t0, 2)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "block_ansatz_scan.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote block_ansatz_scan.json", out["timing"])

if __name__ == "__main__":
    main()
