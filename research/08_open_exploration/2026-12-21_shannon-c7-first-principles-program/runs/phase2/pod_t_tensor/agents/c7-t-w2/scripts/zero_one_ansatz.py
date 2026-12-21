"""Scan 0/1 row ansatze A=B (and symmetric mode pairs) for O34 all-ones tensors.

For each family we use the mode-swap symmetry: F357 swaps modes 0<->1,
F367 swaps 0<->2, F567 swaps 1<->2.  We restrict the two equal maps to be 0/1
matrices whose rows are chosen from a small candidate family (reflection-orbit
unions, or subsets of size <=2), solve linearly for the third map C over Q and
verify exactly.
"""
import sys, os, json, itertools, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from block_ansatz_scan import solve_mod, solve_Q_matrix
from fractions import Fraction

N = 7
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))

FAM_SWAP = {"357": (0, 1, 2, 1), "367": (0, 2, 1, 2), "567": (1, 2, 0, 4)}
# tuple (i,j,r,c0): swap modes i<->j, reflection v -> c0 - v

def orbit_unions(c0):
    # orbits of v -> c0-v mod 7
    seen = set(); orbs = []
    for v in range(N):
        if v in seen: continue
        o = sorted(set([v, (c0 - v) % N]))
        seen.update(o); orbs.append(tuple(o))
    out = []
    for mask in range(1, 1 << len(orbs)):
        s = []
        for k, o in enumerate(orbs):
            if (mask >> k) & 1:
                s += list(o)
        out.append(tuple(sorted(s)))
    return orbs, sorted(set(out))

def supports_le_k(k):
    out = []
    for w in range(1, k + 1):
        for comb in itertools.combinations(range(N), w):
            out.append(tuple(comb))
    return out

def eval_AB(T, rowsA, rowsB, i, j, r):
    """Return M[(a,b),k]=sum_{i in A_a, j in B_b} T[e_i+e_j+e_k], plus mapping."""
    M = [[0] * N for _ in range(16)]
    for a, sa in enumerate(rowsA):
        for b, sb in enumerate(rowsB):
            for x in sa:
                for y in sb:
                    # place x in mode i, y in mode j
                    tup = [0, 0, 0]
                    tup[i] = x; tup[j] = y
                    for k in range(N):
                        tup[r] = k
                        v = T.get(tuple(tup), 0)
                        if v:
                            M[a * 4 + b][k] += int(v)
    return M

def solve_C(M, prime=101):
    sols = []
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        x = solve_mod(M, rhs, prime)
        if x is None:
            return None
        sols.append(x)
    C = []
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        x = solve_Q_matrix(M, rhs)
        if x is None:
            return None
        C.append(x)
    return C

def verify(T, rowsA, rowsB, rowsC, i, j, r):
    # build dense maps
    A = [[1 if v in rowsA[a] else 0 for v in range(N)] for a in range(4)]
    B = [[1 if v in rowsB[a] else 0 for v in range(N)] for a in range(4)]
    C = rowsC  # Fractions
    mats = [None, None, None]
    mats[i] = A; mats[j] = B; mats[r] = C
    # contraction
    for a in range(4):
        for b in range(4):
            for c in range(4):
                val = Fraction(0)
                for (t0, t1, t2), v in T.items():
                    co = [mats[0][a][t0], mats[1][b][t1], mats[2][c][t2]]
                    if all(co):
                        val += co[0] * co[1] * co[2] * v
                if val != (1 if a == b == c else 0):
                    return False
    return True

def main():
    p0 = os.path.abspath('../../../../phase1/pod_t_tensor/agents/c7-t-w2/outputs/phase1_invariants.json')
    with open(p0) as f:
        inv = json.load(f)
    out = {}
    t0 = time.time()
    for fam in ["357", "367", "567"]:
        i, j, r, c0 = FAM_SWAP[fam]
        S = [tuple(t) for t in inv[fam]["O34"]] + [(v, v, v) for v in range(N)]
        T = {t: 1 for t in S}
        orbs, unions = orbit_unions(c0)
        found = None
        # (a) reflection-orbit unions
        for rows in itertools.product(unions, repeat=4):
            M = eval_AB(T, rows, rows, i, j, r)
            C = solve_C(M)
            if C is not None:
                if verify(T, rows, rows, C, i, j, r):
                    found = {"rows": [list(x) for x in rows], "C": [[str(x) for x in row] for row in C],
                             "ansatz": "orbit_unions"}
                    break
        print(fam, "orbit-union ansatz:", found is not None, "time", round(time.time() - t0, 1), flush=True)
        if found is None:
            # (b) subsets of size <=2
            cand = supports_le_k(2)
            cnt = 0
            for rows in itertools.product(cand, repeat=4):
                # skip repeated rows (rank <4)
                if len(set(rows)) < 4: continue
                cnt += 1
                M = eval_AB(T, rows, rows, i, j, r)
                C = solve_C(M)
                if C is not None:
                    if verify(T, rows, rows, C, i, j, r):
                        found = {"rows": [list(x) for x in rows], "C": [[str(x) for x in row] for row in C],
                                 "ansatz": "subsets_le2"}
                        break
            print(fam, "size<=2 ansatz:", found is not None, "tried", cnt, "time", round(time.time() - t0, 1), flush=True)
        out[fam] = {"found": found is not None, "certificate": found, "orbits": [list(o) for o in orbs]}
    out["timing"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "zero_one_ansatz.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote zero_one_ansatz.json", out["timing"])

if __name__ == "__main__":
    main()
