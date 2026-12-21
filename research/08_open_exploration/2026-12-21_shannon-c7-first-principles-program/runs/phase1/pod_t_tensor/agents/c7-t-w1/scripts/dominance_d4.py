#!/usr/bin/env python3
"""c7-t-w1 (Phase 1): independent exact verification of the generic D4 dominance
(submersion) witnesses for the three maximal 77-support sound families, plus an
independent rational witness constructed here.

Theorem (generic dominance).  Let V_S = {T in C^{7x7x7} : T zero outside S} for
a 77-support family S in {{3,5,7},{3,6,7},{5,6,7}}.  If (T0,A,B,C) satisfies
(A x B x C) T0 = c D4 (c != 0) and the derivative of (A,B,C) |-> (A x B x C) T0
is surjective onto C^{4x4x4} (rank 64), then by the implicit function theorem
the set of T in V_S with <4> <= T (i.e. Q(T) >= 4) contains a Euclidean open
neighbourhood of T0 in V_S; hence it is Zariski-open dense in V_S and Q(T)>=4
for Zariski-generic T in V_S.

Inputs (read-only):
  ../c7-pod-t/outputs/dominance_lift.json            (lead, family {3,5,7})
  ../c7-t-w5/outputs/exact_dominance_witness.json     (w5, family {5,6,7})
Outputs: ../outputs/dominance_d4.json, ../outputs/dominance_d4.log
"""
import sys, os, json, itertools, random, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction

N = 7
P1 = 1000003
P2 = 1000033
PAIRS = [(0, 1), (0, 2), (1, 2)]

def adj(a, b):
    return a == b or (a - b) % N in (1, N - 1)

def pattern(t):
    m = 0
    for idx, (i, j) in enumerate(PAIRS):
        if adj(t[i], t[j]):
            m |= 1 << idx
    return m

def support77(fam):
    return [t for t in itertools.product(range(N), repeat=3) if pattern(t) in fam]

def rank_mod(rows, p):
    a = [[int(x) % p for x in r] for r in rows]
    if not a:
        return 0
    m = len(a); n = len(a[0]); r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c]:
                piv = i; break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], p - 2, p)
        for i in range(r + 1, m):
            if a[i][c]:
                f = a[i][c] * inv % p
                for j in range(c, n):
                    a[i][j] = (a[i][j] - f * a[r][j]) % p
        r += 1
        if r == m:
            break
    return r

def apply_maps(T, A, B, C):
    """Return list length 64 of Q entries of (A x B x C) T."""
    out = [Fraction(0)] * 64
    for t, val in T.items():
        if val == 0:
            continue
        a, b, c = t
        for i in range(4):
            ai = A[i][a]
            if ai == 0: continue
            for j in range(4):
                bj = B[j][b]
                if bj == 0: continue
                for k in range(4):
                    ck = C[k][c]
                    if ck == 0: continue
                    out[(i * 4 + j) * 4 + k] += val * ai * bj * ck
    return out

def target_D4():
    v = [Fraction(0)] * 64
    for i in range(4):
        v[(i * 4 + i) * 4 + i] = Fraction(1)
    return v

def scale_to_int(T):
    l = 1
    for v in T.values():
        l = l * v.denominator // math.gcd(l, v.denominator)
    return {k: int(v * l) for k, v in T.items()}, l

def maps_only_jacobian(T, A, B, C):
    """T int dict; A,B,C integer 4x7; return 64 x 84 integer matrix (list of rows)."""
    cols = []
    for which in range(3):
        for row in range(4):
            for a in range(N):
                v = [0] * 64
                for t, val in T.items():
                    if val == 0: continue
                    if which == 0:
                        if t[0] != a: continue
                        for j in range(4):
                            bj = B[j][t[1]]
                            if bj == 0: continue
                            for k in range(4):
                                ck = C[k][t[2]]
                                if ck == 0: continue
                                v[(row * 4 + j) * 4 + k] += val * bj * ck
                    elif which == 1:
                        if t[1] != a: continue
                        for i in range(4):
                            ai = A[i][t[0]]
                            if ai == 0: continue
                            for k in range(4):
                                ck = C[k][t[2]]
                                if ck == 0: continue
                                v[(i * 4 + row) * 4 + k] += val * ai * ck
                    else:
                        if t[2] != a: continue
                        for i in range(4):
                            ai = A[i][t[0]]
                            if ai == 0: continue
                            for j in range(4):
                                bj = B[j][t[1]]
                                if bj == 0: continue
                                v[(i * 4 + j) * 4 + row] += val * ai * bj
                cols.append(v)
    return [[cols[c][r] for c in range(len(cols))] for r in range(64)]

def verify_witness(name, Traw, A, B, C):
    """Traw: dict tuple->Fraction (need not be integer; may have global scale)."""
    Traw = {k: Fraction(v) for k, v in Traw.items() if Fraction(v) != 0}
    diag = [Traw.get((v, v, v), Fraction(0)) for v in range(N)]
    pats = sorted(set(pattern(t) for t in Traw))
    support_fam = pats
    res = apply_maps(Traw, A, B, C)
    tgt = target_D4()
    # find scalar c with res = c * D4
    c = None
    ok = True
    for i in range(64):
        if tgt[i] != 0:
            if c is None:
                c = res[i]
            if res[i] != c * tgt[i]:
                ok = False
        else:
            if res[i] != 0:
                ok = False
    Tint, l = scale_to_int(Traw)
    J = maps_only_jacobian(Tint, A, B, C)
    r1 = rank_mod(J, P1)
    r2 = rank_mod(J, P2)
    return {
        "name": name,
        "num_nonzero_entries": len(Traw),
        "support_patterns": support_fam,
        "support_within_sound_77_family": all(p in (3, 5, 6, 7) for p in pats) and len(pats) >= 2,
        "all_diagonal_nonzero": all(d != 0 for d in diag),
        "diag": [str(d) for d in diag],
        "image_equals_scalar_times_D4": ok,
        "scalar_relative_to_D4": str(c) if c is not None else None,
        "maps_only_jacobian_rank_mod_P1": r1,
        "maps_only_jacobian_rank_mod_P2": r2,
        "submersion": (r1 == 64 and r2 == 64),
        "T_scaled_integer_denominator_lcm": l,
    }

# ---------------- independent witness construction in this script ----------------
def solve_with_random_free(M, b, nvars, rng):
    A = [[Fraction(x) for x in row] + [Fraction(bi)] for row, bi in zip(M, b)]
    m = len(A); n = nvars + 1; r = 0; pivcols = []
    for c in range(nvars):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i; break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(n)]
        pivcols.append(c)
        r += 1
        if r == m:
            break
    for i in range(r, m):
        if all(A[i][j] == 0 for j in range(nvars)) and A[i][nvars] != 0:
            return None
    pivset = set(pivcols)
    x = [Fraction(0)] * nvars
    free = [c for c in range(nvars) if c not in pivset]
    for c in free:
        x[c] = Fraction(rng.randint(-3, 3))
    for i in range(r - 1, -1, -1):
        c = pivcols[i]
        x[c] = A[i][nvars] - sum(A[i][j] * x[j] for j in range(c + 1, nvars))
    return x

def build_M(A, B, C, support):
    M = [[0] * len(support) for _ in range(64)]
    for ci, t in enumerate(support):
        a0, a1, a2 = t
        for i in range(4):
            ai = A[i][a0]
            if ai == 0: continue
            for j in range(4):
                bj = B[j][a1]
                if bj == 0: continue
                for k in range(4):
                    ck = C[k][a2]
                    if ck == 0: continue
                    M[(i * 4 + j) * 4 + k][ci] += ai * bj * ck
    return M

def make_own_witness():
    sup = support77((3, 5, 7))
    for seed in range(1, 30):
        rng = random.Random(seed)
        A = [[rng.randint(-3, 3) for _ in range(N)] for _ in range(4)]
        B = [[rng.randint(-3, 3) for _ in range(N)] for _ in range(4)]
        C = [[rng.randint(-3, 3) for _ in range(N)] for _ in range(4)]
        M = build_M(A, B, C, sup)
        if rank_mod(M, P1) < 64:
            continue
        b = [1 if (i == j == k) else 0 for i in range(4) for j in range(4) for k in range(4)]
        sol = solve_with_random_free(M, b, len(sup), rng)
        if sol is None:
            continue
        T = {t: v for t, v in zip(sup, sol)}
        if any(T.get((v, v, v), 0) == 0 for v in range(N)):
            continue
        return T, A, B, C, seed
    raise RuntimeError("no own witness found")

def main():
    out = {}
    # ---- lead witness {3,5,7}
    lead_path = os.path.join(HERE, "..", "..", "c7-pod-t", "outputs", "dominance_lift.json")
    if os.path.exists(lead_path):
        with open(lead_path) as f:
            d = json.load(f)
        T = {tuple(int(x) for x in t): Fraction(v) for t, v in d["T_entries"]}
        out["lead_witness_F357"] = verify_witness("lead_F357", T, d["A"], d["B"], d["C"])
    # ---- w5 witness {5,6,7}
    w5_path = os.path.join(HERE, "..", "..", "c7-t-w5", "outputs", "exact_dominance_witness.json")
    if os.path.exists(w5_path):
        with open(w5_path) as f:
            d = json.load(f)
        den = Fraction(d["T_denominator"])
        T = {tuple(int(x) for x in t): Fraction(v) / den for t, v in d["T_nonzero_entries_int"]}
        out["w5_witness_F567"] = verify_witness("w5_F567", T, d["A"], d["B"], d["C"])
    # ---- independent witness from this worker (family {3,5,7})
    T, A, B, C, seed = make_own_witness()
    out["own_witness_F357"] = verify_witness("own_F357", T, A, B, C)
    out["own_witness_seed"] = seed
    out["own_witness_T_entries"] = [[list(k), str(v)] for k, v in T.items() if v != 0]
    out["own_witness_maps"] = {"A": A, "B": B, "C": C}
    out["family_mode_permutations"] = {
        "357_to_367": "swap modes 1<->2, i.e. coordinates (u0,u1,u2)->(u0,u2,u1)",
        "357_to_567": "swap modes 0<->2, i.e. coordinates (u0,u1,u2)->(u2,u1,u0)",
        "note": "permuting tensor modes maps V_{357} isomorphically onto V_{367},V_{567} and maps D4 to D4; surjectivity of the maps-only derivative is preserved"
    }
    out["statement"] = ("If (A x B x C)T0 = c D4 (c!=0) and the maps-only derivative of (A,B,C)|->(A x B x C)T0 has rank 64, then by the implicit function "
                        "theorem over C the set of T in the 77-support space with Q(T)>=4 contains a Euclidean open neighbourhood of T0; it is Zariski-open dense; "
                        "hence Q(T)>=4 for Zariski-generic T. Mode permutations cover all three maximal 77-support families. T_cover and w4 sparse T4 are singular "
                        "(maps-only rank 40) and are NOT covered; generic P3 is not covered by this 77-space statement.")
    os.makedirs(os.path.join(HERE, "..", "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "..", "outputs", "dominance_d4.json"), "w") as f:
        json.dump(out, f, indent=1)
    for k in ["lead_witness_F357", "w5_witness_F567", "own_witness_F357"]:
        if k in out:
            r = out[k]
            print(k, "diag_nonzero", r["all_diagonal_nonzero"], "image=cD4", r["image_equals_scalar_times_D4"],
                  "rank", r["maps_only_jacobian_rank_mod_P1"], r["maps_only_jacobian_rank_mod_P2"], "submersion", r["submersion"])
    print("own witness seed", seed)

if __name__ == "__main__":
    main()
