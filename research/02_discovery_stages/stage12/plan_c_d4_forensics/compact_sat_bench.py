#!/usr/bin/env python3
"""
Compact clamped binary-tree totalizer + 4-square / 8-cube indicator SAT & CP-SAT benchmark.
Tests:
1. Exact two-sided totalizer unit check.
2. N=115 calibration (compact CNF).
3. N=112 Case III ((16^7)^4) with exact 10-slab L_{0,0}^{(0,1)} anchoring to the 3 canonical 10-orbits of C_7^2!
"""

import os
import subprocess
import time
from itertools import product

from ortools.sat.python import cp_model

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"
CNF_DIR = os.path.join(WORKDIR, "scratch_cnf")
os.makedirs(CNF_DIR, exist_ok=True)


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def is_c7_adj(x, y):
    d = abs(x - y)
    return d <= 1 or d == 6


def enumerate_c7sq_10_reps():
    """Exhaustively enumerate all 10-element independent sets in C_7^2 and return the 3 canonical Aut(C_7^2) reps."""
    nbr = [0] * 49
    for r in range(7):
        for c in range(7):
            m = 0
            for dr in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    m |= 1 << (((r + dr) % 7) * 7 + ((c + dc) % 7))
            nbr[r * 7 + c] = m

    # Backtrack all 10-sets in C_7^2
    all_10 = []

    def dfs(start, rem_k, avail, cur):
        if rem_k == 0:
            all_10.append(cur)
            return
        if avail.bit_count() < rem_k:
            return
        m = avail
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            if v >= start:
                dfs(v + 1, rem_k - 1, avail & ~nbr[v] & ~((1 << (v + 1)) - 1), cur | (1 << v))
            m ^= lsb

    dfs(0, 10, (1 << 49) - 1, 0)
    assert len(all_10) == 980, f"Expected 980 10-sets in C_7^2, got {len(all_10)}"

    # Aut2 maps
    aut2_lut = []
    for sr in (1, 6):
        for tr in range(7):
            for sc in (1, 6):
                for tc in range(7):
                    for sw in (0, 1):
                        mp = [0] * 49
                        for v in range(49):
                            r, c = v // 7, v % 7
                            r1, c1 = (sr * r + tr) % 7, (sc * c + tc) % 7
                            if sw:
                                r1, c1 = c1, r1
                            mp[v] = r1 * 7 + c1
                        aut2_lut.append(mp)

    canons = {}
    for mask in all_10:
        pts = [v for v in range(49) if (mask >> v) & 1]
        best = None
        for mp in aut2_lut:
            img = 0
            for v in pts:
                img |= 1 << mp[v]
            if best is None or img < best:
                best = img
        canons[best] = canons.get(best, 0) + 1
    assert len(canons) == 3, f"Expected 3 canonical 10-orbits, got {len(canons)}"
    reps = sorted(canons.keys())
    return [[v for v in range(49) if (r >> v) & 1] for r in reps], all_10


class VarGen:
    def __init__(self, start=2402):
        self.top = start

    def new_var(self):
        v = self.top
        self.top += 1
        return v


def add_totalizer(clauses, vgen, lits, max_u, need_lower=False):
    """
    Clamped binary-tree totalizer over `lits`.
    Returns output list `out` of length min(len(lits), max_u), where out[k-1] <-> (sum >= k).
    If need_lower=False, only enforces sum >= k -> out[k-1] (sufficient for sum <= U).
    If need_lower=True, enforces BOTH directions (sum >= k <-> out[k-1]).
    """
    nodes = [[x] for x in lits]
    while len(nodes) > 1:
        nxt = []
        for i in range(0, len(nodes), 2):
            if i + 1 == len(nodes):
                nxt.append(nodes[i])
                continue
            A = nodes[i]
            B = nodes[i + 1]
            p, q = len(A), len(B)
            m = min(p + q, max_u)
            C = [vgen.new_var() for _ in range(m)]
            # Upper direction: A_a & B_b -> C_{a+b}
            for a in range(min(p, m)):
                clauses.append([-A[a], C[a]])
            for b in range(min(q, m)):
                clauses.append([-B[b], C[b]])
            for a in range(p):
                for b in range(q):
                    s = a + b + 2
                    if s <= m:
                        clauses.append([-A[a], -B[b], C[s - 1]])
            if need_lower:
                # Lower direction: C_k -> A_{a+1} | B_{b+1} for a+b = k-1
                # Wait: with 1-based counts: a in 0..p, b in 0..q, a+b = k-1 => C_k -> (A[a] if a<p) | (B[b] if b<q)
                for k in range(1, m + 1):
                    ck = C[k - 1]
                    for a in range(max(0, k - 1 - q), min(p, k - 1) + 1):
                        b = (k - 1) - a
                        cl = [-ck]
                        if a < p:
                            cl.append(A[a])
                        if b < q:
                            cl.append(B[b])
                        clauses.append(cl)
            nxt.append(C)
        nodes = nxt
    return nodes[0]


def unit_test_totalizer():
    vgen = VarGen(10)
    lits = list(range(1, 8))
    cls = []
    out = add_totalizer(cls, vgen, lits, 5, need_lower=True)
    # Force sum == 3 -> out[2]=True, out[3]=False
    cls.append([out[2]])
    cls.append([-out[3]])
    cnf = os.path.join(CNF_DIR, "ut_tot.cnf")
    with open(cnf, "w") as f:
        f.write(f"p cnf {vgen.top - 1} {len(cls)}\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")
    # Count models via blocking clauses with cadical
    models = 0
    while True:
        res = subprocess.run(["/usr/bin/cadical", "-q", cnf], capture_output=True, text=True)
        if res.returncode == 20:
            break
        assert res.returncode == 10
        vals = []
        for line in res.stdout.splitlines():
            if line.startswith("v "):
                vals.extend(int(t) for t in line.split()[1:] if t != "0")
        ass = [v for v in vals if 1 <= abs(v) <= 7]
        assert sum(1 for v in ass if v > 0) == 3
        models += 1
        cls.append([-v for v in ass])
        with open(cnf, "w") as f:
            f.write(f"p cnf {vgen.top - 1} {len(cls)}\n")
            for c in cls:
                f.write(" ".join(map(str, c)) + " 0\n")
    assert models == 35, f"Expected C(7,3)=35 models, got {models}"
    print("[UNIT TEST] Compact 2-sided totalizer PASSED (35/35 models on n=7, k=3).")


def build_base_structures():
    edges = []
    for v in range(2401):
        a, b, c, d = v // 343, (v // 49) % 7, (v // 7) % 7, v % 7
        for da, db, dc, dd in product([-1, 0, 1], repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if v < u:
                edges.append((v, u))
    slices = [[[] for _ in range(7)] for _ in range(4)]
    for v in range(2401):
        coords = (v // 343, (v // 49) % 7, (v // 7) % 7, v % 7)
        for ax in range(4):
            slices[ax][coords[ax]].append(v)
    return edges, slices


EDGES, SLICES = build_base_structures()


def add_slab_indicators_and_limits(clauses, vgen):
    """
    For each of 6 pairs (a1, a2), create 2x2 square indicator vars q[a1,a2,i,j,u,w] (14,406 vars),
    then enforce sum <= 10 over the 49 squares in each slab (294 slabs)!
    """
    # Squares on complementary axes (b1, b2) for fixed (a1, a2, i, j)
    sq_vars = {}
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            b1, b2 = [x for x in range(4) if x not in (a1, a2)]
            for u in range(7):
                for w in range(7):
                    # 2x2 square in (b1, b2) at fixed (a1=u, a2=w)? Wait:
                    # A slab fixes a1 in {i,i+1}, a2 in {j,j+1}, and sums over (b1,b2) in Z_7^2.
                    # Better: define sq[b1,b2,i,j] for (a1=u, a2=w) as OR of 4 vertices in {i,i+1}x{j,j+1} of (b1,b2)?
                    # Wait: BOTH are identical! A 2x2 square in (a1,a2) at (i,j) with fixed (b1=u, b2=w)
                    # is summed over (u,w) in {0..6}^2 to get slab(a1,a2,i,j)!
                    for i in range(7):
                        for j in range(7):
                            vs = []
                            for di in (0, 1):
                                for dj in (0, 1):
                                    c = [0, 0, 0, 0]
                                    c[a1] = (i + di) % 7
                                    c[a2] = (j + dj) % 7
                                    c[b1] = u
                                    c[b2] = w
                                    vs.append(idx4(*c) + 1)
                            qv = vgen.new_var()
                            sq_vars[(a1, a2, i, j, u, w)] = qv
                            for x in vs:
                                clauses.append([-x, qv])
                            clauses.append([-qv] + vs)
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            for i in range(7):
                for j in range(7):
                    lits = [sq_vars[(a1, a2, i, j, u, w)] for u in range(7) for w in range(7)]
                    out = add_totalizer(clauses, vgen, lits, 11, need_lower=False)
                    clauses.append([-out[10]])


def run_cadical_112_case3(rep_idx, rep_pts, add_slabs=True, timeout_s=30, lrat=False):
    vgen = VarGen(2402)
    clauses = [[-(u + 1), -(v + 1)] for u, v in EDGES]

    # Exact L_{0,0}^{(0,1)} = rep_pts anchoring on (a2, a3):
    # All vertices with a0 in {0,1}, a1 in {0,1} and (a2, a3) NOT in rep_pts are FORCED FALSE!
    # All 10 points (c2, c3) in rep_pts must have >=1 (hence ==1) vertex in {0,1}x{0,1}x{c2}x{c3}!
    rep_set = set(rep_pts)
    for a0 in (0, 1):
        for a1 in (0, 1):
            for v23 in range(49):
                if v23 not in rep_set:
                    clauses.append([-(idx4(a0, a1, v23 // 7, v23 % 7) + 1)])
    for v23 in rep_pts:
        c2, c3 = v23 // 7, v23 % 7
        clauses.append([idx4(a0, a1, c2, c3) + 1 for a0 in (0, 1) for a1 in (0, 1)])

    # All 28 slices across all 4 axes == 16
    for ax in range(4):
        for t in range(7):
            lits = [v + 1 for v in SLICES[ax][t]]
            out = add_totalizer(clauses, vgen, lits, 17, need_lower=True)
            clauses.append([out[15]])
            clauses.append([-out[16]])

    if add_slabs:
        add_slab_indicators_and_limits(clauses, vgen)

    name = f"n112_case3_rep{rep_idx}_slabs{int(add_slabs)}"
    cnf_path = os.path.join(CNF_DIR, f"{name}.cnf")
    lrat_path = os.path.join(CNF_DIR, f"{name}.lrat")
    t0 = time.perf_counter()
    with open(cnf_path, "w") as f:
        f.write(f"p cnf {vgen.top - 1} {len(clauses)}\n")
        for c in clauses:
            f.write(" ".join(map(str, c)) + " 0\n")
    tb = time.perf_counter() - t0

    cmd = ["/usr/bin/cadical", "-q", "-t", str(timeout_s)]
    if lrat:
        cmd.extend(["--lrat=true", cnf_path, lrat_path])
    else:
        cmd.append(cnf_path)
    ts = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.perf_counter() - ts
    st = {10: "SAT", 20: "UNSAT", 0: "TIMEOUT"}.get(res.returncode, f"RC={res.returncode}")
    print(f"[CaDiCaL] {name:30s}: {st:7s} | vars={vgen.top-1:6d} cls={len(clauses):7d} | wr={tb:.2f}s solve={dt:.2f}s")
    return st, res.stdout


def run_cpsat_112_case3(rep_idx, rep_pts, timeout_s=30):
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{v}") for v in range(2401)]
    for u, v in EDGES:
        model.AddBoolOr([x[u].Not(), x[v].Not()])

    rep_set = set(rep_pts)
    for a0 in (0, 1):
        for a1 in (0, 1):
            for v23 in range(49):
                if v23 not in rep_set:
                    model.Add(x[idx4(a0, a1, v23 // 7, v23 % 7)] == 0)
    for v23 in rep_pts:
        c2, c3 = v23 // 7, v23 % 7
        model.Add(sum(x[idx4(a0, a1, c2, c3)] for a0 in (0, 1) for a1 in (0, 1)) == 1)

    for ax in range(4):
        for t in range(7):
            model.Add(sum(x[v] for v in SLICES[ax][t]) == 16)

    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            for i in range(7):
                for j in range(7):
                    grp = [v for v in range(2401)
                           if ((v // [343, 49, 7, 1][a1]) % 7) in (i, (i + 1) % 7)
                           and ((v // [343, 49, 7, 1][a2]) % 7) in (j, (j + 1) % 7)]
                    model.Add(sum(x[v] for v in grp) <= 10)

    for free_ax in range(4):
        fixed = [a for a in range(4) if a != free_ax]
        for i, j, k in product(range(7), repeat=3):
            grp = []
            for v in range(2401):
                c = (v // 343, (v // 49) % 7, (v // 7) % 7, v % 7)
                if c[fixed[0]] in (i, (i+1)%7) and c[fixed[1]] in (j, (j+1)%7) and c[fixed[2]] in (k, (k+1)%7):
                    grp.append(v)
            model.Add(sum(x[v] for v in grp) <= 3)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = timeout_s
    solver.parameters.num_search_workers = 10
    ts = time.perf_counter()
    st = solver.Solve(model)
    dt = time.perf_counter() - ts
    print(f"[CP-SAT ] n112_case3_rep{rep_idx}: {solver.StatusName(st):10s} | solve={dt:.2f}s branches={solver.NumBranches()} conflicts={solver.NumConflicts()}")
    return solver.StatusName(st)


def main():
    unit_test_totalizer()
    reps, all10 = enumerate_c7sq_10_reps()
    print(f"C_7^2 10-sets: {len(all10)} total, 3 reps with coords: {[[(v//7, v%7) for v in r] for r in reps]}")

    # Calibration N=115 compact CNF
    vgen = VarGen(2402)
    cls = [[-(u + 1), -(v + 1)] for u, v in EDGES]
    cls.append([1])
    for t, st in enumerate((16, 17, 16, 17, 16, 17, 16)):
        out = add_totalizer(cls, vgen, [v + 1 for v in SLICES[0][t]], st + 1, need_lower=True)
        cls.append([out[st - 1]])
        cls.append([-out[st]])
    add_slab_indicators_and_limits(cls, vgen)
    cnf_p = os.path.join(CNF_DIR, "n115_compact_slabs.cnf")
    with open(cnf_p, "w") as f:
        f.write(f"p cnf {vgen.top - 1} {len(cls)}\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")
    ts = time.perf_counter()
    res = subprocess.run(["/usr/bin/cadical", "-q", "-t", "10", cnf_p], capture_output=True, text=True)
    print(f"[CaDiCaL] n115_compact_slabs          : { {10:'SAT',20:'UNSAT',0:'TIMEOUT'}.get(res.returncode) } | vars={vgen.top-1} cls={len(cls)} | solve={time.perf_counter()-ts:.2f}s")

    # Now test N=112 Case III with 10-slab anchoring (3 reps) in CaDiCaL and CP-SAT!
    for ri, rp in enumerate(reps):
        run_cadical_112_case3(ri, rp, add_slabs=False, timeout_s=15)
        run_cpsat_112_case3(ri, rp, timeout_s=15)


if __name__ == "__main__":
    main()
