#!/usr/bin/env python3
"""Phase 9: search feasible size-22 patterns with a=#{twos}>=4 (SA + MILP),
and binary a=0 MILP with normalization u0=1,u1=0 and raw-orbit cuts.
Any new feasible pattern -> exhaustive lift CSP H_m->complement(Q); SAT -> verify/save 22-set.
"""
import itertools, json, os, random, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, vstack
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "outputs")
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "runs/phase7/pod_l_lower/members/c7-l-w5/scripts"))
import p7_csp
B = (1, 2, 3)

def main():
    os.makedirs(OUT, exist_ok=True)
    S, T, verts, idx, adjQ, diff, bad, amask = p7_csp.build()
    cliques = []
    def bk(R, P, X):
        if P == 0 and X == 0: cliques.append(R); return
        ux = P | X; bu = -1; bc = -1; t = ux
        while t:
            low = t & -t; u = low.bit_length() - 1; c = (P & adjQ[u]).bit_count()
            if c > bc: bc = c; bu = u
            t ^= low
        cand = P & ~adjQ[bu] if bu >= 0 else P
        while cand:
            low = cand & -cand; v = low.bit_length() - 1
            bk(R | low, P & adjQ[v], X & adjQ[v]); P &= ~low; X |= low; cand ^= low
    bk(0, (1 << 49) - 1, 0)
    NC = len(cliques)
    cl_vertices = []; cmask = [0] * 49
    for ci, R in enumerate(cliques):
        vs = []; t = R
        while t:
            low = t & -t; v = low.bit_length() - 1; vs.append(v); t ^= low
        cl_vertices.append(vs)
        for v in vs: cmask[v] |= 1 << ci
    # known raw images of canonical90
    with open(os.path.join(ROOT, "runs/phase8/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json")) as f:
        known90 = [tuple(x) for x in json.load(f)["reps"]]
    gl = [(a, b, c, d) for a in range(7) for b in range(7) for c in range(7)
          for d in range(7) if (a * d - b * c) % 7]
    stab = [M for M in gl if {((M[0]*x+M[1]*y) % 7, (M[2]*x+M[3]*y) % 7)
                              for x, y in S} == S]
    perms = []
    for M in stab:
        a, b, c, d = M
        for sx, sy in verts:
            perms.append([idx[((a*x+b*y+sx) % 7, (c*x+d*y+sy) % 7)] for x, y in verts])
    def enc(m):
        v = 0
        for x in m: v = v * 3 + x
        return v
    raw = set()
    for m in known90:
        for perm in perms:
            out = [0] * 49
            for i, x in enumerate(m):
                if x: out[perm[i]] = x
            raw.add(enc(out))
    print("raw", len(raw), flush=True)
    def new_pattern_check(m, source, found):
        if found[0] is not None: return
        # verify feasible
        if sum(m) != 22 or max(m) > 2: return
        for vs in cl_vertices:
            if sum(m[v] for v in vs) > 4: return
        isnew = enc(m) not in raw
        res, nodes = p7_csp.solve_pattern(m, ajQ if False else adjQ, bad, amask)
        shape = {}
        for x in m:
            if x: shape[x] = shape.get(x, 0) + 1
        rec = {"pattern": list(m), "source": source, "in_known_raw": not isnew,
               "shape": shape, "a_twos": m.count(2), "lift": "SAT" if res is not None else "UNSAT",
               "nodes": nodes}
        print("FEASIBLE PATTERN", {k: v for k, v in rec.items() if k != "pattern"}, flush=True)
        found[1].append(rec)
        if res is not None:
            found[0] = (m, res)
    # ---------- Part A: SA with a>=4 ----------
    rng = random.Random(20261227)
    def state(m):
        Ssum = [sum(m[v] for v in vs) for vs in cl_vertices]
        pen = sum(max(0, s - 4) for s in Ssum)
        A4 = 0; A5 = 0
        for ci, s in enumerate(Ssum):
            if s >= 4: A4 |= 1 << ci
            if s >= 5: A5 |= 1 << ci
        return Ssum, pen, A4, A5, list(m)
    def delta_move(Ssum, A4, A5, i, j):
        mi = cmask[i]; mj = cmask[j]; ci = mi & ~mj; cj = mj & ~mi
        return (cj & A4).bit_count() - (ci & A5).bit_count(), ci, cj
    def apply(m, Ssum, pen, A4, A5, i, j, ci, cj, delta):
        m[i] -= 1; m[j] += 1
        add4 = rem4 = add5 = rem5 = 0
        t = ci
        while t:
            low = t & -t; c = low.bit_length() - 1; s = Ssum[c]; Ssum[c] = s - 1
            if s >= 4 and s - 1 < 4: rem4 |= low
            if s >= 5 and s - 1 < 5: rem5 |= low
            t ^= low
        t = cj
        while t:
            low = t & -t; c = low.bit_length() - 1; s = Ssum[c]; Ssum[c] = s + 1
            if s < 4 and s + 1 >= 4: add4 |= low
            if s < 5 and s + 1 >= 5: add5 |= low
            t ^= low
        return m, Ssum, pen + delta, (A4 & ~rem4) | add4, (A5 & ~rem5) | add5
    def random_a_state(a):
        m = [0] * 49
        idxs = rng.sample(range(49), 22 - a)  # ones
        rest = [v for v in range(49) if v not in set(idxs)]
        twos = rng.sample(rest, a)
        for v in idxs: m[v] = 1
        for v in twos: m[v] = 2
        return m
    found = [None, []]
    tstart = time.time(); budget_sa = float(os.environ.get("SA_BUDGET", "20"))
    chains = steps = 0; best_pen = 10**9
    while time.time() - tstart < budget_sa and found[0] is None:
        chains += 1
        a0 = rng.choice([4, 5, 6, 7, 8, 9, 10])
        m = random_a_state(a0); source = f"sa_a{a0}"
        Ssum, pen, A4, A5, m = state(m)
        if pen == 0: new_pattern_check(m, source + "_init", found)
        T0 = 1.3; T1 = 0.03; nsteps = int(os.environ.get("CHAIN_STEPS", "2000"))
        for step in range(nsteps):
            if time.time() - tstart > budget_sa: break
            Temp = T0 * (T1 / T0) ** (step / max(1, nsteps - 1))
            nz = [v for v in range(49) if m[v] > 0]
            cap = [v for v in range(49) if m[v] < 2]
            i = rng.choice(nz); j = rng.choice(cap)
            if i == j: continue
            # check a>=4 after move
            newa = m.count(2)
            if m[i] == 2: newa -= 1
            if m[j] == 1: newa += 1
            if newa < 4: continue
            delta, ci, cj = delta_move(Ssum, A4, A5, i, j); steps += 1
            if delta <= 0 or rng.random() < (2.718281828 ** (-delta / Temp)):
                m, Ssum, pen, A4, A5 = apply(m, Ssum, pen, A4, A5, i, j, ci, cj, delta)
                best_pen = min(best_pen, pen)
                if pen == 0:
                    new_pattern_check(m, source, found)
                    if found[0] is not None: break
        if chains % 50 == 0:
            print("SA a>=4 chains", chains, "steps", steps, "best_pen", best_pen,
                  "feasible", len(found[1]), "time", round(time.time() - tstart, 1), flush=True)
    print("SA a>=4 done chains", chains, "steps", steps, "best_pen", best_pen,
          "feasible", len(found[1]), flush=True)
    # ---------- Part B: MILP a>=4 ----------
    rows_c = len(cliques)
    Acl = lil_matrix((rows_c, 49))
    for r, R in enumerate(cliques):
        t = R
        while t:
            low = t & -t; v = low.bit_length() - 1; Acl[r, v] = 1; t ^= low
    Acl = Acl.tocsr()
    # vars: y_i (twos), z_i (ones), 98 vars: m=2y+z
    # clique: Acl*(2y+z)<=4 ; sum(2y+z)=22 ; y+z<=1 ; sum y>=4
    def build_a4():
        C = []
        lb = []; ub = []
        # clique inequalities
        M = lil_matrix((rows_c + 49 + 1 + 1, 98))
        for r in range(rows_c):
            # need row entries; use Acl row
            pass
        A = lil_matrix((rows_c + 49 + 2, 98))
        row = 0
        Acl_csr = Acl.tocsr()
        for r in range(rows_c):
            start, end = Acl_csr.indptr[r], Acl_csr.indptr[r+1]
            for k in range(start, end):
                v = Acl_csr.indices[k]
                A[row, v] = 2.0; A[row, 49 + v] = 1.0
            row += 1
        for i in range(49):
            A[row, i] = 1.0; A[row, 49 + i] = 1.0; row += 1  # y+z<=1
        # sum 2y+z=22
        for i in range(49):
            A[row, i] = 2.0; A[row, 49 + i] = 1.0
        sumrow = row; row += 1
        # sum y>=4
        for i in range(49): A[row, i] = 1.0
        yrow = row; row += 1
        A = A.tocsr()
        return A, sumrow, yrow
    Aa, sumrow, yrow = build_a4()
    # constraints: clique rows <=4; y+z<=1; sum row =22; yrow >=4
    lb = np.full(rows_c + 49 + 2, -np.inf); ub = np.full(rows_c + 49 + 2, np.inf)
    ub[:rows_c] = 4.0
    ub[rows_c:rows_c+49] = 1.0
    lb[sumrow] = ub[sumrow] = 22.0
    lb[yrow] = 4.0
    from scipy.optimize import LinearConstraint
    lc = LinearConstraint(Aa, lb, ub)
    rngm = random.Random(20261228); t0 = time.time(); trials = 0; milp_patterns = []
    while time.time() - t0 < float(os.environ.get("MILP_A4_BUDGET", "15")) and len(milp_patterns) < 10:
        trials += 1
        obj = np.array([rngm.uniform(-1, 1) for _ in range(98)])
        res = milp(c=obj, integrality=np.ones(98), bounds=Bounds(0, 1),
                   constraints=lc, options={"time_limit": 3, "mip_rel_gap": 0.0, "disp": False})
        if res.x is not None:
            y = [int(round(res.x[i])) for i in range(49)]
            z = [int(round(res.x[49+i])) for i in range(49)]
            m = [2*y[i] + z[i] for i in range(49)]
            if sum(m) == 22 and m.count(2) >= 4:
                milp_patterns.append(m)
                new_pattern_check(m, "milp_a4", found)
                print("MILP a>=4 feasible pattern a=", m.count(2), "trial", trials, flush=True)
    print("MILP a>=4 trials", trials, "feasible patterns", len(milp_patterns), flush=True)
    # ---------- Part C: binary a=0 MILP with u0=1,u1=0 and raw cuts ----------
    # cuts for raw known images with bit0=1 and bit1=0
    cuts = []
    for code in raw:
        # decode base3 length49
        c = code; m = [0] * 49
        for i in range(48, -1, -1):
            m[i] = c % 3; c //= 3
        if m[0] == 1 and m[1] == 0:
            row = [i for i in range(49) if m[i] == 1]
            cuts.append(row)
    print("binary normalized cuts", len(cuts), flush=True)
    # build MILP rows: clique rows, sum=22, u0=1,u1=0, cuts
    nrows = rows_c + 1 + 2 + len(cuts)
    Ab = lil_matrix((nrows, 49))
    for r in range(rows_c):
        start, end = Acl.indptr[r], Acl.indptr[r+1]
        for k in range(start, end):
            Ab[r, Acl.indices[k]] = 1.0
    row = rows_c
    for i in range(49): Ab[row, i] = 1.0
    sumrow = row; row += 1
    Ab[row, 0] = 1.0; row += 1
    Ab[row, 1] = 1.0; row += 1
    for cut in cuts:
        for i in cut: Ab[row, i] = 1.0
        row += 1
    Ab = Ab.tocsr()
    lb_b = np.full(nrows, -np.inf); ub_b = np.full(nrows, np.inf)
    ub_b[:rows_c] = 4.0
    lb_b[sumrow] = ub_b[sumrow] = 22.0
    lb_b[sumrow+1] = ub_b[sumrow+1] = 1.0
    lb_b[sumrow+2] = ub_b[sumrow+2] = 0.0
    for j, cut in enumerate(cuts):
        ub_b[sumrow+3+j] = len(cut) - 1
    lc_b = LinearConstraint(Ab, lb_b, ub_b)
    rngb = random.Random(20261229); t0 = time.time(); bin_trials = 0; bin_sol = []
    while time.time() - t0 < float(os.environ.get("BIN_BUDGET", "18")) and len(bin_sol) < 3:
        bin_trials += 1
        obj = np.array([rngb.uniform(-1, 1) for _ in range(49)])
        res = milp(c=obj, integrality=np.ones(49), bounds=Bounds(0, 1), constraints=lc_b,
                   options={"time_limit": 6, "mip_rel_gap": 0.0, "disp": False})
        print("binary MILP trial", bin_trials, "status", res.status, res.message, flush=True)
        if res.x is not None:
            m = [int(round(x)) for x in res.x]
            if sum(m) == 22:
                bin_sol.append(m)
                new_pattern_check(m, "binary_normalized_milp", found)
                print("binary MILP feasible solution found", flush=True)
    out = {"raw_images": len(raw), "sa_a4": {"chains": chains, "steps": steps, "best_pen": best_pen},
           "milp_a4_trials": trials, "milp_a4_patterns": len(milp_patterns),
           "binary_cuts": len(cuts), "binary_trials": bin_trials, "binary_solutions": len(bin_sol),
           "feasible_records": found[1], "found_sat": found[0] is not None,
           "found_sat_pattern": None if found[0] is None else list(found[0][0])}
    if found[0] is not None:
        m, res = found[0]
        rows = [i for i, x in enumerate(m) for _ in range(x)]
        pts = [(verts[rows[k]], verts[res[k]]) for k in range(22)]
        ok = True
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                d1 = ((pts[i][0][0] - pts[j][0][0]) % 7, (pts[i][0][1] - pts[j][0][1]) % 7)
                d2 = ((pts[i][1][0] - pts[j][1][0]) % 7, (pts[i][1][1] - pts[j][1][1]) % 7)
                if d1 in T and d2 in T: ok = False; break
            if not ok: break
        idxpts = [idx[a] * 49 + idx[b] for a, b in pts]
        out.update({"found_size": 22, "verified_independent": ok,
                    "points": [[list(a), list(b)] for a, b in pts], "indices_Q2": idxpts})
        with open(os.path.join(OUT, "q2_22_witness.json"), "w") as f: json.dump(out, f, indent=2)
        with open(os.path.join(OUT, "q2_22_witness.txt"), "w") as f:
            for k in idxpts: f.write(f"{k}\n")
        print("FOUND 22-set verified", ok, flush=True)
    with open(os.path.join(OUT, "p9_search.json"), "w") as f: json.dump(out, f, indent=2)
    print("DONE", {k: v for k, v in out.items() if k not in ("points", "indices_Q2", "feasible_records")}, flush=True)

if __name__ == "__main__":
    main()
