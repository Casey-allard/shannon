#!/usr/bin/env python3
"""Penalty local search / simulated annealing over row-fibre patterns m in {0,1,2}^49 sum22.

Penalty = sum over 1379 maximal cliques C of max(0, sum_{x in C} m_x - 4).
Moves transfer one unit i->j (m_i>0, m_j<2).  Delta computed with Python
int bitsets over cliques (A4,A5 masks).  Starts from known feasible patterns
(perturbed) or random; whenever penalty==0 checks membership in the raw
Aut(Q)-orbit images of all known patterns; new pattern -> exhaustive lift CSP
(expanded H_m -> complement(Q) AC-3+MRV); SAT -> verify/save witness.
Outputs: outputs/escape_search.json, new_patterns.json, witness if SAT.
"""
import itertools, json, os, random, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
B = (1, 2, 3)
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
P7SCRIPTS = os.path.join(ROOT, "runs/phase7/pod_l_lower/members/c7-l-w5/scripts")
sys.path.insert(0, P7SCRIPTS)
import p7_csp

def main():
    os.makedirs(OUT, exist_ok=True)
    S, T, verts, idx, adjQ, diff, bad, amask = p7_csp.build()
    # maximal cliques
    cliques = []
    def bk(R, P, X):
        if P == 0 and X == 0:
            cliques.append(R); return
        ux = P | X; bu = -1; bc = -1; t = ux
        while t:
            low = t & -t; u = low.bit_length() - 1
            c = (P & adjQ[u]).bit_count()
            if c > bc: bc = c; bu = u
            t ^= low
        cand = P & ~adjQ[bu] if bu >= 0 else P
        while cand:
            low = cand & -cand; v = low.bit_length() - 1
            bk(R | low, P & adjQ[v], X & adjQ[v])
            P &= ~low; X |= low; cand ^= low
    bk(0, (1 << 49) - 1, 0)
    NC = len(cliques)
    print("cliques", NC, flush=True)
    cl_vertices = []
    cmask = [0] * 49
    for ci, R in enumerate(cliques):
        vs = []; t = R
        while t:
            low = t & -t; v = low.bit_length() - 1; vs.append(v); t ^= low
        cl_vertices.append(vs)
        for v in vs:
            cmask[v] |= 1 << ci
    # known patterns (171 from phase7 loader) and raw orbit images
    known = p7_csp.collect_patterns()
    known_list = [list(m) for m in known.keys()]
    # Aut(Q) perms
    gl = [(a, b, c, d) for a in range(7) for b in range(7) for c in range(7)
          for d in range(7) if (a * d - b * c) % 7]
    stab = [M for M in gl if {((M[0]*x+M[1]*y)%7, (M[2]*x+M[3]*y)%7)
                              for x, y in S} == S]
    perms = []
    for M in stab:
        a, b, c, d = M
        for sx, sy in verts:
            perm = []
            for x, y in verts:
                x2 = (a*x + b*y + sx) % 7; y2 = (c*x + d*y + sy) % 7
                perm.append(idx[(x2, y2)])
            perms.append(perm)
    print("known patterns", len(known_list), "perms", len(perms), flush=True)
    def enc(m):
        # base-3 code, values 0..2
        v = 0
        for x in m:
            v = v * 3 + x
        return v
    known_raw = set()
    t0 = time.time()
    for m in known_list:
        for perm in perms:
            out = [0] * 49
            for i, x in enumerate(m):
                if x:
                    out[perm[i]] = x
            known_raw.add(enc(out))
    print("known raw images", len(known_raw), "build time", round(time.time() - t0, 1), flush=True)
    # penalty machinery
    def init_state(m):
        Ssum = [sum(m[v] for v in vs) for vs in cl_vertices]
        pen = sum(max(0, s - 4) for s in Ssum)
        A4 = 0; A5 = 0
        for ci, s in enumerate(Ssum):
            if s >= 4: A4 |= 1 << ci
            if s >= 5: A5 |= 1 << ci
        return Ssum, pen, A4, A5, list(m)
    def delta_move(m, Ssum, A4, A5, i, j):
        mi = cmask[i]; mj = cmask[j]
        ci = mi & ~mj
        cj = mj & ~mi
        a = (ci & A5).bit_count()
        b = (cj & A4).bit_count()
        return b - a, ci, cj
    def apply_move(m, Ssum, pen, A4, A5, i, j, ci, cj, delta):
        m[i] -= 1; m[j] += 1
        add4 = 0; rem4 = 0; add5 = 0; rem5 = 0
        t = ci
        while t:
            low = t & -t; c = low.bit_length() - 1
            s = Ssum[c]; Ssum[c] = s - 1
            if s >= 4 and s - 1 < 4: rem4 |= low
            if s >= 5 and s - 1 < 5: rem5 |= low
            t ^= low
        t = cj
        while t:
            low = t & -t; c = low.bit_length() - 1
            s = Ssum[c]; Ssum[c] = s + 1
            if s < 4 and s + 1 >= 4: add4 |= low
            if s < 5 and s + 1 >= 5: add5 |= low
            t ^= low
        A4 = (A4 & ~rem4) | add4
        A5 = (A5 & ~rem5) | add5
        pen += delta
        return m, Ssum, pen, A4, A5
    def random_pattern(rng):
        m = [0] * 49
        placed = 0
        while placed < 22:
            v = rng.randrange(49)
            if m[v] < 2:
                m[v] += 1; placed += 1
        return m
    def check_pattern(m, rng, source):
        if sum(m) != 22 or max(m) > 2:
            return None
        # verify all clique sums <=4
        for vs in cl_vertices:
            if sum(m[v] for v in vs) > 4:
                return None
        if enc(m) in known_raw:
            return None
        # NEW feasible pattern: run exhaustive lift CSP
        res, nodes = p7_csp.solve_pattern(m, adjQ, bad, amask)
        rec = {"pattern": list(m), "source": source, "result": "SAT" if res is not None else "UNSAT", "nodes": nodes}
        print("NEW FEASIBLE PATTERN", rec, flush=True)
        return (rec, res)
    rng = random.Random(20261226)
    budget = float(os.environ.get("SA_BUDGET", "45"))
    tstart = time.time()
    best_pen = 10**9
    chains = 0
    steps_total = 0
    new_patterns = []
    found_sat = None
    while time.time() - tstart < budget and found_sat is None:
        chains += 1
        mode = rng.random()
        if mode < 0.75 and known_list:
            m = list(rng.choice(known_list))
            # perturb with k random unit moves (may create penalty)
            for _ in range(rng.choice([1, 2, 3, 4, 5, 6])):
                i = rng.choice([v for v in range(49) if m[v] > 0])
                j = rng.choice([v for v in range(49) if m[v] < 2 and v != i])
                m[i] -= 1; m[j] += 1
            source = "perturbed_known"
        else:
            m = random_pattern(rng)
            source = "random_start"
        Ssum, pen, A4, A5, m = init_state(m)
        if pen == 0:
            r = check_pattern(m, rng, source + "_init")
            if r is not None:
                rec, res = r; new_patterns.append(rec)
                if res is not None:
                    found_sat = (m, res, rec); break
        T0 = 1.2; T1 = 0.03
        nsteps = int(os.environ.get("CHAIN_STEPS", "2500"))
        for step in range(nsteps):
            T = T0 * (T1 / T0) ** (step / max(1, nsteps - 1))
            # random unit move
            nz = [v for v in range(49) if m[v] > 0]
            cap = [v for v in range(49) if m[v] < 2]
            if not nz or not cap: break
            i = rng.choice(nz); j = rng.choice(cap)
            if i == j: continue
            delta, ci, cj = delta_move(m, Ssum, A4, A5, i, j)
            steps_total += 1
            if delta <= 0 or rng.random() < (2.718281828 ** (-delta / T)):
                m, Ssum, pen, A4, A5 = apply_move(m, Ssum, pen, A4, A5, i, j, ci, cj, delta)
                if pen < best_pen: best_pen = pen
                if pen == 0:
                    r = check_pattern(m, rng, source)
                    if r is not None:
                        rec, res = r; new_patterns.append(rec)
                        print("new feasible found in chain", chains, "step", step, rec, flush=True)
                        if res is not None:
                            found_sat = (m, res, rec); break
            if time.time() - tstart > budget:
                break
        if chains % 20 == 0:
            print("chains", chains, "steps", steps_total, "best_pen", best_pen,
                  "new", len(new_patterns), "time", round(time.time() - tstart, 1), flush=True)
    out = {"chains": chains, "steps": steps_total, "best_penalty": best_pen,
           "known_patterns": len(known_list), "known_raw_images": len(known_raw),
           "new_feasible_patterns": new_patterns,
           "found_sat": found_sat is not None,
           "elapsed_s": round(time.time() - tstart, 1)}
    if found_sat is not None:
        m, res, rec = found_sat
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
                    "pattern": list(m), "points": [[list(a), list(b)] for a, b in pts],
                    "indices_Q2": idxpts})
        with open(os.path.join(OUT, "q2_22_witness.json"), "w") as f: json.dump(out, f, indent=2)
        with open(os.path.join(OUT, "q2_22_witness.txt"), "w") as f:
            for k in idxpts: f.write(f"{k}\n")
        print("FOUND 22-set verified", ok, flush=True)
    with open(os.path.join(OUT, "escape_search.json"), "w") as f: json.dump(out, f, indent=2)
    with open(os.path.join(OUT, "new_patterns.json"), "w") as f: json.dump(new_patterns, f, indent=2)
    print("DONE", {k: v for k, v in out.items() if k not in ("points", "indices_Q2")}, flush=True)

if __name__ == "__main__":
    main()
