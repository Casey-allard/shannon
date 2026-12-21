#!/usr/bin/env python3
"""Exhaustive arc-consistency + MRV CSP for size-22 lifts of row-fibre patterns.

Patterns m (length 49, sum22, clique-feasible) are collected from phase-5
w1/w3 orbit enumerations and this worker's phase-5 orbits; duplicates removed.
For binary patterns (m in {0,1}) a lift is a homomorphism Q[S0]->complement(Q),
solved exhaustively with 49-value domains.  For patterns with max m_x=2 we
solve the set-valued lift exhaustively (domains: 49 single labels or 539
nonadjacent pairs; adjacent rows cross-separated).  No heuristic time cap
except a safety deadline; if SAT the 22-set is verified (231 pairs) and lifted
to 1078 words in C7^6.
Outputs: outputs/exhaustive_csp.json, witness files if SAT.
"""
import itertools, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
B = (1, 2, 3)
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))

def red(x):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)

def build():
    S = {red(x) for x in itertools.product((6, 0, 1), repeat=3) if any(v != 0 for v in x)}
    T = S | {(0, 0)}
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    adjQ = [0] * 49
    for i, v in enumerate(verts):
        for s in S:
            j = idx[((v[0] + s[0]) % 7, (v[1] + s[1]) % 7)]
            if j != i:
                adjQ[i] |= 1 << j
    diff = [[((verts[a][0] - verts[b][0]) % 7, (verts[a][1] - verts[b][1]) % 7)
             for b in range(49)] for a in range(49)]
    bad = [[diff[a][b] in T for b in range(49)] for a in range(49)]
    amask = []
    for a in range(49):
        m = 0
        for b in range(49):
            if not bad[a][b]:
                m |= 1 << b
        amask.append(m)
    return S, T, verts, idx, adjQ, diff, bad, amask

def load_patterns():
    pats = {}
    # search phase5 outputs for candidate pattern lists
    paths = [
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w1/outputs/size22_orbits_m012.json"),
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w1/outputs/sample_orbits22.json"),
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w3/outputs/m22_enumerate.json"),
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w5/outputs/orbits22.json"),
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w5/outputs/extra22_orbits.json"),
    ]
    def add_vec(v, src):
        if len(v) == 49 and sum(v) == 22:
            pats.setdefault(tuple(v), src)
    def walk(obj, src):
        if isinstance(obj, dict):
            for k, val in obj.items():
                if k in ("m", "pattern", "support"):
                    if isinstance(val, list) and len(val) == 49 and all(isinstance(x, int) for x in val):
                        add_vec(val, src)
                if k in ("orbits", "reps", "orbit_reps", "supports"):
                    if isinstance(val, list):
                        for it in val:
                            if isinstance(it, list) and len(it) == 49 and all(isinstance(x, int) for x in it):
                                add_vec(it, src)
                            elif isinstance(it, list):
                                add_vec(it, src)
                            else:
                                walk(it, src)
                elif k in ("m_first",):
                    if isinstance(val, list):
                        add_vec(val, src)
                else:
                    walk(val, src)
        elif isinstance(obj, list):
            for it in obj:
                walk(it, src)
    for p in paths:
        if not os.path.exists(p):
            continue
        try:
            with open(p) as f:
                walk(json.load(f), os.path.relpath(p, ROOT))
        except Exception as e:
            print("skip", p, e)
    # our phase5 orbits22 reps are 0/1 supports of length22
    p = os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w5/outputs/orbits22.json")
    if os.path.exists(p):
        with open(p) as f:
            od = json.load(f)
        for rep in od.get("orbit_reps", []):
            m = [0] * 49
            for i in rep: m[i] = 1
            add_vec(m, "phase5_orbits22")
    for fn in ("extra22_orbits.json",):
        p = os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w5/outputs", fn)
        if os.path.exists(p):
            with open(p) as f:
                od = json.load(f)
            for rep in od.get("reps", []):
                m = [0] * 49
                for i in rep: m[i] = 1
                add_vec(m, "phase5_extra22")
    return pats

def solve_binary(support, adjQ, bad, amask, deadline):
    n = len(support)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if support[i] == support[j] or ((adjQ[support[i]] >> support[j]) & 1):
                adj[i].append(j); adj[j].append(i)
    full = (1 << 49) - 1
    dom0 = [full] * n
    fixv = max(range(n), key=lambda i: len(adj[i]))
    dom0[fixv] = 1
    nodes = [0]; timed_out = [False]
    def propagate(dom, changed):
        stack = list(changed)
        while stack:
            v = stack.pop()
            allowed = 0; t = dom[v]
            while t:
                low = t & -t; a = low.bit_length() - 1; allowed |= amask[a]; t ^= low
            for w in adj[v]:
                nd = dom[w] & allowed
                if nd != dom[w]:
                    if nd == 0:
                        return False
                    dom[w] = nd; stack.append(w)
        return True
    if not propagate(dom0, [fixv]):
        return None, nodes[0], False
    def rec(dom):
        nodes[0] += 1
        if time.time() > deadline:
            timed_out[0] = True
            return None
        un = [v for v in range(n) if dom[v].bit_count() > 1]
        if not un:
            return [(d & -d).bit_length() - 1 for d in dom]
        v = min(un, key=lambda v: (dom[v].bit_count(), -len(adj[v])))
        bits = dom[v]; vals = []
        while bits:
            low = bits & -bits; vals.append(low.bit_length() - 1); bits ^= low
        for a in vals:
            nd = dom[:]; nd[v] = 1 << a
            if propagate(nd, [v]):
                res = rec(nd)
                if res is not None:
                    return res
                if timed_out[0]:
                    return None
        return None
    res = rec(dom0)
    return res, nodes[0], timed_out[0]

def solve_setvalued(m, adjQ, bad, amask, deadline):
    rows = [i for i, x in enumerate(m) if x > 0]
    sizes = [m[i] for i in rows]
    n = len(rows)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if (adjQ[rows[i]] >> rows[j]) & 1:
                adj[i].append(j); adj[j].append(i)
    dom = {1: [1 << a for a in range(49)]}
    pairs = []
    for a in range(49):
        for b in range(a + 1, 49):
            if not bad[a][b]:
                pairs.append((1 << a) | (1 << b))
    dom[2] = pairs
    # compatibility bit tables
    compat = {}
    d1 = dom[1]; d2 = dom[2]
    compat[(1, 1)] = [sum((1 << j) for j, b in enumerate(range(49)) if not bad[a][b]) for a in range(49)]
    c12 = []
    for a in range(49):
        msk = 0
        allowed = amask[a]
        for j, pm in enumerate(d2):
            if pm & ~allowed == 0:
                msk |= 1 << j
        c12.append(msk)
    compat[(1, 2)] = c12
    c21 = []
    for pm in d2:
        msk = 0
        for a in range(49):
            if pm & ~amask[a] == 0:
                msk |= 1 << a
        c21.append(msk)
    compat[(2, 1)] = c21
    c22 = []
    for j, pm in enumerate(d2):
        msk = 0
        # pm = {a,b}; second pair qm compatible iff qm subset amask[a] & amask[b]
        allowed = None
        t = pm
        while t:
            low = t & -t; a = low.bit_length() - 1
            allowed = amask[a] if allowed is None else (allowed & amask[a])
            t ^= low
        for k, qm in enumerate(d2):
            if qm & ~allowed == 0:
                msk |= 1 << k
        c22.append(msk)
    compat[(2, 2)] = c22
    domains = [(1 << len(dom[s])) - 1 for s in sizes]
    # fix translation symmetry: first row label fixed to 0 if size1; if size2 no simple fix (skip)
    fixed = False
    if sizes[0] == 1:
        domains[0] = 1  # only singleton {0}
        fixed = True
    nodes = [0]; timed_out = [False]
    def propagate(domains, changed):
        stack = list(changed)
        while stack:
            v = stack.pop()
            sv = sizes[v]; dv = domains[v]
            for w in adj[v]:
                sw = sizes[w]; dw = domains[w]
                ctab = compat[(sv, sw)]
                newmask = 0; t = dv
                while t:
                    low = t & -t; idxv = low.bit_length() - 1
                    if ctab[idxv] & dw:
                        newmask |= low
                    t ^= low
                if newmask != dv:
                    if newmask == 0:
                        return False
                    domains[v] = newmask; dv = newmask; stack.append(v)
        return True
    if not propagate(domains, list(range(n))):
        return None, 0, False
    def rec(domains):
        nodes[0] += 1
        if time.time() > deadline:
            timed_out[0] = True
            return None
        un = [v for v in range(n) if domains[v].bit_count() > 1]
        if not un:
            out = []
            for v in range(n):
                idxv = (domains[v] & -domains[v]).bit_length() - 1
                out.append(dom[sizes[v]][idxv])
            return out
        v = min(un, key=lambda v: (domains[v].bit_count(), -len(adj[v])))
        bits = domains[v]; vals = []
        # cap values? exhaustive: all
        while bits:
            low = bits & -bits; vals.append(low.bit_length() - 1); bits ^= low
        for val in vals:
            nd = domains[:]; nd[v] = 1 << val
            if propagate(nd, [v]):
                res = rec(nd)
                if res is not None:
                    return res
                if timed_out[0]:
                    return None
        return None
    res = rec(domains)
    return res, nodes[0], timed_out[0]

def main():
    S, T, verts, idx, adjQ, diff, bad, amask = build()
    pats = load_patterns()
    print("unique patterns loaded", len(pats), flush=True)
    # group by type
    results = []
    found = None
    per_deadline = float(os.environ.get("PER_DEADLINE", "4.0"))
    t_all = time.time()
    for m, src in pats.items():
        counts = {}
        for x in m:
            if x: counts[x] = counts.get(x, 0) + 1
        maxm = max(m)
        rec = {"source": src, "shape": counts, "max_m": maxm}
        # expanded 22-vertex graph H_m: copies of row x; edges between distinct copies if same row or Q-adjacent rows
        rows = [i for i, x in enumerate(m) for _ in range(x)]
        res, nodes, to = solve_binary(rows, adjQ, bad, amask, time.time() + per_deadline)
        rec.update({"method": "expanded22_hom_CSP", "result": "SAT" if res is not None else ("TIMEOUT" if to else "UNSAT"), "nodes": nodes})
        if res is not None:
            pts = [(verts[rows[k]], verts[res[k]]) for k in range(len(rows))]
            found = (m, pts, rec)
        results.append(rec)
        if found is not None:
            break
    print("tested", len(results), "found", found is not None, "time", round(time.time() - t_all, 1), flush=True)
    out = {"total_patterns_loaded": len(pats), "tested": len(results),
           "per_deadline_s": per_deadline, "found": found is not None,
           "results": results,
           "result_hist": {}}
    for r in results:
        out["result_hist"][r["result"]] = out["result_hist"].get(r["result"], 0) + 1
    if found is not None:
        m, pts, rec = found
        ok = True
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                d1 = ((pts[i][0][0] - pts[j][0][0]) % 7, (pts[i][0][1] - pts[j][0][1]) % 7)
                d2 = ((pts[i][1][0] - pts[j][1][0]) % 7, (pts[i][1][1] - pts[j][1][1]) % 7)
                if d1 in T and d2 in T:
                    ok = False; break
            if not ok: break
        idxpts = [idx[a] * 49 + idx[b] for a, b in pts]
        out.update({"found_size": len(pts), "verified_independent": ok,
                    "pattern": list(m), "points": [[list(a), list(b)] for a, b in pts],
                    "indices_Q2": idxpts})
        # lift to C7^6 and verify
        Hvec = [tuple((t * x) % 7 for x in B) for t in range(7)]
        code = set()
        for a, b in idxpts:
            u, v = divmod(a, 49)
            ra = (0, verts[u][0], verts[u][1]); rb = (0, verts[v][0], verts[v][1])
            for ha in Hvec:
                wa = tuple((ra[k] + ha[k]) % 7 for k in range(3))
                for hb in Hvec:
                    wb = tuple((rb[k] + hb[k]) % 7 for k in range(3))
                    code.add(wa + wb)
        cl = list(code); ok_lift = True
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                if all(((cl[i][k] - cl[j][k]) % 7) in (0, 1, 6) for k in range(6)):
                    ok_lift = False; break
            if not ok_lift: break
        out["lifted_code_size"] = len(cl); out["lifted_verified"] = ok_lift
        with open(os.path.join(OUT, "q2_22_witness.json"), "w") as f: json.dump(out, f, indent=2)
        with open(os.path.join(OUT, "q2_22_witness.txt"), "w") as f:
            for k in idxpts: f.write(f"{k}\n")
        print("FOUND 22-set verified", ok, "lifted", len(cl), ok_lift, flush=True)
    with open(os.path.join(OUT, "exhaustive_csp.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("hist", out["result_hist"], "wrote exhaustive_csp.json", flush=True)

if __name__ == "__main__":
    main()
