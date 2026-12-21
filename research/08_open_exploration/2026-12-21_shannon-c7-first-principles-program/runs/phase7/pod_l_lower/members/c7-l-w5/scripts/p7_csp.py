#!/usr/bin/env python3
"""Phase-7 exhaustive AC-3+MRV lift CSP for size-22 row-fibre patterns.

Collects size-22 patterns from the lead's known_union_all.json (90 canonical
reps), all phase-7 sibling outputs, and phase-6 enumeration sources.  Each
pattern m expands to a 22-vertex graph H_m; a lift is a homomorphism
H_m -> complement(Q).  Solver has no node cap (only records nodes/time).
If SAT: verify 231 pairs, lift to 1078 words in C7^6, save witness.
"""
import itertools, json, os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
B = (1, 2, 3)
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
PODL = os.path.join(ROOT, "runs/phase7/pod_l_lower/members")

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

def collect_patterns():
    pats = {}
    def add(v, src):
        if len(v) == 49 and all(isinstance(x, int) and 0 <= x <= 4 for x in v) and sum(v) == 22:
            pats.setdefault(tuple(v), src)
    # recursive walk of any JSON for candidate m vectors
    def walk(obj, src):
        if isinstance(obj, list):
            if len(obj) == 49 and all(isinstance(x, int) for x in obj):
                add(obj, src)
                return
            for it in obj:
                walk(it, src)
        elif isinstance(obj, dict):
            for k, val in obj.items():
                walk(val, src)
    def load_json(p, src):
        if not os.path.exists(p): return
        try:
            with open(p) as f: obj = json.load(f)
            walk(obj, src)
        except Exception as e:
            print("skip", p, e)
    # lead known union
    load_json(os.path.join(PODL, "c7-pod-l/outputs/known_union_all.json"), "lead_known_union_all")
    # all phase7 sibling outputs json/text
    for root, dirs, files in os.walk(os.path.join(ROOT, "runs/phase7/pod_l_lower/members")):
        if os.path.abspath(root).startswith(os.path.abspath(HERE)):
            continue
        for fn in files:
            p = os.path.join(root, fn)
            src = os.path.relpath(p, ROOT)
            if fn.endswith(".json"):
                load_json(p, src)
            elif fn.endswith(".txt") or fn.endswith(".log"):
                try:
                    with open(p) as f:
                        for line in f:
                            m = re.search(r"\[((?:\s*\d+\s*,){48}\s*\d+\s*)\]", line)
                            if m:
                                try:
                                    vec = json.loads("[" + m.group(1) + "]")
                                    add(vec, src)
                                except Exception:
                                    pass
                except Exception:
                    pass
    # phase6 sources (w1/w3/w5)
    phase6_paths = [
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w1/outputs/size22_orbits_m012.json"),
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w1/outputs/sample_orbits22.json"),
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w3/outputs/m22_enumerate.json"),
        os.path.join(ROOT, "runs/phase6/pod_l_lower/members/c7-l-w5/outputs/exhaustive_csp.json"),
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w5/outputs/orbits22.json"),
        os.path.join(ROOT, "runs/phase5/pod_l_lower/members/c7-l-w5/outputs/extra22_orbits.json"),
    ]
    for p in phase6_paths:
        load_json(p, os.path.relpath(p, ROOT))
    return pats

def solve_pattern(m, adjQ, bad, amask):
    rows = [i for i, x in enumerate(m) for _ in range(x)]
    n = len(rows)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if rows[i] == rows[j] or ((adjQ[rows[i]] >> rows[j]) & 1):
                adj[i].append(j); adj[j].append(i)
    full = (1 << 49) - 1
    dom0 = [full] * n
    fixv = max(range(n), key=lambda i: len(adj[i]))
    dom0[fixv] = 1
    nodes = [0]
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
        return None, nodes[0]
    def rec(dom):
        nodes[0] += 1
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
        return None
    return rec(dom0), nodes[0]

def main():
    os.makedirs(OUT, exist_ok=True)
    S, T, verts, idx, adjQ, diff, bad, amask = build()
    pats = collect_patterns()
    print("unique patterns", len(pats), flush=True)
    results = []
    found = None
    t_all = time.time()
    for m, src in pats.items():
        counts = {}
        for x in m:
            if x: counts[x] = counts.get(x, 0) + 1
        res, nodes = solve_pattern(m, adjQ, bad, amask)
        rec = {"source": src, "shape": counts, "result": "SAT" if res is not None else "UNSAT",
               "nodes": nodes}
        results.append(rec)
        if res is not None:
            rows = [i for i, x in enumerate(m) for _ in range(x)]
            pts = [(verts[rows[k]], verts[res[k]]) for k in range(len(rows))]
            found = (m, pts, rec)
            print("SAT pattern found!", flush=True)
            break
        if len(results) % 25 == 0:
            print("tested", len(results), "time", round(time.time() - t_all, 1), flush=True)
    print("tested", len(results), "found", found is not None, "time", round(time.time() - t_all, 1), flush=True)
    out = {"total_patterns": len(pats), "tested": len(results),
           "found": found is not None, "results": results,
           "result_hist": {}}
    for r in results:
        out["result_hist"][r["result"]] = out["result_hist"].get(r["result"], 0) + 1
        key = str(r["shape"])
        out.setdefault("shape_hist", {})
        out["shape_hist"][key] = out["shape_hist"].get(key, 0) + 1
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
    with open(os.path.join(OUT, "p7_csp.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("hist", out["result_hist"], "shapes", out.get("shape_hist"), flush=True)

if __name__ == "__main__":
    main()
