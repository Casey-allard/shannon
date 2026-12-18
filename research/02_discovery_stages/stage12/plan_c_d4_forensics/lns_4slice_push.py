#!/usr/bin/env python3
"""
Exact 3-slice and 4-slice (57% melted!) CaDiCaL LRAT LNS (N >= 109)
across extreme/diverse 108-orbits (|Stab|=2, max_band=31, cnt32=2, (14,18)),
verified independently via verify_lrat.py!
"""

import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product

sys.path.insert(0, "/home/callard/shannon/search/upper")
from verify_lrat import verify_lrat

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"
CNF_DIR = os.path.join(WORKDIR, "scratch_cnf")
os.makedirs(CNF_DIR, exist_ok=True)


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_nbr4():
    nbr = [set() for _ in range(2401)]
    for v in range(2401):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        for da, db, dc, dd in product((-1, 0, 1), repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if u != v:
                nbr[v].add(u)
    return nbr


NBR4 = build_nbr4()


class VarGen:
    def __init__(self, start=1):
        self.top = start

    def new_var(self):
        v = self.top
        self.top += 1
        return v


def add_totalizer(clauses, vgen, lits, max_u, need_lower=False):
    nodes = [[x] for x in lits]
    while len(nodes) > 1:
        nxt = []
        for i in range(0, len(nodes), 2):
            if i + 1 == len(nodes):
                nxt.append(nodes[i])
                continue
            A, B = nodes[i], nodes[i + 1]
            p, q = len(A), len(B)
            m = min(p + q, max_u)
            C = [vgen.new_var() for _ in range(m)]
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


def verify_witness_standalone(pts):
    if len(pts) < 109 or len(set(pts)) != len(pts):
        return False
    for i in range(len(pts)):
        u = pts[i]
        for j in range(i + 1, len(pts)):
            if pts[j] in NBR4[u]:
                return False
    return True


def run_one_lns(task):
    oid, stab, mb, c32, pts, ax, w_melt, tag, timeout_s = task
    divs = [343, 49, 7, 1]
    melt_set = set(w_melt)
    keep_pts = [v for v in pts if ((v // divs[ax]) % 7) not in melt_set]
    forb = set(keep_pts)
    for v in keep_pts:
        forb |= NBR4[v]
    free_pool = sorted(set(range(2401)) - forb)
    need_k = 109 - len(keep_pts)

    if len(free_pool) < need_k:
        return {"tag": tag, "oid": oid, "ax": ax, "melt": w_melt, "keep": len(keep_pts), "free": len(free_pool), "need": need_k, "status": "TRIV_UNSAT", "sec": 0.0, "lrat_ok": True}

    vgen = VarGen(1)
    vmap = {v: vgen.new_var() for v in free_pool}
    cls = []
    for i, u in enumerate(free_pool):
        for w in free_pool[i + 1 :]:
            if w in NBR4[u]:
                cls.append([-vmap[u], -vmap[w]])
    # Also add explicit 16-box cliques? Pairwise edges already exact!
    # Also add valid 2-slice bands <= 33 if melting >= 4 slices? Wait: pairwise edges alone are exact for alpha!
    # Wait: adding explicit totalizer on free_pool >= need_k:
    out = add_totalizer(cls, vgen, [vmap[v] for v in free_pool], need_k, need_lower=True)
    cls.append([out[need_k - 1]])

    cnf_p = os.path.join(CNF_DIR, f"lns_{tag}.cnf")
    lrat_p = os.path.join(CNF_DIR, f"lns_{tag}.lrat")
    with open(cnf_p, "w") as f:
        f.write(f"p cnf {vgen.top - 1} {len(cls)}\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")

    ts = time.perf_counter()
    res = subprocess.run(
        ["/usr/bin/cadical", "-q", "-t", str(timeout_s), "--lrat=true", "--binary=false", cnf_p, lrat_p],
        capture_output=True, text=True
    )
    dt = time.perf_counter() - ts
    st = {10: "SAT", 20: "UNSAT", 0: "TIMEOUT"}.get(res.returncode, f"RC={res.returncode}")

    lrat_ok = False
    if st == "UNSAT":
        ok_v, msg_v = verify_lrat(cnf_p, lrat_p)
        lrat_ok = bool(ok_v)
        assert lrat_ok, f"LRAT failed on {tag}: {msg_v}"
        # Clean up large .lrat/.cnf files after verification if > 2MB to keep scratch tidy? No, keep < 50MB fine!
    elif st == "SAT":
        # Parse witness!
        chosen = []
        for line in res.stdout.splitlines():
            if line.startswith("v "):
                for tok in line.split()[1:]:
                    val = int(tok)
                    if 0 < val <= len(free_pool):
                        chosen.append(free_pool[val - 1])
        full_pts = sorted(keep_pts + chosen)
        assert verify_witness_standalone(full_pts)
        with open(os.path.join(WORKDIR, f"witness_109_{tag}.txt"), "w") as fw:
            for v in full_pts:
                fw.write(f"{v}\n")

    return {
        "tag": tag, "oid": oid, "stab": stab, "mb": mb, "ax": ax,
        "melt": list(w_melt), "keep": len(keep_pts), "free": len(free_pool),
        "need": need_k, "status": st, "sec": round(dt, 3), "lrat_ok": lrat_ok
    }


def main():
    orbs_108 = []
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            parts = [int(x) for x in line.strip().split()]
            orbs_108.append((parts[0], parts[1], parts[2], parts[3], parts[4:]))

    # Pick 6 diverse extreme 108-orbits: 2 |Stab|=2, 2 max_band=31, 2 cnt32=2
    picks = []
    picks.extend([x for x in orbs_108 if x[1] == 2][:2])
    picks.extend([x for x in orbs_108 if x[2] == 31][:2])
    picks.extend([x for x in orbs_108 if x[3] == 2][:2])

    tasks = []
    for oid, stab, mb, c32, pts in picks:
        # 3-slice melts on axis 0 (w0=0,1,2 and w0=3,4,5) -> 12 tasks
        tasks.append((oid, stab, mb, c32, pts, 0, (0, 1, 2), f"3s_o{oid}_w012", 15))
        tasks.append((oid, stab, mb, c32, pts, 0, (3, 4, 5), f"3s_o{oid}_w345", 15))
        # 4-slice melts (57% of torus!) on axis 0 (w0=0,1,2,3) -> 6 tasks
        tasks.append((oid, stab, mb, c32, pts, 0, (0, 1, 2, 3), f"4s_o{oid}_w0123", 15))

    print(f"Launching {len(tasks)} exact 3-slice & 4-slice CaDiCaL LRAT LNS tasks on 8 workers...", flush=True)
    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as ex:
        results = list(ex.map(run_one_lns, tasks))
    dt = time.perf_counter() - t0
    for r in results:
        print(f"  {r['tag']:18s}: keep={r['keep']:2d} free={r['free']:3d} need={r['need']:2d} -> {r['status']:7s} ({r['sec']:5.2f}s) lrat_ok={r['lrat_ok']}")
    with open(os.path.join(WORKDIR, "lns_3_4slice_results.json"), "w") as f:
        json.dump({"wall_sec": round(dt, 2), "results": results}, f, indent=2)
    print(f"Done in {dt:.2f}s!")


if __name__ == "__main__":
    main()
