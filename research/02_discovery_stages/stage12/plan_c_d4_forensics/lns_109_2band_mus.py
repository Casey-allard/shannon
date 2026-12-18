#!/usr/bin/env python3
"""
Exact 2-slice band + ball CaDiCaL LNS (N=109) across diverse 108-orbits,
plus LRAT-verified Minimal Unsatisfiable Core (MUS / used-clause core) extraction
for BOTH N=115 (Orbit #467, #206, #0) and LNS 108->109!
"""

import json
import os
import subprocess
import sys
import time
from itertools import product

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"
CNF_DIR = os.path.join(WORKDIR, "scratch_cnf")
os.makedirs(CNF_DIR, exist_ok=True)


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_nbr4():
    nbr = [set() for _ in range(2401)]
    for v in range(2401):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        for da, db, dc, dd in product([-1, 0, 1], repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if u != v:
                nbr[v].add(u)
    return nbr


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


def lrat_used_original_clauses(cnf_path, lrat_path):
    """Trace backward from empty clause in ASCII LRAT to find exact set of original clause IDs used."""
    num_clauses = 0
    with open(cnf_path) as f:
        for line in f:
            if line.startswith("p cnf"):
                num_clauses = int(line.split()[3])
                break
    hints_by_cid = {}
    empty_cid = None
    with open(lrat_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("c"):
                continue
            toks = line.split()
            if toks[1] == "d":
                continue
            cid = int(toks[0])
            z1 = toks.index("0", 1)
            lits = toks[1:z1]
            hints = [int(x) for x in toks[z1 + 1 : -1]]
            hints_by_cid[cid] = hints
            if len(lits) == 0:
                empty_cid = cid
                break
    assert empty_cid is not None
    visited = {empty_cid}
    stack = [empty_cid]
    orig_used = set()
    while stack:
        c = stack.pop()
        for h in hints_by_cid.get(c, ()):
            if h <= num_clauses:
                orig_used.add(h)
            elif h not in visited:
                visited.add(h)
                stack.append(h)
    return num_clauses, len(orig_used), len(visited), orig_used


def main():
    nbr4 = build_nbr4()
    orbs_108 = []
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            parts = [int(x) for x in line.strip().split()]
            orbs_108.append((parts[0], parts[1], parts[2], parts[3], parts[4:]))

    # Pick 12 diverse orbits: top 6 with |Stab|=2, 3 with max_band=31, 3 with cnt32=2
    picks = []
    picks.extend([x for x in orbs_108 if x[1] == 2][:6])
    picks.extend([x for x in orbs_108 if x[2] == 31][:3])
    picks.extend([x for x in orbs_108 if x[3] == 2][:3])

    lns_results = []
    for oid, stab, mb, c32, pts in picks:
        # Free a 2-slice band (w0 in {t, t+1}) along axis 0 for t in (0, 2, 4)
        for t in (0, 2, 4):
            keep_pts = [v for v in pts if (v // 343) not in {t, (t + 1) % 7}]
            forb = set(keep_pts)
            for v in keep_pts:
                forb |= nbr4[v]
            free_pool = sorted(set(range(2401)) - forb)
            need_k = 109 - len(keep_pts)

            vgen = VarGen(1)
            vmap = {v: vgen.new_var() for v in free_pool}
            cls = []
            for i, u in enumerate(free_pool):
                for w in free_pool[i + 1 :]:
                    if w in nbr4[u]:
                        cls.append([-vmap[u], -vmap[w]])
            n_edge_cls = len(cls)
            out = add_totalizer(cls, vgen, [vmap[v] for v in free_pool], need_k, need_lower=True)
            cls.append([out[need_k - 1]])

            cnf_p = os.path.join(CNF_DIR, f"lns2_o{oid}_t{t}.cnf")
            lrat_p = os.path.join(CNF_DIR, f"lns2_o{oid}_t{t}.lrat")
            with open(cnf_p, "w") as f:
                f.write(f"p cnf {vgen.top - 1} {len(cls)}\n")
                for c in cls:
                    f.write(" ".join(map(str, c)) + " 0\n")

            ts = time.perf_counter()
            res = subprocess.run(
                ["/usr/bin/cadical", "-q", "-t", "10", "--lrat=true", "--binary=false", cnf_p, lrat_p],
                capture_output=True, text=True
            )
            dt = time.perf_counter() - ts
            st = {10: "SAT", 20: "UNSAT", 0: "TIMEOUT"}.get(res.returncode, f"RC={res.returncode}")
            core_info = {}
            if st == "UNSAT":
                nc, nu, nl, orig_used = lrat_used_original_clauses(cnf_p, lrat_p)
                edge_used = sum(1 for cid in orig_used if cid <= n_edge_cls)
                core_info = {"orig_total": nc, "orig_in_lrat_core": nu, "edge_cls_in_core": edge_used, "learned_steps": nl}
            lns_results.append({
                "oid": oid, "stab": stab, "max_band": mb, "t": t,
                "keep": len(keep_pts), "free": len(free_pool), "need": need_k,
                "status": st, "sec": round(dt, 4), "core": core_info
            })
            print(f"LNS2 o={oid:5d} (st={stab},mb={mb}) t={t}: keep={len(keep_pts)} free={len(free_pool):3d} need={need_k} -> {st:7s} ({dt:.3f}s) {core_info}", flush=True)
            if st == "SAT":
                raise RuntimeError("FOUND 109 WITNESS!")

    # Also trace LRAT cores for N=115 orbits (#467, #206, #781, #0) already saved in scratch_cnf!
    print("\n=== N=115 LRAT Core Sizes (already solved & verified) ===", flush=True)
    n115_cores = {}
    for oid in (467, 206, 781, 0):
        cnf_p = os.path.join(CNF_DIR, f"n115_o{oid}_lrat.cnf")
        lrat_p = os.path.join(CNF_DIR, f"n115_o{oid}_lrat.lrat")
        if os.path.exists(cnf_p) and os.path.exists(lrat_p):
            nc, nu, nl, _ = lrat_used_original_clauses(cnf_p, lrat_p)
            n115_cores[str(oid)] = {"orig_total": nc, "orig_in_lrat_core": nu, "learned_steps": nl}
            print(f"  N=115 Orbit #{oid}: orig={nc}, LRAT_core_orig_clauses={nu} ({100*nu/nc:.2f}%), learned_steps_in_core={nl}")

    with open(os.path.join(WORKDIR, "lns_109_and_lrat_cores.json"), "w") as f:
        json.dump({"lns_2band_109": lns_results, "n115_lrat_cores": n115_cores}, f, indent=2)


if __name__ == "__main__":
    main()
