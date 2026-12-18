#!/usr/bin/env python3
"""
Test N=112 Case III ((16^7)^4) in CaDiCaL WITH full tubes (<=3) + slabs (<=10) + L_{0,0}=rep(k),
and ALSO test N=109..112 CaDiCaL LNS around extreme 108-packings + extract minimal UNSAT core stats!
"""

import json
import os
import subprocess
import time
from itertools import product

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"
CNF_DIR = os.path.join(WORKDIR, "scratch_cnf")
os.makedirs(CNF_DIR, exist_ok=True)


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_edges():
    edges = []
    for v in range(2401):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        for da, db, dc, dd in product([-1, 0, 1], repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if v < u:
                edges.append((v, u))
    return edges


EDGES = build_edges()


class VarGen:
    def __init__(self, start=2402):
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


def enumerate_c7sq_10_reps():
    nbr = [0] * 49
    for r in range(7):
        for c in range(7):
            m = 0
            for dr in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    m |= 1 << (((r + dr) % 7) * 7 + ((c + dc) % 7))
            nbr[r * 7 + c] = m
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
    aut2 = []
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
                        aut2.append(mp)
    canons = {}
    for mask in all_10:
        pts = [v for v in range(49) if (mask >> v) & 1]
        best = min(sum(1 << mp[v] for v in pts) for mp in aut2)
        canons[best] = canons.get(best, 0) + 1
    return [[v for v in range(49) if (r >> v) & 1] for r in sorted(canons.keys())]


def test_112_case3_with_tubes_slabs(rep_idx, rep_pts, timeout_s=20):
    vgen = VarGen(2402)
    clauses = []
    rep_set = set(rep_pts)
    fixed_false = set()
    for a0 in (0, 1):
        for a1 in (0, 1):
            for v23 in range(49):
                v = idx4(a0, a1, v23 // 7, v23 % 7)
                if v23 not in rep_set:
                    fixed_false.add(v)
                    clauses.append([-(v + 1)])
    for v23 in rep_pts:
        c2, c3 = v23 // 7, v23 % 7
        clauses.append([idx4(a0, a1, c2, c3) + 1 for a0 in (0, 1) for a1 in (0, 1)])

    active = set(range(2401)) - fixed_false
    for u, v in EDGES:
        if u in active and v in active:
            clauses.append([-(u + 1), -(v + 1)])

    for ax in range(4):
        for t in range(7):
            lits = [v + 1 for v in range(2401) if v in active and ((v // [343, 49, 7, 1][ax]) % 7) == t]
            out = add_totalizer(clauses, vgen, lits, 17, need_lower=True)
            clauses.append([out[15]])
            clauses.append([-out[16]])

    # Tubes <= 3
    for free_ax in range(4):
        fixed = [a for a in range(4) if a != free_ax]
        z_vars = {}
        for a, b, c, fv in product(range(7), repeat=4):
            vs = []
            for da, db, dc in product((0, 1), repeat=3):
                pt = [0, 0, 0, 0]
                pt[fixed[0]] = (a + da) % 7
                pt[fixed[1]] = (b + db) % 7
                pt[fixed[2]] = (c + dc) % 7
                pt[free_ax] = fv
                v = idx4(*pt)
                if v in active:
                    vs.append(v + 1)
            if vs:
                zv = vgen.new_var()
                z_vars[(a, b, c, fv)] = zv
                for x in vs:
                    clauses.append([-x, zv])
                clauses.append([-zv] + vs)
        for a, b, c in product(range(7), repeat=3):
            lits = [z_vars[(a, b, c, fv)] for fv in range(7) if (a, b, c, fv) in z_vars]
            if len(lits) > 3:
                out_t = add_totalizer(clauses, vgen, lits, 4, need_lower=False)
                clauses.append([-out_t[3]])

    # Slabs <= 10
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            b1, b2 = [x for x in range(4) if x not in (a1, a2)]
            for i in range(7):
                for j in range(7):
                    lits = []
                    for u in range(7):
                        for w in range(7):
                            vs = []
                            for di, dj in product((0, 1), repeat=2):
                                pt = [0, 0, 0, 0]
                                pt[a1] = (i + di) % 7
                                pt[a2] = (j + dj) % 7
                                pt[b1] = u
                                pt[b2] = w
                                v = idx4(*pt)
                                if v in active:
                                    vs.append(v + 1)
                            if vs:
                                qv = vgen.new_var()
                                for x in vs:
                                    clauses.append([-x, qv])
                                clauses.append([-qv] + vs)
                                lits.append(qv)
                    if len(lits) > 10:
                        out_s = add_totalizer(clauses, vgen, lits, 11, need_lower=False)
                        clauses.append([-out_s[10]])

    cnf_p = os.path.join(CNF_DIR, f"n112_c3_rep{rep_idx}_ts.cnf")
    with open(cnf_p, "w") as f:
        f.write(f"p cnf {vgen.top - 1} {len(clauses)}\n")
        for c in clauses:
            f.write(" ".join(map(str, c)) + " 0\n")
    ts = time.perf_counter()
    res = subprocess.run(["/usr/bin/cadical", "-q", "-t", str(timeout_s), cnf_p], capture_output=True, text=True)
    dt = time.perf_counter() - ts
    st = {10: "SAT", 20: "UNSAT", 0: "TIMEOUT"}.get(res.returncode, f"RC={res.returncode}")
    print(f"[CaDiCaL] n112_case3_rep{rep_idx}_tubes_slabs: {st:7s} | vars={vgen.top-1:6d} cls={len(clauses):7d} | solve={dt:.2f}s", flush=True)


def run_lns_around_108():
    # Load top orbits (including |Stab|=2 and max_band=31 and max_band=32) from atlas_108_orbits.txt
    orbs_108 = []
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            parts = [int(x) for x in line.strip().split()]
            oid, stab, mb, c32 = parts[0], parts[1], parts[2], parts[3]
            pts = parts[4:]
            orbs_108.append((oid, stab, mb, c32, pts))

    # Pick 6 diverse orbits: 2 with stab=2, 2 with max_band=31, 2 with cnt32=2
    picks = []
    picks.extend([x for x in orbs_108 if x[1] == 2][:2])
    picks.extend([x for x in orbs_108 if x[2] == 31][:2])
    picks.extend([x for x in orbs_108 if x[3] == 2][:2])

    nbr_map = [set() for _ in range(2401)]
    for u, v in EDGES:
        nbr_map[u].add(v)
        nbr_map[v].add(u)

    print(f"\n=== Exact CaDiCaL LNS (N >= 109) around {len(picks)} diverse 108-orbits ===", flush=True)
    for oid, stab, mb, c32, pts in picks:
        pt_set = set(pts)
        # Test 2 LNS regions per orbit:
        # (a) Free a 3-slice slab (w0 in {0, 1, 2}) -> ~35-50 vertices melted, 1029 vertices free!
        #     Wait: free_verts inside unblocked region of the remaining 4 slices!
        for w_start in (0, 3):
            keep_pts = [v for v in pts if (v // 343) not in {w_start, (w_start + 1) % 7, (w_start + 2) % 7}]
            forb = set(keep_pts)
            for v in keep_pts:
                forb |= nbr_map[v]
            free_pool = sorted(set(range(2401)) - forb)
            need_k = 109 - len(keep_pts)

            vgen = VarGen(1)
            vmap = {v: vgen.new_var() for v in free_pool}
            cls = []
            for i, u in enumerate(free_pool):
                for w in free_pool[i + 1 :]:
                    if w in nbr_map[u]:
                        cls.append([-vmap[u], -vmap[w]])
            out = add_totalizer(cls, vgen, [vmap[v] for v in free_pool], need_k, need_lower=True)
            cls.append([out[need_k - 1]])
            cnf_p = os.path.join(CNF_DIR, f"lns_109_o{oid}_w{w_start}.cnf")
            lrat_p = os.path.join(CNF_DIR, f"lns_109_o{oid}_w{w_start}.lrat")
            with open(cnf_p, "w") as f:
                f.write(f"p cnf {vgen.top - 1} {len(cls)}\n")
                for c in cls:
                    f.write(" ".join(map(str, c)) + " 0\n")
            ts = time.perf_counter()
            res = subprocess.run(["/usr/bin/cadical", "-q", "-t", "15", "--lrat=true", "--binary=false", cnf_p, lrat_p], capture_output=True, text=True)
            dt = time.perf_counter() - ts
            st = {10: "SAT", 20: "UNSAT", 0: "TIMEOUT"}.get(res.returncode, f"RC={res.returncode}")
            print(f"  LNS 108->109 o={oid:5d} (stab={stab},mb={mb}) keep={len(keep_pts)} free={len(free_pool):3d} need={need_k}: {st:7s} ({dt:.2f}s)", flush=True)
            if st == "SAT":
                print("!!! SAT 109 WITNESS FOUND IN LNS !!!")
                return


def main():
    reps = enumerate_c7sq_10_reps()
    test_112_case3_with_tubes_slabs(0, reps[0], timeout_s=20)
    run_lns_around_108()


if __name__ == "__main__":
    main()
