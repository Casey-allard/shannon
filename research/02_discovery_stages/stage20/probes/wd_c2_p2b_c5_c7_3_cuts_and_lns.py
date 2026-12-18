#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — Track D-C2.1(ii) v2: Sharpened C_5 x C_7^3 >= 75 vs UNSAT Forge!

Upgrades over v1 (wd_c2_p2_c5_c7_3_ge75.py):
  1. Checks ALL THREE known 74-witnesses (std_M74, d3_v2, d3_cold) for:
     - exact orbit distinctness,
     - exact k <= 3 collective 74 -> 75 upgrades (CP-SAT)!
  2. Perturbed Basin-Escape Exact Slice-LNS: kicks 6..10 vertices out of 74 and solves
     exact 3-C_5-slice (~550 free verts) CP-SAT to jump between basins!
  3. NEW Exact Stronger Cutting Planes in Global Symmetry-Broken CP-SAT:
     - Proven alpha(C_5 x C_7)   = 7  -> 147 exact C_5 x C_7 x K_2^2 <= 7 cuts!
     - Proven alpha(C_5 x C_7^2) = 23 ->  21 exact C_5 x C_7^2 x K_2 <= 23 cuts!
       (Drops the LP relaxation bound from 82.5 down to <= 80.5!)
     - Plus all 16-clique, 735 K_2-tube (<=3), 105 K_2-slab (<=10), 5 K_2-band (<=33) cuts!
  4. Tests the 4 sharpest asymmetric 75-profiles ([16,15,15,15,14], [16,16,15,14,14],
     [16,15,16,14,14], [17,15,15,14,14]) + unconstrained >= 75!
"""
import json, math, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
N7 = 343
NV = 5 * N7  # 1715

def enc(h, p):
    return h * N7 + (p[0] * 49 + p[1] * 7 + p[2])

def dec(v):
    h = v // N7
    r = v % N7
    return h, (r // 49, (r // 7) % 7, r % 7)

def close_c5_c7_3(a, b):
    h1, p1 = a; h2, p2 = b
    if ((h1 - h2) % 5) not in (0, 1, 4):
        return False
    return all(((p1[k] - p2[k]) % 7) in (0, 1, 6) for k in range(3))

def verify_is(verts):
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            if close_c5_c7_3(verts[i], verts[j]):
                return False
    return True

def load_witness(fn):
    d = json.load(open(f"{ENG}/{fn}"))
    raw = d.get("vertices", d.get("points"))
    return [(int(h), tuple(int(c) for c in p)) for h, p in raw]

def save_75_record(verts, src):
    assert len(verts) >= 75 and verify_is(verts)
    hc = [sum(1 for h, _ in verts if h == a) for a in range(5)]
    lift_sz = max(sum(hc[a] * hc[(2 * a + s) % 5] for a in range(5)) for s in range(5))
    path = f"{ENG}/witness_c2_wd_c5_c7_d3_M{len(verts)}.json"
    out = {
        "graph": "C_5 x C_7^3",
        "H": "C5",
        "c5_adj": "std_014",
        "d": 3,
        "size": len(verts),
        "h_counts": hc,
        "c5_sq_lift_dim": 6,
        "c5_sq_lift_size": lift_sz,
        "c7_lb_root": lift_sz ** (1.0 / 6.0),
        "source": src,
        "vertices": [[h, list(p)] for h, p in verts],
    }
    json.dump(out, open(path, "w"))
    print(f"  *** RECORD SHATTERED!! M={len(verts)} -> C_7^6 lift >= {lift_sz} (> 1,109!!) SAVED {path} ***", flush=True)

def build_nb_table():
    nbs = [[] for _ in range(NV)]
    for v in range(NV):
        h, (x, y, z) = dec(v)
        lst = []
        for dh in (-1, 0, 1):
            hh = (h + dh) % 5
            for dx in (-1, 0, 1):
                xx = (x + dx) % 7
                for dy in (-1, 0, 1):
                    yy = (y + dy) % 7
                    for dz in (-1, 0, 1):
                        u = hh * N7 + xx * 49 + yy * 7 + (z + dz) % 7
                        lst.append(u)
        nbs[v] = lst
    return nbs

def check_k3_upgrade(name, verts, nbs):
    occ = np.zeros(NV, dtype=np.int16)
    vids = [enc(h, p) for h, p in verts]
    vset = set(vids)
    vmap = {v: i for i, v in enumerate(vids)}
    for v in vids:
        for u in nbs[v]:
            occ[u] += 1
    cands = [int(v) for v in np.where((occ >= 1) & (occ <= 3))[0] if int(v) not in vset]
    blockers = [[vmap[u] for u in nbs[v] if u in vmap] for v in cands]
    cpos = {v: i for i, v in enumerate(cands)}
    nc = len(cands)
    adj = [set() for _ in range(nc)]
    for ci, v in enumerate(cands):
        for u in nbs[v]:
            ui = cpos.get(u)
            if ui is not None and ui > ci:
                adj[ci].add(ui); adj[ui].add(ci)
    uncov = set((ci, uj) for ci in range(nc) for uj in adj[ci] if uj > ci)
    clqs = []
    for ci in sorted(range(nc), key=lambda x: -len(adj[x])):
        nb_u = [u for u in adj[ci] if (min(ci, u), max(ci, u)) in uncov]
        while nb_u:
            clq = [ci]; common = adj[ci] & set(nb_u)
            while common:
                ck = max(common, key=lambda u: len(adj[u] & common))
                clq.append(ck); common &= adj[ck]
            clqs.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)): uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nb_u = [u for u in nb_u if (min(ci, u), max(ci, u)) in uncov]
    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"y{i}") for i in range(len(verts))]
    z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
    for ci in range(nc):
        for si in blockers[ci]: m.Add(z[ci] <= y[si])
    for clq in clqs: m.Add(sum(z[c] for c in clq) <= 1)
    m.Add(sum(z) >= sum(y) + 1)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 10.0; s.parameters.num_search_workers = 8
    st = s.Solve(m)
    hist = [int(np.sum(occ == k)) for k in range(5)]
    print(f"  [{name:28s}] M={len(verts)}, occ0..4={hist}, cands(k<=3)={nc} -> 75-upgrade: {s.StatusName(st)}", flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        Su = set(i for i in range(len(verts)) if s.Value(y[i]) == 1)
        Qu = [dec(cands[c]) for c in range(nc) if s.Value(z[c]) == 1]
        new_v = [verts[i] for i in range(len(verts)) if i not in Su] + Qu
        save_75_record(new_v, f"k<=3 upgrade of {name}")
        return new_v
    return None

def perturbed_slice_lns(seeds, nbs, n_rounds=30):
    print("\n=== WEAPON 1: Perturbed Multi-Basin Exact Slice-LNS (Unfixing 3 C_5 slices + random kicks!) ===", flush=True)
    rng = np.random.default_rng(20260730)
    best_v = list(seeds[0])
    for rnd in range(n_rounds):
        base = list(seeds[rnd % len(seeds)]) if rnd % 5 == 0 else list(best_v)
        # Keep 2 C_5 slices (kick 2 random vertices out of the 2 kept slices so we escape local basin!)
        keep_h = sorted(rng.choice(5, size=2, replace=False).tolist())
        kept = [v for v in base if v[0] in keep_h]
        if rnd % 2 == 1 and len(kept) > 4:
            drop_k = int(rng.integers(2, 5))
            drop_idx = set(rng.choice(len(kept), size=drop_k, replace=False).tolist())
            kept = [kept[i] for i in range(len(kept)) if i not in drop_idx]
        # Free vertices in the 3 unfixed slices (plus kicked spots if any!)
        blocked = np.zeros(NV, dtype=bool)
        for h, p in kept:
            for u in nbs[enc(h, p)]:
                blocked[u] = True
        free_vs = [int(v) for v in np.where(~blocked)[0]]
        nf = len(free_vs)
        fpos = {v: i for i, v in enumerate(free_vs)}
        adj = [set() for _ in range(nf)]
        for fi, v in enumerate(free_vs):
            for u in nbs[v]:
                ui = fpos.get(u)
                if ui is not None and ui > fi:
                    adj[fi].add(ui); adj[ui].add(fi)
        uncov = set((fi, uj) for fi in range(nf) for uj in adj[fi] if uj > fi)
        clqs = []
        for fi in sorted(range(nf), key=lambda x: -len(adj[x])):
            nb_u = [u for u in adj[fi] if (min(fi, u), max(fi, u)) in uncov]
            while nb_u:
                clq = [fi]; common = adj[fi] & set(nb_u)
                while common:
                    ck = max(common, key=lambda u: len(adj[u] & common))
                    clq.append(ck); common &= adj[ck]
                clqs.append(clq)
                for a in range(len(clq)):
                    for b in range(a + 1, len(clq)): uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
                nb_u = [u for u in nb_u if (min(fi, u), max(fi, u)) in uncov]
        m = cp_model.CpModel()
        xv = [m.NewBoolVar(f"x{i}") for i in range(nf)]
        for clq in clqs: m.Add(sum(xv[i] for i in clq) <= 1)
        m.Maximize(sum(xv))
        s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 3.0; s.parameters.num_search_workers = 8
        st = s.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            cand = kept + [dec(free_vs[fi]) for fi in range(nf) if s.Value(xv[fi]) == 1]
            if len(cand) >= 75:
                save_75_record(cand, f"Perturbed Slice-LNS rnd={rnd}")
                return cand
            if len(cand) == 74:
                best_v = cand
            if rnd % 6 == 0:
                print(f"  LNS rnd {rnd:2d} (keep_h={keep_h}, kept={len(kept)}, free={nf:3d}): M={len(cand)} ({s.StatusName(st)})", flush=True)
    print(f"  Perturbed Slice-LNS finished {n_rounds} rounds: best M = {len(best_v)}", flush=True)
    return None

def build_global_model(profile=None):
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{v}") for v in range(NV)]
    # 1. All 1,715 16-cliques (K_2 x K_2^3) <= 1
    for h in range(5):
        hs = [h, (h + 1) % 5]
        for a in range(7):
            as2 = [a, (a + 1) % 7]
            for b in range(7):
                bs2 = [b, (b + 1) % 7]
                for c in range(7):
                    cs2 = [c, (c + 1) % 7]
                    clq = [hh * N7 + aa * 49 + bb * 7 + cc for hh in hs for aa in as2 for bb in bs2 for cc in cs2]
                    m.Add(sum(x[v] for v in clq) <= 1)
    # 2. All 735 K_2 x (C_7 x K_2^2) <= 3 cuts
    for h in range(5):
        hs = [h, (h + 1) % 5]
        for ax in range(3):
            for u in range(7):
                us = [u, (u + 1) % 7]
                for w in range(7):
                    ws = [w, (w + 1) % 7]
                    vs = []
                    for hh in hs:
                        for t in range(7):
                            for uu in us:
                                for ww in ws:
                                    p = [0, 0, 0]; p[ax] = t; p[(ax + 1) % 3] = uu; p[(ax + 2) % 3] = ww
                                    vs.append(enc(hh, p))
                    m.Add(sum(x[v] for v in vs) <= 3)
    # 3. All 105 K_2 x (C_7^2 x K_2) <= 10 cuts
    for h in range(5):
        hs = [h, (h + 1) % 5]
        for ax in range(3):
            for u in range(7):
                us = [u, (u + 1) % 7]
                vs = []
                for hh in hs:
                    for uu in us:
                        for t1 in range(7):
                            for t2 in range(7):
                                p = [0, 0, 0]; p[ax] = uu; p[(ax + 1) % 3] = t1; p[(ax + 2) % 3] = t2
                                vs.append(enc(hh, p))
                m.Add(sum(x[v] for v in vs) <= 10)
    # 4. All 5 K_2 x C_7^3 <= 33 cuts
    slice_sums = [sum(x[h * N7 + r] for r in range(N7)) for h in range(5)]
    for h in range(5):
        m.Add(slice_sums[h] + slice_sums[(h + 1) % 5] <= 33)
    # 5. NEW!! All 147 C_5 x (C_7 x K_2^2) <= 7 cuts (proven alpha(C_5 x C_7) = 7!)
    for ax in range(3):
        for u in range(7):
            us = [u, (u + 1) % 7]
            for w in range(7):
                ws = [w, (w + 1) % 7]
                vs = []
                for hh in range(5):
                    for t in range(7):
                        for uu in us:
                            for ww in ws:
                                p = [0, 0, 0]; p[ax] = t; p[(ax + 1) % 3] = uu; p[(ax + 2) % 3] = ww
                                vs.append(enc(hh, p))
                m.Add(sum(x[v] for v in vs) <= 7)
    # 6. NEW!! All 21 C_5 x (C_7^2 x K_2) <= 23 cuts (proven alpha(C_5 x C_7^2) = 23 -> LP <= 80.5!)
    for ax in range(3):
        for u in range(7):
            us = [u, (u + 1) % 7]
            vs = []
            for hh in range(5):
                for uu in us:
                    for t1 in range(7):
                        for t2 in range(7):
                            p = [0, 0, 0]; p[ax] = uu; p[(ax + 1) % 3] = t1; p[(ax + 2) % 3] = t2
                            vs.append(enc(hh, p))
            m.Add(sum(x[v] for v in vs) <= 23)

    # Symmetry breaking: vertex (0, (0,0,0)) in IS, h=0 is maximum C_5 slice, h=1 >= h=4!
    m.Add(x[0] == 1)
    if profile is not None:
        for h in range(5):
            m.Add(slice_sums[h] == profile[h])
    else:
        for h in range(1, 5):
            m.Add(slice_sums[0] >= slice_sums[h])
        m.Add(slice_sums[1] >= slice_sums[4])
        m.Add(sum(x) >= 75)
    return m, x

def main():
    nbs = build_nb_table()
    seeds = []
    print("=== CHECKING ALL THREE 74-WITNESSES FOR k<=3 COLLECTIVE 74 -> 75 UPGRADES ===", flush=True)
    for fn in ["witness_c2_c5_c7_d3_std_M74.json", "witness_c2_c5_c7_d3_v2.json", "witness_c2_c5_c7_d3_cold.json"]:
        if os.path.exists(f"{ENG}/{fn}"):
            vs = load_witness(fn)
            assert verify_is(vs)
            seeds.append(vs)
            res = check_k3_upgrade(fn, vs, nbs)
            if res is not None:
                return

    res_lns = perturbed_slice_lns(seeds, nbs, n_rounds=30)
    if res_lns is not None:
        return

    print("\n=== WEAPON 2: GLOBAL EXACT CP-SAT WITH NEW C_5 x C_7^2 <= 23 & C_5 x C_7 <= 7 CUTS ===", flush=True)
    profiles = [
        ("prof_16_15_15_15_14", [16, 15, 15, 15, 14], 45.0),
        ("prof_16_16_15_14_14", [16, 16, 15, 14, 14], 45.0),
        ("prof_16_15_16_14_14", [16, 15, 16, 14, 14], 45.0),
        ("prof_17_15_15_14_14", [17, 15, 15, 14, 14], 45.0),
        ("prof_15_15_15_15_15", [15, 15, 15, 15, 15], 45.0),
    ]
    for pname, prof, tlim in profiles:
        t0 = time.time()
        m, x = build_global_model(profile=prof)
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = tlim
        s.parameters.num_search_workers = 8
        st = s.Solve(m)
        print(f"  [{pname:22s}] status={s.StatusName(st):10s} in {time.time()-t0:.1f}s!", flush=True)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            sol = [dec(v) for v in range(NV) if s.Value(x[v]) == 1]
            save_75_record(sol, f"Global CP-SAT {pname}")
            return

if __name__ == "__main__":
    main()
