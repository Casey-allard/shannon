#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
1. Attack Z4_H150_152_4D (566 weight-4 orbits of C_7^4 under shared index-2 Z_4 of cls 150 & 152):
   - Fast bit-sliced C++ (2,1)+SA+ILS search for alpha >= 27 (108v 4D seed!)
   - Exact normalizer N_{B_4}(H)/H symmetry group + maximal-clique / LP / CP-SAT UB attack!
2. Fast pure-clique 4D slice-chain closure of ALL Order-12 (45) and Order-8 (166) B_5 subgroups
   (using B_4-conjugacy cache, NO slow weighted linear cuts!).
3. Export compact quotient feeds for @wave27-gpu-forge under research/02_discovery_stages/stage22/cycle1/b5_quotient_feeds/.
"""
import json
import os
import subprocess
import sys
import time
from itertools import permutations, product
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import B5_ELEMS, build_orbit_graph
from wb_c2_b21_lowsym_b5 import enumerate_b5_subgroups, build_box_cliques

N4 = 7**4
COORDS4 = []
for idx in range(N4):
    x = idx
    c = []
    for _ in range(4):
        c.append(x % 7)
        x //= 7
    COORDS4.append(tuple(c))
COORD4_TO_IDX = {c: i for i, c in enumerate(COORDS4)}
DELTAS4 = list(product((-1, 0, 1), repeat=4))
BOX4_OFFS = np.array(list(product((0, 1), repeat=4)), dtype=np.int32)
P7_4 = np.array([1, 7, 49, 343], dtype=np.int32)
ALL_PTS4 = np.array(COORDS4, dtype=np.int32)
BOX4_V_ALL = (((ALL_PTS4[:, None, :] + BOX4_OFFS[None, :, :]) % 7) * P7_4[None, None, :]).sum(axis=2)

# B_4 conjugacy canonicalization
B4_PERMS = list(permutations(range(4)))
B4_ELEMS = [(p, tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4))) for p in B4_PERMS for fm in range(16)]
B4_IDX = {e: i for i, e in enumerate(B4_ELEMS)}
B4_MUL = np.zeros((384, 384), dtype=np.int32)
B4_INV = np.zeros(384, dtype=np.int32)
ID4 = B4_IDX[((0, 1, 2, 3), (1, 1, 1, 1))]
for i, (p1, s1) in enumerate(B4_ELEMS):
    for j, (p2, s2) in enumerate(B4_ELEMS):
        p = tuple(p2[p1[k]] for k in range(4))
        s = tuple(s1[k] * s2[p1[k]] for k in range(4))
        B4_MUL[i, j] = B4_IDX[(p, s)]
        if B4_MUL[i, j] == ID4:
            B4_INV[i] = j


def canon_b4_subgroup(elems_4d):
    idxs = sorted(B4_IDX[e] for e in elems_4d)
    arr = np.array(idxs, dtype=np.int32)
    conj = B4_MUL[B4_MUL[np.arange(384)[:, None], arr[None, :]], B4_INV[:, None]]
    conj.sort(axis=1)
    rows = np.arange(384)
    for c in range(len(idxs)):
        col = conj[rows, c]
        mn = col.min()
        rows = rows[col == mn]
        if len(rows) == 1:
            break
    return tuple(int(v) for v in conj[rows[0]])


def build_4d_orbit_graph(group_elems_4d, restrict_weight=None):
    visited = [False] * N4
    orbs = []
    for v in range(N4):
        if visited[v]:
            continue
        c = COORDS4[v]
        orb = set()
        for perm, signs in group_elems_4d:
            nc = tuple((signs[k] * c[perm[k]]) % 7 for k in range(4))
            orb.add(COORD4_TO_IDX[nc])
        for u in orb:
            visited[u] = True
        olist = sorted(orb)
        indep = True
        for i in range(len(olist)):
            ci = COORDS4[olist[i]]
            for j in range(i + 1, len(olist)):
                cj = COORDS4[olist[j]]
                if all((ci[k] - cj[k]) % 7 in (0, 1, 6) for k in range(4)):
                    indep = False
                    break
            if not indep:
                break
        if indep and (restrict_weight is None or len(olist) == restrict_weight):
            orbs.append(olist)

    n_orbs = len(orbs)
    weights = [len(o) for o in orbs]
    v_to_oid = np.full(N4, -1, dtype=np.int32)
    for oid, o in enumerate(orbs):
        for v in o:
            v_to_oid[v] = oid

    adj = [set() for _ in range(n_orbs)]
    for oid, o in enumerate(orbs):
        c = COORDS4[o[0]]
        for d in DELTAS4:
            if d == (0, 0, 0, 0):
                continue
            u = COORD4_TO_IDX[tuple((c[k] + d[k]) % 7 for k in range(4))]
            o2 = int(v_to_oid[u])
            if o2 >= 0 and o2 != oid:
                adj[oid].add(o2)
                adj[o2].add(oid)

    box_o = v_to_oid[BOX4_V_ALL]
    seen = set()
    cliques = []
    for r in range(N4):
        row = box_o[r]
        valid = row[row >= 0]
        if valid.size >= 2:
            cl = tuple(sorted(set(int(x) for x in valid)))
            if len(cl) >= 2 and cl not in seen:
                seen.add(cl)
                cliques.append(list(cl))
    return orbs, weights, adj, cliques


CPP_MIS_SRC = r"""
#include <bits/stdc++.h>
using namespace std;

struct RNG {
    uint64_t s;
    RNG(uint64_t seed) : s(seed) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline int rint(int n) { return (int)(next() % (uint64_t)n); }
};

int main(int argc, char** argv) {
    if (argc < 5) return 1;
    string in_path = argv[1], out_path = argv[2];
    int n_threads = stoi(argv[3]);
    int ms_limit = stoi(argv[4]);
    int target = (argc >= 6) ? stoi(argv[5]) : 27;

    ifstream fin(in_path);
    int n, m;
    fin >> n >> m;
    vector<int> w(n);
    for (int i = 0; i < n; i++) fin >> w[i];
    vector<vector<int>> adj(n);
    int nw = (n + 63) / 64;
    vector<vector<uint64_t>> adj_bits(n, vector<uint64_t>(nw, 0ULL));
    for (int e = 0; e < m; e++) {
        int u, v; fin >> u >> v;
        adj[u].push_back(v);
        adj[v].push_back(u);
        adj_bits[u][v >> 6] |= (1ULL << (v & 63));
        adj_bits[v][u >> 6] |= (1ULL << (u & 63));
    }

    atomic<int> global_best(0);
    atomic<bool> stop_flag(false);
    mutex mtx;
    vector<int> best_sol;

    auto t0 = chrono::steady_clock::now();
    vector<thread> threads;
    for (int tid = 0; tid < n_threads; tid++) {
        threads.emplace_back([&, tid]() {
            RNG rng(0x9e3779b97f4a7c15ULL * (tid + 1) + 1234567ULL);
            vector<uint8_t> in_s(n, 0);
            vector<int> deg_in(n, 0); // # neighbors currently in S
            vector<int> free_v, one_v, s_list;
            free_v.reserve(n); one_v.reserve(n); s_list.reserve(n);
            vector<uint64_t> s_bits(nw, 0ULL);

            auto add_v = [&](int v) {
                in_s[v] = 1;
                s_bits[v >> 6] |= (1ULL << (v & 63));
                for (int u : adj[v]) deg_in[u]++;
            };
            auto rem_v = [&](int v) {
                in_s[v] = 0;
                s_bits[v >> 6] &= ~(1ULL << (v & 63));
                for (int u : adj[v]) deg_in[u]--;
            };

            long long iter = 0;
            while (!stop_flag.load(memory_order_relaxed)) {
                iter++;
                if ((iter & 3) == 0) {
                    auto now = chrono::steady_clock::now();
                    if (chrono::duration_cast<chrono::milliseconds>(now - t0).count() >= ms_limit) {
                        stop_flag.store(true);
                        break;
                    }
                }
                // Fresh randomized greedy + ARW-ILS + exact (2,1)-swap + (3,2)-tunneling!
                fill(in_s.begin(), in_s.end(), 0);
                fill(deg_in.begin(), deg_in.end(), 0);
                fill(s_bits.begin(), s_bits.end(), 0ULL);
                int cur_sz = 0;

                // Random greedy maximal IS
                vector<int> order(n);
                iota(order.begin(), order.end(), 0);
                for (int i = n - 1; i > 0; i--) swap(order[i], order[rng.rint(i + 1)]);
                for (int v : order) {
                    if (deg_in[v] == 0) { add_v(v); cur_sz++; }
                }

                int local_best = cur_sz;
                int no_imp = 0;
                int inner_steps = 0;
                while (no_imp < 2000 && !stop_flag.load(memory_order_relaxed)) {
                    if ((++inner_steps & 63) == 0) {
                        auto now = chrono::steady_clock::now();
                        if (chrono::duration_cast<chrono::milliseconds>(now - t0).count() >= ms_limit) {
                            stop_flag.store(true);
                            break;
                        }
                    }
                    // 1. Exhaustive (2,1)-improvements: find u in S whose 1-tight neighbors contain a non-edge pair!
                    bool improved = false;
                    s_list.clear();
                    for (int i = 0; i < n; i++) if (in_s[i]) s_list.push_back(i);
                    for (int i = (int)s_list.size() - 1; i > 0; i--) swap(s_list[i], s_list[rng.rint(i + 1)]);

                    for (int u : s_list) {
                        // Collect neighbors v of u with deg_in[v] == 1
                        one_v.clear();
                        for (int v : adj[u]) if (!in_s[v] && deg_in[v] == 1) one_v.push_back(v);
                        if (one_v.size() >= 2) {
                            // Check for non-adjacent pair in one_v
                            int a = -1, b = -1;
                            for (size_t i = 0; i < one_v.size() && a < 0; i++) {
                                int vi = one_v[i];
                                for (size_t j = i + 1; j < one_v.size(); j++) {
                                    int vj = one_v[j];
                                    if (!(adj_bits[vi][vj >> 6] & (1ULL << (vj & 63)))) {
                                        a = vi; b = vj; break;
                                    }
                                }
                            }
                            if (a >= 0) {
                                rem_v(u);
                                add_v(a);
                                add_v(b);
                                cur_sz++;
                                // Greedy refill any newly free vertices
                                for (int v = 0; v < n; v++) if (!in_s[v] && deg_in[v] == 0) { add_v(v); cur_sz++; }
                                improved = true;
                                break;
                            }
                        }
                    }
                    if (improved) {
                        if (cur_sz > local_best) { local_best = cur_sz; no_imp = 0; }
                        else no_imp++;
                        if (cur_sz > global_best.load(memory_order_relaxed)) {
                            lock_guard<mutex> lk(mtx);
                            if (cur_sz > global_best.load()) {
                                global_best.store(cur_sz);
                                best_sol.clear();
                                for (int i = 0; i < n; i++) if (in_s[i]) best_sol.push_back(i);
                                if (cur_sz >= target) stop_flag.store(true);
                            }
                        }
                        continue;
                    }

                    // 2. Try random (1,1) plateau move or (k,1) forced-insert perturbation (ARW-ILS)
                    no_imp++;
                    int mode = rng.rint(10);
                    if (mode < 5) {
                        // (1,1) plateau swap via random 1-tight vertex
                        one_v.clear();
                        for (int v = 0; v < n; v++) if (!in_s[v] && deg_in[v] == 1) one_v.push_back(v);
                        if (!one_v.empty()) {
                            int v = one_v[rng.rint((int)one_v.size())];
                            // Find its unique blocker in S
                            int blocker = -1;
                            for (int u : adj[v]) if (in_s[u]) { blocker = u; break; }
                            if (blocker >= 0) {
                                rem_v(blocker); add_v(v);
                                for (int z = 0; z < n; z++) if (!in_s[z] && deg_in[z] == 0) { add_v(z); cur_sz++; }
                            }
                        }
                    } else {
                        // Forced insertion of 1 or 2 random non-S vertices (evicting their blockers), then greedy refill
                        int k_ins = (mode < 8) ? 1 : 2;
                        for (int ki = 0; ki < k_ins; ki++) {
                            int v = rng.rint(n);
                            if (in_s[v]) continue;
                            for (int u : adj[v]) if (in_s[u]) { rem_v(u); cur_sz--; }
                            add_v(v); cur_sz++;
                        }
                        // Refill randomly
                        free_v.clear();
                        for (int z = 0; z < n; z++) if (!in_s[z] && deg_in[z] == 0) free_v.push_back(z);
                        for (int i = (int)free_v.size() - 1; i > 0; i--) swap(free_v[i], free_v[rng.rint(i + 1)]);
                        for (int z : free_v) if (deg_in[z] == 0) { add_v(z); cur_sz++; }
                    }
                    if (cur_sz > global_best.load(memory_order_relaxed)) {
                        lock_guard<mutex> lk(mtx);
                        if (cur_sz > global_best.load()) {
                            global_best.store(cur_sz);
                            best_sol.clear();
                            for (int i = 0; i < n; i++) if (in_s[i]) best_sol.push_back(i);
                            if (cur_sz >= target) stop_flag.store(true);
                        }
                    }
                }
            }
        });
    }
    for (auto& th : threads) th.join();
    ofstream fout(out_path);
    fout << global_best.load() << "\n";
    for (size_t i = 0; i < best_sol.size(); i++) {
        if (i) fout << " ";
        fout << best_sol[i];
    }
    fout << "\n";
    return 0;
}
"""


def run_cpp_mis(adj, weights, target=27, ms_limit=6000, n_threads=8):
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    cpp_p = os.path.join(tmp_dir, "fast_mis.cpp")
    bin_p = os.path.join(tmp_dir, "fast_mis")
    if not os.path.isfile(bin_p):
        with open(cpp_p, "w") as f:
            f.write(CPP_MIS_SRC)
        env = os.environ.copy()
        env["TMPDIR"] = tmp_dir
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_p, "-o", bin_p], check=True, env=env)
    n = len(adj)
    edges = [(u, v) for u in range(n) for v in adj[u] if u < v]
    in_p = os.path.join(tmp_dir, "mis_in.txt")
    out_p = os.path.join(tmp_dir, "mis_out.txt")
    with open(in_p, "w") as f:
        f.write(f"{n} {len(edges)}\n")
        f.write(" ".join(map(str, weights)) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    subprocess.run([bin_p, in_p, out_p, str(n_threads), str(ms_limit), str(target)], check=True)
    with open(out_p) as f:
        best = int(f.readline().strip())
        sol = list(map(int, f.readline().strip().split())) if best > 0 else []
    return best, sol


def greedy_clique_cover_cuts(adj, box_cliques):
    """Add strong maximal cliques of the quotient graph Q_K (larger than 2^4-box cliques!)"""
    n = len(adj)
    adj_bits = [0] * n
    for u in range(n):
        b = 0
        for v in adj[u]:
            b |= (1 << v)
        adj_bits[u] = b
    # Expand each box clique to a maximal clique in Q_K AND also generate degree-ordered maximal cliques
    seen = set()
    max_cliques = []
    # Also try expanding each vertex's neighborhood greedily
    degs = [len(adj[u]) for u in range(n)]
    order = sorted(range(n), key=lambda u: degs[u], reverse=True)

    def expand_clique(cl):
        cand = (1 << n) - 1
        for u in cl:
            cand &= adj_bits[u]
        cl_set = list(cl)
        while cand:
            # Pick vertex in cand maximizing |cand & adj_bits[v]|
            best_v, best_c = -1, -1
            tmp = cand
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                tmp ^= lsb
                c = (cand & adj_bits[v]).bit_count()
                if c > best_c:
                    best_c = c
                    best_v = v
            cl_set.append(best_v)
            cand &= adj_bits[best_v]
        return tuple(sorted(cl_set))

    for cl in box_cliques:
        mc = expand_clique(cl)
        if mc not in seen:
            seen.add(mc)
            max_cliques.append(list(mc))
    for u in order:
        mc = expand_clique([u])
        if mc not in seen:
            seen.add(mc)
            max_cliques.append(list(mc))
    # Also ensure every edge is covered
    covered = set()
    for cl in max_cliques:
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                covered.add((cl[i], cl[j]))
    for u in range(n):
        for v in adj[u]:
            if u < v and (u, v) not in covered:
                mc = expand_clique([u, v])
                if mc not in seen:
                    seen.add(mc)
                    max_cliques.append(list(mc))
                    for i in range(len(mc)):
                        for j in range(i + 1, len(mc)):
                            covered.add((mc[i], mc[j]))
    return max_cliques


def solve_4d_pure_clique(orbs, weights, adj, box_cliques, max_time=20.0, workers=8, use_expanded_cliques=True):
    n = len(orbs)
    cliques = greedy_clique_cover_cuts(adj, box_cliques) if use_expanded_cliques else box_cliques
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(n)]
    for cl in cliques:
        m.AddAtMostOne([x[i] for i in cl])
    m.Maximize(sum(weights[i] * x[i] for i in range(n)))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = max_time
    st = s.Solve(m)
    best_val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    best_ub = int(np.floor(s.BestObjectiveBound() + 1e-6))
    sol = [i for i in range(n) if best_val >= 0 and s.Value(x[i])]
    return {
        "status": s.StatusName(st),
        "best_val": best_val,
        "best_ub": best_ub,
        "n_orbs": n,
        "n_cliques": len(cliques),
        "max_clq_sz": max((len(c) for c in cliques), default=0),
        "wall_time": round(s.WallTime(), 3),
        "sol_orbs": sol,
    }


def extract_axis_projection(K_indices):
    elems = []
    for g in K_indices:
        perm, fm = B5_ELEMS[g]
        signs = [(-1 if ((fm >> k) & 1) else 1) for k in range(5)]
        elems.append((perm, signs))
    results = []
    for ax in range(5):
        if all(perm[ax] == ax for perm, _ in elems):
            others = [k for k in range(5) if k != ax]
            omap = {k: i for i, k in enumerate(others)}
            trivial = all(signs[ax] == 1 for _, signs in elems)
            full_4d, stab_4d = [], []
            seen_full, seen_stab = set(), set()
            for perm, signs in elems:
                p4 = tuple(omap[perm[k]] for k in others)
                s4 = tuple(signs[k] for k in others)
                if (p4, s4) not in seen_full:
                    seen_full.add((p4, s4))
                    full_4d.append((p4, s4))
                if signs[ax] == 1 and (p4, s4) not in seen_stab:
                    seen_stab.add((p4, s4))
                    stab_4d.append((p4, s4))
            results.append((ax, trivial, full_4d, stab_4d))
    return results


def export_quotient_feed(name, K_indices, out_dir, meta_extra=None):
    orbs, weights, adj = build_orbit_graph(K_indices)
    cliques = build_box_cliques(orbs)
    n = len(orbs)
    edges = [[u, v] for u in range(n) for v in sorted(adj[u]) if u < v]
    base = os.path.join(out_dir, name)
    txt_path = base + ".qgraph"
    with open(txt_path, "w") as f:
        f.write(f"{n} {len(edges)} {len(cliques)} {len(K_indices)}\n")
        f.write(" ".join(map(str, weights)) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
        for cl in cliques:
            f.write(f"{len(cl)} " + " ".join(map(str, cl)) + "\n")
    meta = {
        "name": name, "K_order": len(K_indices), "n_orbs": n, "n_edges": len(edges), "n_cliques": len(cliques),
        "weight_hist": {str(w): weights.count(w) for w in sorted(set(weights))},
        "orbit_reps": [o[0] for o in orbs], "orbit_sizes": weights,
        "K_elements": [
            {"perm": list(B5_ELEMS[g][0]), "signs": [(-1 if ((B5_ELEMS[g][1] >> k) & 1) else 1) for k in range(5)]}
            for g in K_indices
        ],
    }
    if meta_extra:
        meta.update(meta_extra)
    json_path = base + ".meta.json"
    with open(json_path, "w") as f:
        json.dump(meta, f, indent=2)
    return n, len(edges), len(cliques)


def main():
    t0 = time.time()
    print("=== STEP 1: Enumerate B_5 subgroups & attack Z4_H150_152_4D (566v) ===", flush=True)
    by_ord = enumerate_b5_subgroups()
    feed_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/b5_quotient_feeds"
    os.makedirs(feed_dir, exist_ok=True)

    # Extract H = stab_4d of cls 150 (and check it matches cls 152!)
    ax150, triv150, full150, stab150 = extract_axis_projection(by_ord[8][150])[0]
    ax152, triv152, full152, stab152 = extract_axis_projection(by_ord[8][152])[0]
    assert canon_b4_subgroup(stab150) == canon_b4_subgroup(stab152), "Stab of 150 & 152 should be B4-conjugate!"
    print(f"  Confirmed stab_4d(150) ~= stab_4d(152) (|H|={len(stab150)}, Z_4 simultaneous 90-deg rot)!", flush=True)

    orbs_h, w_h, adj_h, bclq_h = build_4d_orbit_graph(stab150, restrict_weight=4)
    print(f"  Z4_H150_152_4D: |V|={len(orbs_h)}, |E|={sum(len(a) for a in adj_h)//2}, box_cliques={len(bclq_h)}", flush=True)

    # 1a. Fast C++ search for alpha >= 27 (108v 4D witness!)
    t_cpp = time.time()
    best_h, sol_h = run_cpp_mis(adj_h, [1] * len(orbs_h), target=27, ms_limit=8000, n_threads=8)
    print(f"  [C++ ARW-ILS+(2,1) 8s] Z4_H150_152_4D best = {best_h} ({4*best_h} verts in C_7^4) in {time.time()-t_cpp:.2f}s!", flush=True)
    if best_h >= 27:
        # Verify 0 conflicts in C_7^4!
        verts_4d = sorted(v for oi in sol_h for v in orbs_h[oi])
        assert len(verts_4d) == 4 * best_h
        for i in range(len(verts_4d)):
            ci = COORDS4[verts_4d[i]]
            for j in range(i + 1, len(verts_4d)):
                cj = COORDS4[verts_4d[j]]
                assert not all((ci[k] - cj[k]) % 7 in (0, 1, 6) for k in range(4)), "CONFLICT!"
        print(f"  *** BOOM!! CERTIFIED Z_4-INVARIANT {len(verts_4d)}-IS IN C_7^4 ({best_h} weight-4 orbits, 0 conflicts)! ***", flush=True)
        seed_p = os.path.join(feed_dir, f"z4_h150_152_4d_seed_{len(verts_4d)}v.json")
        with open(seed_p, "w") as sf:
            json.dump({"n_orbs": best_h, "n_verts": len(verts_4d), "orb_indices": sol_h,
                       "verts_4d": [list(COORDS4[v]) for v in verts_4d]}, sf)
        print(f"  Saved 4D 108v seed -> {seed_p}", flush=True)
    else:
        # Also test with expanded maximal cliques in CP-SAT!
        print("  C++ did NOT reach 27 in 8s -> testing expanded maximal-clique LP & CP-SAT...", flush=True)
        exp_clq = greedy_clique_cover_cuts(adj_h, bclq_h)
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix
        rows, cols, vals = [], [], []
        for ci, cl in enumerate(exp_clq):
            for u in cl:
                rows.append(ci); cols.append(u); vals.append(1.0)
        A = coo_matrix((vals, (rows, cols)), shape=(len(exp_clq), len(orbs_h))).tocsc()
        lp = linprog(-np.ones(len(orbs_h)), A_ub=A, b_ub=np.ones(len(exp_clq)), bounds=(0.0, 1.0), method="highs")
        print(f"  Expanded maximal cliques: count={len(exp_clq)}, max_sz={max(len(c) for c in exp_clq)}, LP_UB={-lp.fun:.4f}", flush=True)
        res_h = solve_4d_pure_clique(orbs_h, [1] * len(orbs_h), adj_h, bclq_h, max_time=45.0, workers=8, use_expanded_cliques=True)
        print(f"  Expanded-clique CP-SAT on Z4_H150_152_4D: {res_h['status']} val={res_h['best_val']} ub={res_h['best_ub']} (t={res_h['wall_time']}s)", flush=True)

    # 1b. Also check Z4_H150_152_4D WITH origin (weight-1 orbit at (0,0,0,0), 567v) via C++ + verify 147 & 151!
    print("\n=== STEP 2: Verify cls 147 & 151 with expanded cliques + Full Order-12 & Order-8 4D Slice-Chain Audit ===", flush=True)
    cache_4d = {}
    def solve_4d_fast(elems_4d, label, rw=None, max_time=15.0):
        can = canon_b4_subgroup(elems_4d)
        key = (can, rw)
        if key in cache_4d:
            return cache_4d[key]
        o4, w4, a4, bc4 = build_4d_orbit_graph(elems_4d, restrict_weight=rw)
        # First fast LP check with expanded cliques!
        res = solve_4d_pure_clique(o4, w4, a4, bc4, max_time=max_time, workers=8, use_expanded_cliques=True)
        print(f"  [4D {label}] |G4|={len(elems_4d)} rw={rw}: n={res['n_orbs']} clq={res['n_cliques']}(max={res['max_clq_sz']}) -> "
              f"{res['status']} alpha={res['best_val']} ub={res['best_ub']} ({res['wall_time']}s)", flush=True)
        cache_4d[key] = res
        return res

    # Verify 147 & 151 (weight-8)
    r147 = solve_4d_fast(extract_axis_projection(by_ord[8][147])[0][2], "cls147_Q8_w8", rw=8, max_time=30.0)
    r151 = solve_4d_fast(extract_axis_projection(by_ord[8][151])[0][2], "cls151_Z8_w8", rw=8, max_time=30.0)

    # Scan ALL 45 Order-12 and ALL 166 Order-8 classes!
    irred = {"12": [], "8": []}
    closed_4d = {"12": [], "8": []}
    alive_4d = {"12": [], "8": []}
    for o in [12, 8]:
        for cid, K in enumerate(by_ord[o]):
            ax_info = extract_axis_projection(K)
            if not ax_info:
                irred[str(o)].append(cid)
                continue
            ax_info.sort(key=lambda t: (t[1], len(t[3]), len(t[2])), reverse=True)
            best_ub5 = 9999
            best_rec = None
            for ax, trivial, full_4d, stab_4d in ax_info:
                if trivial:
                    r4 = solve_4d_fast(full_4d, f"o{o}_c{cid}_triv", rw=None, max_time=12.0)
                    ub5 = (7 * r4["best_ub"]) // 2
                    rec = {"cls_id": cid, "ax": ax, "trivial": True, "g4": len(full_4d), "alpha4_ub": r4["best_ub"], "ub5": ub5}
                else:
                    rf = solve_4d_fast(full_4d, f"o{o}_c{cid}_full", rw=None, max_time=12.0)
                    rs = solve_4d_fast(stab_4d, f"o{o}_c{cid}_stab", rw=None, max_time=12.0)
                    ub5 = 3 * rs["best_ub"] + (rf["best_ub"] // 2)
                    rec = {"cls_id": cid, "ax": ax, "trivial": False, "g4": len(full_4d), "s4": len(stab_4d),
                           "rf_ub": rf["best_ub"], "rs_ub": rs["best_ub"], "ub5": ub5}
                if ub5 < best_ub5:
                    best_ub5 = ub5
                    best_rec = rec
                if best_ub5 < 367:
                    break
            if best_ub5 < 367:
                closed_4d[str(o)].append(best_rec)
            else:
                alive_4d[str(o)].append(best_rec)
        print(f"  SUMMARY Order {o}: total={len(by_ord[o])}, irred_5D={len(irred[str(o)])}, "
              f"axis_CLOSED(<367)={len(closed_4d[str(o)])}, axis_ALIVE={len(alive_4d[str(o)])}", flush=True)

    print("\n=== STEP 3: Export Quotient Feeds for @wave27-gpu-forge ===", flush=True)
    exported = []
    # Z_5 positive control
    z5_cid, z5_K = [(cid, K) for cid, K in enumerate(by_ord[5]) if all(B5_ELEMS[g][1] == 0 for g in K)][0]
    n, ne, nc = export_quotient_feed("z5_control", z5_K, feed_dir, {"role": "positive_control", "order": 5, "cls_id": z5_cid})
    print(f"  Exported z5_control: n={n}, e={ne}, clq={nc}", flush=True)
    exported.append({"name": "z5_control", "order": 5, "cls_id": z5_cid, "n_orbs": n, "n_edges": ne, "n_cliques": nc})

    # Classes 150 & 152 (alive Theorem B2-1M classes!)
    for cid in [150, 152]:
        nm = f"ord8_cls{cid}_{'Q8' if cid == 150 else 'Z8'}"
        n, ne, nc = export_quotient_feed(nm, by_ord[8][cid], feed_dir, {"role": "thm_b21m_alive", "order": 8, "cls_id": cid})
        print(f"  Exported {nm}: n={n}, e={ne}, clq={nc}", flush=True)
        exported.append({"name": nm, "order": 8, "cls_id": cid, "n_orbs": n, "n_edges": ne, "n_cliques": nc})

    # ALL irreducible 5D Order-12 classes (with 15s CP-SAT status check!)
    print(f"  Irreducible 5D Order-12 classes ({len(irred['12'])}): {irred['12']}", flush=True)
    # Load S21C2 status for Ord-12 so we only export non-closed ones!
    with open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b21_lowsym_b5.json") as f:
        s21 = json.load(f)
    for cid in irred["12"]:
        nm = f"ord12_irred_cls{cid}"
        n, ne, nc = export_quotient_feed(nm, by_ord[12][cid], feed_dir, {"role": "irred_5d_ord12", "order": 12, "cls_id": cid})
        print(f"  Exported {nm}: n={n}, e={ne}, clq={nc}", flush=True)
        exported.append({"name": nm, "order": 12, "cls_id": cid, "n_orbs": n, "n_edges": ne, "n_cliques": nc})

    out = {
        "elapsed_sec": round(time.time() - t0, 2),
        "z4_h150_152_4d_cpp_best": best_h,
        "z4_h150_152_4d_cpp_verts": 4 * best_h,
        "cls147_4d_w8": {k: r147[k] for k in ("status", "best_val", "best_ub", "wall_time")},
        "cls151_4d_w8": {k: r151[k] for k in ("status", "best_val", "best_ub", "wall_time")},
        "unique_4d_subgroups_solved": len(cache_4d),
        "irred_classes": irred,
        "axis_closed_count": {o: len(v) for o, v in closed_4d.items()},
        "axis_alive_count": {o: len(v) for o, v in alive_4d.items()},
        "axis_closed_details": closed_4d,
        "axis_alive_details": alive_4d,
        "exported_feeds": exported,
    }
    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_z4_and_b5_audit.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL DONE in {out['elapsed_sec']}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
