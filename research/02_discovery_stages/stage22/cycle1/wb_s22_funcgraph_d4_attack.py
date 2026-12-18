#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Settle alpha_func(C_7^4) (107 vs 108) AND Inspect Chiral Phase Geometry of d=3,4,5,6 Crystals!
1. Audits fiber histograms of seed_d4_108.txt, seed_d5_367.txt, decoded_coset_d6_k1_M1092.txt.
2. Runs ultra-fast C++ K_{7/2}-Coloring Forge with 1-Step Kempe-Shift Insertions + (2,1)-Swaps +
   Perturbation ILS (both cold AND seeded from 108-set doubleton surgery) on C_7^3 -> K_{7/2} (343v)!
3. Runs CP-SAT LNS around best 107 function-graph witnesses targeting 108!
"""
import json
import os
import subprocess
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def load_txt_pts(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def fiber_audit(name, pts):
    d = len(pts[0])
    print(f"\n[Fiber Audit] {name}: d={d}, |S|={len(pts)}", flush=True)
    best_ax, best_sing = -1, -1
    for ax in range(d):
        fib = Counter(p[:ax] + p[ax + 1:] for p in pts)
        hist = dict(sorted(Counter(fib.values()).items()))
        n_u = len(fib)
        print(f"  ax={ax}: |U|={n_u}, hist={hist}", flush=True)
        if n_u > best_sing:
            best_sing = n_u
            best_ax = ax
    return best_ax, best_sing


CPP_K72_FUNC_SRC = r"""
#include <bits/stdc++.h>
using namespace std;

// Bit-sliced K_{7/2}-coloring (pure function graph C_7^3 -> C_7^c, 343 base vertices!)
// With 1-step multi-blocker Kempe-shift insertions, (2,1) swaps, and ARW-ILS perturbations!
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

static const int N3 = 343;
int adj[N3][26];
uint8_t adj_mat[N3][N3];
// Conflict mask for color c in 0..6: {c-1, c, c+1} mod 7
uint8_t CMASK[7];

void init_graph() {
    for (int c = 0; c < 7; c++) {
        CMASK[c] = (uint8_t)((1 << c) | (1 << ((c + 1) % 7)) | (1 << ((c + 6) % 7)));
    }
    memset(adj_mat, 0, sizeof(adj_mat));
    for (int i = 0; i < N3; i++) {
        int x0 = i % 7, x1 = (i / 7) % 7, x2 = i / 49;
        int cnt = 0;
        for (int d0 = -1; d0 <= 1; d0++)
        for (int d1 = -1; d1 <= 1; d1++)
        for (int d2 = -1; d2 <= 1; d2++) {
            if (!d0 && !d1 && !d2) continue;
            int y0 = (x0 + d0 + 7) % 7, y1 = (x1 + d1 + 7) % 7, y2 = (x2 + d2 + 7) % 7;
            int j = y0 + 7 * y1 + 49 * y2;
            adj[i][cnt++] = j;
            adj_mat[i][j] = 1;
        }
    }
}

struct State {
    int8_t col[N3];
    uint8_t bcnt[N3][7]; // number of colored neighbors blocking color c
    int sz;

    void clear() {
        memset(col, -1, sizeof(col));
        memset(bcnt, 0, sizeof(bcnt));
        sz = 0;
    }
    inline uint8_t avail_mask(int u) const {
        uint8_t m = 0;
        for (int c = 0; c < 7; c++) if (bcnt[u][c] == 0) m |= (uint8_t)(1 << c);
        return m;
    }
    inline void set_col(int u, int c) {
        col[u] = (int8_t)c;
        sz++;
        int c0 = c, c1 = (c + 1) % 7, c2 = (c + 6) % 7;
        for (int k = 0; k < 26; k++) {
            int v = adj[u][k];
            bcnt[v][c0]++; bcnt[v][c1]++; bcnt[v][c2]++;
        }
    }
    inline void unset_col(int u) {
        int c = col[u];
        col[u] = -1;
        sz--;
        int c0 = c, c1 = (c + 1) % 7, c2 = (c + 6) % 7;
        for (int k = 0; k < 26; k++) {
            int v = adj[u][k];
            bcnt[v][c0]--; bcnt[v][c1]--; bcnt[v][c2]--;
        }
    }
    inline void recolor(int u, int nc) {
        unset_col(u);
        set_col(u, nc);
    }

    // Try 1-step Kempe-shift insertion of uncolored u with color c:
    // Collect all colored neighbors v of u conflicting with c.
    // Uncolor all of them temporarily, place u=c, and check by tiny DFS if all blockers can be recolored!
    bool try_kempe_insert(int u, int c, int max_blockers = 4) {
        if (col[u] != -1) return false;
        int blk[26], oldc[26], nb = 0;
        uint8_t cm = CMASK[c];
        for (int k = 0; k < 26; k++) {
            int v = adj[u][k];
            if (col[v] >= 0 && (cm & (1 << col[v]))) {
                if (nb >= max_blockers) return false;
                blk[nb] = v;
                oldc[nb] = col[v];
                nb++;
            }
        }
        if (nb == 0) { set_col(u, c); return true; }
        // Temporarily uncolor blockers and set u = c
        for (int i = 0; i < nb; i++) unset_col(blk[i]);
        set_col(u, c);

        // Tiny recursive backtracking to recolor blk[0..nb-1]
        auto dfs = [&](auto&& self, int idx) -> bool {
            if (idx == nb) return true;
            int v = blk[idx];
            for (int nc = 0; nc < 7; nc++) {
                if (bcnt[v][nc] == 0) {
                    set_col(v, nc);
                    if (self(self, idx + 1)) return true;
                    unset_col(v);
                }
            }
            return false;
        };
        if (dfs(dfs, 0)) return true;

        // Rollback
        unset_col(u);
        for (int i = 0; i < nb; i++) set_col(blk[i], oldc[i]);
        return false;
    }

    // Greedy direct + 1-step Kempe refill
    void kempe_refill(RNG& rng, int max_blk = 4) {
        int ord[N3];
        for (int i = 0; i < N3; i++) ord[i] = i;
        bool progress = true;
        while (progress) {
            progress = false;
            for (int i = N3 - 1; i > 0; i--) swap(ord[i], ord[rng.rint(i + 1)]);
            // First direct free inserts
            for (int i = 0; i < N3; i++) {
                int u = ord[i];
                if (col[u] != -1) continue;
                uint8_t am = avail_mask(u);
                if (am) {
                    int cs[7], nc = 0;
                    for (int c = 0; c < 7; c++) if (am & (1 << c)) cs[nc++] = c;
                    set_col(u, cs[rng.rint(nc)]);
                    progress = true;
                }
            }
            if (progress) continue;
            // Next 1-step Kempe-shift inserts!
            for (int i = 0; i < N3; i++) {
                int u = ord[i];
                if (col[u] != -1) continue;
                int c0 = rng.rint(7);
                for (int dc = 0; dc < 7; dc++) {
                    int c = (c0 + dc) % 7;
                    if (try_kempe_insert(u, c, max_blk)) {
                        progress = true;
                        break;
                    }
                }
                if (progress) break;
            }
        }
    }
};

int main(int argc, char** argv) {
    init_graph();
    string seed_path = argv[1];
    string out_path = argv[2];
    int n_threads = stoi(argv[3]);
    int ms_limit = stoi(argv[4]);
    int target = stoi(argv[5]);

    vector<int> seed_col(N3, -1);
    bool has_seed = false;
    if (seed_path != "NONE") {
        ifstream fin(seed_path);
        int x0, x1, x2, c;
        while (fin >> x0 >> x1 >> x2 >> c) {
            seed_col[x0 + 7 * x1 + 49 * x2] = c;
            has_seed = true;
        }
    }

    atomic<int> global_best(0);
    atomic<bool> stop_flag(false);
    mutex mtx;
    vector<int> best_cols(N3, -1);
    auto t0 = chrono::steady_clock::now();

    vector<thread> threads;
    for (int tid = 0; tid < n_threads; tid++) {
        threads.emplace_back([&, tid]() {
            RNG rng(0x517cc1b727220a95ULL * (tid + 1) + 998244353ULL);
            State st;
            auto record_best = [&]() {
                if (st.sz > global_best.load(memory_order_relaxed)) {
                    lock_guard<mutex> lk(mtx);
                    if (st.sz > global_best.load()) {
                        global_best.store(st.sz);
                        for (int i = 0; i < N3; i++) best_cols[i] = st.col[i];
                        if (st.sz >= target) stop_flag.store(true);
                    }
                }
            };

            long long restarts = 0;
            while (!stop_flag.load(memory_order_relaxed)) {
                restarts++;
                auto now = chrono::steady_clock::now();
                if (chrono::duration_cast<chrono::milliseconds>(now - t0).count() >= ms_limit) {
                    stop_flag.store(true);
                    break;
                }
                st.clear();
                if (has_seed && (tid % 2 == 0 || restarts % 3 == 0)) {
                    for (int i = 0; i < N3; i++) if (seed_col[i] >= 0) st.set_col(i, seed_col[i]);
                    // Perturb a random ball of size 6..18
                    int n_drop = 4 + rng.rint(14);
                    int center = rng.rint(N3);
                    for (int k = 0; k < 26 && n_drop > 0; k++) {
                        int v = adj[center][k];
                        if (st.col[v] >= 0 && rng.rint(2) == 0) { st.unset_col(v); n_drop--; }
                    }
                    if (st.col[center] >= 0) st.unset_col(center);
                }
                st.kempe_refill(rng, 4);
                record_best();

                // Save local best for ILS
                int8_t saved_col[N3];
                memcpy(saved_col, st.col, sizeof(saved_col));
                int saved_sz = st.sz;
                int no_imp = 0;

                while (no_imp < 1200 && !stop_flag.load(memory_order_relaxed)) {
                    if ((no_imp & 63) == 0) {
                        auto nw = chrono::steady_clock::now();
                        if (chrono::duration_cast<chrono::milliseconds>(nw - t0).count() >= ms_limit) {
                            stop_flag.store(true);
                            break;
                        }
                    }
                    // 1. Try random single-vertex recolor drift (free Kempe wiggle) + Kempe insert
                    int mode = rng.rint(12);
                    if (mode < 4) {
                        // Random free recolor of 1-3 colored vertices (zero size change!), then try Kempe insert nearby
                        for (int step = 0; step < 3; step++) {
                            int u = rng.rint(N3);
                            if (st.col[u] < 0) continue;
                            int oldc = st.col[u];
                            st.unset_col(u);
                            uint8_t am = st.avail_mask(u);
                            int cs[7], nc = 0;
                            for (int c = 0; c < 7; c++) if (am & (1 << c)) cs[nc++] = c;
                            st.set_col(u, cs[rng.rint(nc)]);
                        }
                        st.kempe_refill(rng, 4);
                    } else if (mode < 9) {
                        // Targeted (2,1)-swap: pick a colored u, uncolor u, try Kempe insert of TWO uncolored neighbors
                        int u = rng.rint(N3);
                        while (st.col[u] < 0) u = rng.rint(N3);
                        int oldc = st.col[u];
                        st.unset_col(u);
                        // Try to refill with Kempe (forcing u to stay uncolored first, or just general refill)
                        int best_before = st.sz + 1;
                        // Pick a random uncolored neighbor v of u and try to Kempe-insert v
                        int vlist[26], nv = 0;
                        for (int k = 0; k < 26; k++) {
                            int v = adj[u][k];
                            if (st.col[v] < 0) vlist[nv++] = v;
                        }
                        bool moved = false;
                        if (nv > 0) {
                            int v = vlist[rng.rint(nv)];
                            int c0 = rng.rint(7);
                            for (int dc = 0; dc < 7; dc++) {
                                if (st.try_kempe_insert(v, (c0 + dc) % 7, 4)) { moved = true; break; }
                            }
                        }
                        if (moved) {
                            st.kempe_refill(rng, 4);
                        } else {
                            st.set_col(u, oldc);
                        }
                    } else {
                        // Forced insertion kick: insert 1 or 2 uncolored vertices (evicting blockers), then Kempe refill!
                        int kicks = 1 + rng.rint(2);
                        for (int ki = 0; ki < kicks; ki++) {
                            int u = rng.rint(N3);
                            if (st.col[u] >= 0) continue;
                            int c = rng.rint(7);
                            uint8_t cm = CMASK[c];
                            for (int k = 0; k < 26; k++) {
                                int v = adj[u][k];
                                if (st.col[v] >= 0 && (cm & (1 << st.col[v]))) st.unset_col(v);
                            }
                            st.set_col(u, c);
                        }
                        st.kempe_refill(rng, 4);
                    }

                    if (st.sz > saved_sz) {
                        saved_sz = st.sz;
                        memcpy(saved_col, st.col, sizeof(saved_col));
                        no_imp = 0;
                        record_best();
                    } else if (st.sz == saved_sz) {
                        memcpy(saved_col, st.col, sizeof(saved_col));
                        no_imp++;
                    } else {
                        no_imp++;
                        // Revert if dropped too far below saved_sz
                        if (st.sz < saved_sz - 2 || (no_imp % 15 == 0)) {
                            st.clear();
                            for (int i = 0; i < N3; i++) if (saved_col[i] >= 0) st.set_col(i, saved_col[i]);
                        }
                    }
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    ofstream fout(out_path);
    fout << global_best.load() << "\n";
    for (int i = 0; i < N3; i++) {
        if (best_cols[i] >= 0) {
            int x0 = i % 7, x1 = (i / 7) % 7, x2 = i / 49;
            fout << x0 << " " << x1 << " " << x2 << " " << best_cols[i] << "\n";
        }
    }
    return 0;
}
"""


def verify_func_graph_4d(pts4):
    assert len(pts4) == len(set(pts4))
    base_seen = set()
    for p in pts4:
        b = p[:3]
        assert b not in base_seen, f"Non-function fiber at {b}!"
        base_seen.add(b)
    for i in range(len(pts4)):
        pi = pts4[i]
        for j in range(i + 1, len(pts4)):
            pj = pts4[j]
            assert not all((pi[k] - pj[k]) % 7 in (0, 1, 6) for k in range(4)), f"Conflict {pi} ~ {pj}!"
    return True


def main():
    t0 = time.time()
    # 1. Fiber audits
    pts108 = load_txt_pts("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    best_ax4, _ = fiber_audit("seed_d4_108.txt", pts108)
    pts367 = load_txt_pts("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")
    fiber_audit("seed_d5_367.txt", pts367)
    pts1092 = load_txt_pts("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k1_M1092.txt")
    fiber_audit("decoded_coset_d6_k1_M1092.txt", pts1092)

    # Also check seeds_c5_c7_d4_108.json for ANY pure function-graph 108!
    with open("/home/callard/shannon/research/02_discovery_stages/stage21/engines/seeds_c5_c7_d4_108.json") as f:
        s108_pool = json.load(f)
    print(f"\n[Pool Audit] seeds_c5_c7_d4_108.json keys/type: {type(s108_pool)}", flush=True)
    if isinstance(s108_pool, list):
        print(f"  {len(s108_pool)} entries", flush=True)
        for idx, item in enumerate(s108_pool[:5]):
            pts = item if isinstance(item[0], list) else item.get("vertices", item.get("pts", []))
            if pts:
                max_u = max(len({tuple(p[:ax] + p[ax+1:]) for p in pts}) for ax in range(4))
                print(f"  entry #{idx}: |S|={len(pts)}, max_func_proj={max_u}", flush=True)
    elif isinstance(s108_pool, dict):
        print(f"  dict keys: {list(s108_pool.keys())[:10]}", flush=True)

    # Create pure-func seed from seed_d4_108.txt along best_ax4 (drop 1 from each doubleton!)
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    seed_func_path = os.path.join(tmp_dir, "seed_func_d4.txt")
    seen_b = set()
    seed_pts = []
    for p in pts108:
        b = p[:best_ax4] + p[best_ax4 + 1:]
        c = p[best_ax4]
        if b not in seen_b:
            seen_b.add(b)
            seed_pts.append(b + (c,))
    with open(seed_func_path, "w") as f:
        for p in seed_pts:
            f.write(f"{p[0]} {p[1]} {p[2]} {p[3]}\n")
    print(f"\nCreated seed_func_d4 ({len(seed_pts)}v pure function graph from seed_d4_108 ax={best_ax4})", flush=True)

    # Compile and run C++ K_{7/2} Kempe-shift forge!
    cpp_p = os.path.join(tmp_dir, "k72_func_d4.cpp")
    bin_p = os.path.join(tmp_dir, "k72_func_d4")
    with open(cpp_p, "w") as f:
        f.write(CPP_K72_FUNC_SRC)
    env = os.environ.copy()
    env["TMPDIR"] = tmp_dir
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_p, "-o", bin_p], check=True, env=env)

    # Run 1: 15s COLD + SEEDED hybrid targeting 108!
    out_p = os.path.join(tmp_dir, "k72_func_d4_out.txt")
    print("\n=== Running 15s 8-thread C++ K_{7/2} Kempe-Shift Forge (target 108) ===", flush=True)
    subprocess.run([bin_p, seed_func_path, out_p, "8", "15000", "108"], check=True)
    with open(out_p) as f:
        best_sz = int(f.readline().strip())
        best_pts = [tuple(map(int, line.split())) for line in f if line.strip()]
    verify_func_graph_4d(best_pts)
    print(f"  [Hybrid Kempe Forge 15s]: CERTIFIED PURE FUNCTION GRAPH |S| = {best_sz} (0 conflicts)!", flush=True)

    # Run 2: 15s PURE COLD targeting 108!
    out_cold = os.path.join(tmp_dir, "k72_func_d4_cold.txt")
    print("=== Running 15s 8-thread PURE COLD C++ K_{7/2} Kempe-Shift Forge (target 108) ===", flush=True)
    subprocess.run([bin_p, "NONE", out_cold, "8", "15000", "108"], check=True)
    with open(out_cold) as f:
        cold_sz = int(f.readline().strip())
        cold_pts = [tuple(map(int, line.split())) for line in f if line.strip()]
    verify_func_graph_4d(cold_pts)
    print(f"  [PURE COLD Kempe Forge 15s]: CERTIFIED PURE FUNCTION GRAPH |S| = {cold_sz} (0 conflicts)!", flush=True)

    final_pts = best_pts if best_sz >= cold_sz else cold_pts
    final_sz = max(best_sz, cold_sz)
    out_witness = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow4_{final_sz}v.json"
    with open(out_witness, "w") as f:
        json.dump({"d": 4, "pure_function_graph": True, "size": final_sz, "vertices": [list(p) for p in final_pts]}, f)
    print(f"  Saved best pure function graph ({final_sz}v) -> {out_witness} (total t={time.time()-t0:.1f}s)", flush=True)

    # If still 107, test 30s CP-SAT LNS on 2-slices / 2-hop balls (size 98-150 base vertices free!)
    if final_sz == 107:
        print("\n=== Testing CP-SAT 2-Band LNS (98/343 base vertices free!) around 107v witness targeting 108 ===", flush=True)
        # Precompute C_7^3 neighbors
        pts3 = list(product(range(7), repeat=3))
        idx3 = {p: i for i, p in enumerate(pts3)}
        adj3 = [[] for _ in range(343)]
        for i, p in enumerate(pts3):
            for dt in product((-1, 0, 1), repeat=3):
                if any(dt):
                    q = tuple((p[k] + dt[k]) % 7 for k in range(3))
                    adj3[i].append(idx3[q])

        cur_map = {p[:3]: p[3] for p in final_pts}
        for ax in range(3):
            for start in range(7):
                # Unfreeze 2 consecutive slices along axis ax (98 base vertices = 686 binary vars!)
                free_set = {i for i, p in enumerate(pts3) if p[ax] in (start, (start + 1) % 7)}
                # Build CP-SAT over free_set
                m = cp_model.CpModel()
                x = {}
                for i in free_set:
                    p = pts3[i]
                    # Compute forbidden colors from FIXED neighbors outside free_set
                    forb = set()
                    for j in adj3[i]:
                        if j not in free_set:
                            c = cur_map.get(pts3[j])
                            if c is not None:
                                forb.update(((c - 1) % 7, c, (c + 1) % 7))
                    avail = [c for c in range(7) if c not in forb]
                    if avail:
                        for c in avail:
                            x[(i, c)] = m.NewBoolVar(f"x_{i}_{c}")
                        m.AddAtMostOne([x[(i, c)] for c in avail])
                # Cliques inside free_set: every 2^3-box inside free_set x 2-color pair {c, c+1}!
                # Or pairwise edges inside free_set:
                for i in free_set:
                    for j in adj3[i]:
                        if j in free_set and j > i:
                            for c1 in range(7):
                                if (i, c1) not in x:
                                    continue
                                for dc in (-1, 0, 1):
                                    c2 = (c1 + dc) % 7
                                    if (j, c2) in x:
                                        m.Add(x[(i, c1)] + x[(j, c2)] <= 1)
                fixed_cnt = sum(1 for i in range(343) if i not in free_set and pts3[i] in cur_map)
                m.Maximize(sum(x.values()))
                s = cp_model.CpSolver()
                s.parameters.num_search_workers = 8
                s.parameters.max_time_in_seconds = 5.0
                st = s.Solve(m)
                val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
                tot = fixed_cnt + val
                if tot >= 108 or start == 0:
                    print(f"  LNS ax={ax} band=({start},{(start+1)%7}): fixed={fixed_cnt} free_opt={val} -> total={tot} ({s.StatusName(st)} {s.WallTime():.2f}s)", flush=True)
                if tot >= 108:
                    new_pts = [pts3[i] + (cur_map[pts3[i]],) for i in range(343) if i not in free_set and pts3[i] in cur_map]
                    for (i, c), var in x.items():
                        if s.Value(var):
                            new_pts.append(pts3[i] + (c,))
                    verify_func_graph_4d(new_pts)
                    print(f"  *** BREAKTHROUGH!! PURE FUNCTION GRAPH alpha_func(C_7^4) = {len(new_pts)} CERTIFIED! ***", flush=True)
                    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow4_108v.json", "w") as wf:
                        json.dump({"d": 4, "pure_function_graph": True, "size": len(new_pts), "vertices": [list(p) for p in sorted(new_pts)]}, wf)
                    return


if __name__ == "__main__":
    main()
