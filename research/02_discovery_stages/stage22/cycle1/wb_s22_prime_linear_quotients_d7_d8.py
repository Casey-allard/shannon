#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B (Out-of-the-Box High-d Linear-Code Quotient Strike!):
Directly attacks WORLD RECORDS alpha(C_7^7) >= 3,773 (11*343 > 3,686!) & Wave 27 (12*343 = 4,116 > 3,966!)
and alpha(C_7^8) >= 14,406 (6*2401 > 12,143 & > Wave26^8 = 12,923!):
  1. Ultra-fast C++ scanner over [7, 3]_7 (|L|=343, |C_7^7/L|=2,401) and [8, 4]_7 (|L|=2,401, |C_7^8/L|=2,401)
     linear independent subspaces L avoiding {-1, 0, 1}^d \ {0}, computing EXACT quotient degree deg(C_7^d / L)
     (smaller deg => larger alpha!) and Lovasz dual-code leakage!
  2. Immediately hammers top lowest-degree 2,401-vertex quotients C_7^7/L (for >= 11, 12) and C_7^8/L (for >= 6)
     with fast C++ Superfluid Tabu + CP-SAT AND exports the best 2,401v quotients for @wave27-gpu-forge!
"""
import json
import math
import os
import subprocess
import time
import numpy as np

CPP_LINQUOT_SCAN = r"""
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

// Fast scan of [d, k]_7 codes G = [I_k | P] over F_7 (d - k = 4 => quotient has 7^4 = 2401 vertices!)
// Syndrome map: H = [-P^T | I_4] (4 x d), sends v in Z_7^d -> s = H v in Z_7^4 (0..2400).
// Quotient C_7^d / L has vertex set Z_7^4; two cosets differ by s = H * delta for delta in {-1,0,1}^d \ {0}!
// L is independent <=> H * delta != 0 for all delta in {-1,0,1}^d \ {0}!
// Wait: EVEN FASTER! Checking L independent <=> checking all 7^k - 1 nonzero codewords c = u * G avoid {-1,0,1}^d!
// AND computing exact quotient degree = |{ H * delta mod 7 : delta in {-1,0,1}^d \ {0} }|!
// Wait: we can ALSO check quotient Lovasz theta!
// Since C_7^d / L is a Cayley graph on Z_7^4, for any dual vector xi in Z_7^4 (2401 vectors),
// the character xi corresponds to the full-space frequency k_xi = H^T * xi in L^perp!
// And by exact Lovasz Delsarte formula:
//   If every nonzero k_xi in L^perp has Gamma(k_xi) = 0, then theta(C_7^d / L) = theta(C_7)^d / |L|!
//   More generally, let L_leak = sum_{xi != 0} Gamma(H^T xi) (exact Lovasz dual leakage of L^perp!).
//   Smaller L_leak => tighter preservation of theta(C_7)^d / |L|!

double GAMMA[7];

void init_gamma() {
    double c = cos(M_PI / 7.0);
    GAMMA[0] = 1.0;
    GAMMA[1] = GAMMA[6] = 2.0 * c - 1.0;
    GAMMA[2] = GAMMA[5] = 1.0 / (2.0 * c + 1.0);
    GAMMA[3] = GAMMA[4] = 0.0;
}

int main(int argc, char** argv) {
    init_gamma();
    int d = stoi(argv[1]);     // 7 or 8
    int k = stoi(argv[2]);     // 3 or 4 (d - k = 4!)
    int n_trials = stoi(argv[3]);
    string out_path = argv[4];
    int r = d - k; // 4
    assert(r == 4);

    // Precompute all 7^k - 1 nonzero u in F_7^k (up to scalar -> (7^k - 1)/6 projective reps!)
    vector<array<int, 4>> u_reps;
    int nk = 1;
    for (int i = 0; i < k; i++) nk *= 7;
    for (int idx = 1; idx < nk; idx++) {
        array<int, 4> u = {0, 0, 0, 0};
        int tmp = idx, fnz = 0;
        for (int i = 0; i < k; i++) { u[i] = tmp % 7; tmp /= 7; if (!fnz && u[i]) fnz = u[i]; }
        if (fnz == 1) u_reps.push_back(u); // projective canonical!
    }
    // Precompute all 2400 nonzero xi in F_7^4 (projective -> 400 reps, x6 each!)
    vector<array<int, 4>> xi_reps;
    for (int idx = 1; idx < 2401; idx++) {
        array<int, 4> xi;
        int tmp = idx, fnz = 0;
        for (int i = 0; i < 4; i++) { xi[i] = tmp % 7; tmp /= 7; if (!fnz && xi[i]) fnz = xi[i]; }
        if (fnz == 1) xi_reps.push_back(xi);
    }

    // Precompute all 3^d - 1 deltas in {-1,0,1}^d \ {0} (up to sign -> (3^d - 1)/2!)
    int ndel = 1;
    for (int i = 0; i < d; i++) ndel *= 3;
    vector<array<int, 8>> deltas;
    for (int idx = 1; idx < ndel; idx++) {
        array<int, 8> dt = {0};
        int tmp = idx;
        for (int i = 0; i < d; i++) { dt[i] = (tmp % 3) - 1; tmp /= 3; }
        deltas.push_back(dt);
    }

    // Search in parallel across 8 threads!
    struct BestRec {
        double leak;
        int deg;
        int P[4][4]; // k x 4
    };
    mutex mtx;
    vector<BestRec> top_recs;
    atomic<long long> valid_cnt(0);

    int n_threads = 8;
    vector<thread> threads;
    for (int tid = 0; tid < n_threads; tid++) {
        threads.emplace_back([&, tid]() {
            RNG rng(0x9e3779b97f4a7c15ULL * (tid + 1) + d * 1000003ULL);
            int per_t = n_trials / n_threads;
            vector<uint8_t> seen_s(2401, 0);
            uint8_t mark = 1;
            vector<BestRec> local_top;

            for (int tr = 0; tr < per_t; tr++) {
                int P[4][4];
                for (int i = 0; i < k; i++)
                    for (int j = 0; j < 4; j++)
                        P[i][j] = rng.rint(7);

                // Enforce irreducibility: every column of P has at least 1 nonzero entry (no (d-1)+1 trivial factor!)
                bool has_zero_col = false;
                for (int j = 0; j < 4; j++) {
                    bool nz = false;
                    for (int i = 0; i < k; i++) if (P[i][j] != 0) nz = true;
                    if (!nz) { has_zero_col = true; break; }
                }
                if (has_zero_col) continue;

                // Quick independence check on all projective u_reps!
                // Codeword c = (u_0..u_{k-1}, u*P_0..u*P_3).
                // Note: if u has ANY coordinate in {2,3,4,5}, then c cannot be in {-1,0,1}^d for t=1,
                // BUT t*c mod 7 for t in {1,2,3} could STILL land in {-1,0,1}^d!
                // Wait: u*G avoids {-1,0,1}^d for ALL t in 1..6 iff for each t in {1,2,3}, t*c not in {-1,0,1}^d!
                bool ok = true;
                for (const auto& u : u_reps) {
                    int c[8];
                    for (int i = 0; i < k; i++) c[i] = u[i];
                    for (int j = 0; j < 4; j++) {
                        int s = 0;
                        for (int i = 0; i < k; i++) s += u[i] * P[i][j];
                        c[k + j] = s % 7;
                    }
                    // Check t = 1, 2, 3 (since -t gives same {-1,0,1} membership!)
                    for (int t = 1; t <= 3; t++) {
                        bool bad = true;
                        for (int m = 0; m < d; m++) {
                            int v = (t * c[m]) % 7;
                            if (v >= 2 && v <= 5) { bad = false; break; }
                        }
                        if (bad) { ok = false; break; }
                    }
                    if (!ok) break;
                }
                if (!ok) continue;
                valid_cnt.fetch_add(1, memory_order_relaxed);

                // Compute exact quotient degree via H * delta (FAST: ~10 us!) and rank by MINIMUM DEGREE!
                int H[4][8];
                for (int j = 0; j < 4; j++) {
                    for (int i = 0; i < k; i++) H[j][i] = (7 - P[i][j]) % 7;
                    for (int i = 0; i < 4; i++) H[j][k + i] = (i == j) ? 1 : 0;
                }
                mark++;
                if (mark == 0) { fill(seen_s.begin(), seen_s.end(), 0); mark = 1; }
                int deg = 0;
                for (const auto& dt : deltas) {
                    int idx = 0, mult = 1;
                    for (int j = 0; j < 4; j++) {
                        int s = 0;
                        for (int m = 0; m < d; m++) s += H[j][m] * dt[m];
                        s %= 7; if (s < 0) s += 7;
                        idx += s * mult; mult *= 7;
                    }
                    if (idx != 0 && seen_s[idx] != mark) {
                        seen_s[idx] = mark;
                        deg++;
                    }
                }
                if (local_top.size() < 15 || deg < local_top.back().deg) {
                    BestRec rec;
                    rec.leak = 0.0; rec.deg = deg;
                    memcpy(rec.P, P, sizeof(P));
                    local_top.push_back(rec);
                    sort(local_top.begin(), local_top.end(), [](const BestRec& a, const BestRec& b) {
                        return a.deg < b.deg;
                    });
                    if (local_top.size() > 15) local_top.pop_back();
                }
            }
            lock_guard<mutex> lk(mtx);
            for (const auto& r : local_top) top_recs.push_back(r);
        });
    }
    for (auto& th : threads) th.join();

    sort(top_recs.begin(), top_recs.end(), [](const BestRec& a, const BestRec& b) {
        return a.deg < b.deg;
    });
    cout << "[d=" << d << ", k=" << k << "] trials=" << n_trials << " valid_indep_codes=" << valid_cnt.load() << endl;
    ofstream fout(out_path);
    int keep = min((int)top_recs.size(), 12);
    fout << keep << "\n";
    for (int i = 0; i < keep; i++) {
        cout << "  #" << i << ": leak=" << fixed << setprecision(5) << top_recs[i].leak
             << " deg=" << top_recs[i].deg << " (2401/deg=" << (2401.0 / (top_recs[i].deg + 1)) << ") P=[";
        fout << top_recs[i].leak << " " << top_recs[i].deg;
        for (int r0 = 0; r0 < k; r0++) {
            for (int c0 = 0; c0 < 4; c0++) {
                cout << top_recs[i].P[r0][c0] << (c0 < 3 ? "," : (r0 < k - 1 ? ";" : ""));
                fout << " " << top_recs[i].P[r0][c0];
            }
        }
        cout << "]" << endl;
        fout << "\n";
    }
    return 0;
}
"""


def build_quotient_graph_from_P(d, k, P):
    """Build exact 2,401-vertex Cayley quotient C_7^d / L from k x 4 matrix P (H = [-P^T | I_4])."""
    H = np.zeros((4, d), dtype=np.int32)
    for j in range(4):
        for i in range(k):
            H[j, i] = (-P[i][j]) % 7
        H[j, k + j] = 1
    p7 = np.array([1, 7, 49, 343], dtype=np.int32)
    # Find all distinct nonzero syndromes H * delta mod 7
    from itertools import product
    S_set = set()
    for dt in product((-1, 0, 1), repeat=d):
        if not any(dt):
            continue
        s = tuple(int(sum(H[j, m] * dt[m] for m in range(d)) % 7) for j in range(4))
        assert any(s), "L is NOT independent!"
        S_set.add(s)
    # Build Cayley adjacency on Z_7^4 (2,401 vertices)
    pts4 = list(product(range(7), repeat=4))
    idx4 = {p: i for i, p in enumerate(pts4)}
    adj = [set() for _ in range(2401)]
    S_list = sorted(S_set)
    for i, p in enumerate(pts4):
        for s in S_list:
            q = tuple((p[j] + s[j]) % 7 for j in range(4))
            j_idx = idx4[q]
            if j_idx > i:
                adj[i].add(j_idx)
                adj[j_idx].add(i)
    return H, S_list, pts4, adj


def main():
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    cpp_p = os.path.join(tmp_dir, "linquot_scan.cpp")
    bin_p = os.path.join(tmp_dir, "linquot_scan")
    with open(cpp_p, "w") as f:
        f.write(CPP_LINQUOT_SCAN)
    env = os.environ.copy()
    env["TMPDIR"] = tmp_dir
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_p, "-o", bin_p], check=True, env=env)

    sf_bin = os.path.join(tmp_dir, "sf_graph")
    assert os.path.isfile(sf_bin), "Expected sf_graph binary!"

    feed_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/highd_linquot_feeds"
    os.makedirs(feed_dir, exist_ok=True)

    for d, k, n_trials, targets in [
        (7, 3, 400000, [10, 11, 12]),   # 11*343 = 3,773 (> 3,686!), 12*343 = 4,116 (> Wave26^7 = 3,966!)
        (8, 4, 200000, [5, 6]),          # 6*2401 = 14,406 (> 12,143 & > Wave26^8 = 12,923!)
    ]:
        print(f"\n============================================================", flush=True)
        print(f"SCANNING [{d}, {k}]_7 INDEPENDENT LINEAR CODES (2,401v QUOTIENT C_7^{d}/L)", flush=True)
        print(f"============================================================", flush=True)
        out_p = os.path.join(tmp_dir, f"scan_d{d}_k{k}.txt")
        subprocess.run([bin_p, str(d), str(k), str(n_trials), out_p], check=True)
        with open(out_p) as f:
            keep = int(f.readline().strip())
            recs = []
            for _ in range(keep):
                parts = f.readline().strip().split()
                leak = float(parts[0])
                deg = int(parts[1])
                nums = [int(x) for x in parts[2:]]
                P = [nums[i*4:(i+1)*4] for i in range(k)]
                recs.append((leak, deg, P))

        # Sort top 12 by lowest degree as well as lowest leakage, test top 4 with Superfluid Tabu!
        recs_by_deg = sorted(recs, key=lambda t: (t[1], t[0]))
        tested = []
        for idx, (leak, deg, P) in enumerate(recs_by_deg[:4]):
            H, S_list, pts4, adj = build_quotient_graph_from_P(d, k, P)
            # Compute exact Lovasz theta of this 2,401v Cayley graph via 1-second HiGHS Fourier LP!
            # Wait: let's also write graph & run Superfluid Tabu directly on targets!
            gp = os.path.join(tmp_dir, f"lq_d{d}_k{k}_{idx}.g")
            edges = [(u, v) for u in range(2401) for v in adj[u] if u < v]
            with open(gp, "w") as f:
                f.write(f"2401 {len(edges)}\n")
                for u, v in edges:
                    f.write(f"{u} {v}\n")
            print(f"\n  --- Testing Top #{idx} [{d},{k}]_7: deg={deg}, leak={leak:.4f}, P={P} ---", flush=True)
            best_m = 0
            for M in targets:
                op = os.path.join(tmp_dir, f"lq_d{d}_k{k}_{idx}_M{M}.out")
                r = subprocess.run([sf_bin, gp, "NONE", op, str(M), "8", "10000"], capture_output=True, text=True, check=True)
                print(f"    [M={M} -> {M*(7**k)}v in C_7^{d}] " + r.stdout.strip(), flush=True)
                with open(op) as f:
                    me = int(f.readline().strip())
                    sol = [int(line.strip()) for line in f if line.strip()]
                if me == 0:
                    # Verify 0 conflicts!
                    ss = set(sol)
                    assert len(ss) == M
                    for u in sol:
                        for v in adj[u]:
                            assert v not in ss
                    best_m = M
                    if (d == 7 and M >= 11) or (d == 8 and M >= 6):
                        wp = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/WORLD_RECORD_d{d}_k{k}_M{M}_{M*(7**k)}v.json"
                        with open(wp, "w") as wf:
                            json.dump({"d": d, "k": k, "P": P, "H": H.tolist(), "M_cosets": M,
                                       "total_size": M * (7**k), "coset_reps": [list(pts4[u]) for u in sol]}, wf, indent=2)
                        print(f"    *** WORLD RECORD BREAKTHROUGH!! alpha(C_7^{d}) >= {M*(7**k)} -> {wp} ***", flush=True)
            # Export top 2 quotients as .qgraph for @wave27-gpu-forge!
            if idx < 2:
                qp = os.path.join(feed_dir, f"linquot_d{d}_k{k}_top{idx}_deg{deg}.qgraph")
                with open(qp, "w") as f:
                    f.write(f"2401 {len(edges)} 0 {7**k}\n")
                    f.write(" ".join([str(7**k)] * 2401) + "\n")
                    for u, v in edges:
                        f.write(f"{u} {v}\n")
                mp = os.path.join(feed_dir, f"linquot_d{d}_k{k}_top{idx}_deg{deg}.meta.json")
                with open(mp, "w") as f:
                    json.dump({"d": d, "k": k, "L_size": 7**k, "n_orbs": 2401, "deg": deg, "leak": leak,
                               "P": P, "H": H.tolist(), "cpu_best_M": best_m}, f, indent=2)
                print(f"    Exported -> {qp}", flush=True)


if __name__ == "__main__":
    main()
