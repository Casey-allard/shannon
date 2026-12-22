// Chunk 12 Goal C — Fast C++ plateau-LS hunter for alpha(C_7^2 ⊠ K_1) (3,969 verts)
// and alpha(C_7^2 ⊠ H_1) (441 verts)!
//
// Threshold to kick u = (1/9)*1_81 out of D_dyn^(2)(K_1):
//   r_0^2 * alpha(C_7^2 ⊠ K_1) / 9 > 1  <=>  alpha(C_7^2 ⊠ K_1) >= 96!
//   (Trivial product: alpha(C_7^2)*alpha(K_1) = 10*9 = 90; vt = 9*11.006916 = 99.062!)
//   (Hamiltonian C_9 cycle UB: alpha(C_7^2 ⊠ K_1) <= 4.5 * alpha(C_7^2 ⊠ H_1)!)
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra goal_c_c72_k1_hunt.cpp -o goal_c_c72_k1_hunt
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static constexpr int N_C72 = 49;
static constexpr int N_K1 = 81;
static constexpr int NV_K1 = N_C72 * N_K1; // 3969
static constexpr int NV_H1 = N_C72 * 9;    // 441

static inline bool c7_cl(int x, int y) { int d=(x-y+7)%7; return d<=1 || d==6; }
static inline bool c9_cl(int x, int y) { int d=(x-y+9)%9; return d<=1 || d==8; }
static inline bool h1_cl(int x, int y) { int d=(x-y+9)%9; return d==0 || (d>=2 && d<=7); }

static uint16_t ADJ_K1[NV_K1][188];
static int DEG_K1[NV_K1];
static uint16_t ADJ_H1[NV_H1][62];
static int DEG_H1[NV_H1];

static void init_graphs() {
    for (int u = 0; u < NV_K1; u++) {
        int c1 = u / 81, k1 = u % 81;
        int x1 = c1 / 7, y1 = c1 % 7, a1 = k1 / 9, b1 = k1 % 9;
        int idx = 0;
        for (int v = 0; v < NV_K1; v++) {
            if (u == v) continue;
            int c2 = v / 81, k2 = v % 81;
            int x2 = c2 / 7, y2 = c2 % 7, a2 = k2 / 9, b2 = k2 % 9;
            if (c7_cl(x1,x2) && c7_cl(y1,y2) && h1_cl(a1,a2) && c9_cl(b1,b2)) {
                ADJ_K1[u][idx++] = (uint16_t)v;
            }
        }
        DEG_K1[u] = idx;
    }
    for (int u = 0; u < NV_H1; u++) {
        int c1 = u / 9, a1 = u % 9;
        int x1 = c1 / 7, y1 = c1 % 7;
        int idx = 0;
        for (int v = 0; v < NV_H1; v++) {
            if (u == v) continue;
            int c2 = v / 9, a2 = v % 9;
            int x2 = c2 / 7, y2 = c2 % 7;
            if (c7_cl(x1,x2) && c7_cl(y1,y2) && h1_cl(a1,a2)) {
                ADJ_H1[u][idx++] = (uint16_t)v;
            }
        }
        DEG_H1[u] = idx;
    }
}

struct Res { int sz = 0; vector<int> verts; };

template<int NV, int MAXD>
static Res plateau_ls(const uint16_t adj[NV][MAXD], const int deg[NV], int steps, uint64_t seed) {
    mt19937_64 rng(seed);
    uint8_t in_I[NV]{}, best_in[NV]{};
    int conf[NV]{};
    vector<int> sel; sel.reserve(150);
    vector<int> perm(NV); iota(perm.begin(), perm.end(), 0); shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) if (!in_I[u] && conf[u] == 0) {
        in_I[u] = 1; sel.push_back(u);
        for (int i = 0; i < deg[u]; i++) conf[adj[u][i]]++;
    }
    int cur = (int)sel.size(), best = cur;
    memcpy(best_in, in_I, NV);
    vector<int> dr, ad, fc; fc.reserve(512);
    for (int st = 0; st < steps; st++) {
        double frac = double(st) / double(steps);
        double T = 1.2 * pow(0.03 / 1.2, frac);
        int kd = (rng() % 5 < 3) ? 1 : ((rng() % 4 < 3) ? 2 : 3);
        if (kd > cur) kd = cur;
        dr.clear();
        for (int i = 0; i < kd; i++) {
            int p = int(rng() % sel.size()); int u = sel[p]; sel[p] = sel.back(); sel.pop_back();
            in_I[u] = 0; cur--;
            for (int k = 0; k < deg[u]; k++) conf[adj[u][k]]--;
            dr.push_back(u);
        }
        fc.clear();
        for (int u : dr) {
            for (int k = 0; k < deg[u]; k++) { int v = adj[u][k]; if (!in_I[v] && conf[v] == 0) fc.push_back(v); }
            if (!in_I[u] && conf[u] == 0) fc.push_back(u);
        }
        shuffle(fc.begin(), fc.end(), rng);
        ad.clear();
        for (int v : fc) if (!in_I[v] && conf[v] == 0) {
            in_I[v] = 1; sel.push_back(v); ad.push_back(v); cur++;
            for (int k = 0; k < deg[v]; k++) conf[adj[v][k]]++;
        }
        int delta = (int)ad.size() - kd;
        if (cur > best) { best = cur; memcpy(best_in, in_I, NV); }
        if (delta < 0 && uniform_real_distribution<double>(0.0, 1.0)(rng) >= exp(delta / T)) {
            for (int v : ad) { in_I[v] = 0; cur--; for (int k = 0; k < deg[v]; k++) conf[adj[v][k]]--; }
            sel.resize(sel.size() - ad.size());
            for (int u : dr) { in_I[u] = 1; sel.push_back(u); cur++; for (int k = 0; k < deg[u]; k++) conf[adj[u][k]]++; }
        }
    }
    Res r; r.sz = best;
    for (int u = 0; u < NV; u++) if (best_in[u]) r.verts.push_back(u);
    return r;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) oss << ","; oss << v[i]; }
    oss << "]"; return oss.str();
}

int main(int argc, char** argv) {
    init_graphs();
    string out_json = "goal_c_c72_k1_results.json";
    if (argc > 1) out_json = argv[1];
    auto t0 = chrono::steady_clock::now();
    cout << "deg(C_7^2 ⊠ K_1)=" << DEG_K1[0] << ", deg(C_7^2 ⊠ H_1)=" << DEG_H1[0] << endl;

    int n_threads = 8;
    mutex mtx;
    Res best_h1, best_k1;
    {
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
            for (int tr = tid; tr < 128; tr += n_threads) {
                auto r = plateau_ls<NV_H1, 62>(ADJ_H1, DEG_H1, 80000, 0xC72900 + tr * 997);
                lock_guard<mutex> lk(mtx);
                if (r.sz > best_h1.sz) best_h1 = std::move(r);
            }
        });
        for (auto& th : ths) th.join();
    }
    cout << "Best C_7^2 ⊠ H_1: |I|=" << best_h1.sz << " (C_9 Ham UB <= " << 4.5 * best_h1.sz << ")" << endl;
    {
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
            for (int tr = tid; tr < 128; tr += n_threads) {
                auto r = plateau_ls<NV_K1, 188>(ADJ_K1, DEG_K1, 200000, 0xC72810 + tr * 7919);
                lock_guard<mutex> lk(mtx);
                if (r.sz > best_k1.sz) best_k1 = std::move(r);
            }
        });
        for (auto& th : ths) th.join();
    }
    cout << "Best C_7^2 ⊠ K_1: |I|=" << best_k1.sz << " (threshold to kick u=(1/9)*1_81 is 96!)" << endl;

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf(out_json);
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n"
       << "  \"best_c72_h1\": {\"size\": " << best_h1.sz << ", \"verts\": " << vec_to_json(best_h1.verts) << "},\n"
       << "  \"best_c72_k1\": {\"size\": " << best_k1.sz << ", \"verts\": " << vec_to_json(best_k1.verts) << "}\n"
       << "}\n";
    cout << "Saved " << out_json << " in " << el << " s" << endl;
    return 0;
}
