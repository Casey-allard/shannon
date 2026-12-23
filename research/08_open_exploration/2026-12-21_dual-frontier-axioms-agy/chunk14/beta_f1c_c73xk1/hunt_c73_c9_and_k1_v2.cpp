// Chunk 14 Goal B (v2) — Deep C_7^3 ⊠ C_9 and C_7^3 ⊠ K_1 (full + Z_3) attack
//   1. C_7^3 ⊠ C_9 (3,087 verts, deg=80): k-SA & warm-started DLS targeting 134..148!
//      (Notice: C_7^2 ⊠ C_9 hit 44 = ⌊9*10/2⌋ - 1; here ⌊9*33/2⌋ = 148!)
//   2. C_7^3 ⊠ K_1 (27,783 verts): k-SA targeting K=298, 299, 300, 312 (warm from 297!)
//   3. Z_3 quotients of C_7^3 ⊠ K_1 (da=3, db=3*d, 9,261 verts): k-SA targeting K=100, 101, 102, 104 (=> 300..312!)
#include <algorithm>
#include <array>
#include <atomic>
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
#include <string>
#include <thread>
#include <vector>

using namespace std;

static inline bool c7_cl(int x, int y) { int d = (x - y + 7) % 7; return d <= 1 || d == 6; }
static inline bool c9_cl(int x, int y) { int d = (x - y + 9) % 9; return d <= 1 || d == 8; }
static inline bool h1_cl(int x, int y) { int d = (x - y + 9) % 9; return d == 0 || (d >= 2 && d <= 7); }

static constexpr int NV_C9 = 343 * 9;   // 3087
static constexpr int MAXD_C9 = 80;
static uint16_t ADJ_C9[NV_C9][MAXD_C9];
static uint64_t BIT_C9[NV_C9][49];

static constexpr int CN_C73 = 27;
static constexpr int CN_K1 = 21;
static uint16_t C73_CN[343][CN_C73];
static uint8_t K1_CN[81][CN_K1];
static uint8_t C73_MAT[343][343];
static uint8_t K1_MAT[81][81];

static void init_all() {
    for (int u = 0; u < 343; u++) {
        int x1 = u / 49, y1 = (u / 7) % 7, z1 = u % 7, d = 0;
        for (int v = 0; v < 343; v++) {
            int x2 = v / 49, y2 = (v / 7) % 7, z2 = v % 7;
            bool cl = c7_cl(x1, x2) && c7_cl(y1, y2) && c7_cl(z1, z2);
            C73_MAT[u][v] = cl ? 1 : 0;
            if (cl) C73_CN[u][d++] = (uint16_t)v;
        }
    }
    for (int u = 0; u < 81; u++) {
        int a1 = u / 9, b1 = u % 9, d = 0;
        for (int v = 0; v < 81; v++) {
            int a2 = v / 9, b2 = v % 9;
            bool cl = h1_cl(a1, a2) && c9_cl(b1, b2);
            K1_MAT[u][v] = cl ? 1 : 0;
            if (cl) K1_CN[u][d++] = (uint8_t)v;
        }
    }
    memset(BIT_C9, 0, sizeof(BIT_C9));
    for (int u = 0; u < NV_C9; u++) {
        int c1 = u / 9, b1 = u % 9, d = 0;
        for (int i = 0; i < CN_C73; i++) {
            int c2 = C73_CN[c1][i];
            for (int db = -1; db <= 1; db++) {
                int v = c2 * 9 + ((b1 + db + 9) % 9);
                if (v == u) continue;
                ADJ_C9[u][d++] = (uint16_t)v;
                BIT_C9[u][v >> 6] |= (1ULL << (v & 63));
            }
        }
        if (d != MAXD_C9) { cerr << "BUG C9 deg=" << d << "\n"; exit(1); }
    }
}

static bool verify_c9(const vector<int>& verts) {
    uint8_t mark[NV_C9]{};
    for (int u : verts) {
        if (u < 0 || u >= NV_C9 || mark[u]) return false;
        mark[u] = 1;
    }
    for (int u : verts) for (int i = 0; i < MAXD_C9; i++) if (mark[ADJ_C9[u][i]]) return false;
    return true;
}

static bool verify_k1(const vector<int>& verts) {
    vector<uint8_t> mark(343 * 81, 0);
    for (int u : verts) {
        if (u < 0 || u >= 343 * 81 || mark[u]) return false;
        mark[u] = 1;
    }
    for (size_t i = 0; i < verts.size(); i++) {
        int u = verts[i], cu = u / 81, ku = u % 81;
        for (size_t j = i + 1; j < verts.size(); j++) {
            int v = verts[j];
            if (C73_MAT[cu][v / 81] && K1_MAT[ku][v % 81]) return false;
        }
    }
    return true;
}

static mutex g_mtx;
static int g_best_c9 = 0;
static vector<int> g_best_c9_v;
static string g_best_c9_tag;
static int g_best_k1 = 0;
static vector<pair<string, vector<int>>> g_k1_hits;

static void rec_c9(const string& tag, const vector<int>& v) {
    if (!verify_c9(v)) { cerr << "INVALID C9 " << tag << "\n"; exit(2); }
    lock_guard<mutex> lk(g_mtx);
    if ((int)v.size() > g_best_c9) {
        g_best_c9 = (int)v.size();
        g_best_c9_v = v;
        g_best_c9_tag = tag;
        cout << "[C73xC9 NEW BEST] " << tag << " |I|=" << g_best_c9 << endl;
    }
}

static void rec_k1(const string& tag, const vector<int>& v) {
    if (!verify_k1(v)) { cerr << "INVALID K1 " << tag << "\n"; exit(2); }
    lock_guard<mutex> lk(g_mtx);
    if ((int)v.size() > g_best_k1) {
        g_best_k1 = (int)v.size();
        cout << "[C73xK1 NEW BEST] " << tag << " |I|=" << g_best_k1 << endl;
    }
    if ((int)v.size() >= 298) {
        vector<int> sv = v; sort(sv.begin(), sv.end());
        g_k1_hits.push_back({tag, sv});
    }
}

// Fast k-SA on C_7^3 ⊠ C_9 (minimizing E(S) to 0 for target K)
static void ksa_c9(const string& tag, uint64_t seed, double seconds, int K, const vector<int>* warm = nullptr) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();
    uint8_t in_S[NV_C9]{};
    int conf[NV_C9]{};
    vector<int> S; S.reserve(K);
    int E = 0;
    auto add_s = [&](int u) { in_S[u] = 1; S.push_back(u); E += conf[u]; for (int i = 0; i < MAXD_C9; i++) conf[ADJ_C9[u][i]]++; };
    auto rem_v = [&](int u) { in_S[u] = 0; for (int i = 0; i < MAXD_C9; i++) conf[ADJ_C9[u][i]]--; E -= conf[u]; };
    if (warm) for (int u : *warm) if ((int)S.size() < K && !in_S[u]) add_s(u);
    while ((int)S.size() < K) { int v = (int)(rng() % NV_C9); if (!in_S[v]) add_s(v); }
    int best_E = E;
    long long step = 0;
    double T0 = 0.85, T1 = 0.12, lr = log(T1 / T0);
    while (true) {
        step++;
        if ((step & 2047) == 0) if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        if (E == 0) { rec_c9(tag, S); return; }
        double T = T0 * exp(lr * fmod((double)step / 200000.0, 1.0));
        int ui = -1;
        if (u01(rng) < 0.7) {
            for (int t = 0; t < 20; t++) { int idx = (int)(rng() % K); if (conf[S[idx]] > 0) { ui = idx; break; } }
        }
        if (ui < 0) ui = (int)(rng() % K);
        int u = S[ui];
        int v = -1, bc = 1000;
        for (int t = 0; t < 8; t++) {
            int cv = (int)(rng() % NV_C9); if (in_S[cv]) continue;
            int adj = (BIT_C9[u][cv >> 6] & (1ULL << (cv & 63))) ? 1 : 0;
            if (conf[cv] - adj < bc) { bc = conf[cv] - adj; v = cv; }
        }
        if (v < 0) continue;
        int adj = (BIT_C9[u][v >> 6] & (1ULL << (v & 63))) ? 1 : 0;
        int dE = conf[v] - conf[u] - adj;
        if (dE <= 0 || u01(rng) < exp(-(double)dE / T)) {
            rem_v(u); S[ui] = v; in_S[v] = 1; E += conf[v];
            for (int i = 0; i < MAXD_C9; i++) conf[ADJ_C9[v][i]]++;
            if (E < best_E) best_E = E;
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[C9 k-SA] " << tag << " K=" << K << " best_E=" << best_E << " steps=" << step << endl;
}

// Fast k-SA on C_7^3 ⊠ C_9 climbing K dynamically: whenever E==0, add a random vertex and keep going!
static void climb_c9(const string& tag, uint64_t seed, double seconds, const vector<int>* warm = nullptr) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();
    uint8_t in_S[NV_C9]{};
    int conf[NV_C9]{};
    vector<int> S; S.reserve(160);
    int E = 0;
    auto add_s = [&](int u) { in_S[u] = 1; S.push_back(u); E += conf[u]; for (int i = 0; i < MAXD_C9; i++) conf[ADJ_C9[u][i]]++; };
    auto rem_v = [&](int u) { in_S[u] = 0; for (int i = 0; i < MAXD_C9; i++) conf[ADJ_C9[u][i]]--; E -= conf[u]; };
    if (warm) for (int u : *warm) if (!in_S[u]) add_s(u);
    for (int v = 0; v < NV_C9; v++) if (!in_S[v] && conf[v] == 0) add_s(v);
    rec_c9(tag, S);
    // Target K = |S| + 1
    while ((int)S.size() < 149) {
        int v = (int)(rng() % NV_C9);
        if (!in_S[v]) { add_s(v); break; }
    }
    long long step = 0;
    double T0 = 0.75, T1 = 0.12, lr = log(T1 / T0);
    while (true) {
        step++;
        if ((step & 2047) == 0) if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        if (E == 0) {
            rec_c9(tag, S);
            // Greedily add any free
            for (int v = 0; v < NV_C9; v++) if (!in_S[v] && conf[v] == 0) { add_s(v); rec_c9(tag, S); }
            // Step up to K+1!
            int bv = -1, bc = 1000;
            for (int v = 0; v < NV_C9; v++) if (!in_S[v] && conf[v] < bc) { bc = conf[v]; bv = v; }
            add_s(bv);
            continue;
        }
        int K = (int)S.size();
        double T = T0 * exp(lr * fmod((double)step / 150000.0, 1.0));
        int ui = -1;
        if (u01(rng) < 0.75) {
            for (int t = 0; t < 24; t++) { int idx = (int)(rng() % K); if (conf[S[idx]] > 0) { ui = idx; break; } }
        }
        if (ui < 0) ui = (int)(rng() % K);
        int u = S[ui];
        int v = -1, bc = 1000;
        for (int t = 0; t < 10; t++) {
            int cv = (int)(rng() % NV_C9); if (in_S[cv]) continue;
            int adj = (BIT_C9[u][cv >> 6] & (1ULL << (cv & 63))) ? 1 : 0;
            if (conf[cv] - adj < bc) { bc = conf[cv] - adj; v = cv; }
        }
        if (v < 0) continue;
        int adj = (BIT_C9[u][v >> 6] & (1ULL << (v & 63))) ? 1 : 0;
        int dE = conf[v] - conf[u] - adj;
        if (dE <= 0 || u01(rng) < exp(-(double)dE / T)) {
            rem_v(u); S[ui] = v; in_S[v] = 1; E += conf[v];
            for (int i = 0; i < MAXD_C9; i++) conf[ADJ_C9[v][i]]++;
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[C9 climb] " << tag << " target_K=" << S.size() << " E=" << E << " steps=" << step << endl;
}

// Fast k-SA on Z_3 quotient of C_7^3 ⊠ K_1 (9,261 verts, target K = 100, 101, 104 => 300, 303, 312)
static void ksa_z3_k1(const string& tag, int d_shift, int K, uint64_t seed, double seconds, const vector<int>* warm_k33 = nullptr) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();

    uint8_t qk_adj[27][27]{};
    vector<int> qk_cn[27];
    for (int i = 0; i < 27; i++) {
        int a1 = i / 9, b1 = i % 9;
        for (int j = 0; j < 27; j++) {
            int a2 = j / 9, b2 = j % 9;
            bool e = false;
            for (int t = 0; t < 3; t++) {
                if (h1_cl(a1, (a2 + 3 * t) % 9) && c9_cl(b1, (b2 + 3 * d_shift * t) % 9)) { e = true; break; }
            }
            if (e) { qk_adj[i][j] = 1; qk_cn[i].push_back(j); }
        }
    }
    const int NQ = 343 * 27; // 9261
    vector<uint8_t> in_S(NQ, 0);
    vector<int> conf(NQ, 0);
    vector<int> S; S.reserve(K);
    int E = 0;
    auto upd = [&](int u, int del) {
        int cu = u / 27, ku = u % 27;
        for (int i = 0; i < CN_C73; i++) {
            int base = C73_CN[cu][i] * 27;
            for (int kj : qk_cn[ku]) conf[base + kj] += del;
        }
    };
    auto add_s = [&](int u) { in_S[u] = 1; S.push_back(u); E += conf[u]; upd(u, +1); };
    auto rem_v = [&](int u) { in_S[u] = 0; upd(u, -1); E -= conf[u]; };
    auto is_adj = [&](int u, int v) { return u != v && C73_MAT[u / 27][v / 27] && qk_adj[u % 27][v % 27]; };
    auto lift = [&]() {
        vector<int> out; out.reserve(S.size() * 3);
        for (int u : S) {
            int c = u / 27, k = u % 27, a = k / 9, b = k % 9;
            for (int t = 0; t < 3; t++) out.push_back(c * 81 + ((a + 3 * t) % 9) * 9 + ((b + 3 * d_shift * t) % 9));
        }
        return out;
    };

    if (warm_k33) {
        for (int c : *warm_k33) {
            for (int a = 0; a < 3; a++) {
                int b = (d_shift == 1) ? a : ((9 - a) % 9);
                int qv = c * 27 + a * 9 + b;
                if ((int)S.size() < K && !in_S[qv]) add_s(qv);
            }
        }
    }
    while ((int)S.size() < K) { int v = (int)(rng() % NQ); if (!in_S[v]) add_s(v); }
    int best_E = E;
    long long step = 0;
    double T0 = 0.80, T1 = 0.14, lr = log(T1 / T0);
    while (true) {
        step++;
        if ((step & 1023) == 0) if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        if (E == 0) { rec_k1(tag, lift()); return; }
        double T = T0 * exp(lr * fmod((double)step / 200000.0, 1.0));
        int ui = -1;
        if (u01(rng) < 0.7) {
            for (int t = 0; t < 24; t++) { int idx = (int)(rng() % K); if (conf[S[idx]] > 0) { ui = idx; break; } }
        }
        if (ui < 0) ui = (int)(rng() % K);
        int u = S[ui];
        int v = -1, bc = 1000;
        for (int t = 0; t < 8; t++) {
            int cv = (int)(rng() % NQ); if (in_S[cv]) continue;
            int adj = is_adj(u, cv) ? 1 : 0;
            if (conf[cv] - adj < bc) { bc = conf[cv] - adj; v = cv; }
        }
        if (v < 0) continue;
        int adj = is_adj(u, v) ? 1 : 0;
        int dE = conf[v] - conf[u] - adj;
        if (dE <= 0 || u01(rng) < exp(-(double)dE / T)) {
            rem_v(u); S[ui] = v; in_S[v] = 1; E += conf[v]; upd(v, +1);
            if (E < best_E) best_E = E;
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[Z3-K1 k-SA] " << tag << " K=" << K << " (lifted " << 3 * K << ") best_E=" << best_E << " steps=" << step << endl;
}

// Fast k-SA on FULL C_7^3 ⊠ K_1 (27,783 verts) targeting K = 298, 299, 300, 312
static void ksa_full_k1(const string& tag, int K, uint64_t seed, double seconds, const vector<int>& warm297) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();
    const int NV = 343 * 81;
    vector<uint8_t> in_S(NV, 0);
    vector<int> conf(NV, 0);
    vector<int> S; S.reserve(K);
    int E = 0;
    auto upd = [&](int u, int del) {
        int cu = u / 81, ku = u % 81;
        for (int i = 0; i < CN_C73; i++) {
            int base = C73_CN[cu][i] * 81;
            for (int j = 0; j < CN_K1; j++) conf[base + K1_CN[ku][j]] += del;
        }
    };
    auto add_s = [&](int u) { in_S[u] = 1; S.push_back(u); E += conf[u]; upd(u, +1); };
    auto rem_v = [&](int u) { in_S[u] = 0; upd(u, -1); E -= conf[u]; };
    auto is_adj = [&](int u, int v) { return u != v && C73_MAT[u / 81][v / 81] && K1_MAT[u % 81][v % 81]; };

    for (int u : warm297) if ((int)S.size() < K && !in_S[u]) add_s(u);
    while ((int)S.size() < K) {
        int bv = -1, bc = 1000;
        for (int t = 0; t < 40; t++) {
            int cv = (int)(rng() % NV); if (in_S[cv]) continue;
            if (conf[cv] < bc) { bc = conf[cv]; bv = cv; }
        }
        add_s(bv);
    }
    int best_E = E;
    long long step = 0;
    double T0 = 0.75, T1 = 0.14, lr = log(T1 / T0);
    while (true) {
        step++;
        if ((step & 511) == 0) if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        if (E == 0) { rec_k1(tag, S); return; }
        double T = T0 * exp(lr * fmod((double)step / 200000.0, 1.0));
        int ui = -1;
        if (u01(rng) < 0.75) {
            for (int t = 0; t < 24; t++) { int idx = (int)(rng() % K); if (conf[S[idx]] > 0) { ui = idx; break; } }
        }
        if (ui < 0) ui = (int)(rng() % K);
        int u = S[ui];
        int v = -1, bc = 1000;
        for (int t = 0; t < 8; t++) {
            int cv = (int)(rng() % NV); if (in_S[cv]) continue;
            int adj = is_adj(u, cv) ? 1 : 0;
            if (conf[cv] - adj < bc) { bc = conf[cv] - adj; v = cv; }
        }
        if (v < 0) continue;
        int adj = is_adj(u, v) ? 1 : 0;
        int dE = conf[v] - conf[u] - adj;
        if (dE <= 0 || u01(rng) < exp(-(double)dE / T)) {
            rem_v(u); S[ui] = v; in_S[v] = 1; E += conf[v]; upd(v, +1);
            if (E < best_E) best_E = E;
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[Full-K1 k-SA] " << tag << " K=" << K << " best_E=" << best_E << " steps=" << step << endl;
}

int main(int argc, char** argv) {
    double budget = (argc >= 2) ? stod(argv[1]) : 45.0;
    string out_path = (argc >= 3) ? argv[2] : "hunt_c73_c9_k1_v2_out.json";
    auto t0 = chrono::steady_clock::now();
    init_all();

    vector<int> k33 = {0,5,15,66,75,78,80,90,93,98,110,112,144,149,163,178,183,188,207,209,217,222,242,253,268,288,293,297,312,314,322,327,332};
    vector<int> prod_c9;
    for (int c : k33) for (int b : {0, 2, 4, 6}) prod_c9.push_back(c * 9 + b);
    vector<int> prod297;
    for (int c : k33) for (int t = 0; t < 9; t++) prod297.push_back(c * 81 + t * 9 + t);

    vector<thread> threads;
    // 3 threads pushing C_7^3 ⊠ C_9 toward 140..148!
    threads.emplace_back([&]() { climb_c9("c9_climb_free", 101, budget); });
    threads.emplace_back([&]() { climb_c9("c9_climb_warm132", 202, budget, &prod_c9); });
    threads.emplace_back([&]() {
        ksa_c9("c9_ksa_140", 303, budget * 0.5, 140, &prod_c9);
        ksa_c9("c9_ksa_145", 304, budget * 0.5, 145, &prod_c9);
    });
    // 3 threads attacking Z_3 (d=1, d=2) C_7^3 ⊠ K_1 at K=100 (300), K=101 (303), K=104 (312)!
    threads.emplace_back([&]() { ksa_z3_k1("z3_d1_k100", 1, 100, 404, budget, &k33); });
    threads.emplace_back([&]() { ksa_z3_k1("z3_d2_k100", 2, 100, 505, budget, &k33); });
    threads.emplace_back([&]() { ksa_z3_k1("z3_d1_k104", 1, 104, 606, budget, &k33); });
    // 2 threads attacking full C_7^3 ⊠ K_1 at K=298, K=300, K=312!
    threads.emplace_back([&]() { ksa_full_k1("full_k1_298", 298, 707, budget, prod297); });
    threads.emplace_back([&]() {
        ksa_full_k1("full_k1_300", 300, 808, budget * 0.5, prod297);
        ksa_full_k1("full_k1_312", 312, 809, budget * 0.5, prod297);
    });

    for (auto& th : threads) th.join();

    // Lift best C_7^3 ⊠ C_9 to a in {0, 8} of C_7^3 ⊠ K_1
    if (!g_best_c9_v.empty()) {
        vector<int> lift08;
        for (int u : g_best_c9_v) {
            int c = u / 9, b = u % 9;
            lift08.push_back(c * 81 + 0 * 9 + b);
            lift08.push_back(c * 81 + 8 * 9 + b);
        }
        if (verify_k1(lift08)) {
            lock_guard<mutex> lk(g_mtx);
            g_k1_hits.push_back({"skew_a08_c9_" + to_string(g_best_c9), lift08});
            cout << "[SKEW a={0,8} LIFT] |I|=" << lift08.size() << " (from C_7^3 x C_9 = " << g_best_c9 << ")" << endl;
        }
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream ofs(out_path);
    ofs << "{\n";
    ofs << "  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n";
    ofs << "  \"best_c73_c9\": {\"tag\": \"" << g_best_c9_tag << "\", \"size\": " << g_best_c9 << ", \"verts\": [";
    for (size_t i = 0; i < g_best_c9_v.size(); i++) ofs << g_best_c9_v[i] << (i + 1 < g_best_c9_v.size() ? "," : "");
    ofs << "]},\n";
    ofs << "  \"best_k1_size\": " << max(297, g_best_k1) << ",\n";
    ofs << "  \"k1_hits\": [\n";
    for (size_t i = 0; i < g_k1_hits.size(); i++) {
        const auto& p = g_k1_hits[i];
        ofs << "    {\"tag\": \"" << p.first << "\", \"size\": " << p.second.size() << ", \"verts\": [";
        for (size_t k = 0; k < p.second.size(); k++) ofs << p.second[k] << (k + 1 < p.second.size() ? "," : "");
        ofs << "]}" << (i + 1 < g_k1_hits.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    cout << "DONE v2 K1 in " << fixed << setprecision(2) << el << "s | best_c9=" << g_best_c9
         << " | best_k1=" << max(297, g_best_k1) << " | k1_hits=" << g_k1_hits.size() << endl;
    return 0;
}
