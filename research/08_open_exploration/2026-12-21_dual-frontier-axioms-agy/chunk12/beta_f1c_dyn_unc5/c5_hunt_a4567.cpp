// Chunk 12 Goal A — Self-test-verified completion hunter for unconstrained C_7^3 ⊠ C_5 [a,a,33-a,a,33-a].
// 1. MANDATORY SELF-TEST FIRST: must rediscover Chunk 6 m=[3,3,30,3,30], [2,2,31,2,31], [1,1,32,1,32]
//    from ONLY (F_1, F_2, F_3) using the corrected exact theorem:
//      F_0 subset W0 := N(F_3) \ (N[F_1] u F_2), exact PM F_0 <-> F_3
//      F_4 subset W4 := V \ (N[F_3] u F_1 u N[F_0]), |F_4| = 33 - a.
// 2. Runs on exact tight-swap candidate files (c5_ts_a6_all.json, c5_ts_a7_all.json, etc.)
//    using parallel plateau-LS / randomized min-deg greedy on W4 \ N[F_0] to hunt for
//    ANY 0-edge [a,a,33-a,a,33-a] witness!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra c5_hunt_a4567.cpp -o c5_hunt_a4567
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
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

static constexpr int N3 = 343;

struct Bits343 {
    uint64_t w[6]{0,0,0,0,0,0};
    inline void set(int i) { w[i>>6] |= (1ULL<<(i&63)); }
    inline void reset(int i) { w[i>>6] &= ~(1ULL<<(i&63)); }
    inline bool test(int i) const { return (w[i>>6]>>(i&63))&1; }
    inline int popcnt() const {
        return __builtin_popcountll(w[0])+__builtin_popcountll(w[1])+__builtin_popcountll(w[2])+
               __builtin_popcountll(w[3])+__builtin_popcountll(w[4])+__builtin_popcountll(w[5]);
    }
    inline bool any() const { return (w[0]|w[1]|w[2]|w[3]|w[4]|w[5])!=0; }
    inline bool intersects(const Bits343& o) const {
        return ((w[0]&o.w[0])|(w[1]&o.w[1])|(w[2]&o.w[2])|(w[3]&o.w[3])|(w[4]&o.w[4])|(w[5]&o.w[5]))!=0;
    }
    inline Bits343 operator&(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]&o.w[i]; return r; }
    inline Bits343 operator|(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]|o.w[i]; return r; }
    inline Bits343 andnot(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]&~o.w[i]; return r; }
    template<typename F> inline void for_each(F&& fn) const {
        for(int i=0;i<6;i++){ uint64_t x=w[i]; while(x){ int b=__builtin_ctzll(x); fn((i<<6)+b); x&=x-1; } }
    }
};

static Bits343 N_closed3[N3], Adj3[N3], ALL3;
static vector<int> adj_list[N3];

static void init_c73() {
    for (int i = 0; i < N3; i++) ALL3.set(i);
    for (int u = 0; u < N3; u++) {
        int x1=u/49, y1=(u/7)%7, z1=u%7;
        for (int v = 0; v < N3; v++) {
            int x2=v/49, y2=(v/7)%7, z2=v%7;
            int dx=(x1-x2+7)%7, dy=(y1-y2+7)%7, dz=(z1-z2+7)%7;
            if ((dx<=1||dx==6)&&(dy<=1||dy==6)&&(dz<=1||dz==6)) {
                N_closed3[u].set(v);
                if (u != v) { Adj3[u].set(v); adj_list[u].push_back(v); }
            }
        }
    }
}

static bool verify_c5_is_bits(const array<Bits343, 5>& F) {
    for (int w = 0; w < 5; w++) {
        int wn = (w + 1) % 5;
        if (F[w].intersects(F[wn])) return false;
        Bits343 U = F[w] | F[wn];
        bool ok = true;
        U.for_each([&](int v) { if (Adj3[v].intersects(U)) ok = false; });
        if (!ok) return false;
    }
    return true;
}

// Fast plateau LS on C_7^3[cand4] seeking an IS of size >= need4
static bool find_f4_ls(const Bits343& cand4, int need4, Bits343& out_f4, int restarts, int steps, uint64_t seed) {
    vector<int> verts; verts.reserve(343);
    cand4.for_each([&](int v) { verts.push_back(v); });
    int nv = (int)verts.size();
    if (nv < need4) return false;
    mt19937_64 rng(seed);
    uint8_t allowed[N3]{};
    for (int v : verts) allowed[v] = 1;

    for (int r = 0; r < restarts; r++) {
        uint8_t in_I[N3]{};
        int conf[N3]{};
        vector<int> sel; sel.reserve(40);
        // Also check max-degree/min-degree randomized greedy!
        if (r == 0) {
            Bits343 rem = cand4;
            while (rem.any()) {
                int bv = -1, bd = 9999;
                rem.for_each([&](int v) {
                    int d = (rem & Adj3[v]).popcnt();
                    if (d < bd) { bd = d; bv = v; }
                });
                in_I[bv] = 1; sel.push_back(bv);
                for (int w : adj_list[bv]) conf[w]++;
                rem = rem.andnot(N_closed3[bv]);
            }
        } else {
            shuffle(verts.begin(), verts.end(), rng);
            for (int v : verts) if (conf[v] == 0) {
                in_I[v] = 1; sel.push_back(v);
                for (int w : adj_list[v]) conf[w]++;
            }
        }
        int cur = (int)sel.size();
        if (cur >= need4) {
            Bits343 res; for (int v : sel) res.set(v); out_f4 = res; return true;
        }
        vector<int> dr, ad, fc; fc.reserve(128);
        for (int st = 0; st < steps; st++) {
            double frac = double(st) / double(steps);
            double T = 1.0 * pow(0.02 / 1.0, frac);
            int rm = rng() % 10;
            int kd = (rm < 5) ? 1 : (rm < 9 ? 2 : 3);
            if (kd > cur) kd = cur;
            dr.clear();
            for (int i = 0; i < kd; i++) {
                int p = int(rng() % sel.size()); int u = sel[p]; sel[p] = sel.back(); sel.pop_back();
                in_I[u] = 0; cur--;
                for (int w : adj_list[u]) conf[w]--;
                dr.push_back(u);
            }
            fc.clear();
            for (int u : dr) {
                for (int w : adj_list[u]) if (allowed[w] && !in_I[w] && conf[w] == 0) fc.push_back(w);
                if (!in_I[u] && conf[u] == 0) fc.push_back(u);
            }
            shuffle(fc.begin(), fc.end(), rng);
            ad.clear();
            for (int v : fc) if (!in_I[v] && conf[v] == 0) {
                in_I[v] = 1; sel.push_back(v); ad.push_back(v); cur++;
                for (int w : adj_list[v]) conf[w]++;
            }
            if (cur >= need4) {
                Bits343 res; for (int v : sel) res.set(v); out_f4 = res; return true;
            }
            int delta = (int)ad.size() - kd;
            if (delta < 0 && uniform_real_distribution<double>(0.0, 1.0)(rng) >= exp(delta / T)) {
                for (int v : ad) { in_I[v] = 0; cur--; for (int w : adj_list[v]) conf[w]--; }
                sel.resize(sel.size() - ad.size());
                for (int u : dr) { in_I[u] = 1; sel.push_back(u); cur++; for (int w : adj_list[u]) conf[w]++; }
            }
        }
    }
    return false;
}

// Try to complete (F1, F2, F3) to full [a, a, 33-a, a, 33-a] IS!
// Enumerates up to `max_f0` valid F0 sets (with exact PM to F3 inside W0) and tests find_f4_ls!
static bool try_complete_c5(const Bits343& F1, const Bits343& F2, const Bits343& F3,
                            int a, vector<int>& full_verts, int max_f0, int ls_restarts, int ls_steps,
                            uint64_t seed, int& f0_tested, int& best_f4_sz) {
    Bits343 NF1, NF3;
    F1.for_each([&](int v) { NF1 = NF1 | N_closed3[v]; });
    F3.for_each([&](int v) { NF3 = NF3 | N_closed3[v]; });
    Bits343 W0 = NF3.andnot(F3 | NF1 | F2);
    Bits343 W4 = ALL3.andnot(NF3 | F1);
    int need4 = 33 - a;
    if (W0.popcnt() < a || W4.popcnt() < need4) return false;

    int f3[16], nf3 = 0;
    F3.for_each([&](int v) { f3[nf3++] = v; });
    bool found = false;
    Bits343 cur_f0, win_f0, win_f4;
    int tested = 0;

    function<void(uint32_t, const Bits343&, const Bits343&, int)> dfs_f0 =
        [&](uint32_t mmask, const Bits343& cand0, const Bits343& cand4, int sz0) {
            if (found || tested >= max_f0) return;
            if (sz0 == a) {
                tested++;
                Bits343 f4;
                if (find_f4_ls(cand4, need4, f4, ls_restarts, ls_steps, seed + tested * 997ULL)) {
                    // Trim to exact need4 if > need4 (impossible since alpha=33)
                    found = true;
                    win_f0 = cur_f0;
                    win_f4 = f4;
                }
                return;
            }
            if (cand0.popcnt() < a - sz0 || cand4.popcnt() < need4) return;
            int bi = -1, bd = 9999; Bits343 bnb;
            for (int i = 0; i < nf3; i++) {
                if ((mmask >> i) & 1) continue;
                Bits343 nb = Adj3[f3[i]] & cand0;
                int d = nb.popcnt();
                if (d == 0) return;
                if (d < bd) { bd = d; bi = i; bnb = nb; }
            }
            vector<int> nbrs;
            bnb.for_each([&](int w) { nbrs.push_back(w); });
            sort(nbrs.begin(), nbrs.end(), [&](int u, int v) {
                return (N_closed3[u] & cand4).popcnt() < (N_closed3[v] & cand4).popcnt();
            });
            for (int w : nbrs) {
                if (found || tested >= max_f0) return;
                cur_f0.set(w);
                dfs_f0(mmask | (1u << bi), cand0.andnot(N_closed3[w]), cand4.andnot(N_closed3[w]), sz0 + 1);
                cur_f0.reset(w);
            }
        };
    dfs_f0(0, W0, W4, 0);
    f0_tested = tested;
    (void)best_f4_sz;
    if (!found) return false;
    array<Bits343, 5> F{win_f0, F1, F2, F3, win_f4};
    if (!verify_c5_is_bits(F)) { cerr << "INTERNAL ERROR: invalid IS!" << endl; exit(2); }
    full_verts.clear();
    for (int w = 0; w < 5; w++) F[w].for_each([&](int v) { full_verts.push_back(v * 5 + w); });
    return true;
}

static bool selftest() {
    struct PC { string name; int a; vector<int> verts; };
    vector<PC> pcs = {
        {"m=[3,3,30,3,30]", 3, {
            54,79,112,137,149,174,207,232,248,250,276,292,301,308,345,367,409,426,468,
            470,484,562,569,579,622,644,669,687,697,744,754,757,767,782,804,857,874,882,
            899,952,974,1052,1074,1077,1099,1147,1159,1169,1172,1242,1249,1264,1274,
            1334,1342,1367,1394,1437,1462,1512,1537,1562,1569,1594,1632,1657,1664,1689,1714
        }},
        {"m=[2,2,31,2,31]", 2, {
            9,32,42,244,84,202,117,169,127,159,264,267,339,437,349,427,352,389,498,523,
            501,515,526,700,569,697,577,689,587,679,789,967,834,922,847,909,859,897,982,
            984,992,1009,1042,1204,1054,1157,1067,1179,1117,1129,1274,1462,1302,1434,
            1349,1387,1359,1377,1522,1704,1529,1697,1539,1687,1572,1654,1579,1612
        }},
        {"m=[1,1,32,1,32]", 1, {
            47,64,54,57,117,134,224,237,282,284,352,354,404,407,462,489,472,479,504,517,
            574,587,577,584,642,659,674,697,742,769,752,759,812,839,929,932,1024,1047,
            1067,1074,1099,1112,1122,1124,1132,1149,1199,1222,1237,1254,1244,1247,1302,
            1329,1419,1422,1472,1474,1549,1572,1594,1597,1613,1615,1641,1657,1674
        }},
    };
    bool ok = true;
    cout << "=== MANDATORY SELF-TEST (CHUNK 6 POSITIVE CONTROLS) ===" << endl;
    for (const auto& pc : pcs) {
        Bits343 F[5];
        for (int v : pc.verts) F[v % 5].set(v / 5);
        vector<int> fw; int tested = 0, bf4 = 0;
        auto t0 = chrono::steady_clock::now();
        bool found = try_complete_c5(F[1], F[2], F[3], pc.a, fw, 500, 80, 12000, 0x12345ULL, tested, bf4);
        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        cout << "  " << pc.name << " -> " << (found ? "PASS" : "FAIL")
             << " (|I|=" << fw.size() << ", f0_tested=" << tested << ", " << fixed << setprecision(3) << dt << " s)" << endl;
        if (!found || (int)fw.size() != 66 + pc.a) ok = false;
    }
    return ok;
}

struct Cand { int oi, a; Bits343 f1, f2, f3; };
static vector<int> parse_int_arr(const string& s, size_t pos) {
    vector<int> out;
    auto ep = s.find(']', pos);
    int val = 0; bool in_n = false;
    for (size_t i = pos; i < ep; i++) {
        char c = s[i];
        if (c >= '0' && c <= '9') { val = val*10 + (c-'0'); in_n = true; }
        else if (in_n) { out.push_back(val); val = 0; in_n = false; }
    }
    if (in_n) out.push_back(val);
    return out;
}
static vector<Cand> load_cands(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    vector<Cand> out;
    size_t pos = 0;
    while ((pos = s.find("\"orbit_idx\": ", pos)) != string::npos) {
        Cand c;
        c.oi = stoi(s.substr(pos + 13));
        auto pa = s.find("\"a\": ", pos);
        c.a = stoi(s.substr(pa + 5));
        auto p1 = s.find("\"f1\": [", pos);
        auto p2 = s.find("\"f2\": [", pos);
        auto p3 = s.find("\"f3\": [", pos);
        for (int v : parse_int_arr(s, p1 + 7)) c.f1.set(v);
        for (int v : parse_int_arr(s, p2 + 7)) c.f2.set(v);
        for (int v : parse_int_arr(s, p3 + 7)) c.f3.set(v);
        out.push_back(c);
        pos = p3 + 7;
    }
    return out;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) oss << ","; oss << v[i]; }
    oss << "]"; return oss.str();
}

int main(int argc, char** argv) {
    init_c73();
    if (!selftest()) { cerr << "SELF-TEST FAILED! ABORTING." << endl; return 1; }
    if (argc < 3) return 0;
    string in_json = argv[1];
    string out_json = argv[2];
    auto cands = load_cands(in_json);
    cout << "\nScanning " << cands.size() << " exact candidates from " << in_json << " ..." << endl;
    auto t0 = chrono::steady_clock::now();
    atomic<size_t> next_i{0}, n_hit{0};
    mutex mtx;
    vector<int> win_verts;
    int win_oi = -1, win_a = 0;
    int n_threads = 8;
    vector<thread> ths;
    for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&]() {
        while (true) {
            size_t i = next_i.fetch_add(1);
            if (i >= cands.size()) break;
            if (n_hit.load() > 0) break;
            const auto& c = cands[i];
            vector<int> fw; int tested = 0, bf4 = 0;
            if (try_complete_c5(c.f1, c.f2, c.f3, c.a, fw, 4, 4, 2500, 0xA67000 + i * 97ULL, tested, bf4)) {
                if (n_hit.fetch_add(1) == 0) {
                    lock_guard<mutex> lk(mtx);
                    win_verts = fw; win_oi = c.oi; win_a = c.a;
                    cout << "  *** WITNESS FOUND!! orbit=" << c.oi << " a=" << c.a << " |I|=" << fw.size() << " ***" << endl;
                }
            }
            if ((i + 1) % 2000 == 0) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                lock_guard<mutex> lk(mtx);
                cout << "  checked " << (i + 1) << "/" << cands.size() << " (" << fixed << setprecision(1) << el << " s) hits=" << n_hit.load() << endl;
            }
        }
    });
    for (auto& th : ths) th.join();
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "DONE in " << el << " s, hits=" << n_hit.load() << endl;
    ofstream jf(out_json);
    jf << "{\n  \"in_json\": \"" << in_json << "\",\n  \"n_cands\": " << cands.size()
       << ",\n  \"elapsed_sec\": " << fixed << setprecision(3) << el
       << ",\n  \"hit\": " << (n_hit.load() > 0 ? "true" : "false")
       << ",\n  \"win_orbit\": " << win_oi
       << ",\n  \"win_a\": " << win_a
       << ",\n  \"witness\": " << vec_to_json(win_verts) << "\n}\n";
    return 0;
}
