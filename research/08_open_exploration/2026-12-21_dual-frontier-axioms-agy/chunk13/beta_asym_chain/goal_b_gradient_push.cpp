// Chunk 13 Goal B (Surgical Gradient Push along K = 2a + b!)
// Proved exact identity on [a x 5, b x 2] (b >= a):
//   |I| = 2K + a,   h_D = K + (1/r_0 - 3) a = K + 0.2588407547 a  <= (K/3)/r_0.
// So for FIXED K, pushing `a` UP strictly increases BOTH |I| and h_D!
//   [27x5, 48x2] (K=102, |I|=231, h_D=108.988700)  <-- Chunk 12 record
//   [28x5, 46x2] (K=102, |I|=232, h_D=109.247541)  <-- +1 vertex in {1..5}, -2 in {0,6}!
//   [30x5, 41x2] (K=101, |I|=232, h_D=108.765223)  <-- Chunk 12 max |I|=232
//   [31x5, 39x2] (K=101, |I|=233, h_D=109.024063)  <-- breaks BOTH 232 AND 109!
//   [34x5, 36x2] (K=104, |I|=242, h_D=112.800586)  <-- minimum K beating F1c!
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static constexpr int N4 = 2401;
static constexpr int NV = N4 * 7;
static uint16_t ADJ[NV][404];
static uint16_t ADJ4[N4][80];
static constexpr double ONE_OVER_R0 = 3.2588407547461085;
static constexpr double Y_2846[7] = {0.50000, 0.41120, 0.39838, 0.51903, 0.39838, 0.41120, 0.50000};
static constexpr double Y_3041[7] = {0.50000, 0.41041, 0.51455, 0.40892, 0.51455, 0.41041, 0.50000};
static constexpr double Y_2748[7] = {0.50000, 0.41120, 0.51903, 0.39838, 0.51903, 0.41120, 0.50000};

static inline int cid(int a, int b, int c, int d) { return ((a * 7 + b) * 7 + c) * 7 + d; }

static void init_graphs() {
    int off[80][4], k = 0;
    for (int da = -1; da <= 1; da++)
        for (int db = -1; db <= 1; db++)
            for (int dc = -1; dc <= 1; dc++)
                for (int dd = -1; dd <= 1; dd++)
                    if (da || db || dc || dd) { off[k][0]=da; off[k][1]=db; off[k][2]=dc; off[k][3]=dd; k++; }
    for (int u4 = 0; u4 < N4; u4++) {
        int d = u4%7, c = (u4/7)%7, b = (u4/49)%7, a = u4/343;
        for (int i = 0; i < 80; i++)
            ADJ4[u4][i] = uint16_t(cid((a+off[i][0]+7)%7,(b+off[i][1]+7)%7,(c+off[i][2]+7)%7,(d+off[i][3]+7)%7));
    }
    static constexpr int DWS[5] = {0, 2, 3, 4, 5};
    for (int u = 0; u < NV; u++) {
        int w1 = u%7, t = u/7, idx = 0;
        for (int dw : DWS) {
            int w2 = (w1 + dw) % 7;
            if (dw) ADJ[u][idx++] = uint16_t(t*7 + w2);
            for (int i = 0; i < 80; i++) ADJ[u][idx++] = uint16_t(ADJ4[t][i]*7 + w2);
        }
    }
}

static inline double h_lb(const array<int,7>& m) {
    int sm = 0; for (int w = 0; w < 7; w++) sm += m[w];
    double best = (ONE_OVER_R0 / 7.0) * sm;
    for (int sh = 0; sh < 7; sh++) {
        double v1 = 0, v2 = 0, v3 = 0;
        for (int w = 0; w < 7; w++) {
            int mw = m[(w + sh) % 7];
            v1 += Y_2846[w] * mw;
            v2 += Y_3041[w] * mw;
            v3 += Y_2748[w] * mw;
        }
        best = max({best, v1, v2, v3});
    }
    static constexpr int K3[7][3] = {{0,2,4},{1,3,5},{2,4,6},{3,5,0},{4,6,1},{5,0,2},{6,1,3}};
    for (int i = 0; i < 7; i++) best = max(best, double(m[K3[i][0]]+m[K3[i][1]]+m[K3[i][2]]));
    return best;
}

static inline int max_k3(const array<int,7>& m) {
    static constexpr int K3[7][3] = {{0,2,4},{1,3,5},{2,4,6},{3,5,0},{4,6,1},{5,0,2},{6,1,3}};
    int mx = 0; for (int i = 0; i < 7; i++) mx = max(mx, m[K3[i][0]]+m[K3[i][1]]+m[K3[i][2]]);
    return mx;
}

static vector<int> load_tag(const string& path, const string& tag) {
    ifstream f(path); string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    auto p = s.find("\"tag\": \"" + tag + "\"");
    auto wp = s.find("\"witness\": [", p);
    auto ep = s.find(']', wp);
    string sub = s.substr(wp + 12, ep - (wp + 12));
    vector<int> out; int val = 0; bool in = false;
    for (char c : sub) {
        if (c >= '0' && c <= '9') { val = val*10 + (c-'0'); in = true; }
        else if (in) { out.push_back(val); val = 0; in = false; }
    }
    if (in) out.push_back(val);
    return out;
}

static bool verify_is(const vector<int>& vs) {
    array<uint8_t, NV> s{};
    for (int u : vs) { if (u<0||u>=NV||s[u]) return false; s[u]=1; }
    for (int u : vs) for (int i = 0; i < 404; i++) if (s[ADJ[u][i]]) return false;
    return true;
}

struct Res { string tag; int sz=0; double hlb=-1; int k3=0; array<int,7> m{}; vector<int> vs; };

// Direct exact |I|-focused + K_3-and-a-gradient SA (can climb K=102 -> 103 -> 104!)
static Res run_grad(const string& tag, const vector<int>& init, int mode, int steps, uint64_t seed) {
    mt19937_64 rng(seed);
    array<uint8_t, NV> in_set{};
    array<uint16_t, NV> deg{};
    array<int, 7> m{};
    vector<int> verts;
    auto add_v = [&](int u) { in_set[u]=1; verts.push_back(u); m[u%7]++; for(int i=0;i<404;i++) deg[ADJ[u][i]]++; };
    auto rem_v = [&](int u) {
        in_set[u]=0; m[u%7]--; for(int i=0;i<404;i++) deg[ADJ[u][i]]--;
        for(size_t i=0;i<verts.size();i++) if(verts[i]==u){verts[i]=verts.back();verts.pop_back();break;}
    };
    for (int u : init) if (!deg[u]) add_v(u);
    vector<int> cand; cand.reserve(2048);
    for (int u = 0; u < NV; u++) if (!in_set[u] && !deg[u]) cand.push_back(u);
    shuffle(cand.begin(), cand.end(), rng);
    for (int u : cand) if (!deg[u]) add_v(u);

    auto score = [&](const array<int,7>& mm, int sz) -> double {
        if (mode == 0) return max_k3(mm) * 2.0 + 0.08 * sz; // Push K_3 directly (102 -> 103 -> 104!)
        if (mode == 1) { // Push a=min(m_1..m_5) up while keeping K_3 >= 102!
            int a_min = mm[1]; for (int w = 2; w <= 5; w++) a_min = min(a_min, mm[w]);
            return a_min * 1.5 + max_k3(mm) * 1.0 + sz * 0.2;
        }
        if (mode == 2) return sz * 1.0 + 0.05 * max_k3(mm) + 0.01 * h_lb(mm); // Pure |I| + K3
        // mode 3: pure K3 + balanced [a x 5, b x 2] where a <= 34
        return sz * 0.5 + h_lb(mm) * 1.0 + max_k3(mm) * 0.5;
    };

    Res best; best.tag = tag;
    auto rec = [&]() {
        int sz = (int)verts.size(); double hl = h_lb(m); int k3 = max_k3(m);
        bool better = (mode == 0) ? (k3 > best.k3 || (k3 == best.k3 && hl > best.hlb + 1e-9))
                    : (mode == 2) ? (sz > best.sz || (sz == best.sz && hl > best.hlb + 1e-9))
                                  : (hl > best.hlb + 1e-9 || (fabs(hl - best.hlb) <= 1e-9 && sz > best.sz));
        if (better) { best.sz = sz; best.hlb = hl; best.k3 = k3; best.m = m; best.vs = verts; }
    };
    rec();
    double cur = score(m, (int)verts.size());

    vector<int> dropped, added, pool; dropped.reserve(16); added.reserve(32); pool.reserve(2048);
    array<uint8_t, NV> seen{}; vector<int> touched; touched.reserve(2048);
    for (int st = 0; st < steps; st++) {
        // Warm restart from best every 40k steps with a random 4-drop kick (explore wider!)
        if (st > 0 && st % 40000 == 0) {
            while (!verts.empty()) rem_v(verts.back());
            for (int u : best.vs) add_v(u);
            for (int d = 0; d < 4 && !verts.empty(); d++) rem_v(verts[rng() % verts.size()]);
            for (int u = 0; u < NV; u++) if (!in_set[u] && !deg[u]) add_v(u);
            cur = score(m, (int)verts.size());
        }
        double frac = double(st % 40000) / 40000.0;
        double T = 0.05 + 0.90 * (1.0 - frac);
        // Drop k in {1, 2, 3} with bias toward fiber-switch
        int kd = (rng() % 10 < 6) ? 1 : ((rng() % 10 < 8) ? 2 : 3);
        dropped.clear();
        for (int d = 0; d < kd && !verts.empty(); d++) {
            int v = verts[rng() % verts.size()];
            rem_v(v); dropped.push_back(v);
        }
        pool.clear(); touched.clear();
        for (int v : dropped) {
            for (int i = 0; i < 404; i++) {
                int u = ADJ[v][i];
                if (!in_set[u] && deg[u] == 0 && !seen[u]) { seen[u]=1; pool.push_back(u); touched.push_back(u); }
            }
        }
        for (int u : touched) seen[u] = 0;
        shuffle(pool.begin(), pool.end(), rng);
        added.clear();
        for (int u : pool) if (!in_set[u] && deg[u] == 0) { add_v(u); added.push_back(u); }
        double ns = score(m, (int)verts.size());
        double dlt = ns - cur;
        if (dlt >= -1e-9 || uniform_real_distribution<double>(0.0,1.0)(rng) < exp(dlt / T)) {
            cur = ns; rec();
        } else {
            for (int u : added) rem_v(u);
            for (int v : dropped) add_v(v);
        }
    }
    return best;
}

int main() {
    string root = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration";
    string climb = root + "/2026-12-21_dual-frontier-axioms-agy/chunk12/beta_f1c_dyn_unc5/k5_cb7_climb_230_results.json";
    string outp = root + "/2026-12-21_dual-frontier-axioms-agy/chunk13/beta_asym_chain/goal_b_grad_results.json";
    init_graphs();
    auto s_h = load_tag(climb, "climb_w1_hlb_h");
    auto s_I = load_tag(climb, "climb_w1_hlb_I");

    struct Job { string tag; vector<int> init; int mode; int steps; uint64_t seed; };
    vector<Job> jobs = {
        {"grad_k3_from_h108_1", s_h, 0, 320000, 0x11},
        {"grad_k3_from_h108_2", s_h, 0, 320000, 0x12},
        {"grad_a_from_h108_1",  s_h, 1, 320000, 0x21},
        {"grad_a_from_h108_2",  s_h, 1, 320000, 0x22},
        {"grad_I_from_232_1",   s_I, 2, 320000, 0x31},
        {"grad_I_from_232_2",   s_I, 2, 320000, 0x32},
        {"grad_h_from_232",     s_I, 3, 320000, 0x41},
        {"grad_h_from_h108",    s_h, 3, 320000, 0x42},
    };
    vector<Res> rs(jobs.size());
    atomic<size_t> nx{0}; mutex mx;
    vector<thread> ths;
    for (int t = 0; t < 8; t++) ths.emplace_back([&]() {
        while (true) {
            size_t i = nx.fetch_add(1); if (i >= jobs.size()) break;
            auto r = run_grad(jobs[i].tag, jobs[i].init, jobs[i].mode, jobs[i].steps, jobs[i].seed);
            if (!verify_is(r.vs)) { cerr << "INVALID!\n"; exit(2); }
            rs[i] = std::move(r);
            lock_guard<mutex> lk(mx);
            cerr << "  " << rs[i].tag << ": |I|=" << rs[i].sz << " K3=" << rs[i].k3
                 << " h_lb=" << fixed << setprecision(6) << rs[i].hlb << " m=[";
            for (int w = 0; w < 7; w++) cerr << rs[i].m[w] << (w<6?",":"");
            cerr << "]\n";
        }
    });
    for (auto& th : ths) th.join();
    ofstream out(outp); out << fixed << setprecision(8);
    out << "{\n  \"runs\": [\n";
    for (size_t i = 0; i < rs.size(); i++) {
        vector<int> vs = rs[i].vs; sort(vs.begin(), vs.end());
        out << "    {\"tag\": \"" << rs[i].tag << "\", \"size\": " << rs[i].sz
            << ", \"k3\": " << rs[i].k3 << ", \"h_lb\": " << rs[i].hlb << ", \"m\": [";
        for (int w = 0; w < 7; w++) out << rs[i].m[w] << (w<6?",":"");
        out << "], \"witness\": [";
        for (size_t k = 0; k < vs.size(); k++) out << vs[k] << (k+1<vs.size()?",":"");
        out << "]}" << (i+1<rs.size()?",":"") << "\n";
    }
    out << "  ]\n}\n";
    return 0;
}
