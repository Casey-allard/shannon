// Direct C_7^8 bitset LNS / ruin-and-recreate / local-swap optimizer (NO C_5 restriction!).
// Represents Z_7^8 as 343 fibers of 16,807 bits (263 uint64_t words each = 721 KB total!).
// Loads d8_stage21_12143.txt (or any d=8 witness), verifies 0 conflicts, and searches
// for any move pushing |I| >= 12144 via:
//   (1) single-triple / adjacent-triple fiber LNS (relaxing identical-copy constraint of 12143!)
//   (2) targeted force-insert of random (x, y) removing conflicting 8D neighbors + exact fiber refill
//   (3) local 5D-ball ruin-and-recreate across a cluster of adjacent triples
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static constexpr int N3 = 343;
static constexpr int N5 = 16807;
static constexpr int WORDS = (N5 + 63) / 64; // 263

struct D8State {
    vector<vector<int>> nbr3;     // 27 closed neighbors in Z_7^3
    vector<vector<int>> nbr5;     // 243 closed neighbors in Z_7^5
    vector<array<uint64_t, WORDS>> fib_bits; // exact points in fiber x
    vector<vector<int>> fib_pts;  // list of 5D indices in fiber x
    vector<array<uint64_t, WORDS>> fib_cn;   // closed neighborhood of fiber x in Z_7^5
    vector<array<uint16_t, N5>> fib_cnt;     // closed neighborhood multiplicity inside fiber x (WAIT: 343*16807*2 = 11.5 MB! Fits L3!)
    int total_pts = 0;

    void init() {
        nbr3.assign(N3, {});
        for (int u = 0; u < N3; u++) {
            int x0 = u / 49, x1 = (u / 7) % 7, x2 = u % 7;
            for (int a = -1; a <= 1; a++)
                for (int b = -1; b <= 1; b++)
                    for (int c = -1; c <= 1; c++)
                        nbr3[u].push_back(((x0+a+7)%7)*49 + ((x1+b+7)%7)*7 + ((x2+c+7)%7));
        }
        nbr5.assign(N5, {});
        int p5[5] = {2401, 343, 49, 7, 1};
        for (int u = 0; u < N5; u++) {
            int c[5], tmp = u;
            for (int i = 4; i >= 0; i--) { c[i] = tmp % 7; tmp /= 7; }
            nbr5[u].reserve(243);
            for (int m = 0; m < 243; m++) {
                int tm = m, v = 0;
                for (int i = 4; i >= 0; i--) {
                    int s = (tm % 3) - 1; tm /= 3;
                    int nc = c[i] + s;
                    if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
                    v += nc * p5[i];
                }
                nbr5[u].push_back(v);
            }
        }
        fib_bits.resize(N3);
        fib_cn.resize(N3);
        fib_pts.assign(N3, {});
        fib_cnt.resize(N3);
        for (int x = 0; x < N3; x++) {
            fib_bits[x].fill(0ULL);
            fib_cn[x].fill(0ULL);
            fib_cnt[x].fill(0);
        }
        total_pts = 0;
    }

    inline bool is_free(int x, int y) const {
        uint64_t mask = 1ULL << (y & 63);
        int w = y >> 6;
        for (int nx : nbr3[x]) {
            if (fib_cn[nx][w] & mask) return false;
        }
        return true;
    }

    inline void add(int x, int y) {
        fib_bits[x][y >> 6] |= (1ULL << (y & 63));
        fib_pts[x].push_back(y);
        auto& cnt = fib_cnt[x];
        auto& cn = fib_cn[x];
        for (int v : nbr5[y]) {
            if (++cnt[v] == 1) cn[v >> 6] |= (1ULL << (v & 63));
        }
        total_pts++;
    }

    inline void rem(int x, int y) {
        fib_bits[x][y >> 6] &= ~(1ULL << (y & 63));
        auto& pts = fib_pts[x];
        for (size_t i = 0; i < pts.size(); i++) {
            if (pts[i] == y) { pts[i] = pts.back(); pts.pop_back(); break; }
        }
        auto& cnt = fib_cnt[x];
        auto& cn = fib_cn[x];
        for (int v : nbr5[y]) {
            if (--cnt[v] == 0) cn[v >> 6] &= ~(1ULL << (v & 63));
        }
        total_pts--;
    }

    // Collect all conflicts of (x, y) in C_7^8
    void get_conflicts(int x, int y, vector<pair<int,int>>& out) const {
        out.clear();
        uint64_t mask = 1ULL << (y & 63);
        int w = y >> 6;
        for (int nx : nbr3[x]) {
            if (!(fib_cn[nx][w] & mask)) continue;
            for (int v : nbr5[y]) {
                if (fib_bits[nx][v >> 6] & (1ULL << (v & 63))) {
                    out.emplace_back(nx, v);
                }
            }
        }
    }

    // Compute exact free bitset of fiber x (NOT in union_{nx in N[x]} fib_cn[nx])
    inline void compute_free_mask(int x, array<uint64_t, WORDS>& free_m) const {
        free_m.fill(~0ULL);
        for (int nx : nbr3[x]) {
            const auto& cn = fib_cn[nx];
            for (int w = 0; w < WORDS; w++) free_m[w] &= ~cn[w];
        }
        // Clear tail bits past N5
        int rem_bits = N5 & 63;
        if (rem_bits) free_m[WORDS - 1] &= (1ULL << rem_bits) - 1ULL;
    }

    // Greedily fill all free vertices in a given triple x (random order)
    int fill_fiber(int x, mt19937_64& rng, vector<pair<int,int>>* added = nullptr) {
        array<uint64_t, WORDS> fm;
        compute_free_mask(x, fm);
        vector<int> cands;
        for (int w = 0; w < WORDS; w++) {
            uint64_t m = fm[w];
            while (m) {
                int b = __builtin_ctzll(m);
                cands.push_back((w << 6) + b);
                m &= m - 1;
            }
        }
        if (cands.empty()) return 0;
        if (cands.size() > 1) shuffle(cands.begin(), cands.end(), rng);
        int cnt = 0;
        for (int y : cands) {
            if (is_free(x, y)) {
                add(x, y);
                if (added) added->emplace_back(x, y);
                cnt++;
            }
        }
        return cnt;
    }

    // Greedily fill all free vertices in N[removed_triples]
    void fill_around(const vector<int>& triples, mt19937_64& rng, vector<pair<int,int>>& added) {
        static thread_local array<uint32_t, N3> seen{};
        static thread_local uint32_t stamp = 0;
        stamp++;
        if (stamp == 0) { seen.fill(0); stamp = 1; }
        vector<int> tlist;
        tlist.reserve(64);
        for (int x : triples) {
            for (int nx : nbr3[x]) {
                if (seen[nx] != stamp) { seen[nx] = stamp; tlist.push_back(nx); }
            }
        }
        shuffle(tlist.begin(), tlist.end(), rng);
        for (int nx : tlist) fill_fiber(nx, rng, &added);
    }

    // Full exact conflict check
    long long count_conflicts() const {
        long long bad = 0;
        for (int x = 0; x < N3; x++) {
            for (int y : fib_pts[x]) {
                for (int nx : nbr3[x]) {
                    int exp_c = (nx == x) ? 1 : 0;
                    if (fib_cnt[nx][y] != exp_c) bad++;
                }
            }
        }
        return bad;
    }

    void save(const string& path) const {
        ofstream out(path);
        out << "# d=8 independent set size=" << total_pts << " conflicts=" << count_conflicts() << "\n";
        for (int x = 0; x < N3; x++) {
            int x0 = x / 49, x1 = (x / 7) % 7, x2 = x % 7;
            for (int y : fib_pts[x]) {
                int c[5], tmp = y;
                for (int i = 4; i >= 0; i--) { c[i] = tmp % 7; tmp /= 7; }
                out << x0 << " " << x1 << " " << x2 << " "
                    << c[0] << " " << c[1] << " " << c[2] << " " << c[3] << " " << c[4] << "\n";
            }
        }
    }
};

int main(int argc, char** argv) {
    string in_path = (argc > 1) ? argv[1] : "";
    string out_path = (argc > 2) ? argv[2] : "best_d8_lns.txt";
    int steps = (argc > 3) ? stoi(argv[3]) : 400000;
    uint64_t seed = (argc > 4) ? stoull(argv[4]) : 20261221ULL;
    double T0 = (argc > 5) ? stod(argv[5]) : 2.5;
    double T1 = (argc > 6) ? stod(argv[6]) : 0.25;

    D8State st;
    st.init();
    ifstream in(in_path);
    if (!in) { cerr << "Cannot open " << in_path << "\n"; return 1; }
    string line;
    int p5[5] = {2401, 343, 49, 7, 1};
    while (getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        istringstream iss(line);
        int a[8];
        for (int i = 0; i < 8; i++) iss >> a[i];
        int x = a[0] * 49 + a[1] * 7 + a[2];
        int y = a[3] * p5[0] + a[4] * p5[1] + a[5] * p5[2] + a[6] * p5[3] + a[7];
        st.add(x, y);
    }
    cout << "Loaded " << in_path << ": size=" << st.total_pts << " conflicts=" << st.count_conflicts() << "\n" << flush;

    int best = st.total_pts;
    vector<pair<int,int>> active_list;
    active_list.reserve(st.total_pts + 200);
    // Keep active triples list (non-empty fibers)
    vector<int> non_empty;
    for (int x = 0; x < N3; x++) if (!st.fib_pts[x].empty()) non_empty.push_back(x);

    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);

    vector<pair<int,int>> confs, added, removed;
    confs.reserve(128); added.reserve(128); removed.reserve(128);
    vector<int> rtriples;
    rtriples.reserve(64);

    // Precompute list of all triples with small fiber size (<= 30) — the W0/W2/W4 bridge triples!
    // In 12143, replacing/perturbing the 8-vertex and 26-vertex fibers is ultra-cheap!
    int accepts = 0;
    for (int step = 0; step < steps; step++) {
        double frac = (double)step / max(1, steps - 1);
        double T = T0 * pow(T1 / T0, frac);

        int roll = (int)(rng() % 100);
        if (roll < 85) {
            // Move 1: Pick a random (x, y) (70% in active triples, 30% in ANY triple)
            int x = (u01(rng) < 0.70) ? non_empty[rng() % non_empty.size()] : (int)(rng() % N3);
            int y = (int)(rng() % N5);
            if (st.fib_bits[x][y >> 6] & (1ULL << (y & 63))) continue;

            st.get_conflicts(x, y, confs);
            if (confs.size() > 3 && u01(rng) > 0.05) continue;

            int prev = st.total_pts;
            removed = confs;
            rtriples.clear();
            for (auto& [rx, ry] : removed) {
                st.rem(rx, ry);
                rtriples.push_back(rx);
            }
            st.add(x, y);
            added.clear();
            st.fill_around(rtriples, rng, added);

            int nxt = st.total_pts;
            int delta = nxt - prev;
            if (delta >= 0 || u01(rng) < exp((double)delta / T)) {
                accepts++;
                if (nxt > best) {
                    best = nxt;
                    cout << "  [step=" << step << " T=" << T << "] NEW RECORD " << best
                         << " conflicts=" << st.count_conflicts() << "\n" << flush;
                    st.save(out_path);
                }
            } else {
                for (auto& [ax, ay] : added) st.rem(ax, ay);
                st.rem(x, y);
                for (auto& [rx, ry] : removed) st.add(rx, ry);
            }
        } else {
            // Move 2: Pick a random active point (x, y), remove ALL points in its 3D-nbr x 5D-nbr ball
            int x = non_empty[rng() % non_empty.size()];
            if (st.fib_pts[x].empty()) continue;
            int y = st.fib_pts[x][rng() % st.fib_pts[x].size()];
            // Remove k=2..4 nearby points in C_7^8 (Lee distance <= 2 in all coords? Just remove y from x and its 3D neighbors if y' is close!)
            removed.clear();
            rtriples.clear();
            removed.emplace_back(x, y);
            rtriples.push_back(x);
            // Also find 1..2 other points at small Lee distance (in same fiber or adjacent fiber)
            for (int nx : st.nbr3[x]) {
                for (int py : st.fib_pts[nx]) {
                    if (nx == x && py == y) continue;
                    // Check Lee dist <= 2 in all 5 coords
                    int t1 = y, t2 = py;
                    bool close = true;
                    for (int i = 0; i < 5; i++) {
                        int d = abs((t1 % 7) - (t2 % 7));
                        if (d > 3) d = 7 - d;
                        if (d > 2) { close = false; break; }
                        t1 /= 7; t2 /= 7;
                    }
                    if (close) {
                        removed.emplace_back(nx, py);
                        rtriples.push_back(nx);
                        if (removed.size() >= 6) break;
                    }
                }
                if (removed.size() >= 6) break;
            }
            int prev = st.total_pts;
            for (auto& [rx, ry] : removed) st.rem(rx, ry);
            added.clear();
            st.fill_around(rtriples, rng, added);
            int nxt = st.total_pts;
            int delta = nxt - prev;
            if (delta >= 0 || u01(rng) < exp((double)delta / (T * 1.2))) {
                accepts++;
                if (nxt > best) {
                    best = nxt;
                    cout << "  [BALL step=" << step << " T=" << T << "] NEW RECORD " << best
                         << " conflicts=" << st.count_conflicts() << "\n" << flush;
                    st.save(out_path);
                }
            } else {
                for (auto& [ax, ay] : added) st.rem(ax, ay);
                for (auto& [rx, ry] : removed) st.add(rx, ry);
            }
        }
        // Keep non_empty refreshed occasionally
        if ((step & 8191) == 0 && step > 0) {
            non_empty.clear();
            for (int tx = 0; tx < N3; tx++) if (!st.fib_pts[tx].empty()) non_empty.push_back(tx);
        }
    }
    cout << "DONE. Best=" << best << " accepts=" << accepts << " final_cur=" << st.total_pts
         << " conflicts=" << st.count_conflicts() << "\n";
    return 0;
}
