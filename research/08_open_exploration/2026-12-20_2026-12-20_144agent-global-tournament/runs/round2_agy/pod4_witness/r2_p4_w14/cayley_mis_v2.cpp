// Cayley-graph & Z_7^7 Maximum Independent Set solver v2
// Supports:
//   - q up to 7 (N = 823,543 uses ~30 MB RAM!)
//   - Optional init_path ("-" for none) to seed from any existing independent set
//   - Modes:
//       0: auto (SA_fast + Bohr-SA + ARW 1-out-2-in ILS)
//       1: ARW ILS (1-out-2-in + smart kick) from init or random
//       2: strict SA (force-insert w with conf<=3 + greedy refill + sawtooth T)
//       3: seeded neighborhood-release LNS (great for d=7 M=3686 or K=70/490!)
//       4: soft-penalty SA (temporarily allows soft_edges>0 to jump basins!)
// Usage: ./cayley_mis_v2 <q> <time_ms> <seed> <mode> <out_path> <S_file> [init_path]

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using namespace std;

static constexpr int BASE = 7;

struct Xoshiro256 {
    uint64_t s[4];
    explicit Xoshiro256(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    inline uint64_t next() {
        uint64_t r = s[1] * 5;
        r = ((r << 7) | (r >> 57)) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t;
        s[3] = (s[3] << 45) | (s[3] >> 19);
        return r;
    }
    inline uint32_t uniform(uint32_t n) {
        return (uint32_t)(((__uint128_t)next() * n) >> 64);
    }
    inline double uniform_f() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

struct Solver {
    int q, N, deg;
    int q_hi, q_lo, B_hi, B_lo;
    vector<int> pow7;
    vector<vector<int8_t>> S_coords;
    vector<int> add_hi, add_lo;
    vector<int> v_hi, v_lo;
    vector<int8_t> coords;

    vector<uint8_t> in_I;
    vector<int> conf;
    vector<int> I_list, I_pos;
    vector<int> free_list, free_pos;
    vector<int> one_list, one_pos; // vertices with conf==1 and !in_I (HUGE speedup for 1-out-k-in!)
    int soft_edges = 0;

    int best_sz = 0;
    vector<int> best_I;

    Solver(int q_, const vector<vector<int8_t>>& S_) : q(q_), S_coords(S_) {
        pow7.assign(q, 1);
        for (int j = q - 2; j >= 0; --j) pow7[j] = pow7[j + 1] * BASE;
        N = pow7[0] * BASE;
        deg = (int)S_coords.size();

        coords.assign((size_t)N * q, 0);
        for (int u = 0; u < N; ++u) {
            int tmp = u;
            for (int j = q - 1; j >= 0; --j) {
                coords[(size_t)u * q + j] = (int8_t)(tmp % BASE);
                tmp /= BASE;
            }
        }
        q_lo = q / 2;
        q_hi = q - q_lo;
        B_lo = 1; for (int i = 0; i < q_lo; ++i) B_lo *= BASE;
        B_hi = 1; for (int i = 0; i < q_hi; ++i) B_hi *= BASE;
        v_hi.assign(N, 0);
        v_lo.assign(N, 0);
        for (int u = 0; u < N; ++u) {
            v_hi[u] = u / B_lo;
            v_lo[u] = u % B_lo;
        }
        add_hi.assign((size_t)B_hi * deg, 0);
        add_lo.assign((size_t)B_lo * deg, 0);
        vector<int8_t> hi_c((size_t)B_hi * q_hi), lo_c((size_t)B_lo * q_lo);
        for (int h = 0; h < B_hi; ++h) {
            int t = h;
            for (int j = q_hi - 1; j >= 0; --j) { hi_c[(size_t)h * q_hi + j] = t % BASE; t /= BASE; }
        }
        for (int l = 0; l < B_lo; ++l) {
            int t = l;
            for (int j = q_lo - 1; j >= 0; --j) { lo_c[(size_t)l * q_lo + j] = t % BASE; t /= BASE; }
        }
        for (int h = 0; h < B_hi; ++h) {
            for (int si = 0; si < deg; ++si) {
                int r = 0;
                for (int j = 0; j < q_hi; ++j) {
                    int x = hi_c[(size_t)h * q_hi + j] + S_coords[si][j];
                    if (x >= BASE) x -= BASE;
                    r = r * BASE + x;
                }
                add_hi[(size_t)h * deg + si] = r * B_lo;
            }
        }
        for (int l = 0; l < B_lo; ++l) {
            for (int si = 0; si < deg; ++si) {
                int r = 0;
                for (int j = 0; j < q_lo; ++j) {
                    int x = lo_c[(size_t)l * q_lo + j] + S_coords[si][q_hi + j];
                    if (x >= BASE) x -= BASE;
                    r = r * BASE + x;
                }
                add_lo[(size_t)l * deg + si] = r;
            }
        }
        in_I.assign(N, 0);
        conf.assign(N, 0);
        I_pos.assign(N, -1);
        free_pos.assign(N, -1);
        one_pos.assign(N, -1);
    }

    inline int pack(const vector<int>& v) const {
        int r = 0;
        for (int j = 0; j < q; ++j) r = r * BASE + v[j];
        return r;
    }

    inline void free_add(int v) {
        if (free_pos[v] != -1) return;
        free_pos[v] = (int)free_list.size();
        free_list.push_back(v);
    }
    inline void free_del(int v) {
        int p = free_pos[v];
        if (p == -1) return;
        int last = free_list.back();
        free_list[p] = last;
        free_pos[last] = p;
        free_list.pop_back();
        free_pos[v] = -1;
    }
    inline void one_add(int v) {
        if (one_pos[v] != -1) return;
        one_pos[v] = (int)one_list.size();
        one_list.push_back(v);
    }
    inline void one_del(int v) {
        int p = one_pos[v];
        if (p == -1) return;
        int last = one_list.back();
        one_list[p] = last;
        one_pos[last] = p;
        one_list.pop_back();
        one_pos[v] = -1;
    }

    void clear_state() {
        fill(in_I.begin(), in_I.end(), 0);
        fill(conf.begin(), conf.end(), 0);
        fill(I_pos.begin(), I_pos.end(), -1);
        fill(one_pos.begin(), one_pos.end(), -1);
        I_list.clear();
        one_list.clear();
        free_list.resize(N);
        free_pos.resize(N);
        for (int u = 0; u < N; ++u) {
            free_list[u] = u;
            free_pos[u] = u;
        }
        soft_edges = 0;
    }

    inline void add_strict(int u) {
        in_I[u] = 1;
        I_pos[u] = (int)I_list.size();
        I_list.push_back(u);
        free_del(u);
        one_del(u);
        const int* ah = add_hi.data() + (size_t)v_hi[u] * deg;
        const int* al = add_lo.data() + (size_t)v_lo[u] * deg;
        for (int si = 0; si < deg; ++si) {
            int w = ah[si] + al[si];
            int c = conf[w];
            if (!in_I[w]) {
                if (c == 0) { free_del(w); one_add(w); }
                else if (c == 1) { one_del(w); }
            }
            conf[w] = c + 1;
        }
    }

    inline void rem_strict(int u) {
        in_I[u] = 0;
        int p = I_pos[u];
        int last = I_list.back();
        I_list[p] = last;
        I_pos[last] = p;
        I_list.pop_back();
        I_pos[u] = -1;
        if (conf[u] == 0) free_add(u);
        else if (conf[u] == 1) one_add(u);
        const int* ah = add_hi.data() + (size_t)v_hi[u] * deg;
        const int* al = add_lo.data() + (size_t)v_lo[u] * deg;
        for (int si = 0; si < deg; ++si) {
            int w = ah[si] + al[si];
            int c = conf[w] - 1;
            conf[w] = c;
            if (!in_I[w]) {
                if (c == 0) { one_del(w); free_add(w); }
                else if (c == 1) { one_add(w); }
            }
        }
    }

    inline void add_soft(int u) {
        in_I[u] = 1;
        I_pos[u] = (int)I_list.size();
        I_list.push_back(u);
        soft_edges += conf[u];
        const int* ah = add_hi.data() + (size_t)v_hi[u] * deg;
        const int* al = add_lo.data() + (size_t)v_lo[u] * deg;
        for (int si = 0; si < deg; ++si) conf[ah[si] + al[si]]++;
    }

    inline void rem_soft(int u) {
        in_I[u] = 0;
        int p = I_pos[u];
        int last = I_list.back();
        I_list[p] = last;
        I_pos[last] = p;
        I_list.pop_back();
        I_pos[u] = -1;
        const int* ah = add_hi.data() + (size_t)v_hi[u] * deg;
        const int* al = add_lo.data() + (size_t)v_lo[u] * deg;
        for (int si = 0; si < deg; ++si) conf[ah[si] + al[si]]--;
        soft_edges -= conf[u];
    }

    void fill_free(Xoshiro256& rng) {
        while (!free_list.empty()) {
            add_strict(free_list[rng.uniform((uint32_t)free_list.size())]);
        }
    }

    void load_init(const vector<int>& init) {
        clear_state();
        for (int u : init) {
            if (!in_I[u] && conf[u] == 0) add_strict(u);
        }
    }

    void save_best() {
        if ((int)I_list.size() > best_sz) {
            best_sz = (int)I_list.size();
            best_I = I_list;
        }
    }

    bool verify(const vector<int>& lst) const {
        vector<uint8_t> pres(N, 0);
        for (int u : lst) {
            if (u < 0 || u >= N || pres[u]) return false;
            pres[u] = 1;
        }
        for (int u : lst) {
            const int* ah = add_hi.data() + (size_t)v_hi[u] * deg;
            const int* al = add_lo.data() + (size_t)v_lo[u] * deg;
            for (int si = 0; si < deg; ++si) {
                if (pres[ah[si] + al[si]]) return false;
            }
        }
        return true;
    }

    // Fast 1-out, k-in scan over I_list
    bool ls_12(Xoshiro256& rng, vector<int>& cand, vector<uint8_t>& mark) {
        int nI = (int)I_list.size();
        if (nI == 0) return false;
        int start = rng.uniform(nI);
        for (int step = 0; step < nI; ++step) {
            int u = I_list[(start + step) % nI];
            cand.clear();
            const int* ah = add_hi.data() + (size_t)v_hi[u] * deg;
            const int* al = add_lo.data() + (size_t)v_lo[u] * deg;
            for (int si = 0; si < deg; ++si) {
                int w = ah[si] + al[si];
                if (conf[w] == 1) cand.push_back(w);
            }
            int nc = (int)cand.size();
            if (nc < 2) continue;
            if (nc > 48) {
                for (int i = nc - 1; i > 0; --i) swap(cand[i], cand[rng.uniform(i + 1)]);
            }
            int lim = min(nc, 48);
            int fa = -1, fb = -1;
            for (int i = 0; i < lim && fa == -1; ++i) {
                int a = cand[i];
                const int* aha = add_hi.data() + (size_t)v_hi[a] * deg;
                const int* ala = add_lo.data() + (size_t)v_lo[a] * deg;
                for (int si = 0; si < deg; ++si) mark[aha[si] + ala[si]] = 1;
                for (int j = i + 1; j < nc; ++j) {
                    if (!mark[cand[j]]) { fa = a; fb = cand[j]; break; }
                }
                for (int si = 0; si < deg; ++si) mark[aha[si] + ala[si]] = 0;
            }
            if (fa != -1) {
                rem_strict(u);
                add_strict(fa);
                add_strict(fb);
                fill_free(rng);
                return true;
            }
        }
        return false;
    }

    // Strict SA using one_list (instant 1-1 / 1-2 moves!) + occasional conf<=3 kicks!
    void run_strict_sa(Xoshiro256& rng, double time_ms, const vector<int>* init, int bohr_bias = 0, double T0 = 1.05, double T1 = 0.16) {
        auto t0 = chrono::steady_clock::now();
        if (init && !init->empty()) {
            load_init(*init);
            fill_free(rng);
        } else {
            clear_state();
            if (bohr_bias) {
                vector<int> chi(q);
                for (int j = 0; j < q; ++j) chi[j] = rng.uniform(7);
                vector<int> good, bad;
                good.reserve(N); bad.reserve(N);
                for (int u = 0; u < N; ++u) {
                    int dot = 0;
                    for (int j = 0; j < q; ++j) dot += chi[j] * coords[(size_t)u * q + j];
                    int r = dot % 7;
                    if (r == 0 || r == 2 || r == 5) good.push_back(u); else bad.push_back(u);
                }
                for (int i = (int)good.size() - 1; i > 0; --i) swap(good[i], good[rng.uniform(i + 1)]);
                for (int i = (int)bad.size() - 1; i > 0; --i) swap(bad[i], bad[rng.uniform(i + 1)]);
                for (int u : good) if (conf[u] == 0) add_strict(u);
                for (int u : bad) if (conf[u] == 0) add_strict(u);
            } else {
                fill_free(rng);
            }
        }
        save_best();

        vector<int> rem_buf, add_buf;
        rem_buf.reserve(deg); add_buf.reserve(deg);
        double T_cur = T0;
        uint64_t iter = 0;
        while (true) {
            if ((iter & 255ULL) == 0) {
                double el = chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();
                if (el >= time_ms) break;
                double cyc = fmod((el / time_ms) * 3.0, 1.0);
                T_cur = T0 * pow(T1 / T0, cyc);
            }
            ++iter;
            int w = -1;
            if (!one_list.empty() && rng.uniform(10) < 7) {
                w = one_list[rng.uniform((uint32_t)one_list.size())];
            } else {
                int best_c = 1000;
                for (int t = 0; t < 5; ++t) {
                    int v = rng.uniform(N);
                    if (!in_I[v] && conf[v] < best_c) {
                        best_c = conf[v]; w = v;
                        if (best_c <= 2) break;
                    }
                }
                if (w == -1 || best_c > 3) continue;
            }
            rem_buf.clear();
            const int* ah = add_hi.data() + (size_t)v_hi[w] * deg;
            const int* al = add_lo.data() + (size_t)v_lo[w] * deg;
            for (int si = 0; si < deg; ++si) {
                int nb = ah[si] + al[si];
                if (in_I[nb]) rem_buf.push_back(nb);
            }
            int old_sz = (int)I_list.size();
            for (int nb : rem_buf) rem_strict(nb);
            add_strict(w);
            add_buf.clear();
            while (!free_list.empty()) {
                int f = free_list[rng.uniform((uint32_t)free_list.size())];
                add_strict(f);
                add_buf.push_back(f);
            }
            int new_sz = (int)I_list.size();
            int diff = new_sz - old_sz;
            if (diff >= 0 || rng.uniform_f() < exp((double)diff / T_cur)) {
                if (new_sz > best_sz) {
                    best_sz = new_sz;
                    best_I = I_list;
                }
            } else {
                for (int f : add_buf) rem_strict(f);
                rem_strict(w);
                for (int nb : rem_buf) add_strict(nb);
            }
        }
    }

    // Seeded LNS: repeatedly delete a random local cluster (or random subset of k vertices in I)
    // and greedily refill + run (1-out, 2-in)!! Awesome for breaking rigid lattices like 3430 / 3686!
    void run_lns(Xoshiro256& rng, double time_ms, const vector<int>* init) {
        auto t0 = chrono::steady_clock::now();
        if (init && !init->empty()) {
            load_init(*init);
            fill_free(rng);
        } else {
            clear_state();
            fill_free(rng);
        }
        save_best();
        vector<int> cand; cand.reserve(deg);
        vector<uint8_t> mark(N, 0);
        vector<int> snapshot;
        int rounds = 0;
        while (true) {
            if ((rounds & 7) == 0) {
                double el = chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();
                if (el >= time_ms) break;
            }
            ++rounds;
            // Start from best_I 50% of the time, current 50%
            if (rng.uniform(2) == 0 && (int)I_list.size() + 3 < best_sz) {
                load_init(best_I);
            }
            snapshot = I_list;
            int old_sz = (int)I_list.size();
            // Two perturbation styles:
            // (a) force-insert 1..3 vertices from one_list or random low-conf
            // (b) ruin-and-recreate around a random center u in I (delete neighbors within radius ~2 in I)
            if (rng.uniform(10) < 6 && !one_list.empty()) {
                int k = 1 + rng.uniform(3);
                for (int j = 0; j < k; ++j) {
                    int w = (!one_list.empty() && rng.uniform(4) < 3) ? one_list[rng.uniform((uint32_t)one_list.size())] : rng.uniform(N);
                    if (in_I[w]) continue;
                    cand.clear();
                    const int* ah = add_hi.data() + (size_t)v_hi[w] * deg;
                    const int* al = add_lo.data() + (size_t)v_lo[w] * deg;
                    for (int si = 0; si < deg; ++si) {
                        int nb = ah[si] + al[si];
                        if (in_I[nb]) cand.push_back(nb);
                    }
                    if (cand.size() > 6) continue;
                    for (int nb : cand) rem_strict(nb);
                    add_strict(w);
                }
            } else {
                // Remove k random vertices from I_list
                int k = 2 + rng.uniform(min(18, max(2, old_sz / 20)));
                for (int j = 0; j < k && !I_list.empty(); ++j) {
                    int u = I_list[rng.uniform((uint32_t)I_list.size())];
                    rem_strict(u);
                }
            }
            fill_free(rng);
            while (ls_12(rng, cand, mark)) {
                save_best();
            }
            save_best();
            if ((int)I_list.size() < old_sz && rng.uniform(5) < 3) {
                load_init(snapshot);
            }
        }
    }

    // Soft-penalty SA: maximize |I| - pen * soft_edges (amazing for crossing 2+ conflict barriers!)
    void run_soft_sa(Xoshiro256& rng, double time_ms, const vector<int>* init) {
        auto t0 = chrono::steady_clock::now();
        clear_state();
        if (init && !init->empty()) {
            for (int u : *init) if (!in_I[u]) add_soft(u);
        } else {
            vector<int> order(N);
            for (int i = 0; i < N; ++i) order[i] = i;
            for (int i = N - 1; i > 0; --i) swap(order[i], order[rng.uniform(i + 1)]);
            for (int u : order) if (conf[u] == 0) add_soft(u);
        }
        if (soft_edges == 0) save_best();

        double pen = 1.25, T = 0.8;
        uint64_t iter = 0;
        while (true) {
            if ((iter & 2047ULL) == 0) {
                double el = chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();
                if (el >= time_ms) break;
                double frac = el / time_ms;
                // Oscillate penalty between 1.05 and 2.5
                double cyc = fmod(frac * 4.0, 1.0);
                pen = 0.95 + 1.65 * cyc;
                T = 0.95 * pow(0.12 / 0.95, cyc);
            }
            ++iter;
            if (rng.uniform(10) < 3 && !I_list.empty()) {
                int u = I_list[rng.uniform((uint32_t)I_list.size())];
                int c = conf[u];
                double dE = -1.0 + pen * c;
                if (dE >= 0.0 || rng.uniform_f() < exp(dE / T)) rem_soft(u);
            } else {
                int u = rng.uniform(N);
                if (in_I[u]) continue;
                int c = conf[u];
                if (c > 3) {
                    u = rng.uniform(N);
                    if (in_I[u]) continue;
                    c = conf[u];
                    if (c > 3) continue;
                }
                double dE = 1.0 - pen * c;
                if (dE >= 0.0 || rng.uniform_f() < exp(dE / T)) add_soft(u);
            }
            if (soft_edges == 0 && (int)I_list.size() > best_sz) {
                best_sz = (int)I_list.size();
                best_I = I_list;
            }
        }
        // Repair & fill
        while (soft_edges > 0) {
            int wu = -1, wc = 0;
            for (int u : I_list) if (conf[u] > wc) { wc = conf[u]; wu = u; }
            if (wu == -1) break;
            rem_soft(wu);
        }
        for (int u = 0; u < N; ++u) if (!in_I[u] && conf[u] == 0) add_soft(u);
        if (soft_edges == 0) save_best();
    }
};

int main(int argc, char** argv) {
    if (argc < 7) {
        cerr << "Usage: " << argv[0] << " <q> <time_ms> <seed> <mode> <out_path> <S_file> [init_path]\n";
        return 1;
    }
    int q = atoi(argv[1]);
    double time_ms = atof(argv[2]);
    uint64_t seed = strtoull(argv[3], nullptr, 10);
    int mode = atoi(argv[4]);
    string out_path = argv[5];
    string s_file = argv[6];
    string init_path = (argc >= 8) ? argv[7] : "-";

    vector<vector<int8_t>> S;
    {
        ifstream fin(s_file);
        if (!fin) { cerr << "Cannot open " << s_file << "\n"; return 1; }
        while (true) {
            vector<int8_t> row(q);
            bool ok = true;
            for (int j = 0; j < q; ++j) {
                int x; if (!(fin >> x)) { ok = false; break; }
                row[j] = (int8_t)x;
            }
            if (!ok) break;
            S.push_back(row);
        }
    }

    Solver solver(q, S);
    vector<int> init;
    if (init_path != "-") {
        ifstream fin(init_path);
        if (!fin) { cerr << "Cannot open init " << init_path << "\n"; return 1; }
        while (true) {
            vector<int> row(q);
            bool ok = true;
            for (int j = 0; j < q; ++j) {
                int x; if (!(fin >> x)) { ok = false; break; }
                row[j] = x;
            }
            if (!ok) break;
            init.push_back(solver.pack(row));
        }
    }

    Xoshiro256 rng(seed);
    const vector<int>* ip = init.empty() ? nullptr : &init;
    if (mode == 0) {
        solver.run_strict_sa(rng, time_ms * 0.55, ip, 0);
        solver.run_strict_sa(rng, time_ms * 0.25, ip, 1);
        solver.run_lns(rng, time_ms * 0.20, solver.best_I.empty() ? ip : &solver.best_I);
    } else if (mode == 1) {
        solver.run_lns(rng, time_ms, ip);
    } else if (mode == 2) {
        solver.run_strict_sa(rng, time_ms, ip, 0);
    } else if (mode == 3) {
        solver.run_strict_sa(rng, time_ms * 0.65, ip, 0, 0.90, 0.14);
        solver.run_lns(rng, time_ms * 0.35, solver.best_I.empty() ? ip : &solver.best_I);
    } else if (mode == 4) {
        solver.run_soft_sa(rng, time_ms * 0.70, ip);
        solver.run_strict_sa(rng, time_ms * 0.30, solver.best_I.empty() ? ip : &solver.best_I, 0, 0.75, 0.12);
    }

    bool ok = solver.verify(solver.best_I);
    if (!ok) {
        cerr << "ERROR: verify failed!\n";
        return 2;
    }
    ofstream fout(out_path);
    for (int u : solver.best_I) {
        for (int j = 0; j < q; ++j) {
            if (j) fout << ' ';
            fout << (int)solver.coords[(size_t)u * q + j];
        }
        fout << '\n';
    }
    cout << "N=" << solver.N << " deg=" << solver.deg << " best=" << solver.best_sz << " verified=" << (ok ? 1 : 0) << "\n";
    return 0;
}
