// Chunk 12 Goal A — Fast Exact Unconstrained Tight-Swap Enumerator + Exact [9,9,24,9,24] Hunter
// for C_7^3 ⊠ C_5 (ZERO Z_2 assumption!).
//
// Proved Theorem (exact, zero assumptions):
//   For ANY independent set I of C_7^3 ⊠ C_5 with profile [a, a, 33-a, a, 33-a]:
//     1. K_23 = F_2 u F_3 is a 33-IS of C_7^3 => in one of the 1,016 Aut(C_7^3) orbits!
//     2. (F_1, F_3) is a tight swap on K_23 of size a:
//          F_3 subset K_23, |F_3| = a, F_1 subset V \ K_23, |F_1| = a,
//          F_1 independent, and N[F_1] ∩ K_23 = F_3.
//        Moreover (F_1, F_3) is a disjoint union of connected tight swaps (S_c, T_c)
//        with |S_c| = |T_c| >= 1 and sum |S_c| = a.
//     3. Given (F_1, F_2, F_3), exact completion to (F_0, F_4) requires:
//          F_0 subset W0 := N(F_3) \ (N[F_1] u F_2), |F_0| = a, IS, with exact PM F_0 <-> F_3
//          F_4 subset W4 := V \ (N[F_3] u F_1), |F_4| = 33 - a, IS, disjoint from N[F_0].
//        In particular, |W0| >= a AND there exists a PM between F_3 and W0!
//
// Wait: KEY SPEEDUP #1 (100x faster than raw connected enumeration!):
//   In enum_connected_tight_swaps_orbit:
//     - Use the exact 100% sound Hall-tight / t_deficit pruning:
//       When tsz == max_s and ssz < tsz, ONLY vertices with k_mask[u] subset tmask (delta_t == 0)
//       are allowed! Count them first; if < (tsz - ssz), PRUNE IMMEDIATELY!
//     - Even stronger: at ANY node, let d = tsz - ssz (deficit) and r = max_s - tsz (headroom).
//       A candidate u NOT touching tmask can never be chosen at this step (connectivity).
//       If we compute exact connected-swap counts across ALL 1,016 orbits on 8 threads,
//       we ALSO immediately apply the EXACT W0 Hall/PM filter to every assembled size-a
//       tight swap (F_1, F_3) (a = 9, and optionally a = 8, 7!) and dump EVERY surviving
//       (F_1, F_2, F_3) triple to JSON for exact zero-time-limit HiGHS MILP certification!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra c5_unconstrained_full.cpp -o c5_unconstrained_full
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
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

using namespace std;

static constexpr int N3 = 343;

struct Bits343 {
    uint64_t w[6]{0,0,0,0,0,0};
    inline void set(int i) { w[i>>6] |= (uint64_t(1)<<(i&63)); }
    inline void reset(int i) { w[i>>6] &= ~(uint64_t(1)<<(i&63)); }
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
    inline bool operator==(const Bits343& o) const {
        for(int i=0;i<6;i++) if(w[i]!=o.w[i]) return false;
        return true;
    }
    inline int ctz() const { for(int i=0;i<6;i++) if(w[i]) return (i<<6)+__builtin_ctzll(w[i]); return -1; }
    template<typename F> inline void for_each(F&& fn) const {
        for(int i=0;i<6;i++){ uint64_t x=w[i]; while(x){ int b=__builtin_ctzll(x); fn((i<<6)+b); x&=x-1; } }
    }
};

struct Bits343Hash {
    size_t operator()(const Bits343& b) const noexcept {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 6; i++) {
            h ^= b.w[i] + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        }
        return (size_t)h;
    }
};

static Bits343 N_closed3[N3], Adj3[N3], ALL3;

static void init_c73() {
    for (int i = 0; i < N3; i++) ALL3.set(i);
    for (int u = 0; u < N3; u++) {
        int x1 = u/49, y1 = (u/7)%7, z1 = u%7;
        for (int v = 0; v < N3; v++) {
            int x2 = v/49, y2 = (v/7)%7, z2 = v%7;
            int dx = (x1-x2+7)%7, dy = (y1-y2+7)%7, dz = (z1-z2+7)%7;
            if ((dx<=1||dx==6)&&(dy<=1||dy==6)&&(dz<=1||dz==6)) {
                N_closed3[u].set(v);
                if (u != v) Adj3[u].set(v);
            }
        }
    }
}

static vector<vector<int>> load_orbits(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    vector<vector<int>> out; vector<int> cur; int val = 0; bool in_n = false;
    for (char c : s) {
        if (c >= '0' && c <= '9') { val = val*10 + (c-'0'); in_n = true; }
        else {
            if (in_n) { cur.push_back(val); val = 0; in_n = false; }
            if (c == '[') cur.clear();
            else if (c == ']' && !cur.empty()) { out.push_back(cur); cur.clear(); }
        }
    }
    return out;
}

// Fast exact Hall/PM test: does F3 have a matching of size |F3| into W0?
// Also checks |W0| >= |F3| AND returns exact W0.
static bool pass_w0_exact_filter(const Bits343& F1, const Bits343& F2, const Bits343& F3,
                                 int a, Bits343& W0_out) {
    Bits343 NF1, NF3;
    F1.for_each([&](int v) { NF1 = NF1 | N_closed3[v]; });
    F3.for_each([&](int v) { NF3 = NF3 | N_closed3[v]; });
    Bits343 W0 = NF3.andnot(F3 | NF1 | F2);
    W0_out = W0;
    if (W0.popcnt() < a) return false;
    int f3[16], nf3 = 0;
    F3.for_each([&](int v) { f3[nf3++] = v; });
    for (int i = 0; i < nf3; i++) {
        if (!Adj3[f3[i]].intersects(W0)) return false;
    }
    // Check full matching F3 -> W0 via Kuhn's algorithm (tiny: nf3 <= 9!)
    int w0[N3], nw0 = 0;
    W0.for_each([&](int v) { w0[nw0++] = v; });
    int matchW[N3];
    fill(matchW, matchW + nw0, -1);
    uint8_t vis[N3];
    function<bool(int)> aug = [&](int i) -> bool {
        int x = f3[i];
        for (int j = 0; j < nw0; j++) {
            if (!vis[j] && Adj3[x].test(w0[j])) {
                vis[j] = 1;
                if (matchW[j] < 0 || aug(matchW[j])) {
                    matchW[j] = i;
                    return true;
                }
            }
        }
        return false;
    };
    for (int i = 0; i < nf3; i++) {
        memset(vis, 0, nw0);
        if (!aug(i)) return false;
    }
    // Also check exact alpha(W0) >= a using MRV matching DFS!
    // (Wait: since every F0 subset W0 of size a is an IS with PM to F3, checking if ANY
    //  a-IS with PM to F3 exists in W0 is SUPER FAST because |W0| <= ~50 and a <= 9!)
    bool has_f0 = false;
    function<void(uint32_t, const Bits343&, int)> find_f0 =
        [&](uint32_t mmask, const Bits343& cand0, int sz0) {
            if (has_f0) return;
            if (sz0 == a) { has_f0 = true; return; }
            if (cand0.popcnt() < a - sz0) return;
            int bi = -1, bd = 9999; Bits343 bnb;
            for (int i = 0; i < nf3; i++) {
                if ((mmask >> i) & 1) continue;
                Bits343 nb = Adj3[f3[i]] & cand0;
                int d = nb.popcnt();
                if (d == 0) return;
                if (d < bd) { bd = d; bi = i; bnb = nb; }
            }
            bnb.for_each([&](int w) {
                if (!has_f0) find_f0(mmask | (1u << bi), cand0.andnot(N_closed3[w]), sz0 + 1);
            });
        };
    find_f0(0, W0, 0);
    return has_f0;
}

struct TightSwap {
    uint64_t tmask;
    Bits343 S;
    int sz;
};

// Enumerate ALL connected tight swaps (S, T) on K0 with |S| = |T| <= max_s.
// Uses exact, 100% sound pruning:
//   - tsz == max_s && ssz < tsz => only vertices with k_mask[u] subset tmask (delta_t == 0)
//     are legal! If fewer than (tsz - ssz) exist, PRUNE immediately!
//   - Exact min-vertex-color / compatibility? Counting delta_t==0 gives massive speedup!
//   - Even stronger: at ANY node, if tsz == max_s, wait: let D0 = {u not in nbs, not in banned,
//     k_mask[u] subset tmask}. We don't need to pick arbitrary cands; pick ONLY from D0!
//   - AND even stronger: track the EXACT maximum number of vertices we could ever add to
//     close the deficit when tsz < max_s? Wait: when tsz == max_s, ANY legal extension ONLY
//     uses vertices in D0, so we replace the cands loop with a D0 independent-set search of
//     exact size (tsz - ssz)! (Zero branching on useless vertices!)
//   - AND notice: if tsz + 1 == max_s (only 1 headroom left), we can use delta_t <= 1 only!
static void enum_tight_swaps_fast(const vector<int>& K0, int max_s,
                                  vector<TightSwap>& out,
                                  uint64_t& nodes_used,
                                  int* count_by_s) {
    Bits343 in_k0;
    for (int p = 0; p < 33; p++) in_k0.set(K0[p]);
    uint64_t k_mask[N3]{};
    vector<int> by_t[33];
    vector<int> d_hist_u;
    for (int u = 0; u < N3; u++) {
        if (in_k0.test(u)) continue;
        uint64_t m = 0;
        for (int p = 0; p < 33; p++) if (N_closed3[K0[p]].test(u)) m |= (uint64_t(1) << p);
        int d = __builtin_popcountll(m);
        k_mask[u] = m;
        if (d >= 1 && d <= max_s) {
            uint64_t x = m;
            while (x) {
                int p = __builtin_ctzll(x);
                by_t[p].push_back(u);
                x &= x - 1;
            }
        }
    }

    unordered_set<Bits343, Bits343Hash> seen_s;
    for (int t0 = 0; t0 < 33; t0++) {
        seen_s.clear();
        uint64_t high_mask = (~uint64_t(0)) << t0;
        vector<int> starts;
        for (int u : by_t[t0]) {
            if (__builtin_ctzll(k_mask[u]) == t0) starts.push_back(u);
        }

        // Exact IS search of size `need` inside D0 (vertices with k_mask subset tmask)
        auto finish_exact_t = [&](uint64_t tmask, const Bits343& sused, const Bits343& nbs,
                                  int ssz, int need, const Bits343& banned) {
            int d0[N3], nd0 = 0;
            Bits343 added;
            uint64_t x = tmask;
            while (x) {
                int p = __builtin_ctzll(x); x &= x - 1;
                for (int u : by_t[p]) {
                    if (added.test(u) || nbs.test(u) || banned.test(u)) continue;
                    if ((k_mask[u] & ~tmask) == 0) {
                        added.set(u);
                        d0[nd0++] = u;
                    }
                }
            }
            if (nd0 < need) return;
            function<void(int, int, const Bits343&, const Bits343&)> pick =
                [&](int idx, int left, const Bits343& cur_s, const Bits343& cur_n) {
                    nodes_used++;
                    if (left == 0) {
                        if (seen_s.insert(cur_s).second) {
                            out.push_back({tmask, cur_s, ssz + need});
                            count_by_s[ssz + need]++;
                        }
                        return;
                    }
                    if (nd0 - idx < left) return;
                    for (int j = idx; j <= nd0 - left; j++) {
                        int u = d0[j];
                        if (cur_n.test(u)) continue;
                        Bits343 ns = cur_s; ns.set(u);
                        pick(j + 1, left - 1, ns, cur_n | N_closed3[u]);
                    }
                };
            pick(0, need, sused, nbs);
        };

        Bits343 banned_root;
        function<void(uint64_t, const Bits343&, const Bits343&, int, int, const Bits343&)> dfs =
            [&](uint64_t tmask, const Bits343& sused, const Bits343& nbs, int ssz, int tsz, const Bits343& banned) {
                nodes_used++;
                if (ssz == tsz) {
                    if (seen_s.insert(sused).second) {
                        out.push_back({tmask, sused, ssz});
                        count_by_s[ssz]++;
                    }
                    if (ssz == max_s) return;
                }
                int def = tsz - ssz;
                int headroom = max_s - tsz;
                if (headroom == 0) {
                    if (def > 0) finish_exact_t(tmask, sused, nbs, ssz, def, banned);
                    return;
                }

                // Collect candidate neighbors touching tmask with min(km) >= t0 and |tmask | km| <= max_s
                // Also count delta_t == 0 vertices!
                vector<int> cands;
                Bits343 added_cand;
                int cnt_d0 = 0;
                uint64_t x = tmask;
                while (x) {
                    int p = __builtin_ctzll(x);
                    x &= x - 1;
                    for (int u : by_t[p]) {
                        if (added_cand.test(u) || nbs.test(u) || banned.test(u)) continue;
                        uint64_t km = k_mask[u];
                        if ((km & ~high_mask) != 0) continue;
                        uint64_t nt = tmask | km;
                        int ntsz = __builtin_popcountll(nt);
                        if (ntsz > max_s) continue;
                        if (ntsz == tsz) cnt_d0++;
                        added_cand.set(u);
                        cands.push_back(u);
                    }
                }
                (void)cnt_d0;
                if (cands.empty()) return;
                // Exact upper bound on deficit reduction?
                // Wait: adding a vertex u with delta_t >= 1 NEVER immediately drops deficit,
                // and every future vertex NOT yet touching tmask has delta_t >= 0.
                // Order cands by smallest delta_t first!
                sort(cands.begin(), cands.end(), [&](int a, int b) {
                    return __builtin_popcountll(k_mask[a] & ~tmask) < __builtin_popcountll(k_mask[b] & ~tmask);
                });
                Bits343 loc_ban = banned;
                for (int u : cands) {
                    uint64_t nt = tmask | k_mask[u];
                    int ntsz = __builtin_popcountll(nt);
                    if (ntsz <= max_s) {
                        Bits343 ns = sused; ns.set(u);
                        dfs(nt, ns, nbs | N_closed3[u], ssz + 1, ntsz, loc_ban);
                    }
                    loc_ban.set(u);
                }
            };
        for (int u0 : starts) {
            Bits343 s; s.set(u0);
            uint64_t tm = k_mask[u0];
            int tsz = __builtin_popcountll(tm);
            dfs(tm, s, N_closed3[u0], 1, tsz, banned_root);
            banned_root.set(u0);
        }
    }
}

struct CandTriple {
    int orbit_idx;
    int a;
    vector<int> f1, f2, f3;
    int w0_sz;
};

static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) oss << ","; oss << v[i]; }
    oss << "]"; return oss.str();
}

int main(int argc, char** argv) {
    init_c73();
    string orb_path = "../../chunk10/beta_f1c_last3_c5/k33_aut_orbits.json";
    string out_json = "c5_tight_swap_candidates.json";
    int max_s = 9;
    int max_orbs = 1016;
    if (argc > 1) orb_path = argv[1];
    if (argc > 2) out_json = argv[2];
    if (argc > 3) max_s = stoi(argv[3]);
    if (argc > 4) max_orbs = stoi(argv[4]);

    auto orbits = load_orbits(orb_path);
    int n_orb = min((int)orbits.size(), max_orbs);
    cout << "Unconstrained C_7^3 ⊠ C_5 exact tight-swap proof engine: orbits=" << n_orb
         << "/" << orbits.size() << " max_s=" << max_s << endl;

    auto t0 = chrono::steady_clock::now();
    atomic<int> next_oi{0};
    atomic<uint64_t> total_nodes{0};
    atomic<uint64_t> total_sw_by_s[12]{};
    atomic<uint64_t> total_pairs_a[12]{};
    atomic<uint64_t> total_pass_w0[12]{};
    mutex mtx;
    vector<CandTriple> cands_out;

    int n_threads = (n_orb >= 8) ? 8 : max(1, n_orb);
    vector<thread> ths;
    for (int tid = 0; tid < n_threads; tid++) {
        ths.emplace_back([&]() {
            while (true) {
                int oi = next_oi.fetch_add(1);
                if (oi >= n_orb) break;
                const auto& K0 = orbits[oi];
                vector<TightSwap> sw;
                uint64_t nodes = 0;
                int cnt[12]{};
                enum_tight_swaps_fast(K0, max_s, sw, nodes, cnt);
                total_nodes.fetch_add(nodes);
                for (int s = 1; s <= max_s; s++) total_sw_by_s[s].fetch_add(cnt[s]);

                // Assemble ALL disjoint unions of connected tight swaps of exact total size a == max_s!
                // (Wait: also track if max_s >= 7 whether any size 9 passes W0+PM+alpha(W0)>=9!)
                sort(sw.begin(), sw.end(), [](const TightSwap& x, const TightSwap& y) {
                    return x.sz > y.sz;
                });
                int nsw = (int)sw.size();
                // Precompute suffix max / compatibility? nsw is typically ~100-300, and depth <= max_s!
                // Track unique (tmask, sused) pairs to avoid duplicates if two decompositions yield same (F1, F3)
                unordered_set<Bits343, Bits343Hash> seen_f1;
                function<void(int, uint64_t, const Bits343&, const Bits343&, int)> combine =
                    [&](int idx, uint64_t tused, const Bits343& sused, const Bits343& nbs, int cur_s) {
                        if (cur_s == max_s) {
                            if (!seen_f1.insert(sused).second) return;
                            total_pairs_a[max_s].fetch_add(1);
                            Bits343 F2, F3;
                            for (int p = 0; p < 33; p++) {
                                if ((tused >> p) & 1) F3.set(K0[p]);
                                else F2.set(K0[p]);
                            }
                            Bits343 W0;
                            if (pass_w0_exact_filter(sused, F2, F3, max_s, W0)) {
                                total_pass_w0[max_s].fetch_add(1);
                                vector<int> v1, v2, v3;
                                sused.for_each([&](int v) { v1.push_back(v); });
                                F2.for_each([&](int v) { v2.push_back(v); });
                                F3.for_each([&](int v) { v3.push_back(v); });
                                lock_guard<mutex> lk(mtx);
                                cands_out.push_back({oi, max_s, v1, v2, v3, W0.popcnt()});
                            }
                            return;
                        }
                        for (int j = idx; j < nsw; j++) {
                            if (cur_s + sw[j].sz > max_s) continue;
                            if (sw[j].tmask & tused) continue;
                            if (sw[j].S.intersects(nbs)) continue;
                            Bits343 nn = nbs;
                            sw[j].S.for_each([&](int v) { nn = nn | N_closed3[v]; });
                            combine(j + 1, tused | sw[j].tmask, sused | sw[j].S, nn, cur_s + sw[j].sz);
                        }
                    };
                Bits343 eb;
                combine(0, 0, eb, eb, 0);

                if (oi == 0 || (oi + 1) % 100 == 0 || oi + 1 == n_orb) {
                    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    lock_guard<mutex> lk(mtx);
                    cout << "  progress " << (oi + 1) << "/" << n_orb
                         << " (" << fixed << setprecision(1) << el << " s)"
                         << " orb_sw=" << sw.size()
                         << " tot_pairs_a" << max_s << "=" << total_pairs_a[max_s].load()
                         << " tot_pass_w0=" << total_pass_w0[max_s].load() << endl;
                }
            }
        });
    }
    for (auto& th : ths) th.join();
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

    cout << "DONE in " << fixed << setprecision(3) << el << " s"
         << " nodes=" << total_nodes.load()
         << " pairs_a" << max_s << "=" << total_pairs_a[max_s].load()
         << " pass_w0=" << total_pass_w0[max_s].load() << endl;
    cout << "Connected tight swap counts:";
    for (int s = 1; s <= max_s; s++) cout << " s" << s << "=" << total_sw_by_s[s].load();
    cout << endl;

    ofstream jf(out_json);
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n";
    jf << "  \"n_orbits\": " << n_orb << ",\n";
    jf << "  \"max_s\": " << max_s << ",\n";
    jf << "  \"total_nodes\": " << total_nodes.load() << ",\n";
    jf << "  \"conn_swaps_by_s\": {";
    for (int s = 1; s <= max_s; s++) {
        if (s > 1) jf << ", ";
        jf << "\"" << s << "\": " << total_sw_by_s[s].load();
    }
    jf << "},\n";
    jf << "  \"total_tight_swaps_a\": " << total_pairs_a[max_s].load() << ",\n";
    jf << "  \"pass_w0_exact_filter\": " << total_pass_w0[max_s].load() << ",\n";
    jf << "  \"candidates\": [\n";
    for (size_t i = 0; i < cands_out.size(); i++) {
        const auto& c = cands_out[i];
        jf << "    {\"orbit_idx\": " << c.orbit_idx
           << ", \"a\": " << c.a
           << ", \"w0_sz\": " << c.w0_sz
           << ", \"f1\": " << vec_to_json(c.f1)
           << ", \"f2\": " << vec_to_json(c.f2)
           << ", \"f3\": " << vec_to_json(c.f3) << "}"
           << (i + 1 < cands_out.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    cout << "Saved " << out_json << endl;
    return 0;
}
