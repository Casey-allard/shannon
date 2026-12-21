#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

static constexpr int Q = 7;
static constexpr int D = 5;
static constexpr int N = 16807;
static constexpr int DEG = 243;
static constexpr int WORDS = (N + 63) / 64;

static int NB[N][DEG];
static std::array<std::array<int, D>, N> COORD;

inline int encode(const std::array<int, D>& c) {
    int x = 0;
    for (int i = 0; i < D; ++i) x = x * Q + c[i];
    return x;
}

void init_graph() {
    for (int x = 0; x < N; ++x) {
        int t = x;
        for (int i = D - 1; i >= 0; --i) { COORD[x][i] = t % Q; t /= Q; }
    }
    int offs[DEG][D];
    int idx = 0;
    for (int a = -1; a <= 1; ++a)
    for (int b = -1; b <= 1; ++b)
    for (int c = -1; c <= 1; ++c)
    for (int d = -1; d <= 1; ++d)
    for (int e = -1; e <= 1; ++e) {
        offs[idx][0] = a; offs[idx][1] = b; offs[idx][2] = c; offs[idx][3] = d; offs[idx][4] = e;
        ++idx;
    }
    for (int x = 0; x < N; ++x) {
        for (int k = 0; k < DEG; ++k) {
            std::array<int, D> nc;
            for (int i = 0; i < D; ++i) nc[i] = (COORD[x][i] + offs[k][i] + Q) % Q;
            NB[x][k] = encode(nc);
        }
    }
}

inline bool adj5(int u, int v) {
    for (int i = 0; i < D; ++i) {
        int d = COORD[u][i] - COORD[v][i];
        if (d < 0) d = -d;
        if (d > 3) d = Q - d;
        if (d > 1) return false;
    }
    return true;
}

std::vector<int> load_w5(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> out;
    std::array<int, D> c;
    while (in >> c[0] >> c[1] >> c[2] >> c[3] >> c[4]) out.push_back(encode(c));
    return out;
}

struct Pair { int w_idx; int u; int v; };

// Extract compatible 2-colorable swappable pairs (u, v) from a 367-set W
std::vector<Pair> extract_bipartite_pairs(const std::vector<int>& w, std::vector<int>& comp, std::vector<int>& ccol, int& ncomp) {
    std::array<int16_t, N> cov; cov.fill(0);
    for (int x : w) for (int k = 0; k < DEG; ++k) cov[NB[x][k]]++;
    std::vector<Pair> raw;
    for (int i = 0; i < (int)w.size(); ++i) {
        int u = w[i];
        for (int k = 0; k < DEG; ++k) {
            int y = NB[u][k];
            if (y != u && cov[y] == 1) { raw.push_back({i, u, y}); break; }
        }
    }
    int m = (int)raw.size();
    std::vector<uint8_t> alive(m, 1);
    // Remove cross u_i - v_j conflicts greedily
    for (int i = 0; i < m; ++i) if (alive[i])
        for (int j = i + 1; j < m; ++j) if (alive[j])
            if (adj5(raw[i].u, raw[j].v) || adj5(raw[j].u, raw[i].v)) alive[j] = 0;
    // Build v-v conflict graph and keep bipartite subgraph
    std::vector<std::vector<int>> g(m);
    for (int i = 0; i < m; ++i) if (alive[i])
        for (int j = i + 1; j < m; ++j) if (alive[j])
            if (adj5(raw[i].v, raw[j].v)) { g[i].push_back(j); g[j].push_back(i); }
    std::vector<int> tc(m, -1), tcol(m, -1);
    int nc = 0;
    for (int s = 0; s < m; ++s) {
        if (!alive[s] || tc[s] != -1) continue;
        tc[s] = nc; tcol[s] = 0;
        std::vector<int> stk = {s};
        while (!stk.empty()) {
            int x = stk.back(); stk.pop_back();
            for (int y : g[x]) {
                if (!alive[y]) continue;
                if (tc[y] == -1) { tc[y] = nc; tcol[y] = 1 - tcol[x]; stk.push_back(y); }
                else if (tc[y] == nc && tcol[y] == tcol[x]) alive[y] = 0;
            }
        }
        ++nc;
    }
    std::vector<Pair> out;
    comp.clear(); ccol.clear();
    std::vector<int> cmap(nc, -1); ncomp = 0;
    for (int i = 0; i < m; ++i) {
        if (!alive[i]) continue;
        if (cmap[tc[i]] == -1) cmap[tc[i]] = ncomp++;
        out.push_back(raw[i]);
        comp.push_back(cmap[tc[i]]);
        ccol.push_back(tcol[i]);
    }
    return out;
}

inline std::array<uint64_t, WORDS> mk_bits(int v) {
    std::array<uint64_t, WORDS> bs; bs.fill(0);
    for (int k = 0; k < DEG; ++k) { int y = NB[v][k]; bs[y >> 6] |= (1ULL << (y & 63)); }
    return bs;
}

// Compute best decoupled (s0, s2A, s2B) hits for fixed (W, WpA, WpB):
// Notice in Orbit-0 r=2:
//   (4,0) = B1A touches s0(5,0).        (3,0) = s3A touches s2A = {(2,1),(2,6)}.
//   (6,1) = B1B touches s0(0,0),s0(5,0). (6,2) = s3B touches s2B = {(6,3)}.
// For any pair (s0, s2A, s2B) from {u_i, v_i}:
//   bA = |WpA ∩ N[s0] ∩ N[s2A]|
//   bB = |WpB ∩ N[s0] ∩ N[s2B]|
// Even better: if s0(0,0) = s0(5,0) = s0, then picking s2A and s2B INDEPENDENTLY among valid splits
//   minimizes bA AND bB separately!
// Here we require s0, s2A, s2B to be valid independent sets (i.e. valid 2-colorings of v-v graph).
struct DecoupledEval {
    int k;
    int bA;
    int bB;
    int M;
    std::vector<int> s0, s1, s2A, s2B;
    std::vector<int> wpA_del, wpB_del; // vertices of WpA/WpB in bothA/bothB
};

DecoupledEval eval_decoupled(const std::vector<int>& W, const std::vector<int>& WpA, const std::vector<int>& WpB) {
    DecoupledEval res; res.k = 0; res.bA = 999; res.bB = 999; res.M = 0;
    std::vector<int> comp, ccol; int ncomp = 0;
    auto pairs = extract_bipartite_pairs(W, comp, ccol, ncomp);
    int m = (int)pairs.size();
    res.k = m;
    if (m == 0) return res;
    for (auto& p : pairs) res.s1.push_back(p.u);

    std::vector<std::array<uint64_t, WORDS>> cu(m), cv(m);
    for (int i = 0; i < m; ++i) { cu[i] = mk_bits(pairs[i].u); cv[i] = mk_bits(pairs[i].v); }

    std::array<uint64_t, WORDS> wA_bs, wB_bs; wA_bs.fill(0); wB_bs.fill(0);
    for (int x : WpA) wA_bs[x >> 6] |= (1ULL << (x & 63));
    for (int x : WpB) wB_bs[x >> 6] |= (1ULL << (x & 63));

    int trials = (ncomp <= 12) ? (1 << (ncomp - 1)) : 1024;
    // Actually: for each choice of s0 (2^(ncomp-1)), choose best s2A (from 2^ncomp valid splits!) and best s2B!
    // For ncomp <= 6 (<= 64 splits), that's at most 32*64 = 2048 tiny bitset ops (~0.1 ms)!
    // Even for ncomp == 7..10, just evaluate the symmetric opposite s2 = opp(s0) AND independent s2A, s2B!
    int best_bA = 999, best_bB = 999;
    uint64_t best_m0 = 0, best_m2A = 0, best_m2B = 0;
    int s0_trials = (ncomp <= 8) ? (1 << (ncomp - 1)) : 128;
    int s2_trials = (ncomp <= 6) ? (1 << ncomp) : 64;
    for (int t0 = 0; t0 < s0_trials; ++t0) {
        uint64_t mask0 = (uint64_t)t0;
        std::array<uint64_t, WORDS> m0; m0.fill(0);
        for (int i = 0; i < m; ++i) {
            int fl = (int)((mask0 >> comp[i]) & 1ULL) ^ ccol[i];
            const auto& a = fl ? cv[i] : cu[i];
            for (int w = 0; w < WORDS; ++w) m0[w] |= a[w];
        }
        int cur_bestA = 999, cur_bestB = 999;
        uint64_t cm2A = 0, cm2B = 0;
        // Always include exact complement mask0 ^ ((1<<ncomp)-1)
        uint64_t full = (ncomp < 64) ? ((1ULL << ncomp) - 1) : ~0ULL;
        for (int t2 = 0; t2 < s2_trials; ++t2) {
            uint64_t mask2 = (t2 == 0) ? (mask0 ^ full) : (uint64_t)t2;
            std::array<uint64_t, WORDS> m2; m2.fill(0);
            for (int i = 0; i < m; ++i) {
                int fl = (int)((mask2 >> comp[i]) & 1ULL) ^ ccol[i];
                const auto& a = fl ? cv[i] : cu[i];
                for (int w = 0; w < WORDS; ++w) m2[w] |= a[w];
            }
            int hA = 0, hB = 0;
            for (int w = 0; w < WORDS; ++w) {
                uint64_t both = m0[w] & m2[w];
                hA += __builtin_popcountll(both & wA_bs[w]);
                hB += __builtin_popcountll(both & wB_bs[w]);
            }
            if (hA < cur_bestA) { cur_bestA = hA; cm2A = mask2; }
            if (hB < cur_bestB) { cur_bestB = hB; cm2B = mask2; }
        }
        if (cur_bestA + cur_bestB < best_bA + best_bB) {
            best_bA = cur_bestA; best_bB = cur_bestB;
            best_m0 = mask0; best_m2A = cm2A; best_m2B = cm2B;
        }
    }
    res.bA = best_bA; res.bB = best_bB;
    res.M = 3670 + 2 * res.k - res.bA - res.bB;

    std::array<uint64_t, WORDS> m0, m2A, m2B; m0.fill(0); m2A.fill(0); m2B.fill(0);
    for (int i = 0; i < m; ++i) {
        int f0 = (int)((best_m0 >> comp[i]) & 1ULL) ^ ccol[i];
        int fA = (int)((best_m2A >> comp[i]) & 1ULL) ^ ccol[i];
        int fB = (int)((best_m2B >> comp[i]) & 1ULL) ^ ccol[i];
        res.s0.push_back(f0 ? pairs[i].v : pairs[i].u);
        res.s2A.push_back(fA ? pairs[i].v : pairs[i].u);
        res.s2B.push_back(fB ? pairs[i].v : pairs[i].u);
        const auto& a0 = f0 ? cv[i] : cu[i];
        const auto& aA = fA ? cv[i] : cu[i];
        const auto& aB = fB ? cv[i] : cu[i];
        for (int w = 0; w < WORDS; ++w) { m0[w] |= a0[w]; m2A[w] |= aA[w]; m2B[w] |= aB[w]; }
    }
    for (int x : WpA) if (((m0[x>>6] & m2A[x>>6]) >> (x&63)) & 1ULL) res.wpA_del.push_back(x);
    for (int x : WpB) if (((m0[x>>6] & m2B[x>>6]) >> (x&63)) & 1ULL) res.wpB_del.push_back(x);
    return res;
}

void write_decoupled_d7(const std::string& path, const std::vector<int>& W,
                        const std::vector<int>& WpA, const std::vector<int>& WpB,
                        const DecoupledEval& ev) {
    std::array<uint8_t, N> in_s1; in_s1.fill(0);
    for (int v : ev.s1) in_s1[v] = 1;
    std::vector<int> B0;
    for (int v : W) if (!in_s1[v]) B0.push_back(v);

    std::array<uint8_t, N> ns0; ns0.fill(0);
    for (int v : ev.s0) for (int k = 0; k < DEG; ++k) ns0[NB[v][k]] = 1;
    std::array<uint8_t, N> delA, delB; delA.fill(0); delB.fill(0);
    for (int v : ev.wpA_del) delA[v] = 1;
    for (int v : ev.wpB_del) delB[v] = 1;

    std::vector<int> B1A, s3A, B1B, s3B;
    for (int v : WpA) {
        if (delA[v]) continue;
        if (ns0[v]) s3A.push_back(v);
        else B1A.push_back(v);
    }
    for (int v : WpB) {
        if (delB[v]) continue;
        if (ns0[v]) s3B.push_back(v);
        else B1B.push_back(v);
    }

    std::ofstream out(path);
    auto emit = [&](const std::vector<std::pair<int,int>>& cells, const std::vector<int>& pts) {
        for (auto [r, c] : cells)
            for (int v : pts) {
                for (int i = 0; i < D; ++i) out << COORD[v][i] << ' ';
                out << r << ' ' << c << '\n';
            }
    };
    emit({{0,4},{1,1},{1,6},{2,3},{3,5},{5,4},{6,6}}, B0);
    emit({{4,2}}, W);
    emit({{4,0}}, B1A);
    emit({{3,0}}, s3A);
    emit({{6,1}}, B1B);
    emit({{6,2}}, s3B);
    emit({{0,0},{5,0}}, ev.s0);
    emit({{0,5},{1,3},{3,4},{5,5}}, ev.s1);
    emit({{2,1},{2,6}}, ev.s2A);
    emit({{6,3}}, ev.s2B);
    int total = 7*(int)B0.size() + (int)W.size() + (int)B1A.size() + (int)s3A.size()
              + (int)B1B.size() + (int)s3B.size() + 2*(int)ev.s0.size() + 4*(int)ev.s1.size()
              + 2*(int)ev.s2A.size() + (int)ev.s2B.size();
    std::cout << "WROTE DECOUPLED d=7 " << path << " M=" << total
              << " (k=" << ev.k << ", bA=" << ev.bA << ", bB=" << ev.bB << ")\n" << std::flush;
}

// Fast exact independent-set drop-and-refill in C_7^5
bool ruin_recreate_w5(const std::vector<int>& w, const std::array<int16_t, N>& cov,
                      int r, std::mt19937_64& rng, std::vector<int>& cand, std::array<int16_t, N>& c_new,
                      const std::array<uint8_t, N>* bad_mask = nullptr) {
    int M = (int)w.size();
    std::vector<int> removed;
    std::array<uint8_t, 512> used; used.fill(0);
    if (bad_mask) {
        std::vector<int> bpos;
        for (int i = 0; i < M; ++i) if ((*bad_mask)[w[i]]) bpos.push_back(i);
        if (!bpos.empty()) {
            int idx = bpos[rng() % bpos.size()];
            used[idx] = 1; removed.push_back(idx);
        }
    }
    int center = w[removed.empty() ? (rng() % M) : removed[0]];
    if ((rng() % 2) == 0) {
        std::vector<std::pair<int,int>> near;
        near.reserve(M);
        for (int i = 0; i < M; ++i) {
            if (used[i]) continue;
            int v = w[i], d1 = 0;
            for (int j = 0; j < D; ++j) { int dd = std::abs(COORD[v][j] - COORD[center][j]); if (dd > 3) dd = Q - dd; d1 += dd; }
            near.push_back({d1 + (int)(rng() % 2), i});
        }
        int need = r - (int)removed.size();
        if (need > 0) {
            std::nth_element(near.begin(), near.begin() + need, near.end());
            for (int t = 0; t < need; ++t) removed.push_back(near[t].second);
        }
    } else {
        while ((int)removed.size() < r) {
            int idx = (int)(rng() % M);
            if (!used[idx]) { used[idx] = 1; removed.push_back(idx); }
        }
    }
    std::array<int16_t, N> c2 = cov;
    for (int idx : removed) { int v = w[idx]; for (int k = 0; k < DEG; ++k) c2[NB[v][k]]--; }
    std::vector<int> free_v;
    for (int x = 0; x < N; ++x) if (c2[x] == 0) free_v.push_back(x);
    if ((int)free_v.size() < r) return false;
    std::vector<int> chosen;
    for (int tr = 0; tr < 8; ++tr) {
        chosen.clear();
        for (int i = (int)free_v.size() - 1; i > 0; --i) std::swap(free_v[i], free_v[rng() % (i + 1)]);
        // If bad_mask present, prefer !bad_mask first
        if (bad_mask && tr < 5) {
            for (int x : free_v) if (!(*bad_mask)[x]) {
                bool ok = true;
                for (int c : chosen) if (adj5(x, c)) { ok = false; break; }
                if (ok) { chosen.push_back(x); if ((int)chosen.size() == r) break; }
            }
            if ((int)chosen.size() < r) {
                for (int x : free_v) if ((*bad_mask)[x]) {
                    bool ok = true;
                    for (int c : chosen) if (adj5(x, c)) { ok = false; break; }
                    if (ok) { chosen.push_back(x); if ((int)chosen.size() == r) break; }
                }
            }
        } else {
            for (int x : free_v) {
                bool ok = true;
                for (int c : chosen) if (adj5(x, c)) { ok = false; break; }
                if (ok) { chosen.push_back(x); if ((int)chosen.size() == r) break; }
            }
        }
        if ((int)chosen.size() == r) {
            cand = w; c_new = c2;
            for (int t = 0; t < r; ++t) {
                cand[removed[t]] = chosen[t];
                for (int k = 0; k < DEG; ++k) c_new[NB[chosen[t]][k]]++;
            }
            return true;
        }
    }
    return false;
}

int main(int argc, char** argv) {
    init_graph();
    if (argc < 7) {
        std::cerr << "usage: solver_decoupled <W_path> <WpA_path> <WpB_path> <rng_seed> <steps> <out_d7>\n";
        return 1;
    }
    auto W = load_w5(argv[1]);
    auto WpA = load_w5(argv[2]);
    auto WpB = load_w5(argv[3]);
    uint64_t seed = std::stoull(argv[4]);
    long long steps = std::stoll(argv[5]);
    std::string out_d7 = argv[6];
    std::mt19937_64 rng(seed);

    // Quick shift optimization of WpA and WpB first!
    auto shift_opt = [&](std::vector<int>& Wp, bool isA) {
        auto ev0 = eval_decoupled(W, WpA, WpB);
        auto best_shift = std::array<int, D>{0,0,0,0,0};
        int best_b = isA ? ev0.bA : ev0.bB;
        std::array<uint8_t, N> both; both.fill(0);
        std::array<uint64_t, WORDS> m0, m2; m0.fill(0); m2.fill(0);
        for (int v : ev0.s0) { auto b = mk_bits(v); for (int w = 0; w < WORDS; ++w) m0[w] |= b[w]; }
        for (int v : (isA ? ev0.s2A : ev0.s2B)) { auto b = mk_bits(v); for (int w = 0; w < WORDS; ++w) m2[w] |= b[w]; }
        for (int x = 0; x < N; ++x) both[x] = (uint8_t)(((m0[x>>6] & m2[x>>6]) >> (x&63)) & 1ULL);
        for (int sx = 0; sx < N; ++sx) {
            auto sc = COORD[sx]; int h = 0;
            for (int v : Wp) {
                int y = 0; for (int i = 0; i < D; ++i) y = y * Q + ((COORD[v][i] + sc[i]) % Q);
                h += both[y]; if (h >= best_b) break;
            }
            if (h < best_b) { best_b = h; best_shift = sc; if (h == 0) break; }
        }
        if (best_b < (isA ? ev0.bA : ev0.bB)) {
            for (int& v : Wp) {
                std::array<int, D> nc;
                for (int i = 0; i < D; ++i) nc[i] = (COORD[v][i] + best_shift[i]) % Q;
                v = encode(nc);
            }
        }
    };
    shift_opt(WpA, true);
    shift_opt(WpB, false);

    std::array<int16_t, N> covW, covA, covB; covW.fill(0); covA.fill(0); covB.fill(0);
    for (int v : W) for (int k = 0; k < DEG; ++k) covW[NB[v][k]]++;
    for (int v : WpA) for (int k = 0; k < DEG; ++k) covA[NB[v][k]]++;
    for (int v : WpB) for (int k = 0; k < DEG; ++k) covB[NB[v][k]]++;

    auto cur = eval_decoupled(W, WpA, WpB);
    int best_M = cur.M;
    std::cout << "START M=" << cur.M << " (k=" << cur.k << ", bA=" << cur.bA << ", bB=" << cur.bB << ")\n" << std::flush;
    if (best_M >= 3687) write_decoupled_d7(out_d7, W, WpA, WpB, cur);

    std::vector<int> cand;
    std::array<int16_t, N> c_new;
    std::array<uint8_t, N> badA, badB;
    double T = 1.0;

    for (long long step = 0; step < steps; ++step) {
        if ((step & 0x3FF) == 0 && step > 0) {
            T = 0.25 + 0.9 * std::pow(0.5, (double)(step % 20000) / 5000.0);
        }
        int which = (int)(rng() % 5);
        int r = 2 + (int)(rng() % 5);
        if (which == 0) {
            // Mutate W!
            if (!ruin_recreate_w5(W, covW, r, rng, cand, c_new, nullptr)) continue;
            auto ev = eval_decoupled(cand, WpA, WpB);
            int dM = ev.M - cur.M;
            if (dM >= 0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((double)dM / T)) {
                W = cand; covW = c_new; cur = ev;
                if (cur.M > best_M) {
                    best_M = cur.M;
                    std::cout << "  step=" << step << " NEW BEST M=" << best_M << " (k=" << cur.k << ", bA=" << cur.bA << ", bB=" << cur.bB << ") [W]\n" << std::flush;
                    if (best_M >= 3687) write_decoupled_d7(out_d7, W, WpA, WpB, cur);
                }
            }
        } else if (which <= 2) {
            // Mutate WpA avoiding bothA!
            badA.fill(0); for (int v : cur.wpA_del) badA[v] = 1;
            if (!ruin_recreate_w5(WpA, covA, r, rng, cand, c_new, cur.bA > 0 ? &badA : nullptr)) continue;
            auto ev = eval_decoupled(W, cand, WpB);
            int dM = ev.M - cur.M;
            if (dM >= 0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((double)dM / T)) {
                WpA = cand; covA = c_new; cur = ev;
                if (cur.M > best_M) {
                    best_M = cur.M;
                    std::cout << "  step=" << step << " NEW BEST M=" << best_M << " (k=" << cur.k << ", bA=" << cur.bA << ", bB=" << cur.bB << ") [WpA]\n" << std::flush;
                    if (best_M >= 3687) write_decoupled_d7(out_d7, W, WpA, WpB, cur);
                }
            }
        } else {
            // Mutate WpB avoiding bothB!
            badB.fill(0); for (int v : cur.wpB_del) badB[v] = 1;
            if (!ruin_recreate_w5(WpB, covB, r, rng, cand, c_new, cur.bB > 0 ? &badB : nullptr)) continue;
            auto ev = eval_decoupled(W, WpA, cand);
            int dM = ev.M - cur.M;
            if (dM >= 0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((double)dM / T)) {
                WpB = cand; covB = c_new; cur = ev;
                if (cur.M > best_M) {
                    best_M = cur.M;
                    std::cout << "  step=" << step << " NEW BEST M=" << best_M << " (k=" << cur.k << ", bA=" << cur.bA << ", bB=" << cur.bB << ") [WpB]\n" << std::flush;
                    if (best_M >= 3687) write_decoupled_d7(out_d7, W, WpA, WpB, cur);
                }
            }
        }
        if (step > 0 && step % 5000 == 0) {
            std::cout << "  [decoupled] step=" << step << " cur_M=" << cur.M << " (k=" << cur.k << ",bA=" << cur.bA << ",bB=" << cur.bB << ") best_M=" << best_M << "\n" << std::flush;
        }
    }
    std::cout << "DONE best_M=" << best_M << "\n";
    return 0;
}
