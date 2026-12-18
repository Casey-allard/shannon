// probe_kappa_lin_star.cpp — Gen 4 Phase B Engine (`@oracle-coder`)
// Fast 3-color pure-kernel (Thm G8(a)) sampler + 49-bit uint64_t bitset |Z(W)| counter +
// exact coset spectrum / sublevel density |B_tau|/|U| / edge-distance d_edge(U) analyzer
// for (n=9, r=3, k=6), (n=10, r=3, k=7), and (n=11, r=3, k=8) in F_7^n!
//
// Compile: g++ -O3 -march=native -std=c++20 probe_kappa_lin_star.cpp -o /tmp/probe_kstar.out

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

static constexpr uint64_t MASK49 = (1ULL << 49) - 1ULL;
static constexpr double PI = 3.14159265358979323846;

static inline uint64_t make_lane_mask(int bits_lo) {
    uint64_t unit = (1ULL << bits_lo) - 1ULL;
    uint64_t m = 0;
    for (int i = 0; i < 7; ++i) m |= (unit << (7 * i));
    return m;
}

struct ShiftTable49 {
    uint64_t lo[7], hi[7];
    ShiftTable49() {
        for (int s = 0; s < 7; ++s) {
            lo[s] = make_lane_mask(7 - s);
            hi[s] = MASK49 ^ lo[s];
        }
    }
    inline uint64_t shift(uint64_t w, int a3, int a4) const {
        uint64_t w1 = (a4 == 0) ? w : (((w & lo[a4]) << a4) | ((w & hi[a4]) >> (7 - a4)));
        if (a3 == 0) return w1;
        int sh = 7 * a3;
        return ((w1 << sh) | (w1 >> (49 - sh))) & MASK49;
    }
};
static const ShiftTable49 ST49;

// 57 projective lines in F_7^3
struct Lines3 {
    std::vector<std::array<uint8_t, 3>> all_lines;
    std::vector<std::array<uint8_t, 3>> d1, d2, d3; // new lines at depth 1, 2, 3
    std::vector<std::array<uint8_t, 3>> act_c;      // 125 active vectors in {0,1,2,5,6}^3
    std::vector<double> w_c;                        // hat_phi_3(c) / 343.0
    double hat_phi1[7];
    double theta7;

    Lines3() {
        theta7 = 7.0 * std::cos(PI / 7.0) / (1.0 + std::cos(PI / 7.0));
        double c1 = 1.0 / (2.0 * std::cos(PI / 7.0));
        for (int r = 0; r < 7; ++r) {
            hat_phi1[r] = 1.0 + 2.0 * c1 * std::cos(2.0 * PI * r / 7.0);
        }
        hat_phi1[3] = 0.0;
        hat_phi1[4] = 0.0;

        for (int a = 0; a < 7; ++a)
            for (int b = 0; b < 7; ++b)
                for (int c = 0; c < 7; ++c) {
                    if (a == 0 && b == 0 && c == 0) continue;
                    int fnz = (a != 0) ? a : ((b != 0) ? b : c);
                    if (fnz != 1) continue;
                    std::array<uint8_t, 3> L = {(uint8_t)a, (uint8_t)b, (uint8_t)c};
                    all_lines.push_back(L);
                    if (c == 0 && b == 0) d1.push_back(L);
                    else if (c == 0) d2.push_back(L);
                    else d3.push_back(L);
                }

        static constexpr uint8_t ACT[5] = {0, 1, 2, 5, 6};
        for (uint8_t a : ACT)
            for (uint8_t b : ACT)
                for (uint8_t c : ACT) {
                    act_c.push_back({a, b, c});
                    w_c.push_back(hat_phi1[a] * hat_phi1[b] * hat_phi1[c] / 343.0);
                }
    }
};
static const Lines3 L3;

// Fast 3-color check on a list of lines for a 3 x k matrix P
static inline bool check_lines_3color(const uint8_t P[3][8], int k, const std::vector<std::array<uint8_t, 3>>& lines) {
    for (const auto& c : lines) {
        uint8_t mask = 0; // bit0={1,6}, bit1={2,5}, bit2={3,4}
        for (int i = 0; i < 3; ++i) {
            uint8_t v = c[i];
            if (v == 1 || v == 6) mask |= 1;
            else if (v == 2 || v == 5) mask |= 2;
            else if (v == 3 || v == 4) mask |= 4;
        }
        if (mask == 7) continue;
        for (int j = 0; j < k; ++j) {
            int s = c[0] * P[0][j] + c[1] * P[1][j] + c[2] * P[2][j];
            int v = s % 7;
            if (v == 1 || v == 6) mask |= 1;
            else if (v == 2 || v == 5) mask |= 2;
            else if (v == 3 || v == 4) mask |= 4;
            if (mask == 7) break;
        }
        if (mask != 7) return false;
    }
    return true;
}

static inline bool is_nondeg(const uint8_t P[3][8], int k) {
    for (int j = 0; j < k; ++j) {
        if (P[0][j] == 0 && P[1][j] == 0 && P[2][j] == 0) return false;
    }
    return true;
}

// Compute deg(G_U) and d_edge(U) (min Hamming weight of an edge in G_U) over ternary y in {-1,0,1}^k
struct EdgeStats {
    int deg;
    int d_edge;
    double parseval_edge_sum; // sum_{u in E(G_U)} alpha^{2 wt(u)}
};

static EdgeStats compute_edge_stats(const uint8_t P[3][8], int k) {
    double alpha = 1.0 / (2.0 * std::cos(PI / 7.0));
    double a2 = alpha * alpha;
    int pow3 = 1;
    for (int j = 0; j < k; ++j) pow3 *= 3;
    int deg = 0;
    int d_edge = 99;
    double psum = 0.0;
    int8_t y[8];
    for (int idx = 1; idx < pow3; ++idx) {
        int tmp = idx, wy = 0;
        for (int j = 0; j < k; ++j) {
            int d = tmp % 3;
            tmp /= 3;
            y[j] = (d == 0) ? 0 : ((d == 1) ? 1 : -1);
            if (y[j] != 0) ++wy;
        }
        // Check x = -P y mod 7 in {0, 1, 6}
        int wx = 0;
        bool ok = true;
        for (int r = 0; r < 3; ++r) {
            int s = 0;
            for (int j = 0; j < k; ++j) s -= P[r][j] * y[j];
            int v = ((s % 7) + 7) % 7;
            if (v != 0 && v != 1 && v != 6) { ok = false; break; }
            if (v != 0) ++wx;
        }
        if (ok) {
            ++deg;
            int wt = wy + wx;
            if (wt < d_edge) d_edge = wt;
            psum += std::pow(a2, wt);
        }
    }
    if (deg == 0) d_edge = 0;
    return {deg, d_edge, psum};
}

// 49-bit word bitset space for F_7^k = Z_7^{k-2} x Z_7^2 (k in {6, 7, 8})
struct BitSpaceK {
    int k;
    int N_hi; // 7^{k-2}: 2401 (k=6), 16807 (k=7), 117649 (k=8)
    int N_tot;
    std::vector<uint64_t> active_base; // bitset of A_k = {0,1,2,5,6}^k
    std::vector<uint32_t> active_hi_list; // indices in 0..N_hi-1 whose k-2 coords are in {0,1,2,5,6}
    uint64_t active_mask49;               // bits (7*y_{k-2}+y_{k-1}) in {0,1,2,5,6}^2
    std::vector<std::array<uint8_t, 6>> hi_coords; // k-2 <= 6
    int pow7[7];

    explicit BitSpaceK(int k_) : k(k_) {
        pow7[0] = 1;
        for (int i = 1; i <= 6; ++i) pow7[i] = pow7[i - 1] * 7;
        N_hi = pow7[k - 2];
        N_tot = N_hi * 49;
        active_mask49 = 0;
        for (int a = 0; a < 7; ++a)
            for (int b = 0; b < 7; ++b)
                if (a != 3 && a != 4 && b != 3 && b != 4)
                    active_mask49 |= (1ULL << (7 * a + b));

        hi_coords.resize(N_hi);
        active_base.assign(N_hi, 0ULL);
        for (int i = 0; i < N_hi; ++i) {
            int tmp = i;
            bool ok = true;
            for (int j = 0; j < k - 2; ++j) {
                uint8_t d = tmp % 7;
                tmp /= 7;
                hi_coords[i][j] = d;
                if (d == 3 || d == 4) ok = false;
            }
            if (ok) {
                active_base[i] = active_mask49;
                active_hi_list.push_back(i);
            }
        }
    }

    inline int sub_hi(int a, const uint8_t s[6]) const {
        int res = 0;
        for (int j = 0; j < k - 2; ++j) {
            int d = hi_coords[a][j] - s[j];
            if (d < 0) d += 7;
            res += d * pow7[j];
        }
        return res;
    }

    // Ultra-fast exact count of |Z(W)| = |{y in F_7^k : y + c P notin A_k for all c in A_3}|!
    // Equivalently y notin union_{c in A_3} (A_k - c P)!
    // Iterating ONLY over active_hi_list (5^{k-2} words instead of 7^{k-2}!) makes this 4x faster!
    int count_zero_cosets(const uint8_t P[3][8], std::vector<uint64_t>& hit_buf) const {
        hit_buf.assign(N_hi, 0ULL);
        uint8_t sh[8];
        for (int ci = 0; ci < 125; ++ci) {
            const auto& c = L3.act_c[ci];
            for (int j = 0; j < k; ++j) {
                sh[j] = (c[0] * P[0][j] + c[1] * P[1][j] + c[2] * P[2][j]) % 7;
            }
            // We want y = a - sh (mod 7) for a in A_k!
            int neg_s3 = (7 - sh[k - 2]) % 7;
            int neg_s4 = (7 - sh[k - 1]) % 7;
            uint64_t shifted_mask = ST49.shift(active_mask49, neg_s3, neg_s4);
            for (uint32_t a_hi : active_hi_list) {
                int dst = sub_hi(a_hi, sh);
                hit_buf[dst] |= shifted_mask;
            }
        }
        int covered = 0;
        for (int i = 0; i < N_hi; ++i) covered += __builtin_popcountll(hit_buf[i]);
        return N_tot - covered;
    }

    // Exact full coset spectrum lambda(y) for all 7^k cosets -> l0, lmin_perp, sublevel counts B_tau!
    struct SpecStats {
        double l0, lmin_perp, var_emp;
        int n_zero;
        double b_005, b_010, b_025, b_050;
    };

    SpecStats full_spectrum(const uint8_t P[3][8]) const {
        std::vector<float> lam(N_tot, 0.0f);
        // Precompute phi_hi for active_hi_list and phi_49 for {0,1,2,5,6}^2
        std::vector<float> phi_hi(active_hi_list.size());
        for (size_t idx = 0; idx < active_hi_list.size(); ++idx) {
            uint32_t a_hi = active_hi_list[idx];
            double v = 1.0;
            for (int j = 0; j < k - 2; ++j) v *= L3.hat_phi1[hi_coords[a_hi][j]];
            phi_hi[idx] = (float)v;
        }
        float phi49[25];
        uint8_t a3_tab[25], a4_tab[25];
        static constexpr uint8_t ACT[5] = {0, 1, 2, 5, 6};
        int p_idx = 0;
        for (uint8_t a3 : ACT)
            for (uint8_t a4 : ACT) {
                a3_tab[p_idx] = a3;
                a4_tab[p_idx] = a4;
                phi49[p_idx] = (float)(L3.hat_phi1[a3] * L3.hat_phi1[a4]);
                ++p_idx;
            }

        uint8_t sh[8];
        int dst49[25];
        for (int ci = 0; ci < 125; ++ci) {
            const auto& c = L3.act_c[ci];
            float wc = (float)L3.w_c[ci];
            for (int j = 0; j < k; ++j) {
                sh[j] = (c[0] * P[0][j] + c[1] * P[1][j] + c[2] * P[2][j]) % 7;
            }
            for (int p = 0; p < 25; ++p) {
                int y3 = (a3_tab[p] + 7 - sh[k - 2]) % 7;
                int y4 = (a4_tab[p] + 7 - sh[k - 1]) % 7;
                dst49[p] = y3 * 7 + y4;
            }
            for (size_t idx = 0; idx < active_hi_list.size(); ++idx) {
                int dst_base = sub_hi(active_hi_list[idx], sh) * 49;
                float scale = wc * phi_hi[idx];
                float* ptr = lam.data() + dst_base;
                for (int p = 0; p < 25; ++p) {
                    ptr[dst49[p]] += scale * phi49[p];
                }
            }
        }
        double l0 = lam[0];
        double lmin = 1e9;
        int nz = 0, c005 = 0, c010 = 0, c025 = 0, c050 = 0;
        double sum_sq = 0.0;
        for (int i = 1; i < N_tot; ++i) {
            double v = lam[i];
            if (v < lmin) lmin = v;
            if (v < 1e-6) ++nz;
            if (v < 0.05) ++c005;
            if (v < 0.10) ++c010;
            if (v < 0.25) ++c025;
            if (v < 0.50) ++c050;
            double d = v - 1.0;
            sum_sq += d * d;
        }
        double denom = (double)(N_tot - 1);
        return {l0, lmin, sum_sq / denom, nz, c005 / denom, c010 / denom, c025 / denom, c050 / denom};
    }
};

struct Cand {
    std::array<std::array<uint8_t, 8>, 3> P;
    int n_zero;
    int deg;
    int d_edge;
    double parseval_sum;
};

static bool sample_one_pk(int k, std::mt19937_64& rng, uint8_t P[3][8], int max_tries = 2000) {
    std::uniform_int_distribution<int> d7(0, 6);
    for (int tr = 0; tr < max_tries; ++tr) {
        std::memset(P, 0, 24);
        bool ok = true;
        for (int r = 0; r < 3; ++r) {
            const auto& ls = (r == 0) ? L3.d1 : ((r == 1) ? L3.d2 : L3.d3);
            bool rok = false;
            int lim = (r == 2) ? 200 : 40;
            for (int t = 0; t < lim; ++t) {
                for (int j = 0; j < k; ++j) P[r][j] = (uint8_t)d7(rng);
                if (check_lines_3color(P, k, ls)) { rok = true; break; }
            }
            if (!rok) { ok = false; break; }
        }
        if (ok && is_nondeg(P, k)) return true;
    }
    return false;
}

static bool sample_u5_seeded_pk(int k, std::mt19937_64& rng, uint8_t P[3][8], int max_tries = 2000) {
    // Seed row 0 with U_5 = (1, 0, 0 | 2, 2, 3, 6, 0...) and row 1 with U_{8,2}'s second row or another U_5!
    std::uniform_int_distribution<int> d7(0, 6);
    for (int tr = 0; tr < max_tries; ++tr) {
        std::memset(P, 0, 24);
        // Row 0 = U_5: [1, 0, 0 | 0, 5, 0, 3, 2, 1, ...]
        P[0][0] = 2; P[0][1] = 2; P[0][2] = 3; P[0][3] = 6;
        if (!check_lines_3color(P, k, L3.d1)) continue;
        // Row 1: try U_5 shifted to the right half (overlapping by 1 or 2 coords!)
        bool r1_ok = false;
        for (int t = 0; t < 80; ++t) {
            for (int j = 0; j < k; ++j) P[1][j] = 0;
            if (t < 40 && k >= 7) {
                // Place another U_5 on 4 of the remaining coords (with random signs/perms)
                uint8_t u5[4] = {2, 2, 3, 6};
                int idxs[8] = {0,1,2,3,4,5,6,7};
                std::shuffle(idxs, idxs + k, rng);
                for (int m = 0; m < 4; ++m) {
                    uint8_t val = (rng() & 1) ? u5[m] : (7 - u5[m]) % 7;
                    P[1][idxs[m]] = val;
                }
            } else {
                for (int j = 0; j < k; ++j) P[1][j] = (uint8_t)d7(rng);
            }
            if (check_lines_3color(P, k, L3.d2)) { r1_ok = true; break; }
        }
        if (!r1_ok) continue;
        // Row 2:
        bool r2_ok = false;
        for (int t = 0; t < 250; ++t) {
            for (int j = 0; j < k; ++j) P[2][j] = 0;
            if (t < 100 && k >= 7) {
                uint8_t u5[4] = {2, 2, 3, 6};
                int idxs[8] = {0,1,2,3,4,5,6,7};
                std::shuffle(idxs, idxs + k, rng);
                for (int m = 0; m < 4; ++m) {
                    uint8_t val = (rng() & 1) ? u5[m] : (7 - u5[m]) % 7;
                    P[2][idxs[m]] = val;
                }
            } else {
                for (int j = 0; j < k; ++j) P[2][j] = (uint8_t)d7(rng);
            }
            if (check_lines_3color(P, k, L3.d3)) { r2_ok = true; break; }
        }
        if (r2_ok && is_nondeg(P, k)) return true;
    }
    return false;
}

int main() {
    auto t_start = std::chrono::steady_clock::now();
    std::mt19937_64 rng(20260401ULL);

    struct Cfg { int n, r, k, n_rand, n_seed, n_hill, hill_steps; };
    std::vector<Cfg> cfgs = {
        {9,  3, 6, 400, 100, 10, 100},
        {10, 3, 7, 300, 150, 10, 80},
        {11, 3, 8, 120, 120,  6, 50},
    };

    std::ofstream jf("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/oracle/probe_kappa_lin_star_cpp.json");
    jf << "{\n  \"configs\": [\n";

    for (size_t ci = 0; ci < cfgs.size(); ++ci) {
        const auto& cfg = cfgs[ci];
        auto tc0 = std::chrono::steady_clock::now();
        BitSpaceK bs(cfg.k);
        std::vector<uint64_t> hit_buf;
        std::vector<Cand> cands;

        auto eval_and_push = [&](const uint8_t P[3][8]) {
            int nz = bs.count_zero_cosets(P, hit_buf);
            EdgeStats es = compute_edge_stats(P, cfg.k);
            Cand c;
            for (int r = 0; r < 3; ++r)
                for (int j = 0; j < 8; ++j) c.P[r][j] = P[r][j];
            c.n_zero = nz;
            c.deg = es.deg;
            c.d_edge = es.d_edge;
            c.parseval_sum = es.parseval_edge_sum;
            cands.push_back(c);
        };

        uint8_t P[3][8];
        for (int i = 0; i < cfg.n_rand; ++i) {
            if (sample_one_pk(cfg.k, rng, P)) eval_and_push(P);
        }
        for (int i = 0; i < cfg.n_seed; ++i) {
            if (sample_u5_seeded_pk(cfg.k, rng, P)) eval_and_push(P);
        }

        // Hill-climb maximizing |Z(W)| (for zero-drop hunt!)
        std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
            if (a.n_zero != b.n_zero) return a.n_zero > b.n_zero;
            return a.deg < b.deg;
        });

        int base_cnt = (int)cands.size();
        for (int h = 0; h < std::min(cfg.n_hill, base_cnt); ++h) {
            uint8_t cur[3][8];
            for (int r = 0; r < 3; ++r)
                for (int j = 0; j < 8; ++j) cur[r][j] = cands[h].P[r][j];
            int cur_nz = cands[h].n_zero;
            int cur_deg = cands[h].deg;
            for (int st = 0; st < cfg.hill_steps; ++st) {
                uint8_t nxt[3][8];
                std::memcpy(nxt, cur, 24);
                int rr = rng() % 3;
                int cc = rng() % cfg.k;
                uint8_t nv = rng() % 7;
                if (nv == nxt[rr][cc]) continue;
                nxt[rr][cc] = nv;
                if (!is_nondeg(nxt, cfg.k)) continue;
                if (!check_lines_3color(nxt, cfg.k, L3.all_lines)) continue;
                int nz2 = bs.count_zero_cosets(nxt, hit_buf);
                if (nz2 > cur_nz) {
                    std::memcpy(cur, nxt, 24);
                    cur_nz = nz2;
                    cur_deg = compute_edge_stats(cur, cfg.k).deg;
                } else if (nz2 == cur_nz && nz2 > 0) {
                    int d2 = compute_edge_stats(nxt, cfg.k).deg;
                    if (d2 < cur_deg) {
                        std::memcpy(cur, nxt, 24);
                        cur_deg = d2;
                    }
                }
            }
            eval_and_push(cur);
        }

        // Also hill-climb MINIMIZING deg while requiring |Z(W)| > 0 (since primal zero-drop needs |Z_half| >= deg/2!)
        std::vector<Cand> pos_z;
        for (const auto& c : cands) if (c.n_zero > 0) pos_z.push_back(c);
        std::sort(pos_z.begin(), pos_z.end(), [](const Cand& a, const Cand& b) {
            // Maximize ratio (n_zero / max(1, deg))!
            double ra = (double)a.n_zero / std::max(1, a.deg);
            double rb = (double)b.n_zero / std::max(1, b.deg);
            return ra > rb;
        });

        int n_with_z = 0, max_z = 0, min_deg = 999999, max_d_edge = 0;
        for (const auto& c : cands) {
            if (c.n_zero > 0) ++n_with_z;
            if (c.n_zero > max_z) max_z = c.n_zero;
            if (c.deg < min_deg) min_deg = c.deg;
            if (c.d_edge > max_d_edge) max_d_edge = c.d_edge;
        }

        // Compute full spectrum on top 3 diverse candidates (max |Z|, best |Z|/deg, and a typical random one)
        std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
            if (a.n_zero != b.n_zero) return a.n_zero > b.n_zero;
            return a.deg < b.deg;
        });
        std::vector<Cand> export_cands;
        for (int i = 0; i < std::min(6, (int)cands.size()); ++i) export_cands.push_back(cands[i]);
        for (int i = 0; i < std::min(6, (int)pos_z.size()); ++i) export_cands.push_back(pos_z[i]);
        // Also add lowest-degree candidate
        auto min_deg_it = std::min_element(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.deg < b.deg; });
        if (min_deg_it != cands.end()) export_cands.push_back(*min_deg_it);

        // Full spectrum check on candidate 0 and a random typical candidate
        auto sp_top = bs.full_spectrum(reinterpret_cast<const uint8_t(*)[8]>(cands[0].P.data()));
        auto sp_mid = bs.full_spectrum(reinterpret_cast<const uint8_t(*)[8]>(cands[cands.size() / 2].P.data()));
        double exp_l0 = (double)bs.N_tot / std::pow(L3.theta7, cfg.n);
        if (std::abs(sp_top.l0 - exp_l0) > 1e-4) {
            std::cerr << "FAIL l0 check! got " << sp_top.l0 << " vs " << exp_l0 << "\n";
            return 1;
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count();
        std::cout << "(n=" << cfg.n << ", r=" << cfg.r << ", k=" << cfg.k
                  << ", kappa=" << std::fixed << std::setprecision(4) << (double)cfg.r / cfg.n << "): "
                  << "eval=" << cands.size() << ", Z!=0: " << n_with_z << "/" << cands.size()
                  << ", max|Z|=" << max_z << ", min_deg=" << min_deg << ", max_d_edge=" << max_d_edge
                  << " | mid_spec: lmin=" << std::setprecision(5) << sp_mid.lmin_perp
                  << ", |B_0.1|/|U|=" << std::scientific << std::setprecision(2) << sp_mid.b_010
                  << ", |B_0.5|/|U|=" << sp_mid.b_050
                  << " (" << std::fixed << std::setprecision(2) << dt << "s)\n" << std::flush;

        // Write JSON entry
        jf << "    {\n"
           << "      \"n\": " << cfg.n << ", \"r\": " << cfg.r << ", \"k\": " << cfg.k
           << ", \"kappa\": " << std::fixed << std::setprecision(6) << (double)cfg.r / cfg.n << ",\n"
           << "      \"n_eval\": " << cands.size() << ", \"n_with_Z\": " << n_with_z
           << ", \"max_Z\": " << max_z << ", \"min_deg\": " << min_deg << ", \"max_d_edge\": " << max_d_edge << ",\n"
           << "      \"expected_l0\": " << std::setprecision(10) << exp_l0 << ",\n"
           << "      \"top_spec\": {\"l0\": " << sp_top.l0 << ", \"lmin_perp\": " << sp_top.lmin_perp
           << ", \"n_zero\": " << sp_top.n_zero << ", \"var_emp\": " << sp_top.var_emp
           << ", \"B005\": " << sp_top.b_005 << ", \"B010\": " << sp_top.b_010
           << ", \"B025\": " << sp_top.b_025 << ", \"B050\": " << sp_top.b_050 << "},\n"
           << "      \"mid_spec\": {\"l0\": " << sp_mid.l0 << ", \"lmin_perp\": " << sp_mid.lmin_perp
           << ", \"n_zero\": " << sp_mid.n_zero << ", \"var_emp\": " << sp_mid.var_emp
           << ", \"B005\": " << sp_mid.b_005 << ", \"B010\": " << sp_mid.b_010
           << ", \"B025\": " << sp_mid.b_025 << ", \"B050\": " << sp_mid.b_050 << "},\n"
           << "      \"export_cands\": [\n";
        for (size_t ei = 0; ei < export_cands.size(); ++ei) {
            const auto& ec = export_cands[ei];
            jf << "        {\"n_zero\": " << ec.n_zero << ", \"deg\": " << ec.deg
               << ", \"d_edge\": " << ec.d_edge << ", \"parseval_sum\": " << ec.parseval_sum << ", \"P\": [";
            for (int r = 0; r < 3; ++r) {
                jf << "[";
                for (int j = 0; j < cfg.k; ++j) jf << (int)ec.P[r][j] << (j + 1 < cfg.k ? "," : "");
                jf << "]" << (r < 2 ? "," : "");
            }
            jf << "]}" << (ei + 1 < export_cands.size() ? ",\n" : "\n");
        }
        jf << "      ]\n    }" << (ci + 1 < cfgs.size() ? ",\n" : "\n");
    }
    double tot_dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    jf << "  ],\n  \"elapsed_s\": " << tot_dt << "\n}\n";
    jf.close();
    std::cout << "Total C++ wall time: " << std::fixed << std::setprecision(2) << tot_dt << "s\n";
    return 0;
}
