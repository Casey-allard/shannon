#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int D = 7;
static constexpr int Q = 7;
static constexpr int N = 823543; // 7^7
static constexpr double PI = 3.1415926535897932384626433832795;

struct Globals {
    int pow7[D];
    uint8_t coords[N][8];
    int nbr_off[D][Q][3];
    double c7[Q], s7[Q];
    double wc[Q][Q], ws[Q][Q];
    uint8_t b34[N];

    Globals() {
        pow7[D - 1] = 1;
        for (int j = D - 2; j >= 0; --j) pow7[j] = pow7[j + 1] * Q;
        for (int u = 0; u < N; ++u) {
            int tmp = u;
            int bc = 0;
            for (int j = D - 1; j >= 0; --j) {
                int dig = tmp % Q;
                coords[u][j] = (uint8_t)dig;
                if (dig == 3 || dig == 4) ++bc;
                tmp /= Q;
            }
            coords[u][7] = 0;
            b34[u] = (uint8_t)bc;
        }
        for (int j = 0; j < D; ++j) {
            for (int c = 0; c < Q; ++c) {
                nbr_off[j][c][0] = ((c + Q - 1) % Q) * pow7[j];
                nbr_off[j][c][1] = c * pow7[j];
                nbr_off[j][c][2] = ((c + 1) % Q) * pow7[j];
            }
        }
        for (int k = 0; k < Q; ++k) {
            double ang = -2.0 * PI * k / Q;
            c7[k] = std::cos(ang);
            s7[k] = std::sin(ang);
        }
        for (int a = 0; a < Q; ++a) {
            for (int b = 0; b < Q; ++b) {
                double ang = -2.0 * PI * ((a * b) % Q) / Q;
                wc[a][b] = std::cos(ang);
                ws[a][b] = std::sin(ang);
            }
        }
    }

    inline int canonical_diff_cc(const uint8_t* ca, const uint8_t* cb) const {
        int s = 0, ns = 0;
        for (int j = 0; j < D; ++j) {
            int d = (int)ca[j] - (int)cb[j];
            if (d < 0) d += Q;
            s = s * Q + d;
            ns = ns * Q + (d == 0 ? 0 : Q - d);
        }
        return (s < ns) ? s : ns;
    }

    inline int dot7(const uint8_t* a, const uint8_t* b) const {
        int s = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] +
                a[4] * b[4] + a[5] * b[5] + a[6] * b[6];
        return s % Q;
    }

    inline bool is_adj_or_eq(int a, int b) const {
        const uint8_t* ca = coords[a];
        const uint8_t* cb = coords[b];
        for (int j = 0; j < D; ++j) {
            int d = (int)ca[j] - (int)cb[j];
            if (d < 0) d = -d;
            if (d > 1 && d < Q - 1) return false;
        }
        return true;
    }
};

static const Globals G;

template <typename Fn>
inline void for_each_nbr(int u, Fn&& fn) {
    const uint8_t* c = G.coords[u];
    const int* n0 = G.nbr_off[0][c[0]];
    const int* n1 = G.nbr_off[1][c[1]];
    const int* n2 = G.nbr_off[2][c[2]];
    const int* n3 = G.nbr_off[3][c[3]];
    const int* n4 = G.nbr_off[4][c[4]];
    const int* n5 = G.nbr_off[5][c[5]];
    const int* n6 = G.nbr_off[6][c[6]];
    for (int i0 = 0; i0 < 3; ++i0) { int s0 = n0[i0];
    for (int i1 = 0; i1 < 3; ++i1) { int s1 = s0 + n1[i1];
    for (int i2 = 0; i2 < 3; ++i2) { int s2 = s1 + n2[i2];
    for (int i3 = 0; i3 < 3; ++i3) { int s3 = s2 + n3[i3];
    for (int i4 = 0; i4 < 3; ++i4) { int s4 = s3 + n4[i4];
    for (int i5 = 0; i5 < 3; ++i5) { int s5 = s4 + n5[i5];
    for (int i6 = 0; i6 < 3; ++i6) { fn(s5 + n6[i6]);
    }}}}}}}
}

static inline int isqrt_exact(uint64_t x, bool& ok) {
    uint64_t r = (uint64_t)std::llround(std::sqrt((double)x));
    if (r * r == x) { ok = true; return (int)r; }
    if ((r + 1) * (r + 1) == x) { ok = true; return (int)(r + 1); }
    if (r > 0 && (r - 1) * (r - 1) == x) { ok = true; return (int)(r - 1); }
    ok = false;
    return -1;
}

static int gf7_rank(const std::vector<int>& chi_ids) {
    int m = (int)chi_ids.size();
    if (m == 0) return 0;
    std::vector<std::array<uint8_t, D>> A(m);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < D; ++j)
            A[i][j] = G.coords[chi_ids[i]][j];
    static constexpr uint8_t inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    int r = 0;
    for (int c = 0; c < D && r < m; ++c) {
        int piv = -1;
        for (int i = r; i < m; ++i) if (A[i][c] != 0) { piv = i; break; }
        if (piv < 0) continue;
        std::swap(A[r], A[piv]);
        uint8_t inv = inv7[A[r][c]];
        for (int j = c; j < D; ++j) A[r][j] = (uint8_t)((A[r][j] * inv) % Q);
        for (int i = 0; i < m; ++i) {
            if (i != r && A[i][c] != 0) {
                uint8_t f = A[i][c];
                for (int j = c; j < D; ++j)
                    A[i][j] = (uint8_t)((A[i][j] + Q - (f * A[r][j]) % Q) % Q);
            }
        }
        ++r;
    }
    return r;
}

struct FullFFTStats {
    double max_nodc = 0.0;
    int max_chi = 0;
    double l4 = 0.0;
    double max_b1 = 0.0;
    int max_b1_chi = 0;
    double b0_share = 0.0;
    double b1_share = 0.0;
    double b2_share = 0.0;
    double b3_share = 0.0;
    int heavy_cnt_15 = 0, heavy_rk_15 = 0;
    int heavy_cnt_20 = 0, heavy_rk_20 = 0;
    int heavy_cnt_25 = 0, heavy_rk_25 = 0;
    int heavy_cnt_30 = 0, heavy_rk_30 = 0;
    int heavy_cnt_35 = 0, heavy_rk_35 = 0;
    int heavy_cnt_40 = 0, heavy_rk_40 = 0;
    int heavy_cnt_50 = 0, heavy_rk_50 = 0;
    double b1_excess_25 = 0.0;
    double top_l8 = 0.0;
    double b1_sum2 = 0.0;
    double b1_ex18 = 0.0;
    std::vector<int> tracked_modes;
};

static void compute_fft7d(const uint8_t* in_I, std::vector<double>& re, std::vector<double>& im) {
    re.assign(N, 0.0);
    im.assign(N, 0.0);
    for (int i = 0; i < N; ++i) re[i] = (double)in_I[i];
    double tr[Q], ti[Q];
    for (int ax = 0; ax < D; ++ax) {
        int stride = G.pow7[ax];
        int block = stride * Q;
        for (int base = 0; base < N; base += block) {
            for (int off = 0; off < stride; ++off) {
                int idx0 = base + off;
                double xr[Q], xi[Q];
                bool any = false;
                for (int t = 0; t < Q; ++t) {
                    xr[t] = re[idx0 + t * stride];
                    xi[t] = im[idx0 + t * stride];
                    if (xr[t] != 0.0 || xi[t] != 0.0) any = true;
                }
                if (!any) continue;
                for (int k = 0; k < Q; ++k) {
                    double sr = 0.0, si = 0.0;
                    for (int t = 0; t < Q; ++t) {
                        double c = G.wc[k][t];
                        double s = G.ws[k][t];
                        sr += xr[t] * c - xi[t] * s;
                        si += xr[t] * s + xi[t] * c;
                    }
                    tr[k] = sr;
                    ti[k] = si;
                }
                for (int k = 0; k < Q; ++k) {
                    re[idx0 + k * stride] = tr[k];
                    im[idx0 + k * stride] = ti[k];
                }
            }
        }
    }
}

static inline int neg_chi(int u) {
    const uint8_t* c = G.coords[u];
    int ns = 0;
    for (int j = 0; j < D; ++j) ns = ns * Q + (c[j] == 0 ? 0 : Q - c[j]);
    return ns;
}

static FullFFTStats analyze_fft(const uint8_t* in_I, int M, int track_K,
                                std::vector<double>& re, std::vector<double>& im,
                                bool build_tracked = true) {
    compute_fft7d(in_I, re, im);
    FullFFTStats st;
    double invM = 1.0 / (double)M;
    double non_dc_pow = 0.0;
    double bpow[8] = {0};
    double l4_sum = 0.0;
    double l8_sum = 0.0;

    std::vector<int> h15, h20, h25, h30, h35, h40, h50;
    std::vector<std::pair<double, int>> all_pairs, b1_pairs;
    if (build_tracked) { all_pairs.reserve(25000); b1_pairs.reserve(15000); }

    for (int u = 1; u < N; ++u) {
        double r = re[u] * invM;
        double ii = im[u] * invM;
        double p2 = r * r + ii * ii;
        double p4 = p2 * p2;
        l4_sum += p4;
        if (p2 > 0.0064) l8_sum += p4 * p4;
        non_dc_pow += p2;
        int b = G.b34[u];
        bpow[b] += p2;
        double mag = std::sqrt(p2);
        if (mag > st.max_nodc) { st.max_nodc = mag; st.max_chi = u; }
        if (b == 1) {
            if (mag > st.max_b1) { st.max_b1 = mag; st.max_b1_chi = u; }
            if (mag >= 0.15) h15.push_back(u);
            if (mag >= 0.20) h20.push_back(u);
            if (mag >= 0.25) { h25.push_back(u); st.b1_excess_25 += (mag - 0.25) * (mag - 0.25); }
            if (mag >= 0.30) h30.push_back(u);
            if (mag >= 0.35) h35.push_back(u);
            if (mag >= 0.40) h40.push_back(u);
            if (mag >= 0.50) h50.push_back(u);
            if (mag > 0.18) st.b1_ex18 += (mag - 0.18) * (mag - 0.18);
        }
        if (build_tracked) {
            int nu = neg_chi(u);
            if (u < nu) {
                if (mag >= 0.06) all_pairs.push_back({mag, u});
                if (b == 1 && mag >= 0.04) b1_pairs.push_back({mag, u});
            }
        }
    }

    st.l4 = l4_sum;
    st.top_l8 = l8_sum;
    st.b0_share = bpow[0] / non_dc_pow;
    st.b1_share = bpow[1] / non_dc_pow;
    st.b2_share = bpow[2] / non_dc_pow;
    st.b3_share = bpow[3] / non_dc_pow;
    st.b1_sum2 = bpow[1];
    st.heavy_cnt_15 = (int)h15.size(); st.heavy_rk_15 = gf7_rank(h15);
    st.heavy_cnt_20 = (int)h20.size(); st.heavy_rk_20 = gf7_rank(h20);
    st.heavy_cnt_25 = (int)h25.size(); st.heavy_rk_25 = gf7_rank(h25);
    st.heavy_cnt_30 = (int)h30.size(); st.heavy_rk_30 = gf7_rank(h30);
    st.heavy_cnt_35 = (int)h35.size(); st.heavy_rk_35 = gf7_rank(h35);
    st.heavy_cnt_40 = (int)h40.size(); st.heavy_rk_40 = gf7_rank(h40);
    st.heavy_cnt_50 = (int)h50.size(); st.heavy_rk_50 = gf7_rank(h50);

    if (build_tracked) {
        std::sort(all_pairs.begin(), all_pairs.end(), [](auto& a, auto& b){ return a.first > b.first; });
        std::sort(b1_pairs.begin(), b1_pairs.end(), [](auto& a, auto& b){ return a.first > b.first; });
        std::vector<uint8_t> seen(N, 0);
        int lim_all = std::min((int)all_pairs.size(), track_K * 3 / 4);
        for (int i = 0; i < lim_all; ++i) {
            int id = all_pairs[i].second;
            if (!seen[id]) { seen[id] = 1; st.tracked_modes.push_back(id); }
        }
        int lim_b1 = std::min((int)b1_pairs.size(), track_K - (int)st.tracked_modes.size());
        for (int i = 0; i < lim_b1; ++i) {
            int id = b1_pairs[i].second;
            if (!seen[id]) { seen[id] = 1; st.tracked_modes.push_back(id); }
        }
    }
    return st;
}

struct TrackMetrics {
    double max_m = 0.0;
    double max_b1 = 0.0;
    double tk_l4 = 0.0;
    double b1_ex25 = 0.0;
    double top_l8 = 0.0;
    double b1_sum2 = 0.0;
    double b1_ex18 = 0.0;
    double b1_ex12 = 0.0;
};

struct State {
    int M = 0;
    std::vector<int> pts;
    std::vector<std::array<uint8_t, 8>> pcoord;
    std::vector<uint8_t> in_I;
    std::vector<uint16_t> deg;
    std::vector<uint32_t> sum_slot;
    std::vector<uint32_t> sum2_slot;
    int64_t dir_conflicts = 0;

    int K = 0;
    std::vector<std::array<uint8_t, 8>> tk_chi;
    std::vector<uint8_t> tk_is_b1;
    std::vector<double> tk_re, tk_im;
    double invM = 0.0;

    std::vector<int> deg1_cells;
    std::vector<int> deg2_cells;
    std::vector<int> free_cands;

    void init(const std::vector<int>& initial_pts) {
        M = (int)initial_pts.size();
        invM = 1.0 / (double)M;
        pts = initial_pts;
        pcoord.resize(M);
        in_I.assign(N, 0);
        deg.assign(N, 0);
        sum_slot.assign(N, 0);
        sum2_slot.assign(N, 0);
        dir_conflicts = 0;
        free_cands.reserve(256);

        for (int slot = 0; slot < M; ++slot) {
            int u = pts[slot];
            std::memcpy(pcoord[slot].data(), G.coords[u], 8);
            in_I[u] = 1;
            uint32_t sl = (uint32_t)slot;
            uint32_t sl2 = sl * sl;
            for_each_nbr(u, [&](int z) {
                deg[z]++;
                sum_slot[z] += sl;
                sum2_slot[z] += sl2;
            });
        }
        for (int slot = 0; slot < M; ++slot)
            dir_conflicts += (int64_t)(deg[pts[slot]] - 1);
    }

    void set_tracked_from_fft(const std::vector<int>& modes,
                              const std::vector<double>& re,
                              const std::vector<double>& im) {
        K = (int)modes.size();
        tk_chi.resize(K);
        tk_is_b1.resize(K);
        tk_re.resize(K);
        tk_im.resize(K);
        for (int k = 0; k < K; ++k) {
            int id = modes[k];
            std::memcpy(tk_chi[k].data(), G.coords[id], 8);
            tk_is_b1[k] = (G.b34[id] == 1) ? 1 : 0;
            tk_re[k] = re[id];
            tk_im[k] = im[id];
        }
    }

    inline TrackMetrics compute_tracked_metrics() const {
        TrackMetrics m;
        double mm = 0.0, mb1 = 0.0;
        for (int k = 0; k < K; ++k) {
            double r = tk_re[k] * invM;
            double ii = tk_im[k] * invM;
            double p2 = r * r + ii * ii;
            double p4 = p2 * p2;
            m.tk_l4 += 2.0 * p4;
            m.top_l8 += 2.0 * p4 * p4;
            if (p2 > mm) mm = p2;
            if (tk_is_b1[k]) {
                m.b1_sum2 += 2.0 * p2;
                if (p2 > mb1) mb1 = p2;
                if (p2 > 0.0144) {
                    double mg = std::sqrt(p2);
                    m.b1_ex12 += 2.0 * (mg - 0.12) * (mg - 0.12);
                    if (mg > 0.18) m.b1_ex18 += 2.0 * (mg - 0.18) * (mg - 0.18);
                    if (mg > 0.25) m.b1_ex25 += 2.0 * (mg - 0.25) * (mg - 0.25);
                }
            }
        }
        m.max_m = std::sqrt(mm);
        m.max_b1 = std::sqrt(mb1);
        return m;
    }

    inline TrackMetrics eval_swap_tracked(int slot, int v) const {
        TrackMetrics m;
        const uint8_t* cu_c = pcoord[slot].data();
        const uint8_t* cv_c = G.coords[v];
        double mm = 0.0, mb1 = 0.0;
        for (int k = 0; k < K; ++k) {
            const uint8_t* chi = tk_chi[k].data();
            int du = G.dot7(chi, cu_c);
            int dv = G.dot7(chi, cv_c);
            double r = (tk_re[k] - G.c7[du] + G.c7[dv]) * invM;
            double ii = (tk_im[k] - G.s7[du] + G.s7[dv]) * invM;
            double p2 = r * r + ii * ii;
            double p4 = p2 * p2;
            m.tk_l4 += 2.0 * p4;
            m.top_l8 += 2.0 * p4 * p4;
            if (p2 > mm) mm = p2;
            if (tk_is_b1[k]) {
                m.b1_sum2 += 2.0 * p2;
                if (p2 > mb1) mb1 = p2;
                if (p2 > 0.0144) {
                    double mg = std::sqrt(p2);
                    m.b1_ex12 += 2.0 * (mg - 0.12) * (mg - 0.12);
                    if (mg > 0.18) m.b1_ex18 += 2.0 * (mg - 0.18) * (mg - 0.18);
                    if (mg > 0.25) m.b1_ex25 += 2.0 * (mg - 0.25) * (mg - 0.25);
                }
            }
        }
        m.max_m = std::sqrt(mm);
        m.max_b1 = std::sqrt(mb1);
        return m;
    }

    inline void remove_slot(int slot) {
        int u = pts[slot];
        in_I[u] = 0;
        dir_conflicts -= 2 * (int64_t)(deg[u] - 1);
        uint32_t sl = (uint32_t)slot;
        uint32_t sl2 = sl * sl;
        for_each_nbr(u, [&](int z) {
            deg[z]--;
            sum_slot[z] -= sl;
            sum2_slot[z] -= sl2;
        });
        const uint8_t* cu = pcoord[slot].data();
        for (int k = 0; k < K; ++k) {
            int du = G.dot7(tk_chi[k].data(), cu);
            tk_re[k] -= G.c7[du];
            tk_im[k] -= G.s7[du];
        }
        pts[slot] = -1;
    }

    inline void add_slot(int slot, int v) {
        pts[slot] = v;
        std::memcpy(pcoord[slot].data(), G.coords[v], 8);
        in_I[v] = 1;
        dir_conflicts += 2 * (int64_t)deg[v];
        uint32_t sl = (uint32_t)slot;
        uint32_t sl2 = sl * sl;
        for_each_nbr(v, [&](int z) {
            deg[z]++;
            sum_slot[z] += sl;
            sum2_slot[z] += sl2;
        });
        const uint8_t* cv = pcoord[slot].data();
        for (int k = 0; k < K; ++k) {
            int dv = G.dot7(tk_chi[k].data(), cv);
            tk_re[k] += G.c7[dv];
            tk_im[k] += G.s7[dv];
        }
    }

    inline bool recover_pair(int z, int& s1, int& s2) const {
        if (deg[z] != 2) return false;
        uint64_t a = sum_slot[z];
        uint64_t b = sum2_slot[z];
        if (2 * b < a * a) return false;
        uint64_t disc = 2 * b - a * a;
        bool ok = false;
        int d = isqrt_exact(disc, ok);
        if (!ok || (((int)a + d) & 1)) return false;
        s1 = ((int)a - d) / 2;
        s2 = ((int)a + d) / 2;
        return (s1 >= 0 && s2 < M && s1 < s2);
    }

    void rebuild_pools() {
        deg1_cells.clear();
        deg2_cells.clear();
        for (int z = 0; z < N; ++z) {
            if (in_I[z]) continue;
            if (deg[z] == 1) deg1_cells.push_back(z);
            else if (deg[z] == 2) deg2_cells.push_back(z);
        }
    }

    bool find_2swap_deg_only(int u1, int u2, int v1, std::vector<int>& out_v2) {
        in_I[u1] = 0; in_I[u2] = 0; in_I[v1] = 1;
        for_each_nbr(u1, [&](int z) { deg[z]--; });
        for_each_nbr(u2, [&](int z) { deg[z]--; });
        for_each_nbr(v1, [&](int z) { deg[z]++; });
        out_v2.clear();
        for_each_nbr(u1, [&](int z) { if (!in_I[z] && deg[z] == 0) out_v2.push_back(z); });
        for_each_nbr(u2, [&](int z) { if (!in_I[z] && deg[z] == 0) out_v2.push_back(z); });
        for_each_nbr(v1, [&](int z) { deg[z]--; });
        for_each_nbr(u2, [&](int z) { deg[z]++; });
        for_each_nbr(u1, [&](int z) { deg[z]++; });
        in_I[v1] = 0; in_I[u1] = 1; in_I[u2] = 1;
        return !out_v2.empty();
    }

    // Conflict repair: drive dir_conflicts to 0 using 1-swaps on conflicting slots
    bool repair_conflicts(std::mt19937_64& rng, int max_iters = 50000) {
        std::vector<int> bad_slots;
        std::vector<int> zero_cells;
        std::vector<int> one_cells;
        for (int it = 0; it < max_iters && dir_conflicts > 0; ++it) {
            bad_slots.clear();
            for (int s = 0; s < M; ++s) if (deg[pts[s]] > 1) bad_slots.push_back(s);
            if (bad_slots.empty()) break;
            if (it % 20 == 0 || zero_cells.empty()) {
                zero_cells.clear();
                one_cells.clear();
                for (int z = 0; z < N; ++z) {
                    if (in_I[z]) continue;
                    if (deg[z] == 0) zero_cells.push_back(z);
                    else if (deg[z] == 1 && one_cells.size() < 4000) one_cells.push_back(z);
                }
            }
            int s = bad_slots[rng() % bad_slots.size()];
            int u = pts[s];
            int v = -1;
            if (!zero_cells.empty()) {
                for (int t = 0; t < 16; ++t) {
                    int z = zero_cells[rng() % zero_cells.size()];
                    if (!in_I[z] && deg[z] == 0) { v = z; break; }
                }
            }
            if (v < 0) {
                // Find a deg==1 cell that is NOT adjacent to another conflicting point (or any deg==1 with lower conflict)
                for (int t = 0; t < 32 && !one_cells.empty(); ++t) {
                    int z = one_cells[rng() % one_cells.size()];
                    if (!in_I[z] && deg[z] <= 1) { v = z; break; }
                }
            }
            if (v < 0) {
                for (int t = 0; t < 40; ++t) {
                    int z = (int)(rng() % N);
                    if (!in_I[z] && deg[z] <= 2) { v = z; break; }
                }
            }
            if (v < 0) continue;
            int adj_uv = G.is_adj_or_eq(u, v) ? 1 : 0;
            int64_t new_c = dir_conflicts - 2 * (int64_t)(deg[u] - 1) + 2 * (int64_t)(deg[v] - adj_uv);
            if (new_c < dir_conflicts || (new_c == dir_conflicts && (rng() % 3 == 0))) {
                remove_slot(s);
                add_slot(s, v);
            }
        }
        return dir_conflicts == 0;
    }
};

struct Config {
    std::string input_path;
    std::string out_pts_path;
    std::string mode = "feasible"; // "feasible", "hybrid", "soft"
    std::string objective = "balanced"; // "balanced", "max", "l4", "b1", "pure_max"
    int steps = 100000;
    double t_start = 0.05;
    double t_end = 0.0001;
    double conf_pen = 0.20;
    int seed = 42;
    int track_K = 640;
    int refresh_every = 3000;
    double max_seconds = 90.0;
    double swap2_prob = 0.15;
    int batch_B = 1;
};

static double calc_obj(const std::string& obj, const TrackMetrics& m) {
    if (obj == "max") {
        return 12.0 * m.max_m + 0.18 * m.tk_l4 + 2.0 * m.top_l8;
    } else if (obj == "pure_max") {
        return 18.0 * m.max_m + 0.05 * m.tk_l4 + 4.0 * m.top_l8;
    } else if (obj == "l4") {
        return 1.0 * m.tk_l4 + 0.6 * m.max_m;
    } else if (obj == "b1") {
        return 7.0 * m.max_m + 4.0 * m.max_b1 + 0.25 * m.tk_l4 + 5.0 * m.b1_ex25 + 4.0 * m.b1_ex18 + 2.0 * m.b1_ex12 + 0.03 * m.b1_sum2;
    } else { // balanced
        return 7.0 * m.max_m + 0.45 * m.tk_l4 + 1.5 * m.max_b1 + 1.5 * m.b1_ex25 + 1.0 * m.top_l8;
    }
}

static void save_pts(const std::string& path, const std::vector<int>& pts) {
    std::ofstream out(path);
    for (int u : pts) {
        const uint8_t* c = G.coords[u];
        for (int j = 0; j < D; ++j) {
            if (j) out << ' ';
            out << (int)c[j];
        }
        out << '\n';
    }
}

static std::string chi_str(int u) {
    std::ostringstream oss;
    oss << "(";
    for (int j = 0; j < D; ++j) { if (j) oss << ","; oss << (int)G.coords[u][j]; }
    oss << ")";
    return oss.str();
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--in" && i + 1 < argc) cfg.input_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) cfg.out_pts_path = argv[++i];
        else if (a == "--mode" && i + 1 < argc) cfg.mode = argv[++i];
        else if (a == "--obj" && i + 1 < argc) cfg.objective = argv[++i];
        else if (a == "--steps" && i + 1 < argc) cfg.steps = std::atoi(argv[++i]);
        else if (a == "--tstart" && i + 1 < argc) cfg.t_start = std::atof(argv[++i]);
        else if (a == "--tend" && i + 1 < argc) cfg.t_end = std::atof(argv[++i]);
        else if (a == "--pen" && i + 1 < argc) cfg.conf_pen = std::atof(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) cfg.seed = std::atoi(argv[++i]);
        else if (a == "--trackK" && i + 1 < argc) cfg.track_K = std::atoi(argv[++i]);
        else if (a == "--refresh" && i + 1 < argc) cfg.refresh_every = std::atoi(argv[++i]);
        else if (a == "--secs" && i + 1 < argc) cfg.max_seconds = std::atof(argv[++i]);
        else if (a == "--swap2" && i + 1 < argc) cfg.swap2_prob = std::atof(argv[++i]);
        else if (a == "--batch" && i + 1 < argc) cfg.batch_B = std::atoi(argv[++i]);
    }
    if (cfg.input_path.empty()) { std::cerr << "Missing --in\n"; return 1; }

    std::vector<int> init_pts;
    {
        std::ifstream fin(cfg.input_path);
        std::string line;
        while (std::getline(fin, line)) {
            std::istringstream iss(line);
            int x, id = 0, cnt = 0;
            while (iss >> x) { id = id * Q + x; ++cnt; }
            if (cnt == D) init_pts.push_back(id);
        }
    }
    std::mt19937_64 rng(cfg.seed);
    std::uniform_real_distribution<double> U01(0.0, 1.0);

    State st;
    st.init(init_pts);
    st.rebuild_pools();

    std::vector<double> fft_re, fft_im;
    FullFFTStats fs = analyze_fft(st.in_I.data(), st.M, cfg.track_K, fft_re, fft_im, true);
    st.set_tracked_from_fft(fs.tracked_modes, fft_re, fft_im);

    TrackMetrics cur_m = st.compute_tracked_metrics();
    double cur_obj = calc_obj(cfg.objective, cur_m);

    double best_score = 1e99;
    std::vector<int> best_pts = st.pts;
    FullFFTStats best_fs = fs;
    if (st.dir_conflicts == 0) {
        best_score = calc_obj(cfg.objective, cur_m);
    }

    auto t0 = std::chrono::steady_clock::now();
    int acc1 = 0, prop1 = 0, acc2 = 0, prop2 = 0, try2_ok = 0, last_refresh = 0, bonus_free = 0;

    std::cerr << std::fixed << std::setprecision(5)
              << "[init " << cfg.mode << "/" << cfg.objective << "/s" << cfg.seed
              << "] M=" << st.M << " max=" << fs.max_nodc << " l4=" << fs.l4
              << " mb1=" << fs.max_b1 << " h25=" << fs.heavy_cnt_25 << "(" << fs.heavy_rk_25 << ")"
              << " tkL4=" << cur_m.tk_l4 << "/" << fs.l4
              << " deg1=" << st.deg1_cells.size() << " deg2=" << st.deg2_cells.size() << "\n";

    for (int step = 1; step <= cfg.steps; ++step) {
        double frac = (double)step / (double)cfg.steps;
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (elapsed > cfg.max_seconds) break;

        double T = cfg.t_start * std::pow(cfg.t_end / cfg.t_start, frac);
        double pen = cfg.conf_pen;
        if (cfg.mode == "soft" || cfg.mode == "hybrid") {
            if (frac > 0.60) {
                double rf = (frac - 0.60) / 0.40;
                pen = cfg.conf_pen * (1.0 + 50.0 * rf * rf);
            }
        }

        bool do_2swap = false;
        if (cfg.mode == "feasible") do_2swap = (U01(rng) < cfg.swap2_prob);
        else if (cfg.mode == "hybrid" && st.dir_conflicts == 0) do_2swap = (U01(rng) < cfg.swap2_prob);

        if (!do_2swap && cfg.mode == "feasible") {
            if (st.deg1_cells.empty()) st.rebuild_pools();
            if (st.deg1_cells.empty()) continue;
            int best_v = -1, best_slot = -1;
            double best_cand_obj = 1e99;
            TrackMetrics best_cm;
            int B = (frac > 0.80) ? std::max(cfg.batch_B, 4) : cfg.batch_B;
            for (int b = 0; b < B; ++b) {
                int v = -1, slot = -1;
                for (int tries = 0; tries < 24; ++tries) {
                    int cand = st.deg1_cells[rng() % st.deg1_cells.size()];
                    if (!st.in_I[cand] && st.deg[cand] == 1) { v = cand; slot = (int)st.sum_slot[cand]; break; }
                }
                if (v < 0) continue;
                TrackMetrics cm = st.eval_swap_tracked(slot, v);
                double co = calc_obj(cfg.objective, cm);
                if (co < best_cand_obj) { best_cand_obj = co; best_v = v; best_slot = slot; best_cm = cm; }
            }
            if (best_v < 0) { st.rebuild_pools(); continue; }
            ++prop1;
            double dE = best_cand_obj - cur_obj;
            if (dE <= 0.0 || (frac <= 0.90 && U01(rng) < std::exp(-dE / T))) {
                int u = st.pts[best_slot];
                st.remove_slot(best_slot);
                st.add_slot(best_slot, best_v);
                for_each_nbr(u, [&](int z) {
                    if (!st.in_I[z]) {
                        if (st.deg[z] == 0) ++bonus_free;
                        else if (st.deg[z] == 1) st.deg1_cells.push_back(z);
                        else if (st.deg[z] == 2) st.deg2_cells.push_back(z);
                    }
                });
                for_each_nbr(best_v, [&](int z) {
                    if (!st.in_I[z]) {
                        if (st.deg[z] == 1) st.deg1_cells.push_back(z);
                        else if (st.deg[z] == 2) st.deg2_cells.push_back(z);
                    }
                });
                cur_m = best_cm;
                cur_obj = best_cand_obj;
                ++acc1;
                if (st.deg1_cells.size() > 60000 || st.deg2_cells.size() > 120000) st.rebuild_pools();
            }
        } else if (do_2swap) {
            if (st.deg2_cells.empty()) st.rebuild_pools();
            int v1 = -1, s1 = -1, s2 = -1;
            for (int tries = 0; tries < 24; ++tries) {
                if (st.deg2_cells.empty()) break;
                int cand = st.deg2_cells[rng() % st.deg2_cells.size()];
                if (!st.in_I[cand] && st.deg[cand] == 2 && st.recover_pair(cand, s1, s2)) { v1 = cand; break; }
            }
            if (v1 < 0) continue;
            int u1 = st.pts[s1], u2 = st.pts[s2];
            ++prop2;
            if (!st.find_2swap_deg_only(u1, u2, v1, st.free_cands)) continue;
            ++try2_ok;
            int v2 = st.free_cands[rng() % st.free_cands.size()];
            st.remove_slot(s1);
            st.remove_slot(s2);
            st.add_slot(s1, v1);
            st.add_slot(s2, v2);
            if (st.dir_conflicts != 0) {
                st.remove_slot(s2); st.remove_slot(s1);
                st.add_slot(s1, u1); st.add_slot(s2, u2);
                continue;
            }
            TrackMetrics nm = st.compute_tracked_metrics();
            double nobj = calc_obj(cfg.objective, nm);
            double dE = nobj - cur_obj;
            if (dE <= 0.0 || (frac <= 0.90 && U01(rng) < std::exp(-dE / T))) {
                cur_m = nm; cur_obj = nobj; ++acc2;
                auto push_nbrs = [&](int w) {
                    for_each_nbr(w, [&](int z) {
                        if (!st.in_I[z]) {
                            if (st.deg[z] == 0) ++bonus_free;
                            else if (st.deg[z] == 1) st.deg1_cells.push_back(z);
                            else if (st.deg[z] == 2) st.deg2_cells.push_back(z);
                        }
                    });
                };
                push_nbrs(u1); push_nbrs(u2); push_nbrs(v1); push_nbrs(v2);
                if (st.deg1_cells.size() > 60000 || st.deg2_cells.size() > 120000) st.rebuild_pools();
            } else {
                st.remove_slot(s2); st.remove_slot(s1);
                st.add_slot(s1, u1); st.add_slot(s2, u2);
            }
        } else {
            // Soft/hybrid 1-swap
            int slot = (int)(rng() % st.M);
            if (st.dir_conflicts > 0 && U01(rng) < 0.70) {
                for (int t = 0; t < 20; ++t) {
                    int s = (int)(rng() % st.M);
                    if (st.deg[st.pts[s]] > 1) { slot = s; break; }
                }
            }
            int v = -1;
            double r = U01(rng);
            if (r < 0.50) {
                for (int t = 0; t < 40; ++t) {
                    int z = (int)(rng() % N);
                    if (!st.in_I[z] && st.deg[z] <= 1) { v = z; break; }
                }
            }
            if (v < 0 && r < 0.85) {
                for (int t = 0; t < 25; ++t) {
                    int z = (int)(rng() % N);
                    if (!st.in_I[z] && st.deg[z] <= 2) { v = z; break; }
                }
            }
            if (v < 0) {
                int z = (int)(rng() % N);
                if (!st.in_I[z]) v = z;
            }
            if (v < 0) continue;
            int u = st.pts[slot];
            int adj_uv = G.is_adj_or_eq(u, v) ? 1 : 0;
            int64_t nconf = st.dir_conflicts - 2 * (int64_t)(st.deg[u] - 1) + 2 * (int64_t)(st.deg[v] - adj_uv);
            ++prop1;
            TrackMetrics nm = st.eval_swap_tracked(slot, v);
            double nobj = calc_obj(cfg.objective, nm);
            double dE = (nobj + pen * (double)(nconf / 2)) - (cur_obj + pen * (double)(st.dir_conflicts / 2));
            if (dE <= 0.0 || U01(rng) < std::exp(-dE / T)) {
                st.remove_slot(slot);
                st.add_slot(slot, v);
                cur_m = nm; cur_obj = nobj; ++acc1;
            }
        }

        if ((acc1 + acc2) - last_refresh >= cfg.refresh_every) {
            last_refresh = acc1 + acc2;
            FullFFTStats nfs = analyze_fft(st.in_I.data(), st.M, cfg.track_K, fft_re, fft_im, true);
            st.set_tracked_from_fft(nfs.tracked_modes, fft_re, fft_im);
            cur_m = st.compute_tracked_metrics();
            cur_obj = calc_obj(cfg.objective, cur_m);
            if (st.dir_conflicts == 0) {
                double real_score = calc_obj(cfg.objective, cur_m);
                if (real_score < best_score) {
                    best_score = real_score; best_pts = st.pts; best_fs = nfs;
                }
            }
        }
    }

    // In soft/hybrid mode, attempt conflict repair if ending with conflicts
    if (st.dir_conflicts > 0) {
        std::cerr << "[repairing " << (st.dir_conflicts / 2) << " conflicts...]\n";
        st.repair_conflicts(rng, 40000);
        std::cerr << "[after repair: conflicts=" << (st.dir_conflicts / 2) << "]\n";
    }

    FullFFTStats ffs = analyze_fft(st.in_I.data(), st.M, cfg.track_K, fft_re, fft_im, false);
    if (st.dir_conflicts == 0) {
        st.set_tracked_from_fft(fs.tracked_modes, fft_re, fft_im); // harmless
        TrackMetrics fm;
        fm.max_m = ffs.max_nodc; fm.max_b1 = ffs.max_b1; fm.tk_l4 = ffs.l4;
        fm.b1_ex25 = ffs.b1_excess_25; fm.top_l8 = ffs.top_l8; fm.b1_sum2 = ffs.b1_sum2; fm.b1_ex18 = ffs.b1_ex18;
        // Compare on consistent objective using full stats!
        double score_best = best_fs.max_nodc + 0.08 * best_fs.l4;
        double score_cur = ffs.max_nodc + 0.08 * ffs.l4;
        if (cfg.objective == "l4") { score_best = best_fs.l4; score_cur = ffs.l4; }
        else if (cfg.objective == "pure_max") { score_best = best_fs.max_nodc; score_cur = ffs.max_nodc; }
        else if (cfg.objective == "b1") { score_best = best_fs.heavy_cnt_25 * 0.01 + best_fs.max_b1 + 0.5 * best_fs.max_nodc; score_cur = ffs.heavy_cnt_25 * 0.01 + ffs.max_b1 + 0.5 * ffs.max_nodc; }
        if (score_cur < score_best) { best_pts = st.pts; best_fs = ffs; }
    }
    if (!cfg.out_pts_path.empty()) save_pts(cfg.out_pts_path, best_pts);

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << std::fixed << std::setprecision(8)
              << "{\"mode\":\"" << cfg.mode << "\""
              << ",\"obj\":\"" << cfg.objective << "\""
              << ",\"seed\":" << cfg.seed
              << ",\"elapsed_s\":" << elapsed
              << ",\"M\":" << best_pts.size()
              << ",\"acc1\":" << acc1 << ",\"prop1\":" << prop1
              << ",\"acc2\":" << acc2 << ",\"try2_ok\":" << try2_ok << ",\"prop2\":" << prop2
              << ",\"bonus_free\":" << bonus_free
              << ",\"final_conf\":" << (st.dir_conflicts / 2)
              << ",\"max_nodc\":" << best_fs.max_nodc
              << ",\"max_chi\":\"" << chi_str(best_fs.max_chi) << "\""
              << ",\"l4\":" << best_fs.l4
              << ",\"max_b1\":" << best_fs.max_b1
              << ",\"max_b1_chi\":\"" << chi_str(best_fs.max_b1_chi) << "\""
              << ",\"b0_share\":" << best_fs.b0_share
              << ",\"b1_share\":" << best_fs.b1_share
              << ",\"b2_share\":" << best_fs.b2_share
              << ",\"b3_share\":" << best_fs.b3_share
              << ",\"heavy15\":" << best_fs.heavy_cnt_15 << ",\"rank15\":" << best_fs.heavy_rk_15
              << ",\"heavy20\":" << best_fs.heavy_cnt_20 << ",\"rank20\":" << best_fs.heavy_rk_20
              << ",\"heavy25\":" << best_fs.heavy_cnt_25 << ",\"rank25\":" << best_fs.heavy_rk_25
              << ",\"heavy30\":" << best_fs.heavy_cnt_30 << ",\"rank30\":" << best_fs.heavy_rk_30
              << ",\"heavy35\":" << best_fs.heavy_cnt_35 << ",\"rank35\":" << best_fs.heavy_rk_35
              << ",\"heavy40\":" << best_fs.heavy_cnt_40 << ",\"rank40\":" << best_fs.heavy_rk_40
              << ",\"heavy50\":" << best_fs.heavy_cnt_50 << ",\"rank50\":" << best_fs.heavy_rk_50
              << "}\n";
    return 0;
}
