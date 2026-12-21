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
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int D = 8;
static constexpr int Q = 7;
static constexpr int N = 5764801; // 7^8
static constexpr int STRIDE[D] = {823543, 117649, 16807, 2401, 343, 49, 7, 1};
static constexpr double PI = 3.1415926535897932384626433832795;

static double COS7[Q], SIN7[Q];
static double WRE[Q][Q], WIM[Q][Q];
static double H0_TAB[14], R_TAB[14];
static uint8_t B34_ARR[N];
static uint8_t IS34[Q] = {0, 0, 0, 1, 1, 0, 0};
static uint8_t IS25[Q] = {0, 0, 1, 0, 0, 1, 0};
static uint8_t IS16[Q] = {0, 1, 0, 0, 0, 0, 1};

static void init_tables() {
    for (int k = 0; k < Q; ++k) {
        double a = 2.0 * PI * k / Q;
        COS7[k] = std::cos(a);
        SIN7[k] = std::sin(a);
    }
    for (int k = 0; k < Q; ++k) {
        for (int x = 0; x < Q; ++x) {
            int r = (k * x) % Q;
            WRE[k][x] = COS7[r];
            WIM[k][x] = -SIN7[r];
        }
    }
    for (int diff = -6; diff <= 6; ++diff) {
        int d = (diff % Q + Q) % Q;
        double h1 = 2.0 * std::cos(6.0 * PI * d / Q);
        double h0 = (d == 0 ? 7.0 : 0.0) - h1;
        H0_TAB[diff + 6] = h0;
        R_TAB[diff + 6] = h1 / h0;
    }
    for (int idx = 0; idx < N; ++idx) {
        int t = idx;
        uint8_t b = 0;
        for (int j = D - 1; j >= 0; --j) {
            int c = t % Q;
            t /= Q;
            b += IS34[c];
        }
        B34_ARR[idx] = b;
    }
}

static inline void decode_idx(int idx, uint8_t c[D]) {
    for (int j = D - 1; j >= 0; --j) {
        c[j] = static_cast<uint8_t>(idx % Q);
        idx /= Q;
    }
}

static inline int encode_c(const uint8_t c[D]) {
    int idx = 0;
    for (int j = 0; j < D; ++j) idx = idx * Q + c[j];
    return idx;
}

static inline int neg_mode_idx(int idx) {
    int t = idx;
    uint8_t c[D];
    for (int j = D - 1; j >= 0; --j) { c[j] = static_cast<uint8_t>(t % Q); t /= Q; }
    int out = 0;
    for (int j = 0; j < D; ++j) out = out * Q + ((Q - c[j]) % Q);
    return out;
}

static inline double K_b1(const uint8_t a[D], const uint8_t b[D]) {
    double p = 1.0, s = 0.0;
    for (int j = 0; j < D; ++j) {
        int off = static_cast<int>(a[j]) - static_cast<int>(b[j]) + 6;
        p *= H0_TAB[off];
        s += R_TAB[off];
    }
    return p * s;
}

static void fft8_float(float* __restrict__ re, float* __restrict__ im, int sign) {
    float wr[Q][Q], wi[Q][Q];
    for (int k = 0; k < Q; ++k)
        for (int x = 0; x < Q; ++x) {
            wr[k][x] = static_cast<float>(WRE[k][x]);
            wi[k][x] = static_cast<float>(sign < 0 ? WIM[k][x] : -WIM[k][x]);
        }
    for (int axis = 0; axis < D; ++axis) {
        const int s = STRIDE[axis];
        const int block = s * Q;
        for (int base = 0; base < N; base += block) {
            for (int off = 0; off < s; ++off) {
                int i0 = base + off;
                float xr[Q], xi[Q];
                for (int x = 0; x < Q; ++x) {
                    int idx = i0 + x * s;
                    xr[x] = re[idx];
                    xi[x] = im[idx];
                }
                float sr1 = xr[1] + xr[6], dr1 = xr[1] - xr[6];
                float si1 = xi[1] + xi[6], di1 = xi[1] - xi[6];
                float sr2 = xr[2] + xr[5], dr2 = xr[2] - xr[5];
                float si2 = xi[2] + xi[5], di2 = xi[2] - xi[5];
                float sr3 = xr[3] + xr[4], dr3 = xr[3] - xr[4];
                float si3 = xi[3] + xi[4], di3 = xi[3] - xi[4];
                re[i0] = xr[0] + sr1 + sr2 + sr3;
                im[i0] = xi[0] + si1 + si2 + si3;
                for (int k = 1; k <= 3; ++k) {
                    float c1 = wr[k][1], s1 = wi[k][1];
                    float c2 = wr[k][2], s2 = wi[k][2];
                    float c3 = wr[k][3], s3 = wi[k][3];
                    float er = xr[0] + c1 * sr1 + c2 * sr2 + c3 * sr3;
                    float ei = xi[0] + c1 * si1 + c2 * si2 + c3 * si3;
                    float or_ = -(s1 * di1 + s2 * di2 + s3 * di3);
                    float oi_ =  (s1 * dr1 + s2 * dr2 + s3 * dr3);
                    int idx_p = i0 + k * s;
                    int idx_m = i0 + (Q - k) * s;
                    re[idx_p] = er + or_;
                    im[idx_p] = ei + oi_;
                    re[idx_m] = er - or_;
                    im[idx_m] = ei - oi_;
                }
            }
        }
    }
}

static void fft8_double(double* __restrict__ re, double* __restrict__ im, int sign) {
    double sgn = (sign < 0 ? 1.0 : -1.0);
    for (int axis = 0; axis < D; ++axis) {
        const int s = STRIDE[axis];
        const int block = s * Q;
        for (int base = 0; base < N; base += block) {
            for (int off = 0; off < s; ++off) {
                int i0 = base + off;
                double xr[Q], xi[Q];
                for (int x = 0; x < Q; ++x) {
                    int idx = i0 + x * s;
                    xr[x] = re[idx];
                    xi[x] = im[idx];
                }
                double sr1 = xr[1] + xr[6], dr1 = xr[1] - xr[6];
                double si1 = xi[1] + xi[6], di1 = xi[1] - xi[6];
                double sr2 = xr[2] + xr[5], dr2 = xr[2] - xr[5];
                double si2 = xi[2] + xi[5], di2 = xi[2] - xi[5];
                double sr3 = xr[3] + xr[4], dr3 = xr[3] - xr[4];
                double si3 = xi[3] + xi[4], di3 = xi[3] - xi[4];
                re[i0] = xr[0] + sr1 + sr2 + sr3;
                im[i0] = xi[0] + si1 + si2 + si3;
                for (int k = 1; k <= 3; ++k) {
                    double c1 = WRE[k][1], s1 = sgn * WIM[k][1];
                    double c2 = WRE[k][2], s2 = sgn * WIM[k][2];
                    double c3 = WRE[k][3], s3 = sgn * WIM[k][3];
                    double er = xr[0] + c1 * sr1 + c2 * sr2 + c3 * sr3;
                    double ei = xi[0] + c1 * si1 + c2 * si2 + c3 * si3;
                    double or_ = -(s1 * di1 + s2 * di2 + s3 * di3);
                    double oi_ =  (s1 * dr1 + s2 * dr2 + s3 * dr3);
                    int idx_p = i0 + k * s;
                    int idx_m = i0 + (Q - k) * s;
                    re[idx_p] = er + or_;
                    im[idx_p] = ei + oi_;
                    re[idx_m] = er - or_;
                    im[idx_m] = ei - oi_;
                }
            }
        }
    }
}

struct Metrics {
    int M = 0;
    double max_hat = 0.0;
    int max_mode = 0;
    double L4 = 0.0;
    double b_shares[D + 1] = {};
    double b1_25 = 0.0, b1_16 = 0.0;
    double S_b1 = 0.0;
    double parseval_err = 0.0;
    int n_gt50 = 0, n_gt40 = 0, n_gt30 = 0;
};

struct TrackedMode {
    uint8_t chi[D];
    int idx;
    double re, im;
};

struct VertexDelta {
    uint8_t c[D];
    int sgn; // +1 added, -1 removed
};

static std::vector<float> g_re, g_im, g_phi_b1, g_phi_pk;
static std::vector<double> g_dre, g_dim;

struct State {
    std::vector<uint8_t> cov, inI;
    std::vector<int32_t> pos;
    std::vector<int> pts;
    std::vector<std::array<uint8_t, D>> cpts;
    std::vector<TrackedMode> modes;
    std::vector<VertexDelta> vdeltas;
    double S_b1_cur = 0.0;
    int M = 0;

    State() : cov(N, 0), inI(N, 0), pos(N, -1) {}

    void reset(const std::vector<std::array<uint8_t, D>>& init_pts) {
        std::fill(cov.begin(), cov.end(), 0);
        std::fill(inI.begin(), inI.end(), 0);
        std::fill(pos.begin(), pos.end(), -1);
        pts.clear(); cpts.clear(); vdeltas.clear();
        M = 0;
        for (const auto& c : init_pts) {
            int idx = encode_c(c.data());
            if (inI[idx] || cov[idx] != 0) {
                std::fprintf(stderr, "ERROR: invalid input vertex idx=%d\n", idx);
                std::exit(2);
            }
            add_vertex(idx, c.data());
        }
    }

    inline void update_cov(const uint8_t c[D], int delta) {
        int b0[3], b1[3], b2[3], b3[3], b4[3], b5[3], b6[3], b7[3];
        for (int t = 0; t < 3; ++t) {
            int dd = t - 1;
            b0[t] = ((c[0] + dd + Q) % Q) * STRIDE[0];
            b1[t] = ((c[1] + dd + Q) % Q) * STRIDE[1];
            b2[t] = ((c[2] + dd + Q) % Q) * STRIDE[2];
            b3[t] = ((c[3] + dd + Q) % Q) * STRIDE[3];
            b4[t] = ((c[4] + dd + Q) % Q) * STRIDE[4];
            b5[t] = ((c[5] + dd + Q) % Q) * STRIDE[5];
            b6[t] = ((c[6] + dd + Q) % Q) * STRIDE[6];
            b7[t] = ((c[7] + dd + Q) % Q);
        }
        for (int i0 = 0; i0 < 3; ++i0) { int o0 = b0[i0];
        for (int i1 = 0; i1 < 3; ++i1) { int o1 = o0 + b1[i1];
        for (int i2 = 0; i2 < 3; ++i2) { int o2 = o1 + b2[i2];
        for (int i3 = 0; i3 < 3; ++i3) { int o3 = o2 + b3[i3];
        for (int i4 = 0; i4 < 3; ++i4) { int o4 = o3 + b4[i4];
        for (int i5 = 0; i5 < 3; ++i5) { int o5 = o4 + b5[i5];
        for (int i6 = 0; i6 < 3; ++i6) { int o6 = o5 + b6[i6];
            cov[o6 + b7[0]] = static_cast<uint8_t>(cov[o6 + b7[0]] + delta);
            cov[o6 + b7[1]] = static_cast<uint8_t>(cov[o6 + b7[1]] + delta);
            cov[o6 + b7[2]] = static_cast<uint8_t>(cov[o6 + b7[2]] + delta);
        }}}}}}}
    }

    inline void add_vertex(int idx, const uint8_t c[D]) {
        inI[idx] = 1;
        pos[idx] = M;
        pts.push_back(idx);
        std::array<uint8_t, D> arr;
        std::memcpy(arr.data(), c, D);
        cpts.push_back(arr);
        ++M;
        update_cov(c, +1);
    }

    inline void remove_at(int p) {
        int idx = pts[p];
        uint8_t c[D];
        std::memcpy(c, cpts[p].data(), D);
        update_cov(c, -1);
        inI[idx] = 0;
        pos[idx] = -1;
        int last = M - 1;
        if (p != last) {
            pts[p] = pts[last];
            cpts[p] = cpts[last];
            pos[pts[p]] = p;
        }
        pts.pop_back();
        cpts.pop_back();
        --M;
    }

    void get_private_neighbors(const uint8_t c[D], std::vector<int>& out) const {
        out.clear();
        int u_idx = encode_c(c);
        int b0[3], b1[3], b2[3], b3[3], b4[3], b5[3], b6[3], b7[3];
        for (int t = 0; t < 3; ++t) {
            int dd = t - 1;
            b0[t] = ((c[0] + dd + Q) % Q) * STRIDE[0];
            b1[t] = ((c[1] + dd + Q) % Q) * STRIDE[1];
            b2[t] = ((c[2] + dd + Q) % Q) * STRIDE[2];
            b3[t] = ((c[3] + dd + Q) % Q) * STRIDE[3];
            b4[t] = ((c[4] + dd + Q) % Q) * STRIDE[4];
            b5[t] = ((c[5] + dd + Q) % Q) * STRIDE[5];
            b6[t] = ((c[6] + dd + Q) % Q) * STRIDE[6];
            b7[t] = ((c[7] + dd + Q) % Q);
        }
        for (int i0 = 0; i0 < 3; ++i0) { int o0 = b0[i0];
        for (int i1 = 0; i1 < 3; ++i1) { int o1 = o0 + b1[i1];
        for (int i2 = 0; i2 < 3; ++i2) { int o2 = o1 + b2[i2];
        for (int i3 = 0; i3 < 3; ++i3) { int o3 = o2 + b3[i3];
        for (int i4 = 0; i4 < 3; ++i4) { int o4 = o3 + b4[i4];
        for (int i5 = 0; i5 < 3; ++i5) { int o5 = o4 + b5[i5];
        for (int i6 = 0; i6 < 3; ++i6) { int o6 = o5 + b6[i6];
            int k0 = o6 + b7[0]; if (cov[k0] == 1 && k0 != u_idx) out.push_back(k0);
            int k1 = o6 + b7[1]; if (cov[k1] == 1 && k1 != u_idx) out.push_back(k1);
            int k2 = o6 + b7[2]; if (cov[k2] == 1 && k2 != u_idx) out.push_back(k2);
        }}}}}}}
    }

    inline double exact_phi_b1(int idx, const uint8_t c[D]) const {
        double val = static_cast<double>(g_phi_b1[idx]);
        for (const auto& vd : vdeltas) val += vd.sgn * K_b1(c, vd.c);
        return val;
    }

    inline double exact_delta_Sb1_swap(int u_idx, const uint8_t uc[D], int v_idx, const uint8_t vc[D]) const {
        double pu = exact_phi_b1(u_idx, uc);
        double pv = exact_phi_b1(v_idx, vc);
        double kuv = K_b1(uc, vc);
        return 2.0 * (pv - pu + 1250000.0 - kuv);
    }

    bool verify_exact() const {
        for (int i = 0; i < M; ++i) {
            int idx = pts[i];
            if (!inI[idx] || cov[idx] != 1) return false;
        }
        return true;
    }

    Metrics refresh_fft(int K_modes, bool build_phi_b1, bool build_phi_pk, double pk_beta) {
        std::fill(g_re.begin(), g_re.end(), 0.0f);
        std::fill(g_im.begin(), g_im.end(), 0.0f);
        for (int i = 0; i < M; ++i) g_re[pts[i]] = 1.0f;
        fft8_float(g_re.data(), g_im.data(), -1);

        Metrics mt;
        mt.M = M;
        const double invM = 1.0 / static_cast<double>(M);
        const double invM2 = invM * invM;
        double sum2 = 0.0, sum4 = 0.0;
        double bsum[D + 1] = {};
        double s_b1 = 0.0;

        struct Cand { double m2; int idx; };
        std::vector<Cand> top;
        top.reserve(K_modes * 4);
        double max_m2 = 0.0;
        int max_idx = 0;
        int n50 = 0, n40 = 0, n30 = 0;

        for (int idx = 1; idx < N; ++idx) {
            double fr = g_re[idx], fi = g_im[idx];
            double f2 = fr * fr + fi * fi;
            double m2 = f2 * invM2;
            sum2 += m2;
            sum4 += m2 * m2;
            uint8_t b = B34_ARR[idx];
            bsum[b] += m2;
            if (b == 1) s_b1 += f2;
            if (m2 > max_m2) { max_m2 = m2; max_idx = idx; }
            if (m2 >= 0.25) ++n50;
            if (m2 >= 0.16) ++n40;
            if (m2 >= 0.09) ++n30;
            if (m2 >= 0.04 && idx < neg_mode_idx(idx)) top.push_back({m2, idx});
        }
        if (static_cast<int>(top.size()) < K_modes) {
            top.clear();
            for (int idx = 1; idx < N; ++idx) {
                if (idx >= neg_mode_idx(idx)) continue;
                double fr = g_re[idx], fi = g_im[idx];
                double m2 = (fr * fr + fi * fi) * invM2;
                if (m2 >= 0.01) top.push_back({m2, idx});
            }
        }
        std::sort(top.begin(), top.end(), [](const Cand& a, const Cand& b) { return a.m2 > b.m2; });
        if (static_cast<int>(top.size()) > K_modes) top.resize(K_modes);

        modes.clear();
        modes.reserve(top.size());
        for (const auto& cnd : top) {
            TrackedMode tm;
            tm.idx = cnd.idx;
            decode_idx(cnd.idx, tm.chi);
            tm.re = g_re[cnd.idx];
            tm.im = g_im[cnd.idx];
            modes.push_back(tm);
        }

        double np_mass = (static_cast<double>(N) * invM) - 1.0;
        mt.max_hat = std::sqrt(max_m2);
        mt.max_mode = max_idx;
        mt.L4 = sum4;
        for (int b = 0; b <= D; ++b) mt.b_shares[b] = bsum[b] / np_mass;
        mt.S_b1 = s_b1;
        mt.parseval_err = std::fabs((sum2 + 1.0) - static_cast<double>(N) * invM);
        mt.n_gt50 = n50; mt.n_gt40 = n40; mt.n_gt30 = n30;
        S_b1_cur = s_b1;
        vdeltas.clear();

        if (build_phi_pk) {
            if (g_phi_pk.size() != N) g_phi_pk.resize(N);
            std::vector<float> tmp_im(N, 0.0f);
            std::fill(g_phi_pk.begin(), g_phi_pk.end(), 0.0f);
            for (const auto& tm : modes) {
                double mag = std::hypot(tm.re, tm.im) * invM;
                if (mag < mt.max_hat * 0.65) continue;
                double w = std::exp(pk_beta * (mag - mt.max_hat)) / (mag * M);
                int cidx = neg_mode_idx(tm.idx);
                g_phi_pk[tm.idx] = static_cast<float>(w * tm.re);
                tmp_im[tm.idx]   = static_cast<float>(w * tm.im);
                g_phi_pk[cidx]   = static_cast<float>(w * tm.re);
                tmp_im[cidx]     = static_cast<float>(-w * tm.im);
            }
            fft8_float(g_phi_pk.data(), tmp_im.data(), +1);
        }

        if (build_phi_b1) {
            if (g_phi_b1.size() != N) g_phi_b1.resize(N);
            for (int idx = 0; idx < N; ++idx) {
                if (B34_ARR[idx] == 1) g_phi_b1[idx] = g_re[idx];
                else { g_phi_b1[idx] = 0.0f; g_im[idx] = 0.0f; }
            }
            fft8_float(g_phi_b1.data(), g_im.data(), +1);
        }
        return mt;
    }

    Metrics exact_double_metrics() const {
        if (g_dre.size() != N) { g_dre.resize(N); g_dim.resize(N); }
        std::fill(g_dre.begin(), g_dre.end(), 0.0);
        std::fill(g_dim.begin(), g_dim.end(), 0.0);
        for (int i = 0; i < M; ++i) g_dre[pts[i]] = 1.0;
        fft8_double(g_dre.data(), g_dim.data(), -1);

        Metrics mt;
        mt.M = M;
        const double invM = 1.0 / static_cast<double>(M);
        const double invM2 = invM * invM;
        double sum2 = 0.0, sum4 = 0.0;
        double bsum[D + 1] = {};
        double s_b1 = 0.0, s_b1_25 = 0.0, s_b1_16 = 0.0;
        double max_m2 = 0.0;
        int max_idx = 0, n50 = 0, n40 = 0, n30 = 0;

        for (int idx = 1; idx < N; ++idx) {
            double fr = g_dre[idx], fi = g_dim[idx];
            double f2 = fr * fr + fi * fi;
            double m2 = f2 * invM2;
            sum2 += m2;
            sum4 += m2 * m2;
            uint8_t b = B34_ARR[idx];
            bsum[b] += m2;
            if (b == 1) s_b1 += f2;
            int t = idx, c25 = 0, c16 = 0;
            for (int j = D - 1; j >= 0; --j) {
                int c = t % Q; t /= Q;
                c25 += IS25[c]; c16 += IS16[c];
            }
            if (c25 == 1) s_b1_25 += m2;
            if (c16 == 1) s_b1_16 += m2;
            if (m2 > max_m2) { max_m2 = m2; max_idx = idx; }
            if (m2 >= 0.25) ++n50;
            if (m2 >= 0.16) ++n40;
            if (m2 >= 0.09) ++n30;
        }
        double np_mass = (static_cast<double>(N) * invM) - 1.0;
        mt.max_hat = std::sqrt(max_m2);
        mt.max_mode = max_idx;
        mt.L4 = sum4;
        for (int b = 0; b <= D; ++b) mt.b_shares[b] = bsum[b] / np_mass;
        mt.b1_25 = s_b1_25 / np_mass;
        mt.b1_16 = s_b1_16 / np_mass;
        mt.S_b1 = s_b1;
        mt.parseval_err = std::fabs((sum2 + 1.0) - static_cast<double>(N) * invM);
        mt.n_gt50 = n50; mt.n_gt40 = n40; mt.n_gt30 = n30;
        return mt;
    }

    inline void mode_delta_swap(const uint8_t u[D], const uint8_t v[D],
                                double& out_max, double& out_lse, double& out_sum4, double beta) const {
        double max_m = 0.0, s4 = 0.0;
        const double invM = 1.0 / static_cast<double>(M);
        const double invM2 = invM * invM;
        const size_t K = modes.size();
        thread_local std::vector<double> mags;
        if (mags.size() < K) mags.resize(K);
        for (size_t i = 0; i < K; ++i) {
            const auto& tm = modes[i];
            int du = 0, dv = 0;
            for (int j = 0; j < D; ++j) {
                du += tm.chi[j] * u[j];
                dv += tm.chi[j] * v[j];
            }
            du %= Q; dv %= Q;
            double nr = tm.re + (COS7[dv] - COS7[du]);
            double ni = tm.im - (SIN7[dv] - SIN7[du]);
            double m2 = (nr * nr + ni * ni) * invM2;
            double m = std::sqrt(m2);
            mags[i] = m;
            if (m > max_m) max_m = m;
            s4 += m2 * m2;
        }
        double es = 0.0;
        for (size_t i = 0; i < K; ++i) {
            double df = beta * (mags[i] - max_m);
            if (df > -30.0) es += std::exp(df);
        }
        out_max = max_m;
        out_lse = max_m + std::log(es) / beta;
        out_sum4 = s4;
    }

    inline void mode_cur_stats(double& out_max, double& out_lse, double& out_sum4, double beta) const {
        double max_m = 0.0, s4 = 0.0;
        const double invM = 1.0 / static_cast<double>(M);
        const double invM2 = invM * invM;
        const size_t K = modes.size();
        thread_local std::vector<double> mags;
        if (mags.size() < K) mags.resize(K);
        for (size_t i = 0; i < K; ++i) {
            const auto& tm = modes[i];
            double m2 = (tm.re * tm.re + tm.im * tm.im) * invM2;
            double m = std::sqrt(m2);
            mags[i] = m;
            if (m > max_m) max_m = m;
            s4 += m2 * m2;
        }
        double es = 0.0;
        for (size_t i = 0; i < K; ++i) {
            double df = beta * (mags[i] - max_m);
            if (df > -30.0) es += std::exp(df);
        }
        out_max = max_m;
        out_lse = max_m + std::log(es) / beta;
        out_sum4 = s4;
    }

    inline void mode_apply_swap(const uint8_t u[D], const uint8_t v[D]) {
        for (auto& tm : modes) {
            int du = 0, dv = 0;
            for (int j = 0; j < D; ++j) { du += tm.chi[j] * u[j]; dv += tm.chi[j] * v[j]; }
            du %= Q; dv %= Q;
            tm.re += (COS7[dv] - COS7[du]);
            tm.im -= (SIN7[dv] - SIN7[du]);
        }
    }
};

static std::vector<std::array<uint8_t, D>> load_txt(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) { std::fprintf(stderr, "Cannot open %s\n", path.c_str()); std::exit(2); }
    std::vector<std::array<uint8_t, D>> pts;
    std::string line;
    while (std::getline(ifs, line)) {
        size_t s = line.find_first_not_of(" \t\r\n");
        if (s == std::string::npos || line[s] == '#') continue;
        std::istringstream iss(line);
        std::array<uint8_t, D> c{};
        for (int j = 0; j < D; ++j) {
            int v;
            if (!(iss >> v) || v < 0 || v >= Q) {
                std::fprintf(stderr, "Bad line in %s\n", path.c_str()); std::exit(2);
            }
            c[j] = static_cast<uint8_t>(v);
        }
        pts.push_back(c);
    }
    return pts;
}

static void save_txt(const std::string& path, const std::vector<std::array<uint8_t, D>>& pts,
                     const std::string& header) {
    std::ofstream ofs(path);
    ofs << "# " << header << "\n";
    for (const auto& c : pts) {
        for (int j = 0; j < D; ++j) { if (j) ofs << ' '; ofs << static_cast<int>(c[j]); }
        ofs << '\n';
    }
}

static void print_metrics_line(const char* tag, const Metrics& mt) {
    uint8_t mc[D];
    decode_idx(mt.max_mode, mc);
    std::printf("[%s] M=%d max=%.6f mode=(%d,%d,%d,%d,%d,%d,%d,%d) L4=%.4f | b0=%.5f b1=%.5f b2=%.5f b3=%.5f | b1_25=%.5f b1_16=%.5f | n50=%d n40=%d n30=%d | perr=%.2e\n",
                tag, mt.M, mt.max_hat, mc[0], mc[1], mc[2], mc[3], mc[4], mc[5], mc[6], mc[7],
                mt.L4, mt.b_shares[0], mt.b_shares[1], mt.b_shares[2], mt.b_shares[3],
                mt.b1_25, mt.b1_16, mt.n_gt50, mt.n_gt40, mt.n_gt30, mt.parseval_err);
    std::fflush(stdout);
}

static std::vector<std::array<uint8_t, D>> twist_product_3x5(
    const std::vector<std::array<uint8_t, D>>& pts,
    uint64_t seed, bool flip_signs, bool perm_coords, bool shift_fibers) {
    std::mt19937_64 rng(seed);
    std::vector<int> base_key(pts.size()), uniq;
    for (size_t i = 0; i < pts.size(); ++i) {
        int k = pts[i][5] * 49 + pts[i][6] * 7 + pts[i][7];
        base_key[i] = k;
        uniq.push_back(k);
    }
    std::sort(uniq.begin(), uniq.end());
    uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
    std::vector<std::array<int, 5>> perms(uniq.size()), signs(uniq.size()), shifts(uniq.size());
    for (size_t g = 0; g < uniq.size(); ++g) {
        perms[g] = {0, 1, 2, 3, 4};
        if (perm_coords && g > 0) std::shuffle(perms[g].begin(), perms[g].end(), rng);
        for (int j = 0; j < 5; ++j) {
            signs[g][j] = (flip_signs && g > 0 && (rng() & 1)) ? -1 : 1;
            shifts[g][j] = (shift_fibers && g > 0) ? static_cast<int>(rng() % Q) : 0;
        }
    }
    std::vector<std::array<uint8_t, D>> out = pts;
    for (size_t i = 0; i < out.size(); ++i) {
        size_t g = static_cast<size_t>(std::lower_bound(uniq.begin(), uniq.end(), base_key[i]) - uniq.begin());
        uint8_t tmp[5];
        for (int j = 0; j < 5; ++j) tmp[j] = out[i][j];
        for (int j = 0; j < 5; ++j) {
            int v = tmp[perms[g][j]];
            v = ((signs[g][j] * v + shifts[g][j]) % Q + Q) % Q;
            out[i][j] = static_cast<uint8_t>(v);
        }
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fprintf(stderr, "Usage: %s <in.txt> <out.txt> <min_max|min_b1|joint|twist> <rounds> [opts...]\n", argv[0]);
        return 1;
    }
    std::string in_path = argv[1], out_path = argv[2], mode = argv[3];
    int rounds = std::atoi(argv[4]);

    uint64_t seed = 42;
    double w_max = 0.0, w_b1 = 0.0, w_l4 = 0.0;
    double T0 = 0.002, T1 = 0.00005;
    int K_modes = 384;
    double beta = 45.0;
    int batch_max = 80;
    int drop_to = 0;
    int greedy_only = 0;
    int twist_flag = 0;
    int teleport_k = 0; // non-local k-swap via free vertices when slack exists (cov==0)
    int ref_every = 1;
    double log_every = 0.0;
    int scan_all_movable = 1;
    int pnb_sample = 64;

    if (mode == "min_max") { w_max = 1.0; }
    else if (mode == "min_b1") { w_b1 = 1.0; }
    else if (mode == "joint") { w_max = 1.0; w_b1 = 4.0; }

    for (int i = 5; i < argc; ++i) {
        std::string s = argv[i];
        auto eq = s.find('=');
        if (eq == std::string::npos) continue;
        std::string k = s.substr(0, eq), v = s.substr(eq + 1);
        if (k == "seed") seed = std::stoull(v);
        else if (k == "w_max") w_max = std::stod(v);
        else if (k == "w_b1") w_b1 = std::stod(v);
        else if (k == "w_l4") w_l4 = std::stod(v);
        else if (k == "T0") T0 = std::stod(v);
        else if (k == "T1") T1 = std::stod(v);
        else if (k == "K") K_modes = std::stoi(v);
        else if (k == "beta") beta = std::stod(v);
        else if (k == "batch") batch_max = std::stoi(v);
        else if (k == "drop_to") drop_to = std::stoi(v);
        else if (k == "greedy") greedy_only = std::stoi(v);
        else if (k == "twist") twist_flag = std::stoi(v);
        else if (k == "teleport") teleport_k = std::stoi(v);
        else if (k == "scan") scan_all_movable = std::stoi(v);
        else if (k == "pnb_sample") pnb_sample = std::stoi(v);
        (void)ref_every; (void)log_every;
    }

    init_tables();
    g_re.resize(N); g_im.resize(N);

    auto init_pts = load_txt(in_path);
    if (twist_flag == 1) init_pts = twist_product_3x5(init_pts, seed, true, true, true);
    else if (twist_flag == 2) init_pts = twist_product_3x5(init_pts, seed, false, false, true);
    else if (twist_flag == 3) init_pts = twist_product_3x5(init_pts, seed, true, false, false);
    else if (twist_flag == 4) init_pts = twist_product_3x5(init_pts, seed, false, true, false);

    State st;
    st.reset(init_pts);
    if (!st.verify_exact()) return 2;

    if (mode == "twist") {
        Metrics mt = st.exact_double_metrics();
        print_metrics_line("TWIST", mt);
        save_txt(out_path, st.cpts, "twisted d=8 witness");
        return 0;
    }

    bool need_b1 = (w_b1 != 0.0);
    bool need_pk = (w_max != 0.0);

    Metrics mt0 = st.refresh_fft(K_modes, need_b1, need_pk, beta);
    print_metrics_line("INIT", mt0);

    // Smart drop: drop highest-gradient vertices down to drop_to (for M >= 12000 slack!)
    if (drop_to > 0 && drop_to < st.M) {
        std::vector<std::pair<double, int>> sc;
        sc.reserve(st.M);
        double np_denom0 = static_cast<double>(st.M) * (static_cast<double>(N) - static_cast<double>(st.M));
        for (int p = 0; p < st.M; ++p) {
            int idx = st.pts[p];
            double g = 0.0;
            if (need_pk) g += w_max * static_cast<double>(g_phi_pk[idx]);
            if (need_b1) g += w_b1 * static_cast<double>(g_phi_b1[idx]) / np_denom0;
            sc.push_back({g, idx});
        }
        std::sort(sc.begin(), sc.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        int need_drop = st.M - drop_to;
        for (int i = 0; i < need_drop; ++i) {
            int p = st.pos[sc[i].second];
            if (p >= 0) st.remove_at(p);
        }
        mt0 = st.refresh_fft(K_modes, need_b1, need_pk, beta);
        print_metrics_line("AFTER_DROP", mt0);
    }

    auto score_fn = [&](double max_m, double lse_m, double sum4, double b1_val) {
        double m_term = (w_max != 0.0) ? w_max * (0.75 * lse_m + 0.25 * max_m) : 0.0;
        double b_term = (w_b1 != 0.0) ? w_b1 * b1_val : 0.0;
        double l_term = (w_l4 != 0.0) ? w_l4 * sum4 : 0.0;
        return m_term + b_term + l_term;
    };

    double best_obj = score_fn(mt0.max_hat, mt0.max_hat, mt0.L4, mt0.b_shares[1]);
    double best_max = mt0.max_hat, best_b1 = mt0.b_shares[1];
    std::vector<std::array<uint8_t, D>> best_pts = st.cpts;
    {
        std::ostringstream hdr;
        hdr << "r2_p4_w13 INIT mode=" << mode << " M=" << mt0.M << " max=" << std::fixed << std::setprecision(6) << mt0.max_hat
            << " b1_34=" << mt0.b_shares[1] << " L4=" << std::setprecision(4) << mt0.L4;
        save_txt(out_path, best_pts, hdr.str());
    }

    std::mt19937_64 rng(seed ^ 0x9e3779b97f4a7c15ULL);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<int> pnb;
    pnb.reserve(256);
    std::vector<int> free_list;
    free_list.reserve(4096);
    std::vector<uint8_t> dead_u;

    auto t_start = std::chrono::steady_clock::now();

    for (int r = 0; r < rounds; ++r) {
        double frac = (rounds <= 1) ? 1.0 : static_cast<double>(r) / static_cast<double>(rounds - 1);
        double T = greedy_only ? 0.0 : (T0 * std::pow(T1 / T0, frac));
        double np_denom = static_cast<double>(st.M) * (static_cast<double>(N) - static_cast<double>(st.M));

        // 1. Optional non-local teleport swaps using cov==0 free vertices (when drop_to created slack)
        int tele_acc = 0;
        if (teleport_k > 0) {
            free_list.clear();
            for (int idx = 0; idx < N; ++idx) {
                if (st.cov[idx] == 0) free_list.push_back(idx);
            }
            if (!free_list.empty()) {
                // Score free vertices by lowest gradient, score I vertices by highest gradient
                std::vector<std::pair<double, int>> fsc;
                fsc.reserve(free_list.size());
                for (int fidx : free_list) {
                    double g = 0.0;
                    if (need_pk) g += w_max * static_cast<double>(g_phi_pk[fidx]);
                    if (need_b1) g += w_b1 * static_cast<double>(g_phi_b1[fidx]) / np_denom;
                    fsc.push_back({g, fidx});
                }
                std::sort(fsc.begin(), fsc.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                if (fsc.size() > 600) fsc.resize(600);

                std::vector<std::pair<double, int>> usc;
                usc.reserve(st.M);
                for (int p = 0; p < st.M; ++p) {
                    int idx = st.pts[p];
                    double g = 0.0;
                    if (need_pk) g += w_max * static_cast<double>(g_phi_pk[idx]);
                    if (need_b1) g += w_b1 * static_cast<double>(g_phi_b1[idx]) / np_denom;
                    usc.push_back({g, idx});
                }
                std::sort(usc.begin(), usc.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
                if (usc.size() > 600) usc.resize(600);

                double cur_max, cur_lse, cur_s4;
                st.mode_cur_stats(cur_max, cur_lse, cur_s4, beta);
                double cur_b1 = need_b1 ? (st.S_b1_cur / np_denom) : 0.0;
                double cur_obj = score_fn(cur_max, cur_lse, cur_s4, cur_b1);

                for (int tk = 0; tk < teleport_k && tele_acc < batch_max; ++tk) {
                    int u_idx = usc[rng() % std::min<size_t>(usc.size(), 120)].second;
                    int p = st.pos[u_idx];
                    if (p < 0) continue;
                    int v_idx = fsc[rng() % std::min<size_t>(fsc.size(), 120)].second;
                    if (st.cov[v_idx] != 0) continue;
                    uint8_t uc[D], vc[D];
                    std::memcpy(uc, st.cpts[p].data(), D);
                    decode_idx(v_idx, vc);

                    double n_max = cur_max, n_lse = cur_lse, n_s4 = cur_s4;
                    if (need_pk || w_l4 != 0.0) st.mode_delta_swap(uc, vc, n_max, n_lse, n_s4, beta);
                    double dSb1 = 0.0, n_b1 = cur_b1;
                    if (need_b1) {
                        dSb1 = st.exact_delta_Sb1_swap(u_idx, uc, v_idx, vc);
                        n_b1 = (st.S_b1_cur + dSb1) / np_denom;
                    }
                    double n_obj = score_fn(n_max, n_lse, n_s4, n_b1);
                    double dobj = n_obj - cur_obj;
                    if (dobj <= 0.0 || (T > 0.0 && U(rng) < std::exp(-dobj / T))) {
                        st.remove_at(p);
                        st.add_vertex(v_idx, vc);
                        if (need_pk || w_l4 != 0.0) st.mode_apply_swap(uc, vc);
                        if (need_b1) {
                            VertexDelta vd1, vd2;
                            std::memcpy(vd1.c, uc, D); vd1.sgn = -1;
                            std::memcpy(vd2.c, vc, D); vd2.sgn = +1;
                            st.vdeltas.push_back(vd1);
                            st.vdeltas.push_back(vd2);
                            st.S_b1_cur += dSb1;
                        }
                        cur_max = n_max; cur_lse = n_lse; cur_s4 = n_s4; cur_b1 = n_b1; cur_obj = n_obj;
                        ++tele_acc;
                    }
                }
            }
        }

        // 2. Local 1<->1 swaps ranked by gradient (skipping dead vertices with no private neighbors!)
        std::vector<std::pair<double, int>> scored;
        scored.reserve(st.M);
        for (int p = 0; p < st.M; ++p) {
            int idx = st.pts[p];
            double g = 0.0;
            if (need_pk) g += w_max * static_cast<double>(g_phi_pk[idx]);
            if (need_b1) g += w_b1 * static_cast<double>(g_phi_b1[idx]) / np_denom;
            scored.push_back({g, idx});
        }
        std::sort(scored.begin(), scored.end(), [](const auto& a, const auto& b) { return a.first > b.first; });

        // Optionally collect up to 4000 hot/random vertices; shuffle tail for diversity
        int pool_n = scan_all_movable ? st.M : std::min(st.M, 3000);
        int hot_n = std::min(pool_n, 1500);
        if (pool_n > hot_n) std::shuffle(scored.begin() + hot_n, scored.end(), rng);

        double cur_max, cur_lse, cur_s4;
        st.mode_cur_stats(cur_max, cur_lse, cur_s4, beta);
        double cur_b1 = need_b1 ? (st.S_b1_cur / np_denom) : 0.0;
        double cur_obj = score_fn(cur_max, cur_lse, cur_s4, cur_b1);

        int acc = 0, tried = 0, visited = 0;
        for (int si = 0; si < pool_n && acc < batch_max; ++si) {
            int u_idx = scored[si].second;
            int p = st.pos[u_idx];
            if (p < 0) continue;
            uint8_t uc[D];
            std::memcpy(uc, st.cpts[p].data(), D);
            ++visited;
            st.get_private_neighbors(uc, pnb);
            if (pnb.empty()) continue;

            // Pick best candidate private neighbor by gradient (sample if huge)
            int v_idx = pnb[0];
            double best_vg = 1e100;
            int checks = std::min<int>(static_cast<int>(pnb.size()), pnb_sample);
            for (int c_i = 0; c_i < checks; ++c_i) {
                int cand = (checks == static_cast<int>(pnb.size())) ? pnb[c_i] : pnb[rng() % pnb.size()];
                double vg = 0.0;
                if (need_pk) vg += w_max * static_cast<double>(g_phi_pk[cand]);
                if (need_b1) vg += w_b1 * static_cast<double>(g_phi_b1[cand]) / np_denom;
                if (vg < best_vg) { best_vg = vg; v_idx = cand; }
            }
            // With 20% probability during SA, pick a random private neighbor to escape local minima
            if (T > 0.0 && pnb.size() > 1 && U(rng) < 0.20) {
                v_idx = pnb[rng() % pnb.size()];
            }
            uint8_t vc[D];
            decode_idx(v_idx, vc);
            ++tried;

            double n_max = cur_max, n_lse = cur_lse, n_s4 = cur_s4;
            if (need_pk || w_l4 != 0.0) st.mode_delta_swap(uc, vc, n_max, n_lse, n_s4, beta);
            double dSb1 = 0.0, n_b1 = cur_b1;
            if (need_b1) {
                dSb1 = st.exact_delta_Sb1_swap(u_idx, uc, v_idx, vc);
                n_b1 = (st.S_b1_cur + dSb1) / np_denom;
            }
            double n_obj = score_fn(n_max, n_lse, n_s4, n_b1);
            double dobj = n_obj - cur_obj;
            if (dobj <= 0.0 || (T > 0.0 && U(rng) < std::exp(-dobj / T))) {
                st.remove_at(p);
                st.add_vertex(v_idx, vc);
                if (need_pk || w_l4 != 0.0) st.mode_apply_swap(uc, vc);
                if (need_b1) {
                    VertexDelta vd1, vd2;
                    std::memcpy(vd1.c, uc, D); vd1.sgn = -1;
                    std::memcpy(vd2.c, vc, D); vd2.sgn = +1;
                    st.vdeltas.push_back(vd1);
                    st.vdeltas.push_back(vd2);
                    st.S_b1_cur += dSb1;
                }
                cur_max = n_max; cur_lse = n_lse; cur_s4 = n_s4; cur_b1 = n_b1; cur_obj = n_obj;
                ++acc;
            }
            if (st.vdeltas.size() > 160) break; // keep exact delta cost fast
        }

        Metrics mt = st.refresh_fft(K_modes, need_b1, need_pk, beta);
        double real_obj = score_fn(mt.max_hat, mt.max_hat, mt.L4, mt.b_shares[1]);
        if (mt.max_hat < best_max) best_max = mt.max_hat;
        if (mt.b_shares[1] < best_b1) best_b1 = mt.b_shares[1];
        if (real_obj < best_obj) {
            best_obj = real_obj;
            best_pts = st.cpts;
            std::ostringstream hdr;
            hdr << "r2_p4_w13 mode=" << mode << " r=" << r << " M=" << mt.M
                << " max=" << std::fixed << std::setprecision(6) << mt.max_hat
                << " b1_34=" << mt.b_shares[1] << " L4=" << std::setprecision(4) << mt.L4;
            save_txt(out_path, best_pts, hdr.str());
        }
        if (r == 0 || (r + 1) % std::max(1, rounds / 12) == 0 || r + 1 == rounds) {
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            std::printf("  r=%3d/%d T=%.2e tele=%2d acc=%3d/%3d (vis=%d, %.1fs) | max=%.6f b1=%.5f b0=%.5f L4=%.4f | best_obj=%.6f\n",
                        r + 1, rounds, T, tele_acc, acc, tried, visited, dt,
                        mt.max_hat, mt.b_shares[1], mt.b_shares[0], mt.L4, best_obj);
            std::fflush(stdout);
        }
        if (greedy_only && acc == 0 && tele_acc == 0) {
            std::printf("  [STOP] Greedy local minimum at round %d\n", r + 1);
            break;
        }
    }

    st.reset(best_pts);
    if (!st.verify_exact()) return 2;
    Metrics mtf = st.exact_double_metrics();
    print_metrics_line("BEST_FINAL", mtf);
    std::ostringstream hdr;
    hdr << "r2_p4_w13 BEST mode=" << mode
        << " M=" << mtf.M << " max=" << std::fixed << std::setprecision(6) << mtf.max_hat
        << " b1_34=" << mtf.b_shares[1] << " L4=" << std::setprecision(4) << mtf.L4;
    save_txt(out_path, best_pts, hdr.str());
    return 0;
}
