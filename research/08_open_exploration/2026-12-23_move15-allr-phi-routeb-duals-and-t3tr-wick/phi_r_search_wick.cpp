// phi_r_search_wick.cpp — 32-core CPU search for max Phi_r(U, j) (r=3, 4) and
// edge-free primal linear codes W <= F_7^n (k=3, 4) using pure uint8_t mod-7 LUT arithmetic.
// Compile: /usr/bin/g++ -O3 -march=native -fopenmp phi_r_search_wick.cpp -o phi_r_search_wick
// Always run with CUDA_VISIBLE_DEVICES="".

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;

struct Constants {
    double beta0, th7, vbar7, W1, W2;
    double wc[7];
    double cos6[7];
    uint8_t add_lut[7][7];
    uint8_t mul_lut[7][7];
    uint8_t is_cube[7];
};

static Constants make_constants() {
    Constants c{};
    c.beta0 = 1.0 / (2.0 * std::cos(PI / 7.0));
    c.th7 = 7.0 * std::cos(PI / 7.0) / (1.0 + std::cos(PI / 7.0));
    c.vbar7 = 7.0 / c.th7;
    c.W1 = (1.0 + 2.0 * c.beta0 * std::cos(2.0 * PI / 7.0)) / c.vbar7;
    c.W2 = (1.0 + 2.0 * c.beta0 * std::cos(4.0 * PI / 7.0)) / c.vbar7;
    c.wc[0] = 1.0;
    c.wc[1] = c.wc[6] = c.W1;
    c.wc[2] = c.wc[5] = c.W2;
    c.wc[3] = c.wc[4] = 0.0;
    for (int x = 0; x < 7; ++x) {
        c.cos6[x] = std::cos(6.0 * PI * x / 7.0);
        c.is_cube[x] = (x == 0 || x == 1 || x == 6) ? 1 : 0;
        for (int y = 0; y < 7; ++y) {
            c.add_lut[x][y] = static_cast<uint8_t>((x + y) % 7);
            c.mul_lut[x][y] = static_cast<uint8_t>((x * y) % 7);
        }
    }
    return c;
}

static inline int pow7(int e) {
    int v = 1;
    for (int i = 0; i < e; ++i) v *= 7;
    return v;
}

// Fast dual evaluation for basis H (r x n) with column 0 = (3, 0, ..., 0).
// Exploit antipodal symmetry: skip nothing or only compute c0 in {0, 1, 2, 3}.
// To make column updates O(N_sub) fast, maintain col_val[k][idx] = (c . col_k) mod 7
// and prefix product? Even simpler: for N = 343 or 2401, direct loop with per-vector
// rest-weight + zero-count is blazing fast (~10us for r=3, ~70us for r=4)!
struct DualState {
    int r, n, N;
    int col0_n; // index range for c0 in {0,1,2,3}: c0=0,1,2,3 => N_half
    std::vector<uint8_t> coeffs; // (N, r) flat
    std::vector<uint8_t> cols;   // (n, r) flat
    std::vector<uint8_t> col_val; // (n, N) flat: dot product of coeffs[idx] with cols[k]
    std::vector<int16_t> zcnt;   // count of cols k>=1 where wc == 0
    std::vector<double> wprod;   // product of wc over cols k>=1 where wc > 0
    std::vector<uint8_t> row_c0; // c0 value per idx
    double num = 0.0, den = 0.0;
    const Constants* C = nullptr;

    void init(int r_, int n_, const Constants& c, std::mt19937_64& rng) {
        r = r_;
        n = n_;
        C = &c;
        // Store only half of antipodal pairs + (0,...,0):
        //   c0 = 0: only half of remaining coords (first nonzero in {1,2,3}) + 0
        //   c0 in {1, 2, 3}: ALL 7^{r-1} combos!
        // Total M = (7^{r-1} + 1)/2 + 3 * 7^{r-1} = (7^r + 1)/2
        int p_sub = pow7(r - 1);
        int M = (pow7(r) + 1) / 2;
        N = M;
        coeffs.assign(M * r, 0);
        row_c0.assign(M, 0);
        int idx = 0;
        std::vector<uint8_t> tmp(r, 0);
        // c0 = 0: idx_sub in 0..(p_sub-1), canonicalize first nonzero in {1,2,3}
        for (int s = 0; s < p_sub; ++s) {
            int t = s;
            bool ok = true;
            for (int d = r - 1; d >= 1; --d) {
                tmp[d] = static_cast<uint8_t>(t % 7);
                t /= 7;
            }
            for (int d = 1; d < r; ++d) {
                if (tmp[d] != 0) {
                    if (tmp[d] > 3) ok = false;
                    break;
                }
            }
            if (!ok) continue;
            coeffs[idx * r + 0] = 0;
            for (int d = 1; d < r; ++d) coeffs[idx * r + d] = tmp[d];
            row_c0[idx] = 0;
            ++idx;
        }
        // c0 in {1, 2, 3}
        for (int c0 = 1; c0 <= 3; ++c0) {
            for (int s = 0; s < p_sub; ++s) {
                int t = s;
                coeffs[idx * r + 0] = static_cast<uint8_t>(c0);
                for (int d = r - 1; d >= 1; --d) {
                    coeffs[idx * r + d] = static_cast<uint8_t>(t % 7);
                    t /= 7;
                }
                row_c0[idx] = static_cast<uint8_t>(c0);
                ++idx;
            }
        }
        N = idx;
        cols.assign(n * r, 0);
        cols[0] = 3; // column 0 = (3, 0, ..., 0)
        std::uniform_int_distribution<int> d7(0, 6);
        for (int k = 1; k < n; ++k) {
            do {
                for (int d = 0; d < r; ++d) cols[k * r + d] = static_cast<uint8_t>(d7(rng));
            } while (is_forbidden_col(&cols[k * r]));
        }
        rebuild();
    }

    bool is_forbidden_col(const uint8_t* col) const {
        if (col[0] != 3 && col[0] != 4) return false;
        for (int d = 1; d < r; ++d) if (col[d] != 0) return false;
        return true;
    }

    void rebuild() {
        col_val.assign(n * N, 0);
        zcnt.assign(N, 0);
        wprod.assign(N, 1.0);
        for (int k = 1; k < n; ++k) {
            const uint8_t* ck = &cols[k * r];
            uint8_t* cv = &col_val[k * N];
            for (int i = 0; i < N; ++i) {
                const uint8_t* cf = &coeffs[i * r];
                int sum = 0;
                for (int d = 0; d < r; ++d) sum += cf[d] * ck[d];
                uint8_t val = static_cast<uint8_t>(sum % 7);
                cv[i] = val;
                double w = C->wc[val];
                if (w == 0.0) zcnt[i]++;
                else wprod[i] *= w;
            }
        }
        recompute_sums();
    }

    void recompute_sums() {
        double nm = 0.0, dn = 0.0;
        for (int i = 0; i < N; ++i) {
            if (zcnt[i] != 0) continue;
            uint8_t c0 = row_c0[i];
            double mult = (i == 0) ? 1.0 : 2.0;
            if (c0 == 1) {
                nm += wprod[i];
            } else {
                uint8_t v0 = C->mul_lut[c0][3];
                dn += mult * C->wc[v0] * wprod[i];
            }
        }
        num = nm;
        den = dn;
    }

    double phi() const { return den > 0.0 ? num / den : 0.0; }

    // Evaluate replacing column k with new_col without mutating state
    double eval_replace(int k, const uint8_t* new_col, double& out_num, double& out_den) const {
        const uint8_t* old_cv = &col_val[k * N];
        double nm = 0.0, dn = 0.0;
        for (int i = 0; i < N; ++i) {
            int16_t z = zcnt[i];
            // Quick skip if z >= 2 (removing one col can't make z==0)
            if (z >= 2) continue;
            uint8_t old_v = old_cv[i];
            double old_w = C->wc[old_v];
            if (z == 1 && old_w != 0.0) continue;

            const uint8_t* cf = &coeffs[i * r];
            int sum = 0;
            for (int d = 0; d < r; ++d) sum += cf[d] * new_col[d];
            uint8_t new_v = static_cast<uint8_t>(sum % 7);
            double new_w = C->wc[new_v];
            if (new_w == 0.0) continue;

            double w_new = wprod[i];
            if (old_w != 0.0) w_new /= old_w;
            w_new *= new_w;

            uint8_t c0 = row_c0[i];
            if (c0 == 1) {
                nm += w_new;
            } else {
                double mult = (i == 0) ? 1.0 : 2.0;
                dn += mult * C->wc[C->mul_lut[c0][3]] * w_new;
            }
        }
        out_num = nm;
        out_den = dn;
        return dn > 0.0 ? nm / dn : 0.0;
    }

    void apply_replace(int k, const uint8_t* new_col) {
        std::memcpy(&cols[k * r], new_col, r);
        uint8_t* cv = &col_val[k * N];
        for (int i = 0; i < N; ++i) {
            double old_w = C->wc[cv[i]];
            const uint8_t* cf = &coeffs[i * r];
            int sum = 0;
            for (int d = 0; d < r; ++d) sum += cf[d] * new_col[d];
            uint8_t new_v = static_cast<uint8_t>(sum % 7);
            cv[i] = new_v;
            double new_w = C->wc[new_v];
            if (old_w == 0.0) zcnt[i]--;
            else wprod[i] /= old_w;
            if (new_w == 0.0) zcnt[i]++;
            else wprod[i] *= new_w;
        }
        // Recompute periodically? Better: exact recompute sums right away (O(N), avoids drift!)
        // Wait: periodically rebuild wprod to avoid floating-point division drift
        recompute_sums();
    }
};

struct SearchResult {
    int r = 0, n = 0, k = 0;
    bool edge_free = false;
    double best_phi = -1.0;
    double best_num = 0.0, best_den = 0.0;
    std::vector<uint8_t> best_mat; // (r x n) or (k x n) row-major
    int j_col = 0;
};

static SearchResult search_dual_phi(int r, int n, int restarts, int steps, const Constants& C, uint64_t seed) {
    std::vector<SearchResult> locals(restarts);
    #pragma omp parallel for schedule(dynamic)
    for (int t = 0; t < restarts; ++t) {
        std::mt19937_64 rng(seed + 1000003ULL * (t + 1) + 97ULL * r + 13ULL * n);
        DualState st;
        st.init(r, n, C, rng);
        double cur = st.phi();
        double best = cur;
        std::vector<uint8_t> best_cols = st.cols;
        double best_num = st.num, best_den = st.den;

        std::uniform_int_distribution<int> dk(1, n - 1);
        std::uniform_int_distribution<int> d7(0, 6);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        uint8_t cand[8];

        for (int s = 0; s < steps; ++s) {
            // Cooling schedule for SA, then greedy polish in final 30%
            double frac = static_cast<double>(s) / std::max(1, steps);
            double temp = (frac < 0.7) ? 0.03 * std::pow(0.01, frac / 0.7) : 0.0;
            int col_i = dk(rng);
            do {
                for (int d = 0; d < r; ++d) cand[d] = static_cast<uint8_t>(d7(rng));
            } while (st.is_forbidden_col(cand));
            double nn = 0.0, nd = 0.0;
            double nv = st.eval_replace(col_i, cand, nn, nd);
            double diff = nv - cur;
            if (diff > 1e-12 || (temp > 0.0 && nv > 0.0 && u01(rng) < std::exp(diff / temp))) {
                st.apply_replace(col_i, cand);
                if ((s & 63) == 63) st.rebuild();
                cur = st.phi();
                if (cur > best + 1e-12) {
                    best = cur;
                    best_num = st.num;
                    best_den = st.den;
                    best_cols = st.cols;
                }
            }
        }
        // Final exact rebuild verification
        st.cols = best_cols;
        st.rebuild();
        locals[t].r = r;
        locals[t].n = n;
        locals[t].best_phi = st.phi();
        locals[t].best_num = st.num;
        locals[t].best_den = st.den;
        locals[t].j_col = 0;
        locals[t].best_mat.assign(r * n, 0);
        for (int row = 0; row < r; ++row)
            for (int col = 0; col < n; ++col)
                locals[t].best_mat[row * n + col] = best_cols[col * r + row];
    }
    SearchResult g = locals[0];
    for (int t = 1; t < restarts; ++t)
        if (locals[t].best_phi > g.best_phi) g = locals[t];
    return g;
}

// Primal edge-free search for dim k linear code W <= F_7^n (Poisson exact formula!)
static SearchResult search_primal_ef(int k, int n, int restarts, int steps, const Constants& C, uint64_t seed) {
    int N = pow7(k);
    std::vector<uint8_t> coeffs(N * k, 0);
    for (int i = 0; i < N; ++i) {
        int t = i;
        for (int d = k - 1; d >= 0; --d) {
            coeffs[i * k + d] = static_cast<uint8_t>(t % 7);
            t /= 7;
        }
    }
    double bpow[20];
    bpow[0] = 1.0;
    for (int i = 1; i < 20; ++i) bpow[i] = bpow[i - 1] * C.beta0;

    std::vector<SearchResult> locals(restarts);
    #pragma omp parallel for schedule(dynamic)
    for (int t = 0; t < restarts; ++t) {
        std::mt19937_64 rng(seed + 2000003ULL * (t + 1) + 131ULL * k + 17ULL * n);
        std::uniform_int_distribution<int> d7(0, 6);
        std::uniform_int_distribution<int> dc(0, n - 1);
        std::uniform_int_distribution<int> dr(0, k - 1);

        // Generator matrix G (k x n), systematic [I_k | A] so full rank k guaranteed
        std::vector<uint8_t> G(k * n, 0);
        for (int i = 0; i < k; ++i) G[i * n + i] = 1;
        // Randomize non-identity columns until edge-free
        std::vector<uint8_t> W(N * n, 0);
        auto eval_ef = [&](const std::vector<uint8_t>& Gmat, int& edge_cnt, double& best_phi, int& best_j, double& bnum, double& bden) {
            edge_cnt = 0;
            // Track vectors in W with at most 1 coordinate outside {-1,0,1}
            std::vector<int> nz_cube; // weights for pure cube vectors (actually for edge-free, only 0!)
            std::vector<double> num_j(n, 0.0);
            double den_all = 0.0;
            for (int i = 0; i < N; ++i) {
                const uint8_t* cf = &coeffs[i * k];
                int bad = 0, bad_j = -1, bad_v = 0, wt_all = 0;
                for (int col = 0; col < n; ++col) {
                    int s = 0;
                    for (int row = 0; row < k; ++row) s += cf[row] * Gmat[row * n + col];
                    uint8_t v = static_cast<uint8_t>(s % 7);
                    if (!C.is_cube[v]) {
                        bad++;
                        bad_j = col;
                        bad_v = v;
                        if (bad >= 2) break;
                    } else if (v != 0) {
                        wt_all++;
                    }
                }
                if (bad >= 2) continue;
                if (bad == 0) {
                    if (i != 0) {
                        edge_cnt++;
                    }
                    double bw = bpow[wt_all];
                    den_all += bw;
                    for (int col = 0; col < n; ++col) {
                        int s = 0;
                        for (int row = 0; row < k; ++row) s += cf[row] * Gmat[row * n + col];
                        uint8_t v = static_cast<uint8_t>(s % 7);
                        double wt_rest = (v != 0) ? bpow[wt_all - 1] : bw;
                        num_j[col] += C.cos6[v] * wt_rest;
                    }
                } else {
                    // bad == 1 at bad_j, rest are all in {-1,0,1} with weight wt_all!
                    num_j[bad_j] += C.cos6[bad_v] * bpow[wt_all];
                }
            }
            best_phi = -1.0;
            best_j = 0;
            bnum = 0.0;
            bden = den_all;
            for (int j = 0; j < n; ++j) {
                double ph = (1.0 / C.th7) * (num_j[j] / den_all);
                if (ph > best_phi) {
                    best_phi = ph;
                    best_j = j;
                    bnum = num_j[j];
                }
            }
        };

        for (int row = 0; row < k; ++row)
            for (int col = k; col < n; ++col)
                G[row * n + col] = static_cast<uint8_t>(d7(rng));

        int cur_e = 0, cur_j = 0;
        double cur_phi = 0.0, cur_num = 0.0, cur_den = 1.0;
        eval_ef(G, cur_e, cur_phi, cur_j, cur_num, cur_den);

        double best_ef_phi = -1.0;
        int best_ef_j = 0;
        double best_ef_num = 0.0, best_ef_den = 1.0;
        std::vector<uint8_t> best_G;
        if (cur_e == 0) {
            best_ef_phi = cur_phi;
            best_ef_j = cur_j;
            best_ef_num = cur_num;
            best_ef_den = cur_den;
            best_G = G;
        }

        // First drive edge_cnt to 0 (penalty), then maximize Phi among edge-free codes!
        std::uniform_int_distribution<int> dcol_nonid(k, n - 1);
        for (int s = 0; s < steps; ++s) {
            int r0 = dr(rng);
            int c0 = dcol_nonid(rng);
            uint8_t oldv = G[r0 * n + c0];
            uint8_t newv = static_cast<uint8_t>(d7(rng));
            if (newv == oldv) continue;
            G[r0 * n + c0] = newv;
            int ne = 0, nj = 0;
            double nphi = 0.0, nnum = 0.0, nden = 1.0;
            eval_ef(G, ne, nphi, nj, nnum, nden);
            bool accept = false;
            if (cur_e > 0) {
                accept = (ne < cur_e) || (ne == cur_e && nphi >= cur_phi);
            } else {
                accept = (ne == 0 && nphi > cur_phi - 1e-12);
            }
            if (accept) {
                cur_e = ne; cur_phi = nphi; cur_j = nj; cur_num = nnum; cur_den = nden;
                if (cur_e == 0 && cur_phi > best_ef_phi) {
                    best_ef_phi = cur_phi;
                    best_ef_j = cur_j;
                    best_ef_num = cur_num;
                    best_ef_den = cur_den;
                    best_G = G;
                }
            } else {
                G[r0 * n + c0] = oldv;
            }
        }
        locals[t].k = k;
        locals[t].r = n - k;
        locals[t].n = n;
        locals[t].edge_free = (best_ef_phi > 0.0);
        locals[t].best_phi = best_ef_phi;
        locals[t].best_num = best_ef_num;
        locals[t].best_den = best_ef_den;
        locals[t].j_col = best_ef_j;
        locals[t].best_mat = best_G;
    }
    SearchResult g = locals[0];
    for (int t = 1; t < restarts; ++t) {
        if (locals[t].edge_free && (!g.edge_free || locals[t].best_phi > g.best_phi))
            g = locals[t];
    }
    return g;
}

static void write_mat_json(std::ofstream& out, const std::vector<uint8_t>& M, int rows, int cols) {
    out << "[";
    for (int r = 0; r < rows; ++r) {
        if (r) out << ",";
        out << "[";
        for (int c = 0; c < cols; ++c) {
            if (c) out << ",";
            out << int(M[r * cols + c]);
        }
        out << "]";
    }
    out << "]";
}

int main(int argc, char** argv) {
    const char* out_path = (argc > 1) ? argv[1] : "phi_r_search_wick_out.json";
    Constants C = make_constants();
    int n_threads = omp_get_max_threads();
    std::printf("phi_r_search_wick: threads=%d beta0=%.12f\n", n_threads, C.beta0);

    std::vector<SearchResult> dual_results;
    double t_start = omp_get_wtime();

    // r = 3 (M = 172 half-vectors), n in {6, 8, 10, 12, 16}
    for (int n : {6, 8, 10, 12, 16}) {
        double t0 = omp_get_wtime();
        auto res = search_dual_phi(3, n, 128, 2000, C, 100001ULL + n);
        dual_results.push_back(res);
        std::printf("[dual r=3 n=%2d] best_Phi=%.12f margin=%.12f (%.2fs)\n",
                    n, res.best_phi, C.beta0 - res.best_phi, omp_get_wtime() - t0);
        std::fflush(stdout);
    }

    // r = 4 (M = 1201 half-vectors), n in {8, 10, 12, 16}
    for (int n : {8, 10, 12, 16}) {
        double t0 = omp_get_wtime();
        auto res = search_dual_phi(4, n, 64, 500, C, 200001ULL + n);
        dual_results.push_back(res);
        std::printf("[dual r=4 n=%2d] best_Phi=%.12f margin=%.12f (%.2fs)\n",
                    n, res.best_phi, C.beta0 - res.best_phi, omp_get_wtime() - t0);
        std::fflush(stdout);
    }

    // Primal edge-free linear codes W <= F_7^n: k=3 (n=5,6,7), k=4 (n=7,8,9,10)
    std::vector<SearchResult> ef_results;
    for (int n : {5, 6, 7}) {
        double t0 = omp_get_wtime();
        auto res = search_primal_ef(3, n, 128, 1500, C, 300001ULL + n);
        ef_results.push_back(res);
        std::printf("[primal ef k=3 r=%d n=%2d] found=%d best_Phi=%.12f margin=%.12f (%.2fs)\n",
                    n - 3, n, int(res.edge_free), res.best_phi,
                    res.edge_free ? (C.beta0 - res.best_phi) : -1.0, omp_get_wtime() - t0);
        std::fflush(stdout);
    }
    for (int n : {7, 8, 9, 10}) {
        double t0 = omp_get_wtime();
        auto res = search_primal_ef(4, n, 64, 800, C, 400001ULL + n);
        ef_results.push_back(res);
        std::printf("[primal ef k=4 r=%d n=%2d] found=%d best_Phi=%.12f margin=%.12f (%.2fs)\n",
                    n - 4, n, int(res.edge_free), res.best_phi,
                    res.edge_free ? (C.beta0 - res.best_phi) : -1.0, omp_get_wtime() - t0);
        std::fflush(stdout);
    }

    double total_s = omp_get_wtime() - t_start;
    std::ofstream out(out_path);
    out.precision(15);
    out << "{\n";
    out << "  \"threads\": " << n_threads << ",\n";
    out << "  \"elapsed_s\": " << total_s << ",\n";
    out << "  \"beta0\": " << C.beta0 << ",\n";
    out << "  \"dual_results\": [\n";
    for (size_t i = 0; i < dual_results.size(); ++i) {
        const auto& x = dual_results[i];
        out << "    {\"r\": " << x.r << ", \"n\": " << x.n << ", \"j\": " << x.j_col
            << ", \"phi\": " << x.best_phi << ", \"margin\": " << (C.beta0 - x.best_phi)
            << ", \"num\": " << x.best_num << ", \"den\": " << x.best_den
            << ", \"H\": ";
        write_mat_json(out, x.best_mat, x.r, x.n);
        out << "}" << (i + 1 < dual_results.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"primal_ef_results\": [\n";
    for (size_t i = 0; i < ef_results.size(); ++i) {
        const auto& x = ef_results[i];
        out << "    {\"k\": " << x.k << ", \"r\": " << x.r << ", \"n\": " << x.n
            << ", \"j\": " << x.j_col << ", \"edge_free\": " << (x.edge_free ? "true" : "false")
            << ", \"phi\": " << x.best_phi
            << ", \"margin\": " << (x.edge_free ? (C.beta0 - x.best_phi) : -1.0)
            << ", \"G\": ";
        if (x.edge_free) write_mat_json(out, x.best_mat, x.k, x.n);
        else out << "[]";
        out << "}" << (i + 1 < ef_results.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    std::printf("Wrote %s in %.2fs\n", out_path, total_s);
    return 0;
}
