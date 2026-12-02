// Fast C++17 builder for exact B_5 = S_5 wr {+-1}^5 orbit-by-orbit sparse 3-pt Lasserre-2 SDP
// on C_7^{x 5} (16,807 vertices). Builds triplet CSC matrix directly for any chosen sign sectors k_list!
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <unordered_map>
#include <vector>

static int pair_id[7][7];
static int s3_map[25][6];

static void init_pair_tables() {
    std::vector<std::pair<int,int>> p1d;
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            auto p1 = std::make_pair(a, b);
            auto p2 = std::make_pair((7 - a) % 7, (7 - b) % 7);
            auto c = std::min(p1, p2);
            p1d.push_back(c);
        }
    }
    std::sort(p1d.begin(), p1d.end());
    p1d.erase(std::unique(p1d.begin(), p1d.end()), p1d.end());
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            auto p1 = std::make_pair(a, b);
            auto p2 = std::make_pair((7 - a) % 7, (7 - b) % 7);
            auto c = std::min(p1, p2);
            pair_id[a][b] = (int)(std::lower_bound(p1d.begin(), p1d.end(), c) - p1d.begin());
        }
    }
    for (int i = 0; i < 25; ++i) {
        int a = p1d[i].first, b = p1d[i].second;
        int d = (b - a + 7) % 7;
        int cands[6][2] = {
            {a, b}, {b, a},
            {(7 - a) % 7, d}, {d, (7 - a) % 7},
            {(7 - b) % 7, (7 - d) % 7}, {(7 - d) % 7, (7 - b) % 7}
        };
        for (int j = 0; j < 6; ++j) {
            s3_map[i][j] = pair_id[cands[j][0]][cands[j][1]];
        }
    }
}

static inline uint32_t pack5_sorted(int c0, int c1, int c2, int c3, int c4) {
    int a[5] = {c0, c1, c2, c3, c4};
    // 5-element sorting network (9 comparators)
    auto sw = [](int& x, int& y) { if (x > y) std::swap(x, y); };
    sw(a[0], a[1]); sw(a[3], a[4]); sw(a[2], a[4]); sw(a[2], a[3]);
    sw(a[0], a[3]); sw(a[0], a[2]); sw(a[1], a[4]); sw(a[1], a[3]); sw(a[1], a[2]);
    return (uint32_t)(a[0] | (a[1] << 5) | (a[2] << 10) | (a[3] << 15) | (a[4] << 20));
}

static inline uint32_t triple_key5(const int u[5], const int v[5], bool use_s3) {
    int p[5] = {
        pair_id[u[0]][v[0]], pair_id[u[1]][v[1]], pair_id[u[2]][v[2]],
        pair_id[u[3]][v[3]], pair_id[u[4]][v[4]]
    };
    uint32_t best = pack5_sorted(p[0], p[1], p[2], p[3], p[4]);
    int lim = use_s3 ? 6 : 2;
    for (int j = 1; j < lim; ++j) {
        uint32_t img = pack5_sorted(
            s3_map[p[0]][j], s3_map[p[1]][j], s3_map[p[2]][j],
            s3_map[p[3]][j], s3_map[p[4]][j]
        );
        if (img < best) best = img;
    }
    return best;
}

static inline bool is_edge5(const int v[5]) {
    bool nz = false;
    for (int r = 0; r < 5; ++r) {
        if (v[r] != 0) {
            nz = true;
            if (v[r] != 1 && v[r] != 6) return false;
        }
    }
    return nz;
}

extern "C" {

// Build sparse projected CSC entries for ONE sign sector k on C_7^5!
// Inputs:
//   k: sign sector (0..5)
//   use_s3: 1 for S_3-coupled, 0 for NO-S_3
//   n_ne: number of 2-point non-edge types (50)
//   d_sec: dimension of sector
//   sec_reps_flat: d_sec * 5 ints (-1 for orig row 0 if k==0)
//   ne_type_id: map from packed sorted {0..3}^5 -> 0..n_ne-1 (length 1024)
//   n_blks: number of irrep blocks in this sector
//   blk_rks: array of length n_blks (rank of each block)
//   Q_indptr, Q_indices, Q_data: concatenated CSR rows of Q_b for each block b (transposed: Q_b row a!)
//   tri_keys_in / tri_keys_out: persistent hash map managed via C++ static!
// Outputs written to user-allocated buffers or returned via static vectors + getters!

static std::unordered_map<uint32_t, int> g_tri_map;
static std::vector<int32_t> g_rows;
static std::vector<int32_t> g_cols;
static std::vector<double> g_vals;
static std::vector<double> g_b_blk;

void reset_c75_state() {
    init_pair_tables();
    g_tri_map.clear();
    g_rows.clear();
    g_cols.clear();
    g_vals.clear();
    g_b_blk.clear();
}

int get_n_tri() { return (int)g_tri_map.size(); }
int64_t get_nnz() { return (int64_t)g_rows.size(); }
int64_t get_b_len() { return (int64_t)g_b_blk.size(); }
const int32_t* get_rows_ptr() { return g_rows.data(); }
const int32_t* get_cols_ptr() { return g_cols.data(); }
const double* get_vals_ptr() { return g_vals.data(); }
const double* get_b_ptr() { return g_b_blk.data(); }

// Build sector k and append all block svec entries directly into g_rows, g_cols, g_vals, g_b_blk!
void build_sector_c75(
    int k,
    int use_s3,
    int n_ne,
    int d_sec,
    const int32_t* sec_reps_flat, // d_sec x 5; row 0 is {-1,-1,-1,-1,-1} if k==0
    const int32_t* rep_to_nt,     // length 1024: c0*256+c1*64+c2*16+c3*4+c4 -> nt_idx
    int n_blks,
    const int32_t* blk_rks,
    const int32_t* blk_Q_row_off, // length n_blks * (d_sec + 1) -> CSR indptr per block
    const int32_t* blk_Q_col,     // CSR col indices of Q (0..rk-1)
    const double* blk_Q_val,      // CSR values of Q
    int64_t* io_row_off           // global row offset in SCS A matrix (updated in place!)
) {
    // Build sign-orbit vectors for each row a in 0..d_sec-1
    struct VecEntry { int v[5]; double c; };
    std::vector<std::vector<VecEntry>> vecs(d_sec);
    for (int a = 0; a < d_sec; ++a) {
        if (k == 0 && a == 0) {
            VecEntry e; for (int r=0;r<5;++r) e.v[r]=0; e.c=1.0;
            vecs[0].push_back(e);
            continue;
        }
        int rep[5];
        int nz_pos[5], n_nz = 0;
        for (int r = 0; r < 5; ++r) {
            rep[r] = sec_reps_flat[a * 5 + r];
            if (rep[r] != 0) nz_pos[n_nz++] = r;
        }
        int m_orb = 1 << n_nz;
        double norm = 1.0 / std::sqrt((double)m_orb);
        vecs[a].reserve(m_orb);
        for (int mask = 0; mask < m_orb; ++mask) {
            VecEntry e;
            double sgn = 1.0;
            for (int r = 0; r < 5; ++r) e.v[r] = rep[r];
            for (int j = 0; j < n_nz; ++j) {
                if ((mask >> j) & 1) {
                    int r = nz_pos[j];
                    e.v[r] = 7 - rep[r];
                    if (r >= 5 - k) sgn = -sgn;
                }
            }
            e.c = sgn * norm;
            vecs[a].push_back(e);
        }
    }

    auto get_nt = [&](const int v[5]) -> int {
        int d[5];
        for (int r = 0; r < 5; ++r) d[r] = std::min(v[r], 7 - v[r]);
        std::sort(d, d + 5);
        int code = (((d[0] * 4 + d[1]) * 4 + d[2]) * 4 + d[3]) * 4 + d[4];
        return rep_to_nt[code];
    };

    // For each block b, accumulate map<(vid, svec_idx), double> directly!
    // Wait: vid can be -1 (constant RHS), 0..n_ne-1, or n_ne + tid.
    // Even faster: accumulate per block using vector of unordered_map<int, double> per svec_idx?
    // No, svec_idx <= 132*133/2 = 8,778 -> an array of small sorted vectors or unordered_map<uint64_t, double>!
    // KEY: For each pair (a, b) with a <= b, FIRST compute the small list of (vid, w_ab) pairs!
    // Then scatter (vid, w_ab) into EVERY block blk via Q_blk[a, :] x Q_blk[b, :]!
    // Since Q_blk has avg ~1.0 nnz/row, each (a, b) hits ONLY ~1-2 entries per block!!
    std::vector<std::unordered_map<uint64_t, double>> blk_acc(n_blks);
    for (int bi = 0; bi < n_blks; ++bi) blk_acc[bi].reserve(200000);

    // Precompute svec offset table for each block (column-major lower triangle: i >= j)
    // svec_idx(i, j) for j <= i: j*(2*rk - j + 1)/2 + (i - j)
    const double sqrt2 = std::sqrt(2.0);
    std::vector<std::pair<int, double>> ab_terms;
    ab_terms.reserve(64);
    std::unordered_map<int, double> ab_map;
    ab_map.reserve(64);

    for (int a = 0; a < d_sec; ++a) {
        const auto& ent_a = vecs[a];
        const int* u0 = ent_a[0].v;
        double c_u0 = ent_a[0].c;
        double mult_a = (double)ent_a.size();
        bool is_orig_a = (k == 0 && a == 0);

        for (int b = a; b < d_sec; ++b) {
            const auto& ent_b = vecs[b];
            ab_map.clear();

            if (is_orig_a && b == 0) {
                ab_map[-1] = 1.0;
            } else if (is_orig_a) {
                int k_phi = get_nt(ent_b[0].v);
                double val = 0.0;
                for (const auto& eb : ent_b) val += eb.c;
                if (std::abs(val) > 1e-14) ab_map[k_phi] += val;
            } else {
                for (const auto& eb : ent_b) {
                    double w_uv = mult_a * c_u0 * eb.c;
                    if (u0[0]==eb.v[0] && u0[1]==eb.v[1] && u0[2]==eb.v[2] && u0[3]==eb.v[3] && u0[4]==eb.v[4]) {
                        int k_phi = get_nt(u0);
                        ab_map[k_phi] += w_uv;
                    } else {
                        int diff[5];
                        for (int r = 0; r < 5; ++r) diff[r] = (u0[r] - eb.v[r] + 7) % 7;
                        if (is_edge5(diff)) continue;
                        uint32_t tk = triple_key5(u0, eb.v, use_s3 != 0);
                        auto it = g_tri_map.find(tk);
                        int tid;
                        if (it == g_tri_map.end()) {
                            tid = (int)g_tri_map.size();
                            g_tri_map.emplace(tk, tid);
                        } else {
                            tid = it->second;
                        }
                        ab_map[n_ne + tid] += w_uv;
                    }
                }
            }
            if (ab_map.empty()) continue;

            // Scatter into each block bi using Q_bi[a, :] and Q_bi[b, :]!
            // Note: V is symmetric: if a == b, V_{a,a} contributes Q[a,p]*Q[a,q] to (p,q);
            // if a < b, V_{a,b} contributes (Q[a,p]*Q[b,q] + Q[b,p]*Q[a,q]) to (p,q)!
            for (int bi = 0; bi < n_blks; ++bi) {
                int rk = blk_rks[bi];
                const int32_t* indptr = blk_Q_row_off + (int64_t)bi * (d_sec + 1);
                int a0 = indptr[a], a1 = indptr[a + 1];
                int b0 = indptr[b], b1 = indptr[b + 1];
                if (a0 == a1 || b0 == b1) continue;

                auto& acc = blk_acc[bi];
                // Collect tiny outer-product contributions (p >= q)
                for (int ia = a0; ia < a1; ++ia) {
                    int pa = blk_Q_col[ia];
                    double qa = blk_Q_val[ia];
                    for (int ib = b0; ib < b1; ++ib) {
                        int pb = blk_Q_col[ib];
                        double qb = blk_Q_val[ib];
                        double coef = qa * qb;
                        if (a == b) {
                            if (pa < pb) continue; // only lower triangle pa >= pb (we'll hit (pa,pb) once!)
                            // Wait: if pa > pb, (pa, pb) and (pb, pa) BOTH appear in the double loop!
                            // So for a==b, just take ALL (ia, ib) with pa >= pb? Wait: for pa > pb,
                            // B[pa, pb] = sum_{a} Q[a, pa]*Q[a, pb]*V[a,a], which is hit ONCE when pa > pb!
                            int sidx = pb * (2 * rk - pb + 1) / 2 + (pa - pb);
                            double sc = (pa == pb) ? coef : (coef * sqrt2);
                            for (const auto& kv : ab_map) {
                                uint64_t key = ((uint64_t)(uint32_t)(kv.first + 1) << 20) | (uint64_t)sidx;
                                acc[key] += sc * kv.second;
                            }
                        } else {
                            // Symmetric pair (a, b) and (b, a): contributes Q[a,pa]*Q[b,pb] to (pa, pb)
                            // AND Q[b,pb]*Q[a,pa] to (pb, pa)!
                            // So if pa == pb: contributes 2*coef to (pa, pa) (diagonal)!
                            // If pa != pb: contributes coef to (max(pa,pb), min(pa,pb)) (lower triangle),
                            // and svec multiplies off-diag by sqrt(2)!
                            int hi = (pa >= pb) ? pa : pb;
                            int lo = (pa >= pb) ? pb : pa;
                            int sidx = lo * (2 * rk - lo + 1) / 2 + (hi - lo);
                            double sc = (pa == pb) ? (2.0 * coef) : (coef * sqrt2);
                            for (const auto& kv : ab_map) {
                                uint64_t key = ((uint64_t)(uint32_t)(kv.first + 1) << 20) | (uint64_t)sidx;
                                acc[key] += sc * kv.second;
                            }
                        }
                    }
                }
            }
        }
    }

    // Flush each block's accumulated entries into g_rows, g_cols, g_vals, g_b_blk!
    int64_t row_off = *io_row_off;
    for (int bi = 0; bi < n_blks; ++bi) {
        int rk = blk_rks[bi];
        int dim_s = rk * (rk + 1) / 2;
        size_t b_start = g_b_blk.size();
        g_b_blk.resize(b_start + dim_s, 0.0);
        for (const auto& kv : blk_acc[bi]) {
            double val = kv.second;
            if (std::abs(val) < 1e-12) continue;
            int vid = (int)(kv.first >> 20) - 1;
            int sidx = (int)(kv.first & ((1ULL << 20) - 1));
            if (vid == -1) {
                g_b_blk[b_start + sidx] += val;
            } else {
                g_rows.push_back((int32_t)(row_off + sidx));
                g_cols.push_back((int32_t)vid);
                g_vals.push_back(-val);
            }
        }
        row_off += dim_s;
        blk_acc[bi].clear();
    }
    *io_row_off = row_off;
}

} // extern "C"
