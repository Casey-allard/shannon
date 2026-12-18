// Exact Genus-2 (GL2(F_p) x B_d) Krawtchouk Matrix Builder
// Uses Glynn's 2^{d-1} permanent formula with AVX-512 8-wide double vectorization
// and OpenMP parallelization + exact transpose reciprocity.

#include <immintrin.h>
#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

struct Orbit {
    int id;
    std::vector<uint8_t> rep;
    uint64_t size;
    int rank;
    bool is_adm;
    double denom;
    uint32_t comb_start;
    uint32_t comb_count;
};

static uint64_t fact_u64(int n) {
    uint64_t r = 1;
    for (int i = 2; i <= n; ++i) r *= static_cast<uint64_t>(i);
    return r;
}

static void build_binom(int max_n, int max_k, std::vector<std::vector<uint64_t>>& C) {
    C.assign(max_n + 1, std::vector<uint64_t>(max_k + 1, 0));
    for (int n = 0; n <= max_n; ++n) {
        C[n][0] = 1;
        for (int k = 1; k <= std::min(n, max_k); ++k) {
            C[n][k] = C[n - 1][k - 1] + C[n - 1][k];
        }
    }
}

static inline uint64_t rank_comb(const uint8_t* c, int d,
                                 const std::vector<std::vector<uint64_t>>& C) {
    uint64_t r = 0;
    for (int k = 0; k < d; ++k) {
        r += C[static_cast<int>(c[k]) + k][k + 1];
    }
    return r;
}

template <int D>
struct GlynnSchedule {
    static constexpr int NSTEPS = (1 << (D - 1));
    int bit[NSTEPS];
    int dir[NSTEPS];  // -1 means sub M2, +1 means add M2

    GlynnSchedule() {
        bit[0] = 0;
        dir[0] = 0;
        int prev_g = 0;
        for (int step = 1; step < NSTEPS; ++step) {
            int g = step ^ (step >> 1);
            int diff = g ^ prev_g;
            int b = __builtin_ctz(diff);
            bit[step] = b + 1;  // column index in 1..D-1
            dir[step] = (g & diff) ? -1 : +1;
            prev_g = g;
        }
    }
};

template <int D>
static double sum_perm_orbit_avx512(
    const uint8_t* rep_j,
    const uint8_t* orb_combs,  // comb_count * D
    uint32_t comb_count,
    const double* P_flat,
    int S,
    const GlynnSchedule<D>& sched) {
    // Pre-fetch pointers to the D rows of P corresponding to rep_j
    const double* P_row[D];
    for (int r = 0; r < D; ++r) {
        P_row[r] = P_flat + static_cast<size_t>(rep_j[r]) * S;
    }

    double total = 0.0;
    constexpr int NSTEPS = (1 << (D - 1));
    const double inv_scale = 1.0 / static_cast<double>(NSTEPS);

    uint32_t idx = 0;
    for (; idx < comb_count; idx += 8) {
        uint32_t rem = comb_count - idx;
        uint32_t lanes = (rem >= 8) ? 8 : rem;

        __m512d row_sum[D];
        __m512d M2[D][D];

        alignas(64) double buf[8];
        for (int r = 0; r < D; ++r) {
            const double* pr = P_row[r];
            // k = 0
            for (uint32_t b = 0; b < lanes; ++b) {
                buf[b] = pr[orb_combs[(idx + b) * D + 0]];
            }
            for (uint32_t b = lanes; b < 8; ++b) buf[b] = 0.0;
            __m512d rs = _mm512_load_pd(buf);

            for (int k = 1; k < D; ++k) {
                for (uint32_t b = 0; b < lanes; ++b) {
                    buf[b] = pr[orb_combs[(idx + b) * D + k]];
                }
                for (uint32_t b = lanes; b < 8; ++b) buf[b] = 0.0;
                __m512d v = _mm512_load_pd(buf);
                rs = _mm512_add_pd(rs, v);
                M2[r][k] = _mm512_add_pd(v, v);
            }
            row_sum[r] = rs;
        }

        // step = 0 (sign = +1)
        __m512d acc = row_sum[0];
        for (int r = 1; r < D; ++r) {
            acc = _mm512_mul_pd(acc, row_sum[r]);
        }

        for (int step = 1; step < NSTEPS; ++step) {
            int k = sched.bit[step];
            if (sched.dir[step] < 0) {
                for (int r = 0; r < D; ++r) {
                    row_sum[r] = _mm512_sub_pd(row_sum[r], M2[r][k]);
                }
            } else {
                for (int r = 0; r < D; ++r) {
                    row_sum[r] = _mm512_add_pd(row_sum[r], M2[r][k]);
                }
            }
            __m512d prod = row_sum[0];
            for (int r = 1; r < D; ++r) {
                prod = _mm512_mul_pd(prod, row_sum[r]);
            }
            if (step & 1) {
                acc = _mm512_sub_pd(acc, prod);
            } else {
                acc = _mm512_add_pd(acc, prod);
            }
        }

        alignas(64) double out[8];
        _mm512_store_pd(out, acc);
        for (uint32_t b = 0; b < lanes; ++b) {
            total += out[b];
        }
    }
    return total * inv_scale;
}

template <int D>
static void compute_K_templated(
    const std::vector<Orbit>& orbits,
    const std::vector<int>& adm_idx,
    const std::vector<uint8_t>& orb_combs_flat,
    const std::vector<double>& P_flat,
    int S,
    bool full_mode,
    std::vector<double>& K_out,
    double& recip_max_err) {
    const int n_orb = static_cast<int>(orbits.size());
    const int n_adm = static_cast<int>(adm_idx.size());
    GlynnSchedule<D> sched;
    recip_max_err = 0.0;

    if (full_mode) {
        K_out.assign(static_cast<size_t>(n_orb) * n_orb, 0.0);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int j = 0; j < n_orb; ++j) {
            const uint8_t* rep_j = orbits[j].rep.data();
            for (int i = 0; i < n_orb; ++i) {
                const uint8_t* combs_i = orb_combs_flat.data() + static_cast<size_t>(orbits[i].comb_start) * D;
                double s = sum_perm_orbit_avx512<D>(rep_j, combs_i, orbits[i].comb_count, P_flat.data(), S, sched);
                K_out[static_cast<size_t>(i) * n_orb + j] = s / orbits[i].denom;
            }
        }
        // Verify reciprocity directly
        double max_rel = 0.0;
        for (int i = 0; i < n_orb; ++i) {
            for (int j = i + 1; j < n_orb; ++j) {
                double lhs = static_cast<double>(orbits[j].size) * K_out[static_cast<size_t>(i) * n_orb + j];
                double rhs = static_cast<double>(orbits[i].size) * K_out[static_cast<size_t>(j) * n_orb + i];
                double denom = std::max(1.0, std::max(std::fabs(lhs), std::fabs(rhs)));
                double rel = std::fabs(lhs - rhs) / denom;
                if (rel > max_rel) max_rel = rel;
            }
        }
        recip_max_err = max_rel;
    } else {
        // adm mode: shape (n_orb, n_adm)
        K_out.assign(static_cast<size_t>(n_orb) * n_adm, 0.0);

        std::vector<int> nonadm_idx;
        nonadm_idx.reserve(n_orb - n_adm);
        for (int i = 0; i < n_orb; ++i) {
            if (!orbits[i].is_adm) nonadm_idx.push_back(i);
        }

        // 1. Compute (adm, adm) upper triangle (r_pos <= c_pos) + (nonadm, adm)
        #pragma omp parallel for schedule(dynamic, 2)
        for (int c_pos = 0; c_pos < n_adm; ++c_pos) {
            int j = adm_idx[c_pos];
            const uint8_t* rep_j = orbits[j].rep.data();
            // Upper triangle of (adm, adm)
            for (int r_pos = 0; r_pos <= c_pos; ++r_pos) {
                int i = adm_idx[r_pos];
                const uint8_t* combs_i = orb_combs_flat.data() + static_cast<size_t>(orbits[i].comb_start) * D;
                double s = sum_perm_orbit_avx512<D>(rep_j, combs_i, orbits[i].comb_count, P_flat.data(), S, sched);
                K_out[static_cast<size_t>(i) * n_adm + c_pos] = s / orbits[i].denom;
            }
            // All non-admissible rows
            for (int i : nonadm_idx) {
                const uint8_t* combs_i = orb_combs_flat.data() + static_cast<size_t>(orbits[i].comb_start) * D;
                double s = sum_perm_orbit_avx512<D>(rep_j, combs_i, orbits[i].comb_count, P_flat.data(), S, sched);
                K_out[static_cast<size_t>(i) * n_adm + c_pos] = s / orbits[i].denom;
            }
        }

        // 2. Fill lower triangle of (adm, adm) via exact transpose reciprocity:
        //    K[i, j] = (|O_i| / |O_j|) * K[j, i]
        for (int c_pos = 0; c_pos < n_adm; ++c_pos) {
            int j = adm_idx[c_pos];
            double sz_j = static_cast<double>(orbits[j].size);
            for (int r_pos = c_pos + 1; r_pos < n_adm; ++r_pos) {
                int i = adm_idx[r_pos];
                double sz_i = static_cast<double>(orbits[i].size);
                K_out[static_cast<size_t>(i) * n_adm + c_pos] =
                    (sz_i / sz_j) * K_out[static_cast<size_t>(j) * n_adm + r_pos];
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: " << argv[0] << " <p> <d> <mode:full|adm> <out_prefix>\n";
        return 1;
    }
    const int p = std::atoi(argv[1]);
    const int d = std::atoi(argv[2]);
    const std::string mode = argv[3];
    const std::string out_prefix = argv[4];
    const bool full_mode = (mode == "full");
    if (!full_mode && mode != "adm") {
        std::cerr << "Invalid mode: " << mode << "\n";
        return 1;
    }
    if ((p != 5 && p != 7) || d < 2 || d > 8) {
        std::cerr << "Unsupported (p, d) = (" << p << ", " << d << ")\n";
        return 1;
    }

    double t0 = omp_get_wtime();

    // 1. Build symbol table: (0,0) -> 0, nonzero +-(a,b) -> 1..(p^2-1)/2
    std::vector<std::vector<int>> sym_map(p, std::vector<int>(p, -1));
    std::vector<std::pair<int, int>> syms;
    sym_map[0][0] = 0;
    syms.push_back({0, 0});
    for (int a = 0; a < p; ++a) {
        for (int b = 0; b < p; ++b) {
            if (a == 0 && b == 0) continue;
            int na = (p - a) % p;
            int nb = (p - b) % p;
            if (sym_map[na][nb] != -1) {
                sym_map[a][b] = sym_map[na][nb];
            } else {
                int idx = static_cast<int>(syms.size());
                syms.push_back({a, b});
                sym_map[a][b] = idx;
            }
        }
    }
    const int S = static_cast<int>(syms.size());

    // 2. Character matrix P[r][c]
    std::vector<double> P_flat(static_cast<size_t>(S) * S, 0.0);
    const long double pi_ld = std::acos(-1.0L);
    for (int r = 0; r < S; ++r) {
        P_flat[static_cast<size_t>(r) * S + 0] = 1.0;
        for (int c = 1; c < S; ++c) {
            int dot = (syms[r].first * syms[c].first + syms[r].second * syms[c].second) % p;
            long double val = 2.0L * std::cos(2.0L * pi_ld * static_cast<long double>(dot) / static_cast<long double>(p));
            P_flat[static_cast<size_t>(r) * S + c] = static_cast<double>(val);
        }
    }

    // 3. GL2(F_p) / {+-I} permutations on 0..S-1
    std::vector<std::vector<uint8_t>> mats;
    for (int a = 0; a < p; ++a) {
        for (int b = 0; b < p; ++b) {
            for (int c = 0; c < p; ++c) {
                for (int e = 0; e < p; ++e) {
                    if ((a * e - b * c) % p == 0) continue;
                    std::vector<uint8_t> perm(S);
                    for (int s = 0; s < S; ++s) {
                        int x = syms[s].first;
                        int y = syms[s].second;
                        int nx = (a * x + b * y) % p;
                        int ny = (c * x + e * y) % p;
                        perm[s] = static_cast<uint8_t>(sym_map[nx][ny]);
                    }
                    mats.push_back(std::move(perm));
                }
            }
        }
    }
    std::sort(mats.begin(), mats.end());
    mats.erase(std::unique(mats.begin(), mats.end()), mats.end());

    // 4. Enumerate all C(S + d - 1, d) compositions in colex order (matching rank_comb!)
    std::vector<std::vector<uint64_t>> C;
    build_binom(S + d, d + 1, C);
    const uint64_t N_combs = C[S + d - 1][d];

    std::vector<uint8_t> all_combs(N_combs * d);
    {
        // Generate in colex order so index == rank_comb(c)
        std::vector<uint8_t> cur(d, 0);
        for (uint64_t idx = 0; idx < N_combs; ++idx) {
            std::memcpy(all_combs.data() + idx * d, cur.data(), d);
            // Verify rank
            // Next colex composition: find smallest k where cur[k] + 1 <= (k+1 < d ? cur[k+1] : S-1)
            int k = 0;
            while (k < d) {
                int lim = (k + 1 < d) ? static_cast<int>(cur[k + 1]) : (S - 1);
                if (static_cast<int>(cur[k]) < lim) {
                    cur[k]++;
                    for (int j = 0; j < k; ++j) cur[j] = 0;
                    break;
                }
                k++;
            }
        }
    }

    // 5. Partition compositions into GL2(F_p) orbits
    std::vector<int32_t> orb_of_comb(N_combs, -1);
    std::vector<Orbit> orbits;
    std::vector<uint8_t> orb_combs_flat;
    orb_combs_flat.reserve(N_combs * d);

    std::vector<std::pair<int, int>> proj_dirs;
    proj_dirs.push_back({1, 0});
    for (int c = 0; c < p; ++c) proj_dirs.push_back({c, 1});

    const uint64_t fact_d = fact_u64(d);
    std::vector<uint64_t> orb_indices;
    orb_indices.reserve(mats.size());
    uint8_t tmp_c[8];

    uint64_t total_sz_check = 0;
    for (uint64_t idx = 0; idx < N_combs; ++idx) {
        if (orb_of_comb[idx] != -1) continue;
        int oid = static_cast<int>(orbits.size());
        const uint8_t* rep = all_combs.data() + idx * d;
        orb_indices.clear();

        for (const auto& perm : mats) {
            for (int k = 0; k < d; ++k) tmp_c[k] = perm[rep[k]];
            std::sort(tmp_c, tmp_c + d);
            uint64_t r = rank_comb(tmp_c, d, C);
            if (orb_of_comb[r] == -1) {
                orb_of_comb[r] = oid;
                orb_indices.push_back(r);
            }
        }

        // Compute rank of [u; v] over F_p
        int rank = 0;
        int ref_u = 0, ref_v = 0;
        for (int k = 0; k < d; ++k) {
            int x = syms[rep[k]].first;
            int y = syms[rep[k]].second;
            if (x != 0 || y != 0) {
                if (rank == 0) {
                    rank = 1;
                    ref_u = x;
                    ref_v = y;
                } else if (rank == 1) {
                    if ((ref_u * y - ref_v * x) % p != 0) {
                        rank = 2;
                        break;
                    }
                }
            }
        }

        // Check 2-word admissibility
        bool is_adm = true;
        for (auto [alpha, beta] : proj_dirs) {
            uint32_t mask = 0;
            for (int k = 0; k < d; ++k) {
                int x = syms[rep[k]].first;
                int y = syms[rep[k]].second;
                int val = (alpha * x + beta * y) % p;
                if (val != 0) {
                    int cls = std::min(val, p - val);
                    mask |= (1u << cls);
                }
            }
            if (__builtin_popcount(mask) == 1) {
                is_adm = false;
                break;
            }
        }

        // Compute denom and orbit size
        uint64_t denom_u = 1;
        int n_zeros = 0;
        for (int k = 0; k < d;) {
            int k2 = k + 1;
            while (k2 < d && rep[k2] == rep[k]) k2++;
            if (rep[k] == 0) n_zeros = k2 - k;
            denom_u *= fact_u64(k2 - k);
            k = k2;
        }
        uint64_t sz_one = (fact_d / denom_u) * (1ULL << (d - n_zeros));
        uint64_t sz = sz_one * static_cast<uint64_t>(orb_indices.size());
        total_sz_check += sz;

        Orbit orb;
        orb.id = oid;
        orb.rep.assign(rep, rep + d);
        orb.size = sz;
        orb.rank = rank;
        orb.is_adm = is_adm;
        orb.denom = static_cast<double>(denom_u);
        orb.comb_start = static_cast<uint32_t>(orb_combs_flat.size() / d);
        orb.comb_count = static_cast<uint32_t>(orb_indices.size());
        orbits.push_back(std::move(orb));

        for (uint64_t r : orb_indices) {
            const uint8_t* cptr = all_combs.data() + r * d;
            orb_combs_flat.insert(orb_combs_flat.end(), cptr, cptr + d);
        }
    }

    // Verify sum |O_i| == p^{2d}
    uint64_t expected_total = 1;
    for (int k = 0; k < 2 * d; ++k) expected_total *= static_cast<uint64_t>(p);
    if (total_sz_check != expected_total) {
        std::cerr << "FATAL: orbit size sum mismatch: " << total_sz_check << " vs " << expected_total << "\n";
        return 2;
    }

    std::vector<int> adm_idx;
    for (const auto& o : orbits) {
        if (o.is_adm) adm_idx.push_back(o.id);
    }

    double t1 = omp_get_wtime();

    // 6. Compute K matrix via templated AVX-512 Glynn permanent
    std::vector<double> K_out;
    double recip_max_err = 0.0;
    switch (d) {
        case 2: compute_K_templated<2>(orbits, adm_idx, orb_combs_flat, P_flat, S, full_mode, K_out, recip_max_err); break;
        case 3: compute_K_templated<3>(orbits, adm_idx, orb_combs_flat, P_flat, S, full_mode, K_out, recip_max_err); break;
        case 4: compute_K_templated<4>(orbits, adm_idx, orb_combs_flat, P_flat, S, full_mode, K_out, recip_max_err); break;
        case 5: compute_K_templated<5>(orbits, adm_idx, orb_combs_flat, P_flat, S, full_mode, K_out, recip_max_err); break;
        case 6: compute_K_templated<6>(orbits, adm_idx, orb_combs_flat, P_flat, S, full_mode, K_out, recip_max_err); break;
        case 7: compute_K_templated<7>(orbits, adm_idx, orb_combs_flat, P_flat, S, full_mode, K_out, recip_max_err); break;
        case 8: compute_K_templated<8>(orbits, adm_idx, orb_combs_flat, P_flat, S, full_mode, K_out, recip_max_err); break;
        default: return 3;
    }

    double t2 = omp_get_wtime();

    // 7. Write outputs: _K.bin, _orb_of_comb.bin, _meta.json
    {
        std::ofstream fk(out_prefix + "_K.bin", std::ios::binary);
        fk.write(reinterpret_cast<const char*>(K_out.data()),
                 static_cast<std::streamsize>(K_out.size() * sizeof(double)));
    }
    {
        std::ofstream fo(out_prefix + "_orb_of_comb.bin", std::ios::binary);
        fo.write(reinterpret_cast<const char*>(orb_of_comb.data()),
                 static_cast<std::streamsize>(orb_of_comb.size() * sizeof(int32_t)));
    }
    {
        std::ofstream fm(out_prefix + "_meta.json");
        fm << "{\n";
        fm << "  \"p\": " << p << ",\n";
        fm << "  \"d\": " << d << ",\n";
        fm << "  \"S\": " << S << ",\n";
        fm << "  \"N_combs\": " << N_combs << ",\n";
        fm << "  \"n_orb\": " << orbits.size() << ",\n";
        fm << "  \"n_adm\": " << adm_idx.size() << ",\n";
        fm << "  \"mode\": \"" << mode << "\",\n";
        fm << "  \"t_orb_s\": " << (t1 - t0) << ",\n";
        fm << "  \"t_K_s\": " << (t2 - t1) << ",\n";
        fm << "  \"reciprocity_max_rel_err\": " << recip_max_err << ",\n";
        fm << "  \"syms\": [";
        for (int s = 0; s < S; ++s) {
            if (s > 0) fm << ", ";
            fm << "[" << syms[s].first << ", " << syms[s].second << "]";
        }
        fm << "],\n";
        fm << "  \"adm_idx\": [";
        for (size_t i = 0; i < adm_idx.size(); ++i) {
            if (i > 0) fm << ", ";
            fm << adm_idx[i];
        }
        fm << "],\n";
        fm << "  \"orbits\": [\n";
        for (size_t i = 0; i < orbits.size(); ++i) {
            const auto& o = orbits[i];
            fm << "    {\"id\": " << o.id
               << ", \"size\": " << o.size
               << ", \"rank\": " << o.rank
               << ", \"is_adm\": " << (o.is_adm ? "true" : "false")
               << ", \"n_combs\": " << o.comb_count
               << ", \"rep\": [";
            for (int k = 0; k < d; ++k) {
                if (k > 0) fm << ", ";
                fm << static_cast<int>(o.rep[k]);
            }
            fm << "]}" << (i + 1 < orbits.size() ? "," : "") << "\n";
        }
        fm << "  ]\n";
        fm << "}\n";
    }

    std::printf("[genus2_exact_builder] p=%d d=%d mode=%s N_combs=%llu n_orb=%zu n_adm=%zu t_orb=%.3fs t_K=%.3fs recip_err=%.3e\n",
                p, d, mode.c_str(), static_cast<unsigned long long>(N_combs),
                orbits.size(), adm_idx.size(), t1 - t0, t2 - t1, recip_max_err);
    return 0;
}
