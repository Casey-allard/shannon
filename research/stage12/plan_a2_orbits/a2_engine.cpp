#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

static constexpr int MAXD = 8;

struct GroupElem {
    uint8_t perm[MAXD]{};
    int8_t sign[MAXD]{};   // +1 or -1
    uint8_t shift[MAXD]{}; // 0..6

    bool operator==(const GroupElem& o) const {
        for (int i = 0; i < MAXD; ++i) {
            if (perm[i] != o.perm[i] || sign[i] != o.sign[i] || shift[i] != o.shift[i])
                return false;
        }
        return true;
    }
};

struct ElemHash {
    size_t operator()(const GroupElem& e) const {
        uint64_t h = 1469598103934665603ULL;
        for (int i = 0; i < MAXD; ++i) {
            h ^= (uint64_t)e.perm[i] + ((uint64_t)(e.sign[i] == 1 ? 1 : 2) << 4) + ((uint64_t)e.shift[i] << 8);
            h *= 1099511628211ULL;
        }
        return (size_t)h;
    }
};

static GroupElem compose(const GroupElem& a, const GroupElem& b, int d) {
    GroupElem r;
    for (int i = 0; i < d; ++i) {
        int j = a.perm[i];
        r.perm[i] = b.perm[j];
        r.sign[i] = a.sign[i] * b.sign[j];
        int bs = b.shift[j];
        int term = (a.sign[i] == 1) ? bs : (7 - bs) % 7;
        r.shift[i] = (uint8_t)((term + a.shift[i]) % 7);
    }
    for (int i = d; i < MAXD; ++i) {
        r.perm[i] = 0;
        r.sign[i] = 1;
        r.shift[i] = 0;
    }
    return r;
}

static inline void decode_pt(uint32_t idx, int d, uint8_t* x) {
    for (int i = 0; i < d; ++i) {
        x[i] = (uint8_t)(idx % 7);
        idx /= 7;
    }
}

static inline uint32_t encode_pt(const uint8_t* x, int d, const uint32_t* pow7) {
    uint32_t idx = 0;
    for (int i = 0; i < d; ++i) idx += (uint32_t)x[i] * pow7[i];
    return idx;
}

static inline uint32_t apply_elem(const GroupElem& g, const uint8_t* x, int d, const uint32_t* pow7) {
    uint32_t idx = 0;
    for (int i = 0; i < d; ++i) {
        int v = x[g.perm[i]];
        int nv = (g.sign[i] == 1) ? v : (7 - v) % 7;
        nv = (nv + g.shift[i]) % 7;
        idx += (uint32_t)nv * pow7[i];
    }
    return idx;
}

static inline bool is_adj_pts(const uint8_t* a, const uint8_t* b, int d) {
    for (int i = 0; i < d; ++i) {
        int diff = (int)a[i] - (int)b[i];
        if (diff < 0) diff = -diff;
        if (diff > 3) diff = 7 - diff;
        if (diff >= 2) return false;
    }
    return true;
}

static std::vector<GroupElem> close_group(const std::vector<GroupElem>& gens, int d, int max_order, bool& overflow) {
    overflow = false;
    if (d < 1 || d > MAXD) return {};
    GroupElem id;
    for (int i = 0; i < d && i < MAXD; ++i) { id.perm[i] = (uint8_t)i; id.sign[i] = 1; id.shift[i] = 0; }
    for (int i = d; i < MAXD; ++i) { id.perm[i] = 0; id.sign[i] = 1; id.shift[i] = 0; }

    std::unordered_set<GroupElem, ElemHash> seen;
    std::vector<GroupElem> elems;
    seen.insert(id);
    elems.push_back(id);

    std::vector<GroupElem> all_gens = gens;
    // Also add inverses for fast BFS
    size_t head = 0;
    while (head < elems.size()) {
        GroupElem cur = elems[head++];
        for (const auto& g : all_gens) {
            GroupElem nxt = compose(g, cur, d);
            if (seen.find(nxt) == seen.end()) {
                seen.insert(nxt);
                elems.push_back(nxt);
                if ((int)elems.size() > max_order) {
                    overflow = true;
                    return elems;
                }
            }
            GroupElem nxt2 = compose(cur, g, d);
            if (seen.find(nxt2) == seen.end()) {
                seen.insert(nxt2);
                elems.push_back(nxt2);
                if ((int)elems.size() > max_order) {
                    overflow = true;
                    return elems;
                }
            }
        }
    }
    return elems;
}

static bool load_generators(const std::string& path, int d, std::vector<GroupElem>& gens) {
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        GroupElem g;
        for (int i = d; i < MAXD; ++i) { g.perm[i] = 0; g.sign[i] = 1; g.shift[i] = 0; }
        for (int i = 0; i < d; ++i) {
            int p;
            if (!(iss >> p)) return false;
            g.perm[i] = (uint8_t)p;
        }
        for (int i = 0; i < d; ++i) {
            int s;
            if (!(iss >> s)) return false;
            g.sign[i] = (int8_t)(s >= 0 ? 1 : -1);
        }
        for (int i = 0; i < d; ++i) {
            int t;
            if (!(iss >> t)) return false;
            g.shift[i] = (uint8_t)(((t % 7) + 7) % 7);
        }
        gens.push_back(g);
    }
    return true;
}

static void build_delta_vecs(int d, std::vector<std::vector<int8_t>>& deltas) {
    int p3 = 1;
    for (int i = 0; i < d; ++i) p3 *= 3;
    deltas.reserve(p3 - 1);
    for (int m = 0; m < p3; ++m) {
        std::vector<int8_t> v(d);
        int t = m;
        bool all0 = true;
        for (int i = 0; i < d; ++i) {
            int r = t % 3;
            t /= 3;
            v[i] = (int8_t)(r == 0 ? 0 : (r == 1 ? 1 : 6)); // 0, +1, -1 mod 7
            if (v[i] != 0) all0 = false;
        }
        if (!all0) deltas.push_back(std::move(v));
    }
}

static int cmd_orbit(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: a2_engine orbit <d> <gens_file> <out_graph> [max_order=20000] [threads=10]\n";
        return 1;
    }
    int d = std::stoi(argv[2]);
    std::string gens_file = argv[3];
    std::string out_graph = argv[4];
    int max_order = (argc > 5) ? std::stoi(argv[5]) : 20000;
    int threads = (argc > 6) ? std::min(10, std::stoi(argv[6])) : 10;
    omp_set_num_threads(threads);

    std::vector<GroupElem> gens;
    if (!load_generators(gens_file, d, gens)) {
        std::cerr << "Failed to load generators from " << gens_file << "\n";
        return 1;
    }

    bool overflow = false;
    auto elems = close_group(gens, d, max_order, overflow);
    if (overflow) {
        std::cerr << "Group exceeded max_order=" << max_order << "\n";
        return 2;
    }
    int H_order = (int)elems.size();

    // Check abelianity & pure translation subgroup size
    bool is_abelian = true;
    for (int i = 0; i < H_order && is_abelian; ++i) {
        for (int j = i + 1; j < H_order; ++j) {
            if (!(compose(elems[i], elems[j], d) == compose(elems[j], elems[i], d))) {
                is_abelian = false;
                break;
            }
        }
    }
    int pure_trans = 0;
    for (const auto& e : elems) {
        bool is_id_lin = true;
        for (int i = 0; i < d; ++i) {
            if (e.perm[i] != i || e.sign[i] != 1) { is_id_lin = false; break; }
        }
        if (is_id_lin) pure_trans++;
    }

    uint32_t pow7[MAXD + 1];
    pow7[0] = 1;
    for (int i = 1; i <= d; ++i) pow7[i] = pow7[i - 1] * 7;
    uint32_t N = pow7[d];

    std::vector<int32_t> orb_of(N, -1);
    std::vector<uint32_t> surv_reps;
    std::vector<int32_t> surv_weights;
    std::vector<int32_t> surv_map(N, -1); // vertex idx -> surviving orbit id (-1 if killed)

    std::vector<uint32_t> cur_orb;
    cur_orb.reserve(H_order);
    int total_orbits = 0;

    for (uint32_t v = 0; v < N; ++v) {
        if (orb_of[v] != -1) continue;
        int oid = total_orbits++;
        cur_orb.clear();
        uint8_t xv[MAXD], yv[MAXD];
        decode_pt(v, d, xv);

        bool self_conflict = false;
        for (int g = 0; g < H_order; ++g) {
            uint32_t w = apply_elem(elems[g], xv, d, pow7);
            if (orb_of[w] == -1) {
                orb_of[w] = oid;
                cur_orb.push_back(w);
                if (w != v && !self_conflict) {
                    decode_pt(w, d, yv);
                    if (is_adj_pts(xv, yv, d)) self_conflict = true;
                }
            }
        }
        if (!self_conflict) {
            int32_t sid = (int32_t)surv_reps.size();
            surv_reps.push_back(v);
            surv_weights.push_back((int32_t)cur_orb.size());
            for (uint32_t w : cur_orb) surv_map[w] = sid;
        }
    }

    int M = (int)surv_reps.size();
    std::vector<std::vector<int8_t>> deltas;
    build_delta_vecs(d, deltas);
    int Dsz = (int)deltas.size();

    std::vector<std::vector<int32_t>> adj(M);

    #pragma omp parallel for schedule(dynamic, 32)
    for (int a = 0; a < M; ++a) {
        uint8_t xa[MAXD], zn[MAXD];
        decode_pt(surv_reps[a], d, xa);
        std::vector<int32_t> nbrs;
        nbrs.reserve(64);
        for (int k = 0; k < Dsz; ++k) {
            const auto& del = deltas[k];
            uint32_t zidx = 0;
            for (int i = 0; i < d; ++i) {
                zn[i] = (uint8_t)((xa[i] + del[i]) % 7);
                zidx += (uint32_t)zn[i] * pow7[i];
            }
            int32_t b = surv_map[zidx];
            if (b > a) nbrs.push_back(b);
        }
        std::sort(nbrs.begin(), nbrs.end());
        nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
        adj[a] = std::move(nbrs);
    }

    uint64_t edge_cnt = 0;
    uint64_t total_surv_wt = 0;
    for (int a = 0; a < M; ++a) {
        edge_cnt += adj[a].size();
        total_surv_wt += surv_weights[a];
    }

    std::ofstream out(out_graph, std::ios::binary);
    // Simple clean text header + binary or pure text format; text is easy & fast for <= 20k vertices
    // Actually write pure ASCII with fast buffered I/O (or compact binary)
    // Let's write a clean binary format!
    // Magic: "A2GR" (4 bytes)
    // Header: int32 d, H_order, pure_trans, is_abelian, total_orbits, M; uint64 edge_cnt, total_surv_wt
    // Then M int32 weights, M uint32 reps, then for each a: int32 deg, deg int32 neighbors (>a)
    out.write("A2GR", 4);
    int32_t hdr[6] = {d, H_order, pure_trans, is_abelian ? 1 : 0, total_orbits, M};
    out.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
    out.write(reinterpret_cast<const char*>(&edge_cnt), sizeof(edge_cnt));
    out.write(reinterpret_cast<const char*>(&total_surv_wt), sizeof(total_surv_wt));
    out.write(reinterpret_cast<const char*>(surv_weights.data()), M * sizeof(int32_t));
    out.write(reinterpret_cast<const char*>(surv_reps.data()), M * sizeof(uint32_t));
    for (int a = 0; a < M; ++a) {
        int32_t deg = (int32_t)adj[a].size();
        out.write(reinterpret_cast<const char*>(&deg), sizeof(deg));
        if (deg > 0)
            out.write(reinterpret_cast<const char*>(adj[a].data()), deg * sizeof(int32_t));
    }

    std::cout << "ORBIT_GRAPH d=" << d << " |H|=" << H_order
              << " pure_trans=" << pure_trans
              << " abelian=" << (is_abelian ? 1 : 0)
              << " total_orbits=" << total_orbits
              << " surv_orbits=" << M
              << " surv_wt=" << total_surv_wt
              << " edges=" << edge_cnt << "\n";
    return 0;
}

static int cmd_decode_orbit(int argc, char** argv) {
    // decode_orbit <d> <gens_file> <reps_file> <out_txt>
    if (argc < 6) {
        std::cerr << "Usage: a2_engine decode_orbit <d> <gens_file> <reps_file> <out_txt> [max_order=20000]\n";
        return 1;
    }
    int d = std::stoi(argv[2]);
    std::string gens_file = argv[3];
    std::string reps_file = argv[4];
    std::string out_txt = argv[5];
    int max_order = (argc > 6) ? std::stoi(argv[6]) : 20000;

    std::vector<GroupElem> gens;
    if (!load_generators(gens_file, d, gens)) return 1;
    bool overflow = false;
    auto elems = close_group(gens, d, max_order, overflow);
    if (overflow) return 2;

    uint32_t pow7[MAXD + 1];
    pow7[0] = 1;
    for (int i = 1; i <= d; ++i) pow7[i] = pow7[i - 1] * 7;

    std::ifstream rin(reps_file);
    std::vector<uint32_t> reps;
    uint32_t r;
    while (rin >> r) reps.push_back(r);

    std::unordered_set<uint32_t> pts_set;
    std::vector<uint32_t> pts;
    uint8_t xv[MAXD];
    for (uint32_t rep : reps) {
        decode_pt(rep, d, xv);
        for (const auto& g : elems) {
            uint32_t w = apply_elem(g, xv, d, pow7);
            if (pts_set.insert(w).second) pts.push_back(w);
        }
    }
    std::sort(pts.begin(), pts.end());

    // Zero-float pairwise check
    std::vector<std::vector<uint8_t>> coords(pts.size(), std::vector<uint8_t>(d));
    for (size_t i = 0; i < pts.size(); ++i) decode_pt(pts[i], d, coords[i].data());

    uint64_t bad = 0;
    for (size_t i = 0; i < pts.size(); ++i) {
        for (size_t j = i + 1; j < pts.size(); ++j) {
            if (is_adj_pts(coords[i].data(), coords[j].data(), d)) bad++;
        }
    }

    std::ofstream out(out_txt);
    for (size_t i = 0; i < pts.size(); ++i) {
        for (int k = 0; k < d; ++k) {
            if (k) out << ' ';
            out << (int)coords[i][k];
        }
        out << '\n';
    }
    std::cout << "DECODED_ORBIT d=" << d << " M=" << pts.size() << " edges=" << bad << "\n";
    return (bad == 0) ? 0 : 3;
}

// Track 2: Parity-check matrix P of size r x d over F_7 (r = d - k, |L| = 7^k, N_cosets = 7^r)
// Check independence of L = ker(P) and compute connection set size |S_P| and Hoffman bound via exact 7^r DFT!
static void dft_7r(int r, std::vector<double>& re, std::vector<double>& im) {
    static const double cos7[7] = {
        1.0,
        std::cos(2.0 * M_PI * 1.0 / 7.0),
        std::cos(2.0 * M_PI * 2.0 / 7.0),
        std::cos(2.0 * M_PI * 3.0 / 7.0),
        std::cos(2.0 * M_PI * 4.0 / 7.0),
        std::cos(2.0 * M_PI * 5.0 / 7.0),
        std::cos(2.0 * M_PI * 6.0 / 7.0)
    };
    static const double sin7[7] = {
        0.0,
        -std::sin(2.0 * M_PI * 1.0 / 7.0),
        -std::sin(2.0 * M_PI * 2.0 / 7.0),
        -std::sin(2.0 * M_PI * 3.0 / 7.0),
        -std::sin(2.0 * M_PI * 4.0 / 7.0),
        -std::sin(2.0 * M_PI * 5.0 / 7.0),
        -std::sin(2.0 * M_PI * 6.0 / 7.0)
    };
    int N = 1;
    for (int i = 0; i < r; ++i) N *= 7;
    int stride = 1;
    for (int ax = 0; ax < r; ++ax) {
        int block = stride * 7;
        for (int base = 0; base < N; base += block) {
            for (int off = 0; off < stride; ++off) {
                double xr[7], xi[7], yr[7], yi[7];
                for (int a = 0; a < 7; ++a) {
                    xr[a] = re[base + off + a * stride];
                    xi[a] = im[base + off + a * stride];
                }
                for (int k = 0; k < 7; ++k) {
                    double sr = 0.0, si = 0.0;
                    for (int a = 0; a < 7; ++a) {
                        int t = (a * k) % 7;
                        sr += xr[a] * cos7[t] - xi[a] * sin7[t];
                        si += xr[a] * sin7[t] + xi[a] * cos7[t];
                    }
                    yr[k] = sr;
                    yi[k] = si;
                }
                for (int k = 0; k < 7; ++k) {
                    re[base + off + k * stride] = yr[k];
                    im[base + off + k * stride] = yi[k];
                }
            }
        }
        stride = block;
    }
}

static int cmd_coset_search(int argc, char** argv) {
    // coset_search <d> <k> <n_samples> <seed> <out_top_json> [threads=10] [top_keep=20]
    if (argc < 6) {
        std::cerr << "Usage: a2_engine coset_search <d> <k> <n_samples> <seed> <out_file> [threads=10] [top_keep=20]\n";
        return 1;
    }
    int d = std::stoi(argv[2]);
    int k = std::stoi(argv[3]);
    int n_samples = std::stoi(argv[4]);
    uint64_t seed = std::stoull(argv[5]);
    std::string out_file = argv[6];
    int threads = (argc > 7) ? std::min(10, std::stoi(argv[7])) : 10;
    int top_keep = (argc > 8) ? std::stoi(argv[8]) : 20;
    omp_set_num_threads(threads);

    int r = d - k;
    int N_cosets = 1;
    for (int i = 0; i < r; ++i) N_cosets *= 7;

    // Precompute half of {-1, 0, 1}^d \ {0} (first nonzero entry is +1)
    int p3 = 1;
    for (int i = 0; i < d; ++i) p3 *= 3;
    std::vector<std::vector<int8_t>> half_u;
    half_u.reserve((p3 - 1) / 2);
    for (int m = 0; m < p3; ++m) {
        std::vector<int8_t> u(d);
        int t = m;
        int first_nz = 0;
        for (int i = 0; i < d; ++i) {
            int rem = t % 3;
            t /= 3;
            u[i] = (int8_t)(rem == 0 ? 0 : (rem == 1 ? 1 : -1));
            if (first_nz == 0 && u[i] != 0) first_nz = u[i];
        }
        if (first_nz == 1) half_u.push_back(std::move(u));
    }
    int Hsz = (int)half_u.size();

    uint32_t pow7r[MAXD + 1];
    pow7r[0] = 1;
    for (int i = 1; i <= r; ++i) pow7r[i] = pow7r[i - 1] * 7;

    struct Cand {
        double hoffman;
        int deg_sp;
        int64_t L_val;
        std::vector<uint8_t> P; // r * d
        bool operator<(const Cand& o) const {
            if (hoffman != o.hoffman) return hoffman > o.hoffman;
            return deg_sp < o.deg_sp;
        }
    };

    std::vector<std::vector<Cand>> thread_best(threads);
    uint64_t valid_count = 0;

    #pragma omp parallel reduction(+:valid_count)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed + 0x9e3779b97f4a7c15ULL * (uint64_t)(tid + 1));
        std::vector<uint8_t> P(r * d);
        std::vector<uint8_t> seen_sp(N_cosets, 0);
        std::vector<double> f_re(N_cosets, 0.0), f_im(N_cosets, 0.0);
        std::vector<int> cols(d);
        std::vector<Cand> local;

        #pragma omp for schedule(dynamic, 256)
        for (int s = 0; s < n_samples; ++s) {
            // Generate random systematic [I_r | A] with random column permutation
            std::iota(cols.begin(), cols.end(), 0);
            for (int i = d - 1; i > 0; --i) {
                int j = (int)(rng() % (i + 1));
                std::swap(cols[i], cols[j]);
            }
            std::fill(P.begin(), P.end(), 0);
            for (int i = 0; i < r; ++i) P[i * d + cols[i]] = 1;
            for (int j = r; j < d; ++j) {
                int c = cols[j];
                for (int i = 0; i < r; ++i) {
                    P[i * d + c] = (uint8_t)(rng() % 7);
                }
            }

            // Check independence: P u != 0 mod 7 for all u in half_u
            bool indep = true;
            for (int hi = 0; hi < Hsz; ++hi) {
                const auto& u = half_u[hi];
                bool all0 = true;
                for (int i = 0; i < r; ++i) {
                    int acc = 0;
                    const uint8_t* Prow = &P[i * d];
                    for (int j = 0; j < d; ++j) acc += (int)Prow[j] * (int)u[j];
                    int modv = ((acc % 7) + 7) % 7;
                    if (modv != 0) { all0 = false; break; }
                }
                if (all0) { indep = false; break; }
            }
            if (!indep) continue;
            valid_count++;

            // Compute connection set S_P
            std::fill(seen_sp.begin(), seen_sp.end(), 0);
            int deg_sp = 0;
            for (int hi = 0; hi < Hsz; ++hi) {
                const auto& u = half_u[hi];
                uint32_t idx_pos = 0, idx_neg = 0;
                for (int i = 0; i < r; ++i) {
                    int acc = 0;
                    const uint8_t* Prow = &P[i * d];
                    for (int j = 0; j < d; ++j) acc += (int)Prow[j] * (int)u[j];
                    int mp = ((acc % 7) + 7) % 7;
                    int mn = (7 - mp) % 7;
                    idx_pos += (uint32_t)mp * pow7r[i];
                    idx_neg += (uint32_t)mn * pow7r[i];
                }
                if (!seen_sp[idx_pos]) { seen_sp[idx_pos] = 1; deg_sp++; }
                if (!seen_sp[idx_neg]) { seen_sp[idx_neg] = 1; deg_sp++; }
            }

            // Exact Hoffman bound via complex 7^r DFT
            for (int idx = 0; idx < N_cosets; ++idx) {
                f_re[idx] = seen_sp[idx] ? 1.0 : 0.0;
                f_im[idx] = 0.0;
            }
            dft_7r(r, f_re, f_im);
            double min_eig = 1e18;
            for (int idx = 1; idx < N_cosets; ++idx) {
                if (f_re[idx] < min_eig) min_eig = f_re[idx];
            }
            double hoff = (double)N_cosets * (-min_eig) / ((double)deg_sp - min_eig);
            Cand c;
            c.hoffman = hoff;
            c.deg_sp = deg_sp;
            c.L_val = 1;
            for (int t = 0; t < k; ++t) c.L_val *= 7;
            c.P = P;
            local.push_back(std::move(c));
            if ((int)local.size() > top_keep * 4) {
                std::sort(local.begin(), local.end());
                local.resize(top_keep);
            }
        }
        std::sort(local.begin(), local.end());
        if ((int)local.size() > top_keep) local.resize(top_keep);
        thread_best[tid] = std::move(local);
    }

    std::vector<Cand> all;
    for (auto& v : thread_best) all.insert(all.end(), v.begin(), v.end());
    std::sort(all.begin(), all.end());
    if ((int)all.size() > top_keep) all.resize(top_keep);

    std::ofstream out(out_file);
    out << "# d=" << d << " k=" << k << " |L|=7^" << k << " N_cosets=" << N_cosets
        << " valid=" << valid_count << "/" << n_samples << "\n";
    for (size_t idx = 0; idx < all.size(); ++idx) {
        const auto& c = all[idx];
        out << std::fixed << std::setprecision(6) << c.hoffman << " " << c.deg_sp << " "
            << (c.hoffman * c.L_val);
        for (uint8_t v : c.P) out << " " << (int)v;
        out << "\n";
    }
    std::cout << "COSET_SEARCH d=" << d << " k=" << k << " valid=" << valid_count << "/" << n_samples;
    if (!all.empty()) {
        std::cout << " best_hoffman=" << std::fixed << std::setprecision(4) << all[0].hoffman
                  << " (M_ub=" << (all[0].hoffman * all[0].L_val) << ", deg_sp=" << all[0].deg_sp << ")";
    }
    std::cout << "\n";
    return 0;
}

static int cmd_coset_graph(int argc, char** argv) {
    // coset_graph <d> <k> <P_file> <out_graph> [threads=10]
    // P_file has r*d ints mod 7
    if (argc < 6) {
        std::cerr << "Usage: a2_engine coset_graph <d> <k> <P_file> <out_graph> [threads=10]\n";
        return 1;
    }
    int d = std::stoi(argv[2]);
    int k = std::stoi(argv[3]);
    std::string P_file = argv[4];
    std::string out_graph = argv[5];
    int threads = (argc > 6) ? std::min(10, std::stoi(argv[6])) : 10;
    omp_set_num_threads(threads);

    int r = d - k;
    std::ifstream pin(P_file);
    std::vector<uint8_t> P(r * d);
    for (int i = 0; i < r * d; ++i) {
        int val;
        if (!(pin >> val)) return 1;
        P[i] = (uint8_t)(((val % 7) + 7) % 7);
    }

    int N_cosets = 1;
    for (int i = 0; i < r; ++i) N_cosets *= 7;
    uint32_t pow7r[MAXD + 1];
    pow7r[0] = 1;
    for (int i = 1; i <= r; ++i) pow7r[i] = pow7r[i - 1] * 7;

    int L_sz = 1;
    for (int i = 0; i < k; ++i) L_sz *= 7;

    // Verify independence and extract S_P
    int p3 = 1;
    for (int i = 0; i < d; ++i) p3 *= 3;
    std::vector<uint8_t> seen_sp(N_cosets, 0);
    std::vector<uint32_t> sp_list;

    for (int m = 0; m < p3; ++m) {
        int8_t u[MAXD];
        int t = m;
        bool all0 = true;
        for (int i = 0; i < d; ++i) {
            int rem = t % 3; t /= 3;
            u[i] = (int8_t)(rem == 0 ? 0 : (rem == 1 ? 1 : -1));
            if (u[i] != 0) all0 = false;
        }
        if (all0) continue;
        uint32_t sidx = 0;
        for (int i = 0; i < r; ++i) {
            int acc = 0;
            for (int j = 0; j < d; ++j) acc += (int)P[i * d + j] * (int)u[j];
            int mv = ((acc % 7) + 7) % 7;
            sidx += (uint32_t)mv * pow7r[i];
        }
        if (sidx == 0) {
            std::cerr << "ERROR: L is NOT independent!\n";
            return 2;
        }
        if (!seen_sp[sidx]) {
            seen_sp[sidx] = 1;
            sp_list.push_back(sidx);
        }
    }

    // Build Cayley conflict graph on [0, N_cosets)
    std::vector<std::vector<int32_t>> adj(N_cosets);
    #pragma omp parallel for schedule(dynamic, 32)
    for (int a = 0; a < N_cosets; ++a) {
        uint8_t sa[MAXD], sb[MAXD];
        decode_pt((uint32_t)a, r, sa);
        std::vector<int32_t> nbrs;
        nbrs.reserve(sp_list.size() / 2 + 8);
        for (uint32_t sidx : sp_list) {
            decode_pt(sidx, r, sb);
            uint32_t b = 0;
            for (int i = 0; i < r; ++i) {
                uint8_t c = (uint8_t)((sa[i] + sb[i]) % 7);
                b += (uint32_t)c * pow7r[i];
            }
            if ((int)b > a) nbrs.push_back((int32_t)b);
        }
        std::sort(nbrs.begin(), nbrs.end());
        adj[a] = std::move(nbrs);
    }

    uint64_t edge_cnt = 0;
    for (int a = 0; a < N_cosets; ++a) edge_cnt += adj[a].size();
    std::vector<int32_t> weights(N_cosets, L_sz);
    std::vector<uint32_t> reps(N_cosets);
    std::iota(reps.begin(), reps.end(), 0);

    std::ofstream out(out_graph, std::ios::binary);
    out.write("A2GR", 4);
    int32_t hdr[6] = {d, L_sz, L_sz, 1, N_cosets, N_cosets};
    out.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
    out.write(reinterpret_cast<const char*>(&edge_cnt), sizeof(edge_cnt));
    uint64_t total_wt = (uint64_t)N_cosets * (uint64_t)L_sz;
    out.write(reinterpret_cast<const char*>(&total_wt), sizeof(total_wt));
    out.write(reinterpret_cast<const char*>(weights.data()), N_cosets * sizeof(int32_t));
    out.write(reinterpret_cast<const char*>(reps.data()), N_cosets * sizeof(uint32_t));
    for (int a = 0; a < N_cosets; ++a) {
        int32_t deg = (int32_t)adj[a].size();
        out.write(reinterpret_cast<const char*>(&deg), sizeof(deg));
        if (deg > 0)
            out.write(reinterpret_cast<const char*>(adj[a].data()), deg * sizeof(int32_t));
    }

    std::cout << "COSET_GRAPH d=" << d << " k=" << k << " |L|=" << L_sz
              << " N_cosets=" << N_cosets << " deg_sp=" << sp_list.size()
              << " edges=" << edge_cnt << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Subcommands: orbit | decode_orbit | coset_search | coset_graph\n";
        return 1;
    }
    std::string sub = argv[1];
    if (sub == "orbit") return cmd_orbit(argc, argv);
    if (sub == "decode_orbit") return cmd_decode_orbit(argc, argv);
    if (sub == "coset_search") return cmd_coset_search(argc, argv);
    if (sub == "coset_graph") return cmd_coset_graph(argc, argv);
    std::cerr << "Unknown subcommand: " << sub << "\n";
    return 1;
}
