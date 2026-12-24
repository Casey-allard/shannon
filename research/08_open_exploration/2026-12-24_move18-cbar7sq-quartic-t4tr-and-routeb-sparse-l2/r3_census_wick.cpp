// Move 18 Track 1 (Part C1): Exact exhaustive r=3 edge-free census over ALL 7^9 = 40,353,607
// matrices M in F_7^{3x3} using OpenMP (32c CPU, CUDA_VISIBLE_DEVICES="").
//
// Zero-loss exact equivalence: P = [I_3 | M] is edge-free iff for all y in {-1,0,1}^3 \ {0}
// (13 canonical nonzero vectors up to sign), M*y mod 7 is NOT in {0, 1, 6}^3.
//
// For every edge-free M:
//   - Compute W(xi) over all 343 points xi in F_7^3 via uint8 LUT
//   - Compute f_0(z) via 3 separable length-7 DFT passes (exact)
//   - If n_Z > 0, compute 128-bit invariant hash of (n_Z, n_core, sorted W, sorted f_0)
//     and deduplicate per-thread, then merge globally.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <vector>
#include <omp.h>

static constexpr int Q = 7;
static constexpr int N = 343;
static constexpr double PI = 3.14159265358979323846;

struct Key128 {
    uint64_t hi, lo;
    bool operator==(const Key128& o) const { return hi == o.hi && lo == o.lo; }
};

struct Key128Hash {
    size_t operator()(const Key128& k) const {
        uint64_t x = k.hi ^ (k.lo + 0x9e3779b97f4a7c15ULL + (k.hi << 6) + (k.hi >> 2));
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return static_cast<size_t>(x ^ (x >> 31));
    }
};

struct ClassInfo {
    uint64_t count;
    int rep_M[9];
    int n_Z;
    int n_core;
    double R2;
};

static inline uint64_t mix64(uint64_t h, uint64_t v) {
    h ^= v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    return h;
}

static inline Key128 hash_sig(int n_Z, int n_core, const std::array<int64_t, N>& qW, const std::array<int64_t, N>& qF) {
    uint64_t h1 = 0x243f6a8885a308d3ULL;
    uint64_t h2 = 0x13198a2e03707344ULL;
    h1 = mix64(h1, static_cast<uint64_t>(n_Z));
    h2 = mix64(h2, static_cast<uint64_t>(n_core));
    for (int i = 0; i < N; ++i) {
        h1 = mix64(h1, static_cast<uint64_t>(qW[i]));
        h2 = mix64(h2, static_cast<uint64_t>(qF[i]));
    }
    // Cross mix
    uint64_t o1 = mix64(h1, h2);
    uint64_t o2 = mix64(h2, h1 ^ 0x9e3779b97f4a7c15ULL);
    return {o1, o2};
}

int main(int argc, char** argv) {
    const char* out_path = (argc > 1) ? argv[1] : "r3_census_classes.json";
    double t0 = omp_get_wtime();

    // Constants for C_7
    const double beta0 = 1.0 / (2.0 * std::cos(PI / 7.0));
    const double vbar = 1.0 + 2.0 * beta0;
    const double vbar6 = std::pow(vbar, 6);
    const double u1 = (1.0 + 2.0 * beta0 * std::cos(2.0 * PI / 7.0)) / vbar;
    const double u2 = (1.0 + 2.0 * beta0 * std::cos(4.0 * PI / 7.0)) / vbar;
    const double W7[7] = {1.0, u1, u2, 0.0, 0.0, u2, u1};
    // Mask: residue in {0, 1, 6} -> 1, else 0
    uint8_t is_small[7] = {1, 1, 0, 0, 0, 0, 1};

    // 13 canonical nonzero ternary vectors y in {-1, 0, 1}^3 (first nonzero +1)
    int y_vecs[13][3];
    int ny = 0;
    for (int y0 = -1; y0 <= 1; ++y0) {
        for (int y1 = -1; y1 <= 1; ++y1) {
            for (int y2 = -1; y2 <= 1; ++y2) {
                if (y0 == 0 && y1 == 0 && y2 == 0) continue;
                int first = (y0 != 0) ? y0 : ((y1 != 0) ? y1 : y2);
                if (first == 1) {
                    y_vecs[ny][0] = y0;
                    y_vecs[ny][1] = y1;
                    y_vecs[ny][2] = y2;
                    ++ny;
                }
            }
        }
    }
    if (ny != 13) return 2;

    // Precompute DFT tables for length-7 inverse DFT: exp(+2pi i k x / 7)
    double c7[7][7], s7[7][7];
    for (int x = 0; x < 7; ++x) {
        for (int k = 0; k < 7; ++k) {
            double ang = 2.0 * PI * (x * k) / 7.0;
            c7[x][k] = std::cos(ang);
            s7[x][k] = std::sin(ang);
        }
    }

    // Precompute coordinates of all 343 points and W7(x0)*W7(x1)*W7(x2)
    uint8_t X[N][3];
    double W_base[N];
    uint8_t zero_base[N];
    for (int i = 0; i < N; ++i) {
        int x0 = i / 49;
        int x1 = (i / 7) % 7;
        int x2 = i % 7;
        X[i][0] = static_cast<uint8_t>(x0);
        X[i][1] = static_cast<uint8_t>(x1);
        X[i][2] = static_cast<uint8_t>(x2);
        double wb = W7[x0] * W7[x1] * W7[x2];
        W_base[i] = wb;
        zero_base[i] = (wb == 0.0) ? 1 : 0;
    }

    // Precompute mod-7 add table (max index 6*6*3 = 108 < 128)
    uint8_t mod7_lut[128];
    for (int v = 0; v < 128; ++v) mod7_lut[v] = static_cast<uint8_t>(v % 7);

    // Parallelize over outer 7^3 = 343 choices of row 0 (m00, m01, m02) — or even 7^4 = 2401
    // Row-wise representation: M[r][c] in 0..6
    const int n_threads = omp_get_max_threads();
    std::vector<std::unordered_map<Key128, ClassInfo, Key128Hash>> local_maps(n_threads);
    uint64_t total_scanned = 0;
    uint64_t total_ef = 0;
    uint64_t total_ef_z = 0;

    #pragma omp parallel reduction(+:total_scanned, total_ef, total_ef_z)
    {
        int tid = omp_get_thread_num();
        auto& lmap = local_maps[tid];
        lmap.reserve(1024);

        double W[N];
        double re0[N], im0[N], re1[N], im1[N];
        std::array<int64_t, N> qW, qF;

        #pragma omp for schedule(dynamic, 4)
        for (int outer = 0; outer < 2401; ++outer) {
            int m00 = (outer / 343) % 7;
            int m01 = (outer / 49) % 7;
            int m02 = (outer / 7) % 7;
            int m10 = outer % 7;

            // Pre-check row 0 dot products for all 13 canonical vectors
            uint8_t r0_ok[13];
            for (int t = 0; t < 13; ++t) {
                int v0 = (m00 * y_vecs[t][0] + m01 * y_vecs[t][1] + m02 * y_vecs[t][2] + 49) % 7;
                r0_ok[t] = is_small[v0];
            }

            // Precompute column products for row 0? Actually inner loop is 7^5 = 16,807
            for (int m11 = 0; m11 < 7; ++m11) {
                for (int m12 = 0; m12 < 7; ++m12) {
                    // Check which of the 13 vectors already have row 0 AND row 1 in {0,1,6}
                    int active_t[13];
                    int n_act = 0;
                    for (int t = 0; t < 13; ++t) {
                        if (!r0_ok[t]) continue;
                        int v1 = (m10 * y_vecs[t][0] + m11 * y_vecs[t][1] + m12 * y_vecs[t][2] + 49) % 7;
                        if (is_small[v1]) active_t[n_act++] = t;
                    }

                    // If n_act == 0, ALL 343 completions of row 2 are edge-free!
                    for (int m20 = 0; m20 < 7; ++m20) {
                        for (int m21 = 0; m21 < 7; ++m21) {
                            for (int m22 = 0; m22 < 7; ++m22) {
                                total_scanned++;
                                bool edge = false;
                                for (int ai = 0; ai < n_act; ++ai) {
                                    int t = active_t[ai];
                                    int v2 = (m20 * y_vecs[t][0] + m21 * y_vecs[t][1] + m22 * y_vecs[t][2] + 49) % 7;
                                    if (is_small[v2]) { edge = true; break; }
                                }
                                if (edge) continue;
                                total_ef++;

                                // Compute W[xi] for all 343 points
                                int n_core = 0;
                                double R2 = 0.0;
                                for (int i = 0; i < N; ++i) {
                                    if (zero_base[i]) {
                                        W[i] = 0.0;
                                    } else {
                                        int x0 = X[i][0], x1 = X[i][1], x2 = X[i][2];
                                        int c0 = mod7_lut[x0 * m00 + x1 * m10 + x2 * m20];
                                        int c1 = mod7_lut[x0 * m01 + x1 * m11 + x2 * m21];
                                        int c2 = mod7_lut[x0 * m02 + x1 * m12 + x2 * m22];
                                        double wv = W_base[i] * W7[c0] * W7[c1] * W7[c2];
                                        W[i] = wv;
                                        if (i > 0 && wv > 1e-14) {
                                            n_core++;
                                            R2 += wv * wv;
                                        }
                                    }
                                }

                                // 3D separable length-7 inverse DFT of (vbar^6 * W)
                                // Pass 1 along axis 2 (stride 1)
                                for (int a = 0; a < 49; ++a) {
                                    int base = a * 7;
                                    for (int z2 = 0; z2 < 7; ++z2) {
                                        double sr = 0.0, si = 0.0;
                                        for (int k = 0; k < 7; ++k) {
                                            double wk = W[base + k];
                                            sr += wk * c7[z2][k];
                                            si += wk * s7[z2][k];
                                        }
                                        re0[base + z2] = sr;
                                        im0[base + z2] = si;
                                    }
                                }
                                // Pass 2 along axis 1 (stride 7)
                                for (int x0 = 0; x0 < 7; ++x0) {
                                    for (int z2 = 0; z2 < 7; ++z2) {
                                        int base = x0 * 49 + z2;
                                        for (int z1 = 0; z1 < 7; ++z1) {
                                            double sr = 0.0, si = 0.0;
                                            for (int k = 0; k < 7; ++k) {
                                                double r_ = re0[base + k * 7];
                                                double i_ = im0[base + k * 7];
                                                double ck = c7[z1][k], sk = s7[z1][k];
                                                sr += r_ * ck - i_ * sk;
                                                si += r_ * sk + i_ * ck;
                                            }
                                            re1[base + z1 * 7] = sr;
                                            im1[base + z1 * 7] = si;
                                        }
                                    }
                                }
                                // Pass 3 along axis 0 (stride 49) — only real part needed!
                                const double scale = vbar6 / double(N);
                                int n_Z = 0;
                                for (int z12 = 0; z12 < 49; ++z12) {
                                    for (int z0 = 0; z0 < 7; ++z0) {
                                        double sr = 0.0;
                                        for (int k = 0; k < 7; ++k) {
                                            double r_ = re1[k * 49 + z12];
                                            double i_ = im1[k * 49 + z12];
                                            sr += r_ * c7[z0][k] - i_ * s7[z0][k];
                                        }
                                        double fv = sr * scale;
                                        if (fv < 1e-9) n_Z++;
                                        qF[z0 * 49 + z12] = static_cast<int64_t>(std::llround(fv * 1e6));
                                    }
                                }
                                if (n_Z == 0) continue;
                                total_ef_z++;

                                for (int i = 0; i < N; ++i) {
                                    qW[i] = static_cast<int64_t>(std::llround(W[i] * 1e7));
                                }
                                std::sort(qW.begin(), qW.end());
                                std::sort(qF.begin(), qF.end());
                                Key128 key = hash_sig(n_Z, n_core, qW, qF);
                                auto it = lmap.find(key);
                                if (it == lmap.end()) {
                                    ClassInfo ci;
                                    ci.count = 1;
                                    ci.rep_M[0] = m00; ci.rep_M[1] = m01; ci.rep_M[2] = m02;
                                    ci.rep_M[3] = m10; ci.rep_M[4] = m11; ci.rep_M[5] = m12;
                                    ci.rep_M[6] = m20; ci.rep_M[7] = m21; ci.rep_M[8] = m22;
                                    ci.n_Z = n_Z;
                                    ci.n_core = n_core;
                                    ci.R2 = R2;
                                    lmap.emplace(key, ci);
                                } else {
                                    it->second.count++;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Merge thread-local maps
    std::unordered_map<Key128, ClassInfo, Key128Hash> global_map;
    for (const auto& lmap : local_maps) {
        for (const auto& kv : lmap) {
            auto it = global_map.find(kv.first);
            if (it == global_map.end()) {
                global_map.emplace(kv.first, kv.second);
            } else {
                it->second.count += kv.second.count;
            }
        }
    }

    double elapsed = omp_get_wtime() - t0;
    std::vector<ClassInfo> classes;
    classes.reserve(global_map.size());
    uint64_t check_sum = 0;
    for (const auto& kv : global_map) {
        classes.push_back(kv.second);
        check_sum += kv.second.count;
    }
    std::sort(classes.begin(), classes.end(), [](const ClassInfo& a, const ClassInfo& b) {
        if (a.n_Z != b.n_Z) return a.n_Z < b.n_Z;
        if (a.R2 != b.R2) return a.R2 < b.R2;
        return a.count > b.count;
    });

    std::cout << "r=3 census: scanned=" << total_scanned
              << " ef=" << total_ef
              << " ef_with_Z=" << total_ef_z
              << " distinct_classes=" << classes.size()
              << " check_sum=" << check_sum
              << " elapsed=" << elapsed << "s" << std::endl;

    // Write JSON
    std::ofstream f(out_path);
    f << "{\n";
    f << "  \"total_scanned\": " << total_scanned << ",\n";
    f << "  \"edge_free_count\": " << total_ef << ",\n";
    f << "  \"edge_free_with_Z\": " << total_ef_z << ",\n";
    f << "  \"distinct_classes\": " << classes.size() << ",\n";
    f << "  \"threads\": " << n_threads << ",\n";
    f << "  \"elapsed_s\": " << elapsed << ",\n";
    f << "  \"classes\": [\n";
    for (size_t i = 0; i < classes.size(); ++i) {
        const auto& c = classes[i];
        f << "    {\"count\": " << c.count
          << ", \"n_Z\": " << c.n_Z
          << ", \"n_core\": " << c.n_core
          << ", \"R2\": " << c.R2
          << ", \"rep_M\": [[" << c.rep_M[0] << "," << c.rep_M[1] << "," << c.rep_M[2] << "],"
          << "[" << c.rep_M[3] << "," << c.rep_M[4] << "," << c.rep_M[5] << "],"
          << "[" << c.rep_M[6] << "," << c.rep_M[7] << "," << c.rep_M[8] << "]]}";
        if (i + 1 < classes.size()) f << ",";
        f << "\n";
    }
    f << "  ]\n}\n";
    return 0;
}
