#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

static constexpr int D = 6;
static constexpr int K = 7;
static constexpr int N = 117649; // 7^6
static constexpr int DEG = 728;  // 3^6 - 1

static int POW7[D];
static uint32_t adj[N][DEG];

// Fast check of adjacency in C_7^6
inline bool is_adj(int a, int b) {
    if (a == b) return false;
    for (int i = 0; i < D; ++i) {
        int da = (a / POW7[i]) % K;
        int db = (b / POW7[i]) % K;
        int diff = da > db ? da - db : db - da;
        if (diff > 1 && diff < 6) return false;
    }
    return true;
}

static uint8_t coords[N][D];
static uint8_t dist_adj[K][K];

inline bool is_adj_fast(int a, int b) {
    if (a == b) return false;
    const uint8_t* ca = coords[a];
    const uint8_t* cb = coords[b];
    return dist_adj[ca[0]][cb[0]] & dist_adj[ca[1]][cb[1]] &
           dist_adj[ca[2]][cb[2]] & dist_adj[ca[3]][cb[3]] &
           dist_adj[ca[4]][cb[4]] & dist_adj[ca[5]][cb[5]];
}

void init_graph() {
    POW7[0] = 1;
    for (int i = 1; i < D; ++i) POW7[i] = POW7[i - 1] * K;
    for (int a = 0; a < K; ++a)
        for (int b = 0; b < K; ++b) {
            int d = a > b ? a - b : b - a;
            dist_adj[a][b] = (d <= 1 || d == 6) ? 1 : 0;
        }
    for (int v = 0; v < N; ++v) {
        int x = v;
        for (int i = 0; i < D; ++i) {
            coords[v][i] = static_cast<uint8_t>(x % K);
            x /= K;
        }
    }
    int off[729][D];
    int cnt = 0;
    for (int idx = 0; idx < 729; ++idx) {
        int x = idx;
        bool zero = true;
        for (int i = 0; i < D; ++i) {
            int d = (x % 3) - 1;
            x /= 3;
            off[cnt][i] = d;
            if (d != 0) zero = false;
        }
        if (!zero) ++cnt;
    }
    for (int v = 0; v < N; ++v) {
        const uint8_t* cv = coords[v];
        for (int e = 0; e < DEG; ++e) {
            int nb = 0;
            for (int i = 0; i < D; ++i) {
                int c = cv[i] + off[e][i];
                if (c < 0) c += K;
                else if (c >= K) c -= K;
                nb += c * POW7[i];
            }
            adj[v][e] = static_cast<uint32_t>(nb);
        }
    }
}

std::vector<int> load_code(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> pts;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        for (char& ch : line) if (ch == ',') ch = ' ';
        std::istringstream iss(line);
        int v = 0, c, k = 0;
        while (iss >> c) {
            v += c * POW7[k++];
        }
        if (k == D) pts.push_back(v);
    }
    std::sort(pts.begin(), pts.end());
    return pts;
}

// Check if subset cands contains an independent set of size need (exact BnB)
bool has_is_of_size(const int* cands, int n, int need, int start) {
    if (need <= 0) return true;
    if (n - start < need) return false;
    if (need == 1) return true;
    if (need == 2) {
        for (int i = start; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (!is_adj_fast(cands[i], cands[j])) return true;
        return false;
    }
    // General small recursion
    int next_c[256];
    for (int i = start; i < n - need + 1; ++i) {
        int vi = cands[i];
        int m = 0;
        for (int j = i + 1; j < n; ++j) {
            if (!is_adj_fast(vi, cands[j])) {
                next_c[m++] = cands[j];
            }
        }
        if (m >= need - 1 && has_is_of_size(next_c, m, need - 1, 0)) return true;
    }
    return false;
}

// Maximum independent set size in small vector cands (capped at cap or exact)
int max_is_small(const int* cands, int n, int cap = 99) {
    if (n == 0) return 0;
    int best = 0;
    int next_c[512];
    for (int i = 0; i < n && i + best < n; ++i) {
        int vi = cands[i];
        int m = 0;
        for (int j = i + 1; j < n; ++j)
            if (!is_adj_fast(vi, cands[j])) next_c[m++] = cands[j];
        int r = 1 + max_is_small(next_c, m, cap - 1);
        if (r > best) best = r;
        if (best >= cap) return best;
    }
    return best;
}

// Pack pair (a, b) with a < b
inline uint64_t pack2(int a, int b) {
    return (static_cast<uint64_t>(a) << 16) | static_cast<uint64_t>(b);
}
// Pack triple (a, b, c) with a < b < c
inline uint64_t pack3(int a, int b, int c) {
    return (static_cast<uint64_t>(a) << 32) | (static_cast<uint64_t>(b) << 16) | static_cast<uint64_t>(c);
}

void audit_code(const std::string& label, const std::string& path) {
    auto t0 = std::chrono::steady_clock::now();
    auto pts = load_code(path);
    int M = static_cast<int>(pts.size());
    std::vector<int> idx_of(N, -1);
    for (int i = 0; i < M; ++i) idx_of[pts[i]] = i;

    std::vector<uint8_t> cc(N, 0);
    std::vector<uint8_t> in_I(N, 0);
    int conflicts = 0;
    for (int i = 0; i < M; ++i) {
        int u = pts[i];
        in_I[u] = 1;
        for (int e = 0; e < DEG; ++e) {
            int nb = adj[u][e];
            cc[nb]++;
        }
    }
    for (int u : pts) if (cc[u] > 0) conflicts += cc[u];
    conflicts /= 2;

    std::array<int, 20> fhist{};
    std::vector<std::vector<int>> F1(M);
    std::unordered_map<uint64_t, std::vector<int>> F2;
    std::unordered_map<uint64_t, std::vector<int>> F3;
    std::vector<std::vector<int>> f2_nbrs(M);

    int f0 = 0;
    for (int v = 0; v < N; ++v) {
        if (in_I[v]) continue;
        int c = cc[v];
        if (c < 20) fhist[c]++;
        if (c == 0) ++f0;
        else if (c == 1) {
            for (int e = 0; e < DEG; ++e) {
                int id = idx_of[adj[v][e]];
                if (id >= 0) { F1[id].push_back(v); break; }
            }
        } else if (c == 2) {
            int ids[2], k = 0;
            for (int e = 0; e < DEG; ++e) {
                int id = idx_of[adj[v][e]];
                if (id >= 0) { ids[k++] = id; if (k == 2) break; }
            }
            if (ids[0] > ids[1]) std::swap(ids[0], ids[1]);
            uint64_t key = pack2(ids[0], ids[1]);
            auto& vec = F2[key];
            if (vec.empty()) {
                f2_nbrs[ids[0]].push_back(ids[1]);
                f2_nbrs[ids[1]].push_back(ids[0]);
            }
            vec.push_back(v);
        } else if (c == 3) {
            int ids[3], k = 0;
            for (int e = 0; e < DEG; ++e) {
                int id = idx_of[adj[v][e]];
                if (id >= 0) { ids[k++] = id; if (k == 3) break; }
            }
            std::sort(ids, ids + 3);
            F3[pack3(ids[0], ids[1], ids[2])].push_back(v);
        }
    }

    // 1-out / 2-in exact
    int imp_1_2 = 0;
    int neut_1_1 = 0;
    int max_f1 = 0;
    int u_with_f1 = 0;
    for (int u = 0; u < M; ++u) {
        int s = static_cast<int>(F1[u].size());
        neut_1_1 += s;
        if (s > 0) ++u_with_f1;
        if (s > max_f1) max_f1 = s;
        if (s >= 2 && has_is_of_size(F1[u].data(), s, 2, 0)) {
            ++imp_1_2;
        }
    }

    // 2-out / 3-in EXACT over ALL C(M, 2) pairs!
    int imp_2_3 = 0;
    int neut_2_2_coupled = 0;
    int pairs_checked_2_3 = 0;
    int max_cuv = 0;
    std::vector<int> buf;
    buf.reserve(64);
    for (int u = 0; u < M; ++u) {
        int su = static_cast<int>(F1[u].size());
        for (int v = u + 1; v < M; ++v) {
            int sv = static_cast<int>(F1[v].size());
            auto it = F2.find(pack2(u, v));
            int s2 = (it != F2.end()) ? static_cast<int>(it->second.size()) : 0;
            int tot = su + sv + s2;
            if (tot < 2) continue;
            if (s2 > 0) {
                buf.clear();
                buf.insert(buf.end(), F1[u].begin(), F1[u].end());
                buf.insert(buf.end(), F1[v].begin(), F1[v].end());
                buf.insert(buf.end(), it->second.begin(), it->second.end());
                // Check coupled 2-out/2-in (not just one from F1[u] and one from F1[v])
                bool coupled = false;
                if (s2 >= 2 && has_is_of_size(it->second.data(), s2, 2, 0)) coupled = true;
                else {
                    for (int x : it->second) {
                        for (int y : F1[u]) if (!is_adj_fast(x, y)) { coupled = true; break; }
                        if (coupled) break;
                        for (int y : F1[v]) if (!is_adj_fast(x, y)) { coupled = true; break; }
                        if (coupled) break;
                    }
                }
                if (coupled) ++neut_2_2_coupled;
                if (tot >= 3) {
                    if (tot > max_cuv) max_cuv = tot;
                    ++pairs_checked_2_3;
                    if (has_is_of_size(buf.data(), tot, 3, 0)) ++imp_2_3;
                }
            } else {
                if (tot >= 3) {
                    // Only possible if F1[u] or F1[v] itself has a 2-IS (already caught by 1-2)
                    // Still check unconditionally for completeness
                    buf.clear();
                    buf.insert(buf.end(), F1[u].begin(), F1[u].end());
                    buf.insert(buf.end(), F1[v].begin(), F1[v].end());
                    if (tot > max_cuv) max_cuv = tot;
                    ++pairs_checked_2_3;
                    if (has_is_of_size(buf.data(), tot, 3, 0)) ++imp_2_3;
                }
            }
        }
    }

    // 3-out / 4-in EXACT over ALL connected triples (provably exhaustive if f0=imp_1_2=imp_2_3=0)!
    int imp_3_4 = 0;
    long long triples_connected = 0;
    long long triples_checked_3_4 = 0;
    int max_cuvw = 0;
    if (f0 == 0 && imp_1_2 == 0 && imp_2_3 == 0) {
        // Deduplicate connected triples using sorted packing
        std::vector<uint64_t> triples;
        triples.reserve(F3.size() + 200000);
        for (const auto& kv : F3) triples.push_back(kv.first);
        // Any triple (a,b,c) with at least two pairs in F2
        for (int u = 0; u < M; ++u) {
            auto& nb = f2_nbrs[u];
            int d = static_cast<int>(nb.size());
            for (int i = 0; i < d; ++i) {
                int a = nb[i];
                for (int j = i + 1; j < d; ++j) {
                    int b = nb[j];
                    int t[3] = {u, a, b};
                    std::sort(t, t + 3);
                    triples.push_back(pack3(t[0], t[1], t[2]));
                }
            }
        }
        std::sort(triples.begin(), triples.end());
        triples.erase(std::unique(triples.begin(), triples.end()), triples.end());
        triples_connected = static_cast<long long>(triples.size());

        std::vector<int> cbuf;
        cbuf.reserve(128);
        for (uint64_t key : triples) {
            int u = static_cast<int>((key >> 32) & 0xffff);
            int v = static_cast<int>((key >> 16) & 0xffff);
            int w = static_cast<int>(key & 0xffff);
            auto it_uv = F2.find(pack2(u, v));
            auto it_uw = F2.find(pack2(u, w));
            auto it_vw = F2.find(pack2(v, w));
            auto it_uvw = F3.find(key);
            int s_uv = it_uv != F2.end() ? (int)it_uv->second.size() : 0;
            int s_uw = it_uw != F2.end() ? (int)it_uw->second.size() : 0;
            int s_vw = it_vw != F2.end() ? (int)it_vw->second.size() : 0;
            int s_uvw = it_uvw != F3.end() ? (int)it_uvw->second.size() : 0;
            int tot = (int)F1[u].size() + (int)F1[v].size() + (int)F1[w].size()
                    + s_uv + s_uw + s_vw + s_uvw;
            if (tot < 4) continue;
            // Also check connectivity via nonempty F2/F3 (already guaranteed, but check 4-IS)
            if (s_uvw == 0 && ((s_uv > 0) + (s_uw > 0) + (s_vw > 0) < 2)) continue;
            cbuf.clear();
            cbuf.insert(cbuf.end(), F1[u].begin(), F1[u].end());
            cbuf.insert(cbuf.end(), F1[v].begin(), F1[v].end());
            cbuf.insert(cbuf.end(), F1[w].begin(), F1[w].end());
            if (s_uv) cbuf.insert(cbuf.end(), it_uv->second.begin(), it_uv->second.end());
            if (s_uw) cbuf.insert(cbuf.end(), it_uw->second.begin(), it_uw->second.end());
            if (s_vw) cbuf.insert(cbuf.end(), it_vw->second.begin(), it_vw->second.end());
            if (s_uvw) cbuf.insert(cbuf.end(), it_uvw->second.begin(), it_uvw->second.end());
            if ((int)cbuf.size() > max_cuvw) max_cuvw = (int)cbuf.size();
            ++triples_checked_3_4;
            if (has_is_of_size(cbuf.data(), (int)cbuf.size(), 4, 0)) {
                ++imp_3_4;
                if (imp_3_4 == 1) {
                    std::cout << "  FOUND 3-out/4-in move on triple (" << u << "," << v << "," << w << ") tot=" << cbuf.size() << "\n";
                }
            }
        }
    }

    // Slice release residual free-set sizes for 1-slice and 2-consecutive-slice
    // Find most asymmetric coordinate
    int best_c = 0, best_span = -1;
    std::array<int, K> hist_best{};
    for (int c = 0; c < D; ++c) {
        std::array<int, K> h{};
        for (int u : pts) h[coords[u][c]]++;
        int mn = *std::min_element(h.begin(), h.end());
        int mx = *std::max_element(h.begin(), h.end());
        if (mx - mn > best_span) { best_span = mx - mn; best_c = c; hist_best = h; }
    }

    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "{\n";
    std::cout << "  \"label\": \"" << label << "\",\n";
    std::cout << "  \"M\": " << M << ",\n";
    std::cout << "  \"conflicts\": " << conflicts << ",\n";
    std::cout << "  \"F0\": " << f0 << ",\n";
    std::cout << "  \"F1_total\": " << neut_1_1 << ", \"F1_vertices\": " << u_with_f1 << ", \"F1_max\": " << max_f1 << ",\n";
    std::cout << "  \"F2_total\": " << fhist[2] << ", \"F2_pairs\": " << F2.size() << ",\n";
    std::cout << "  \"F3_total\": " << fhist[3] << ", \"F3_triples\": " << F3.size() << ",\n";
    std::cout << "  \"F4_total\": " << fhist[4] << ", \"F5_total\": " << fhist[5] << ", \"F6_total\": " << fhist[6] << ",\n";
    std::cout << "  \"imp_1_2\": " << imp_1_2 << ",\n";
    std::cout << "  \"imp_2_3\": " << imp_2_3 << ", \"pairs_checked_2_3\": " << pairs_checked_2_3 << ", \"max_Cuv\": " << max_cuv << ",\n";
    std::cout << "  \"neut_2_2_coupled\": " << neut_2_2_coupled << ",\n";
    std::cout << "  \"triples_connected\": " << triples_connected << ", \"triples_checked_3_4\": " << triples_checked_3_4 << ", \"max_Cuvw\": " << max_cuvw << ",\n";
    std::cout << "  \"imp_3_4\": " << imp_3_4 << ",\n";
    std::cout << "  \"asym_coord\": " << best_c << ", \"asym_hist\": [";
    for (int i = 0; i < K; ++i) std::cout << hist_best[i] << (i + 1 < K ? "," : "");
    std::cout << "],\n";
    std::cout << "  \"slice_release_2consec\": [";
    for (int s = 0; s < K; ++s) {
        int s2 = (s + 1) % K;
        int removed = hist_best[s] + hist_best[s2];
        int res = 0;
        for (int v = 0; v < N; ++v) {
            if (coords[v][best_c] != s && coords[v][best_c] != s2) continue;
            // count conflicts from outside {s, s2}
            bool ok = true;
            for (int e = 0; e < DEG; ++e) {
                int nb = adj[v][e];
                if (in_I[nb] && coords[nb][best_c] != s && coords[nb][best_c] != s2) {
                    ok = false; break;
                }
            }
            if (ok) ++res;
        }
        std::cout << "{\"slices\":[" << s << "," << s2 << "],\"in_I\":" << removed << ",\"residual_V\":" << res << "}" << (s + 1 < K ? "," : "");
    }
    std::cout << "],\n";
    std::cout << "  \"seconds\": " << sec << "\n";
    std::cout << "}\n";
}

int main(int argc, char** argv) {
    init_graph();
    std::string out_dir = argc >= 2 ? argv[1] : ".";
    const std::string r1 = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/";
    audit_code("stage22_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt");
    audit_code("r1_seed_1109", r1 + "seed_d6_1109.txt");
    audit_code("s25_1118", r1 + "d6_stage25_1118.txt");
    audit_code("s25_1118_c2", r1 + "d6_stage25_1118_cycle2.txt");
    audit_code("champion_M1119", out_dir + "/champion_d6_M1119.txt");
    return 0;
}
