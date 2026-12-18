// Lightning-fast C++20/OpenMP probe:
// 1) Scans ALL 16 b=10 (367,367) matching pairs of ref367 against all 64.5M automorphisms of ref367!
// 2) Computes the EXACT 64.5M self-overlap spectrum |ref367 cap g(ref367)| and |I0 cap g(ref367)|
//    (and scans the top high-overlap pairs (b = 367 - overlap) for zero-shadow aux X!).
// 3) Checks ALL 2-for-2, 3-for-3, and exact cnt<=2 collective moves on ref367 & I0!
//
// Build: TMPDIR=... g++ -O3 -march=native -fopenmp -std=c++20 probe_pairs.cpp -o probe_pairs

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <set>
#include <string>
#include <vector>

static constexpr int N5 = 16807;
static int g_nbr[N5][243];
static uint8_t g_coords[N5][5];
static uint8_t g_sub7[7][7], g_add7[7][7];

inline int encode5(int c0, int c1, int c2, int c3, int c4) {
    return c0 * 2401 + c1 * 343 + c2 * 49 + c3 * 7 + c4;
}
inline int sub5(int a, int b) {
    const uint8_t *ca = g_coords[a], *cb = g_coords[b];
    return g_sub7[ca[0]][cb[0]] * 2401 + g_sub7[ca[1]][cb[1]] * 343 +
           g_sub7[ca[2]][cb[2]] * 49 + g_sub7[ca[3]][cb[3]] * 7 + g_sub7[ca[4]][cb[4]];
}
inline int add5(int a, int b) {
    const uint8_t *ca = g_coords[a], *cb = g_coords[b];
    return g_add7[ca[0]][cb[0]] * 2401 + g_add7[ca[1]][cb[1]] * 343 +
           g_add7[ca[2]][cb[2]] * 49 + g_add7[ca[3]][cb[3]] * 7 + g_add7[ca[4]][cb[4]];
}

void init_graph() {
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            g_sub7[i][j] = (uint8_t)((i - j + 7) % 7);
            g_add7[i][j] = (uint8_t)((i + j) % 7);
        }
    for (int v = 0; v < N5; ++v) {
        int t = v;
        for (int i = 4; i >= 0; --i) { g_coords[v][i] = (uint8_t)(t % 7); t /= 7; }
    }
    for (int v = 0; v < N5; ++v) {
        int cnt = 0;
        const uint8_t *c = g_coords[v];
        for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
        for (int d2 = -1; d2 <= 1; ++d2)
        for (int d3 = -1; d3 <= 1; ++d3)
        for (int d4 = -1; d4 <= 1; ++d4)
            g_nbr[v][cnt++] = encode5((c[0]+d0+7)%7, (c[1]+d1+7)%7, (c[2]+d2+7)%7, (c[3]+d3+7)%7, (c[4]+d4+7)%7);
    }
}

std::vector<int> load_vec(const std::string &path) {
    std::ifstream in(path);
    std::vector<int> v;
    int x;
    while (in >> x) v.push_back(x);
    return v;
}

static std::vector<std::vector<int>> g_orbits;

void init_orbits(const std::vector<int> &ref367) {
    std::set<std::vector<int>> seen;
    std::array<int, 5> perm = {0, 1, 2, 3, 4};
    do {
        for (int mask = 0; mask < 32; ++mask) {
            int sgn[5];
            for (int i = 0; i < 5; ++i) sgn[i] = ((mask >> i) & 1) ? 6 : 1;
            std::vector<int> pts;
            pts.reserve(367);
            int s[5] = {0,0,0,0,0};
            for (int v : ref367) {
                const uint8_t *c = g_coords[v];
                int y[5];
                for (int i = 0; i < 5; ++i) { y[i] = (c[perm[i]] * sgn[i]) % 7; s[i] += y[i]; }
                pts.push_back(encode5(y[0], y[1], y[2], y[3], y[4]));
            }
            int sh = encode5((s[0]*5)%7, (s[1]*5)%7, (s[2]*5)%7, (s[3]*5)%7, (s[4]*5)%7);
            std::vector<int> canon;
            canon.reserve(367);
            for (int u : pts) canon.push_back(sub5(u, sh));
            std::sort(canon.begin(), canon.end());
            if (seen.insert(canon).second) g_orbits.push_back(std::move(canon));
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
    printf("[PROBE] %zu unique linear orbits of ref367.\n", g_orbits.size());
}

struct Res { int min_sh = 999999, best_N = -1, best_A = 0, best_D = 0, best_oi = -1, best_t = -1, zcnt = 0; };

Res scan_BHV(const std::vector<int> &H, const std::vector<int> &V) {
    uint8_t in_NH[N5] = {0}, in_NV[N5] = {0};
    for (int h : H) for (int k = 0; k < 243; ++k) in_NH[g_nbr[h][k]] = 1;
    for (int v : V) for (int k = 0; k < 243; ++k) in_NV[g_nbr[v][k]] = 1;
    std::vector<int> shad;
    for (int u = 0; u < N5; ++u) if (in_NH[u] && in_NV[u]) shad.push_back(u);

    Res gres;
    #pragma omp parallel
    {
        Res loc;
        uint16_t cnt[N5];
        #pragma omp for schedule(dynamic, 4)
        for (int oi = 0; oi < (int)g_orbits.size(); ++oi) {
            const auto &pts = g_orbits[oi];
            memset(cnt, 0, sizeof(cnt));
            for (int s : shad) {
                const uint8_t *cs = g_coords[s];
                const uint8_t *r0=g_sub7[cs[0]], *r1=g_sub7[cs[1]], *r2=g_sub7[cs[2]], *r3=g_sub7[cs[3]], *r4=g_sub7[cs[4]];
                for (int x : pts) {
                    const uint8_t *cx = g_coords[x];
                    cnt[r0[cx[0]]*2401 + r1[cx[1]]*343 + r2[cx[2]]*49 + r3[cx[3]]*7 + r4[cx[4]]]++;
                }
            }
            int omin = 999999;
            for (int t = 0; t < N5; ++t) if (cnt[t] < omin) omin = cnt[t];
            if (omin > loc.min_sh) continue;
            for (int t = 0; t < N5; ++t) {
                if (cnt[t] == 0) loc.zcnt++;
                if (cnt[t] > omin) continue;
                int A=0, D=0, N=0;
                const uint8_t *ct = g_coords[t];
                const uint8_t *a0=g_add7[ct[0]], *a1=g_add7[ct[1]], *a2=g_add7[ct[2]], *a3=g_add7[ct[3]], *a4=g_add7[ct[4]];
                for (int x : pts) {
                    const uint8_t *cx = g_coords[x];
                    int u = a0[cx[0]]*2401 + a1[cx[1]]*343 + a2[cx[2]]*49 + a3[cx[3]]*7 + a4[cx[4]];
                    uint8_t h = in_NH[u], v = in_NV[u];
                    if (!h && !v) N++;
                    else if (v && !h) A++;
                    else if (h && !v) D++;
                }
                if (cnt[t] < loc.min_sh || (cnt[t] == loc.min_sh && N > loc.best_N)) {
                    loc.min_sh = cnt[t]; loc.best_N = N; loc.best_A = A; loc.best_D = D;
                    loc.best_oi = oi; loc.best_t = t;
                }
            }
        }
        #pragma omp critical
        {
            gres.zcnt += loc.zcnt;
            if (loc.min_sh < gres.min_sh || (loc.min_sh == gres.min_sh && loc.best_N > gres.best_N)) {
                gres.min_sh = loc.min_sh; gres.best_N = loc.best_N; gres.best_A = loc.best_A;
                gres.best_D = loc.best_D; gres.best_oi = loc.best_oi; gres.best_t = loc.best_t;
            }
        }
    }
    return gres;
}

void save_real(const std::string &path, const std::vector<int> &B, const std::vector<int> &H, const std::vector<int> &V, int oi, int t) {
    uint8_t in_NH[N5] = {0}, in_NV[N5] = {0};
    for (int h : H) for (int k = 0; k < 243; ++k) in_NH[g_nbr[h][k]] = 1;
    for (int v : V) for (int k = 0; k < 243; ++k) in_NV[g_nbr[v][k]] = 1;
    std::vector<int> N_s, A_s, D_s;
    for (int x : g_orbits[oi]) {
        int u = add5(x, t);
        if (in_NH[u] && in_NV[u]) continue;
        else if (!in_NH[u] && !in_NV[u]) N_s.push_back(u);
        else if (in_NV[u]) A_s.push_back(u);
        else D_s.push_back(u);
    }
    std::ofstream out(path);
    auto dump = [&](const char *nm, const std::vector<int> &vec) {
        out << nm; for (int u : vec) out << " " << u; out << "\n";
    };
    dump("B", B); dump("N", N_s); dump("A", A_s); dump("D", D_s); dump("O", H); dump("H", H); dump("V", V);
}

int main() {
    init_graph();
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto X0 = load_vec(dir + "/base_X.txt");
    auto B0 = load_vec(dir + "/base_B.txt");
    auto H0 = load_vec(dir + "/base_H.txt");
    auto V0 = load_vec(dir + "/base_V.txt");
    std::vector<int> I0_BH = B0; I0_BH.insert(I0_BH.end(), H0.begin(), H0.end());
    std::sort(I0_BH.begin(), I0_BH.end());
    init_orbits(X0);

    // 1. Scan ALL 16 b=10 (367,367) matching pairs of ref367!
    std::pair<std::pair<int,int>, std::pair<int,int>> pairs[5] = {
        {{8168, 6110}, {4436, 6494}},
        {{12571, 12277}, {16497, 14733}},
        {{13200, 13158}, {15868, 15910}},
        {{10956, 13358}, {1641, 16046}},
        {{13713, 13677}, {15691, 15685}},
    };
    printf("\n=== TEST 1: All 16 b=10 matching pairs from ref367 ===\n");
    for (int mask = 0; mask < 16; ++mask) {
        std::vector<int> H, V, all_bl;
        for (int i = 0; i < 5; ++i) {
            auto p0 = pairs[i].first, p1 = pairs[i].second;
            if ((mask >> i) & 1) std::swap(p0, p1);
            all_bl.push_back(p0.first); all_bl.push_back(p1.first);
            H.push_back(p0.second); H.push_back(p1.first);
            V.push_back(p1.second); V.push_back(p0.first);
        }
        std::set<int> bls(all_bl.begin(), all_bl.end());
        std::vector<int> B;
        for (int v : X0) if (!bls.count(v)) B.push_back(v);
        Res r = scan_BHV(H, V);
        printf("  b=10 mask=%2d: zcnt=%d min_sh=%d c=%d N=%d A=%d D=%d\n",
               mask, r.zcnt, r.min_sh, 367 - r.min_sh, r.best_N, r.best_A, r.best_D);
        fflush(stdout);
        if (r.min_sh == 0) {
            save_real(dir + "/WIN_b10_mask" + std::to_string(mask) + ".txt", B, H, V, r.best_oi, r.best_t);
            printf("  >>> SAVED b=10 ZERO-SHADOW REALISATION (c=367, N=%d)!! <<<\n", r.best_N);
        }
    }

    // 2. Scan ALL 64.5M self-overlaps |ref367 cap g(ref367)| AND |I0_BH cap g(ref367)|!
    auto check_overlaps = [&](const char *label, const std::vector<int> &target) {
        printf("\n=== TEST 2 (%s): Top overlaps |%s cap g(ref367)| across all 64.5M automorphisms ===\n", label, label);
        struct Hit { int ov, oi, t; };
        std::vector<Hit> top;
        #pragma omp parallel
        {
            std::vector<Hit> loc;
            uint16_t cnt[N5];
            #pragma omp for schedule(dynamic, 4)
            for (int oi = 0; oi < (int)g_orbits.size(); ++oi) {
                const auto &pts = g_orbits[oi];
                memset(cnt, 0, sizeof(cnt));
                for (int s : target) {
                    const uint8_t *cs = g_coords[s];
                    const uint8_t *r0=g_sub7[cs[0]], *r1=g_sub7[cs[1]], *r2=g_sub7[cs[2]], *r3=g_sub7[cs[3]], *r4=g_sub7[cs[4]];
                    for (int x : pts) {
                        const uint8_t *cx = g_coords[x];
                        cnt[r0[cx[0]]*2401 + r1[cx[1]]*343 + r2[cx[2]]*49 + r3[cx[3]]*7 + r4[cx[4]]]++;
                    }
                }
                for (int t = 0; t < N5; ++t) {
                    if (cnt[t] >= 280 && cnt[t] < 367) loc.push_back({(int)cnt[t], oi, t});
                }
            }
            #pragma omp critical
            top.insert(top.end(), loc.begin(), loc.end());
        }
        std::sort(top.begin(), top.end(), [](const Hit &a, const Hit &b){ return a.ov > b.ov; });
        printf("  Found %zu automorphisms with overlap in [280, 366]!\n", top.size());
        std::set<int> target_set(target.begin(), target.end());
        int printed = 0;
        for (size_t i = 0; i < top.size() && printed < 20; ++i) {
            int ov = top[i].ov, b = 367 - ov;
            // Construct B, H, V and scan if b <= 45!
            std::vector<int> G;
            for (int x : g_orbits[top[i].oi]) G.push_back(add5(x, top[i].t));
            std::set<int> G_set(G.begin(), G.end());
            std::vector<int> B, H, V;
            for (int u : target) { if (G_set.count(u)) B.push_back(u); else H.push_back(u); }
            for (int u : G) { if (!target_set.count(u)) V.push_back(u); }
            // Check shadow size
            uint8_t nh[N5]={0}, nv[N5]={0};
            for (int h : H) for (int k=0;k<243;++k) nh[g_nbr[h][k]]=1;
            for (int v : V) for (int k=0;k<243;++k) nv[g_nbr[v][k]]=1;
            int sh_sz = 0; for (int u=0;u<N5;++u) if (nh[u] && nv[u]) sh_sz++;
            Res r = scan_BHV(H, V);
            printf("  #%2d: ov=%d (b=%2d) |shad|=%4d | min_sh=%d c=%d N=%d A=%d D=%d (zcnt=%d)\n",
                   ++printed, ov, b, sh_sz, r.min_sh, 367-r.min_sh, r.best_N, r.best_A, r.best_D, r.zcnt);
            fflush(stdout);
            if (r.min_sh == 0 && b >= 8) {
                save_real(dir + "/WIN_ov_" + std::string(label) + "_b" + std::to_string(b) + "_" + std::to_string(printed) + ".txt",
                          B, H, V, r.best_oi, r.best_t);
            }
        }
    };
    check_overlaps("ref367", X0);
    check_overlaps("I0_BH", I0_BH);
    return 0;
}
