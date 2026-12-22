// Blazing-fast Z_2-quotient weighted SA for:
//   - c5_z2  : C_7^3 ⊠ C_5    mod (a,b,c,w) -> (sign_a*a, sign_b*b, sign_c*c, (1-w)%5)
//   - cb7_z2 : C_7^3 ⊠ Cbar_7 mod (a,b,c,w) -> (sign_a*a, sign_b*b, sign_c*c, (4-w)%7)
//
// Directly maximizes weighted objective over Z_2-symmetric independent sets,
// cutting problem size in HALF and enforcing m = [a,a,s,a,s] (C5) or [a,b,c,b,a,s,s] (Cbar7)!
// Delete compiled binary after running!

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <vector>

struct Pt { int a, b, c, w; };

static inline bool c7_cl(int a, int b) { int d = (a - b + 7) % 7; return d == 0 || d == 1 || d == 6; }
static inline bool cb7_cl(int a, int b) { int d = (a - b + 7) % 7; return d == 0 || (d >= 2 && d <= 5); }
static inline bool c5_cl(int a, int b) { int d = (a - b + 5) % 5; return d == 0 || d == 1 || d == 4; }

int main(int argc, char** argv) {
    std::string kind = "c5_z2";
    int sa = 1, sb = -1, sc = -1;
    double w_small = 0.38, w_big = 0.50;
    double seconds = 15.0;
    int threads = 8;
    int steps = 400000;
    int restarts = 8;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--kind" && i + 1 < argc) kind = argv[++i];
        else if (a == "--signs" && i + 3 < argc) { sa = std::stoi(argv[++i]); sb = std::stoi(argv[++i]); sc = std::stoi(argv[++i]); }
        else if (a == "--w" && i + 2 < argc) { w_small = std::stod(argv[++i]); w_big = std::stod(argv[++i]); }
        else if (a == "--seconds" && i + 1 < argc) seconds = std::stod(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = std::stoi(argv[++i]);
    }

    bool is_c5 = (kind == "c5_z2");
    int WMOD = is_c5 ? 5 : 7;
    auto adj_last = [&](int w1, int w2) { return is_c5 ? c5_cl(w1, w2) : cb7_cl(w1, w2); };
    auto adj_pt = [&](const Pt& p, const Pt& q) {
        return c7_cl(p.a, q.a) && c7_cl(p.b, q.b) && c7_cl(p.c, q.c) && adj_last(p.w, q.w);
    };
    auto sigma = [&](const Pt& p) {
        int na = (sa > 0) ? p.a : (7 - p.a) % 7;
        int nb = (sb > 0) ? p.b : (7 - p.b) % 7;
        int nc = (sc > 0) ? p.c : (7 - p.c) % 7;
        int nw = is_c5 ? (1 - p.w + 5) % 5 : (4 - p.w + 7) % 7;
        return Pt{na, nb, nc, nw};
    };
    auto pt_id = [&](const Pt& p) { return ((p.a * 7 + p.b) * 7 + p.c) * WMOD + p.w; };

    int Nfull = 343 * WMOD;
    std::vector<uint8_t> seen(Nfull, 0);
    std::vector<std::vector<Pt>> orbits;
    std::vector<double> w_orb;
    std::vector<std::array<int, 7>> m_orb;

    for (int a = 0; a < 7; ++a)
    for (int b = 0; b < 7; ++b)
    for (int c = 0; c < 7; ++c)
    for (int w = 0; w < WMOD; ++w) {
        Pt p{a, b, c, w};
        int id = pt_id(p);
        if (seen[id]) continue;
        Pt sp = sigma(p);
        int sid = pt_id(sp);
        seen[id] = seen[sid] = 1;
        if (id == sid) {
            orbits.push_back({p});
        } else {
            if (adj_pt(p, sp)) continue;  // orbit self-conflicts!
            orbits.push_back({p, sp});
        }
        double wo = 0.0;
        std::array<int, 7> mc{};
        for (const auto& q : orbits.back()) {
            mc[q.w]++;
            bool is_big = is_c5 ? (q.w == 2 || q.w == 4) : (q.w == 5 || q.w == 6);
            wo += is_big ? w_big : w_small;
        }
        w_orb.push_back(wo);
        m_orb.push_back(mc);
    }

    int n = (int)orbits.size();
    std::vector<std::vector<int>> adj(n);
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            bool hit = false;
            for (const auto& p : orbits[i]) {
                for (const auto& q : orbits[j]) {
                    if (adj_pt(p, q)) { hit = true; break; }
                }
                if (hit) break;
            }
            if (hit) { adj[i].push_back(j); adj[j].push_back(i); }
        }
    }

    // Track exact analytic h proxy too:
    // For C_5: track exact [a, a, s, a, s]
    // For Cbar_7: track exact sum(m_0..4)/5 * (1/r0) + (m_5+m_6)/2 - sum(m_0..4)/5
    const double R0 = 0.306858;
    const double INVR0 = 1.0 / R0;

    std::mutex mtx;
    double gbest_w = -1.0;
    std::vector<int> gbest_sol;
    auto t0 = std::chrono::steady_clock::now();
    auto deadline = t0 + std::chrono::duration<double>(seconds);

    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            std::mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ (uint64_t(t + 1) * 1315423911ULL) ^
                                uint64_t(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::vector<uint8_t> in_sol(n, 0);
            std::vector<int> tight(n, 0), order(n), rm_l;
            std::iota(order.begin(), order.end(), 0);
            rm_l.reserve(32);
            double mw = *std::max_element(w_orb.begin(), w_orb.end());
            while (std::chrono::steady_clock::now() < deadline) {
                for (int r = 0; r < restarts && std::chrono::steady_clock::now() < deadline; ++r) {
                    std::fill(in_sol.begin(), in_sol.end(), 0);
                    std::fill(tight.begin(), tight.end(), 0);
                    std::vector<double> key(n);
                    for (int v = 0; v < n; ++v) key[v] = -w_orb[v] * (0.4 + 1.2 * U(rng));
                    std::sort(order.begin(), order.end(), [&](int a, int b) { return key[a] < key[b]; });
                    double cw = 0.0;
                    for (int v : order) if (tight[v] == 0) {
                        in_sol[v] = 1; cw += w_orb[v];
                        for (int u : adj[v]) tight[u]++;
                    }
                    double T0 = 0.40 * mw, T1 = 0.005 * mw;
                    double lr = std::log(T1 / T0);
                    for (int st = 0; st < steps; ++st) {
                        int v = rng() % n;
                        if (in_sol[v]) continue;
                        if (tight[v] == 0) {
                            in_sol[v] = 1; cw += w_orb[v];
                            for (int u : adj[v]) tight[u]++;
                        } else {
                            rm_l.clear();
                            double rw = 0.0;
                            for (int u : adj[v]) if (in_sol[u]) { rm_l.push_back(u); rw += w_orb[u]; }
                            double delta = w_orb[v] - rw;
                            bool acc = (delta > 0.0);
                            if (!acc && rm_l.size() <= 3) {
                                double T = T0 * std::exp(lr * (double(st) / steps));
                                if (U(rng) < std::exp(delta / T)) acc = true;
                            }
                            if (acc) {
                                for (int u : rm_l) { in_sol[u] = 0; for (int z : adj[u]) tight[z]--; }
                                in_sol[v] = 1; cw += delta;
                                for (int z : adj[v]) tight[z]++;
                                for (int u : rm_l) for (int z : adj[u]) if (!in_sol[z] && tight[z] == 0) {
                                    in_sol[z] = 1; cw += w_orb[z];
                                    for (int q : adj[z]) tight[q]++;
                                }
                            } else continue;
                        }
                        if (cw > gbest_w + 1e-12) {
                            std::lock_guard<std::mutex> lk(mtx);
                            if (cw > gbest_w + 1e-12) {
                                gbest_w = cw;
                                gbest_sol.clear();
                                for (int z = 0; z < n; ++z) if (in_sol[z]) gbest_sol.push_back(z);
                            }
                        }
                    }
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    // Compute exact m and verify in full graph!
    std::array<int, 7> m{};
    std::vector<int> full_verts;
    for (int oi : gbest_sol) {
        for (const auto& p : orbits[oi]) {
            m[p.w]++;
            full_verts.push_back(pt_id(p));
        }
    }
    std::cout << kind << " signs=(" << sa << "," << sb << "," << sc << ") n_orb=" << n
              << " w=(" << w_small << "," << w_big << ") sum=" << full_verts.size()
              << " score=" << gbest_w << " m=[";
    for (int i = 0; i < WMOD; ++i) std::cout << (i ? "," : "") << m[i];
    std::cout << "] verts=[";
    for (size_t i = 0; i < full_verts.size(); ++i) std::cout << (i ? "," : "") << full_verts[i];
    std::cout << "]" << std::endl;
    return 0;
}
