// Custom per-slice-weight Z_2-quotient SA for:
//   - cb7_z2 : (a,b,c,w) -> (sa*a, sb*b, sc*c, (4-w)%7)  [pairs 0<->4, 1<->3, 2<->2, 5<->6]
//   - hb8_z2 : (a,b,c,w) -> (sa*a, sb*b, sc*c, inv(w))   [inv=(3,2,1,0,7,6,5,4)]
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
#include <sstream>
#include <string>
#include <thread>
#include <vector>

struct Pt { int a, b, c, w; };
static inline bool c7_cl(int a, int b) { int d = (a - b + 7) % 7; return d == 0 || d == 1 || d == 6; }
static inline bool cb7_cl(int a, int b) { int d = (a - b + 7) % 7; return d == 0 || (d >= 2 && d <= 5); }

static std::array<std::array<int, 8>, 8> make_hb8_closed() {
    const int S8[8] = {0, 1, 3, 4, 5, 8, 13, 16};
    bool qr[17] = {};
    for (int x = 1; x < 17; ++x) qr[(x * x) % 17] = true;
    std::array<std::array<int, 8>, 8> M{};
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            M[i][j] = (i == j) ? 1 : (qr[(S8[i] - S8[j] + 17) % 17] ? 1 : 0);
    return M;
}

static std::vector<double> parse_d(const std::string& s) {
    std::vector<double> o; std::stringstream ss(s); std::string t;
    while (std::getline(ss, t, ',')) if (!t.empty()) o.push_back(std::stod(t));
    return o;
}

int main(int argc, char** argv) {
    std::string kind = "cb7_z2";
    int sa = 1, sb = 1, sc = -1;
    std::string w_str;
    double seconds = 20.0;
    int threads = 4;
    int steps = 500000;
    int w_shift = 4;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--kind" && i + 1 < argc) kind = argv[++i];
        else if (a == "--signs" && i + 3 < argc) { sa = std::stoi(argv[++i]); sb = std::stoi(argv[++i]); sc = std::stoi(argv[++i]); }
        else if (a == "--weights" && i + 1 < argc) w_str = argv[++i];
        else if (a == "--seconds" && i + 1 < argc) seconds = std::stod(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = std::stoi(argv[++i]);
    }

    bool is_hb8 = (kind == "hb8_z2");
    int WMOD = is_hb8 ? 8 : 7;
    auto hb = make_hb8_closed();
    const int inv8[8] = {3, 2, 1, 0, 7, 6, 5, 4};
    auto lw = parse_d(w_str);
    if ((int)lw.size() != WMOD) { std::cerr << "bad weights\n"; return 1; }

    auto adj_pt = [&](const Pt& p, const Pt& q) {
        if (!c7_cl(p.a, q.a) || !c7_cl(p.b, q.b) || !c7_cl(p.c, q.c)) return false;
        return is_hb8 ? (hb[p.w][q.w] != 0) : cb7_cl(p.w, q.w);
    };
    auto sigma = [&](const Pt& p) {
        int na = (sa > 0) ? p.a : (7 - p.a) % 7;
        int nb = (sb > 0) ? p.b : (7 - p.b) % 7;
        int nc = (sc > 0) ? p.c : (7 - p.c) % 7;
        int nw = is_hb8 ? inv8[p.w] : (w_shift - p.w + 7) % 7;
        return Pt{na, nb, nc, nw};
    };
    auto pt_id = [&](const Pt& p) { return ((p.a * 7 + p.b) * 7 + p.c) * WMOD + p.w; };

    int Nfull = 343 * WMOD;
    std::vector<uint8_t> seen(Nfull, 0);
    std::vector<std::vector<Pt>> orbits;
    std::vector<double> w_orb;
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
        if (id == sid) orbits.push_back({p});
        else {
            if (adj_pt(p, sp)) continue;
            orbits.push_back({p, sp});
        }
        double wo = 0.0;
        for (const auto& q : orbits.back()) wo += lw[q.w];
        w_orb.push_back(wo);
    }

    int n = (int)orbits.size();
    std::vector<std::vector<int>> adj(n);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            bool hit = false;
            for (const auto& p : orbits[i]) {
                for (const auto& q : orbits[j]) if (adj_pt(p, q)) { hit = true; break; }
                if (hit) break;
            }
            if (hit) { adj[i].push_back(j); adj[j].push_back(i); }
        }

    std::mutex mtx;
    double gbest_w = -1.0;
    std::vector<int> gbest_sol;
    auto deadline = std::chrono::steady_clock::now() + std::chrono::duration<double>(seconds);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            std::mt19937_64 rng(0x517cc1b727220a95ULL ^ (uint64_t(t + 1) * 2654435761ULL) ^
                                uint64_t(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::vector<uint8_t> in_sol(n, 0);
            std::vector<int> tight(n, 0), order(n), rm_l;
            std::iota(order.begin(), order.end(), 0);
            rm_l.reserve(32);
            double mw = *std::max_element(w_orb.begin(), w_orb.end());
            while (std::chrono::steady_clock::now() < deadline) {
                std::fill(in_sol.begin(), in_sol.end(), 0);
                std::fill(tight.begin(), tight.end(), 0);
                std::vector<double> key(n);
                for (int v = 0; v < n; ++v) key[v] = -w_orb[v] * (0.4 + 1.2 * U(rng));
                std::sort(order.begin(), order.end(), [&](int a, int b) { return key[a] < key[b]; });
                double cw = 0.0;
                for (int v : order) if (w_orb[v] > 0.0 && tight[v] == 0) {
                    in_sol[v] = 1; cw += w_orb[v];
                    for (int u : adj[v]) tight[u]++;
                }
                double T0 = 0.45 * mw, T1 = 0.005 * mw;
                double lr = std::log(T1 / T0);
                for (int st = 0; st < steps; ++st) {
                    if ((st & 8191) == 0 && std::chrono::steady_clock::now() >= deadline) break;
                    int v = rng() % n;
                    if (in_sol[v] || w_orb[v] <= 0.0) continue;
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
                            for (int u : rm_l) for (int z : adj[u]) if (!in_sol[z] && tight[z] == 0 && w_orb[z] > 0.0) {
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
        });
    }
    for (auto& th : pool) th.join();
    std::array<int, 8> m{};
    std::vector<int> fv;
    for (int oi : gbest_sol) for (const auto& p : orbits[oi]) { m[p.w]++; fv.push_back(pt_id(p)); }
    std::cout << kind << " signs=(" << sa << "," << sb << "," << sc << ") n_orb=" << n
              << " sum=" << fv.size() << " score=" << gbest_w << " m=[";
    for (int i = 0; i < WMOD; ++i) std::cout << (i ? "," : "") << m[i];
    std::cout << "] verts=[";
    for (size_t i = 0; i < fv.size(); ++i) std::cout << (i ? "," : "") << fv[i];
    std::cout << "]" << std::endl;
    return 0;
}
