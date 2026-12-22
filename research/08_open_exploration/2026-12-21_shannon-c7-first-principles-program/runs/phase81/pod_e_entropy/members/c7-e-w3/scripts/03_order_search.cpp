// c7-e-w3 Phase81 independent fast prefix-trie order evaluator + search
// for a fixed signed kernel D (digits 0,1,2 mapped from {0,+1,-1}).
//
// Data file (binary):
//   int32 m, int32 n, double target,
//   uint8 digits[m*n] (row-major, values 0,1,2),
//   double p[m] (probability law sum p = 1).
//
// Modes:
//   eval  <data> <orders.txt>   -> one line per order: Rphi R2 RJ
//   search <data> <seed> <steps> <out.json>
//        exhaustive single-move families + SA/ILS over all permutations.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <functional>
#include <numeric>
#include <random>
#include <string>
#include <vector>

struct Data {
    int m = 0, n = 0;
    double target = 0.0;
    std::vector<uint8_t> dig;
    std::vector<double> p;
};

static inline double phi_val(double C) {
    if (C >= 1.0 - 1e-15) return 0.0;
    if (C <= 1.0 / 3.0 + 1e-14) return std::log(3.0);
    double best = 1e300;
    for (int m = 2; m <= 3; ++m) {
        for (int k = 1; k < m; ++k) {
            double V = C - 1.0 / (double)m;
            if (V < -1e-13) continue;
            double Vp = V > 0.0 ? V : 0.0;
            double db = std::sqrt(Vp * (double)(m - k) / (double)(k * m));
            double da = std::sqrt(Vp * (double)k / (double)((m - k) * m));
            double b = 1.0 / (double)m + db;
            double a = 1.0 / (double)m - da;
            if (a < -1e-12) continue;
            double aa = a > 0.0 ? a : 0.0;
            double ent = -(double)k * b * std::log(b);
            if (aa > 0.0) ent -= (double)(m - k) * aa * std::log(aa);
            if (ent < best) best = ent;
        }
    }
    return best;
}

struct Evaluator {
    const Data& D;
    std::vector<int32_t> par, nxt, idx, cnt, pos;
    std::vector<double> mass, newmass, sumsq;
    explicit Evaluator(const Data& d) : D(d) {
        int m = D.m;
        par.resize(m); nxt.resize(m); idx.resize(m);
        cnt.resize(3 * m + 4); pos.resize(3 * m + 4);
        mass.resize(m + 2); newmass.resize(m + 2); sumsq.resize(m + 2);
    }
    // returns {Rphi, R2, RJ}
    void eval(const std::vector<int>& order, double* out) {
        const int m = D.m, n = D.n;
        const uint8_t* dig = D.dig.data();
        const double* p = D.p.data();
        for (int i = 0; i < m; ++i) par[i] = 0;
        mass[0] = 1.0;
        int ng = 1;
        double Ephi = 0.0, Eneg = 0.0, sumLogEC = 0.0;
        for (int lev = 0; lev < n; ++lev) {
            const int col = order[lev];
            const int K = 3 * ng;
            std::memset(cnt.data(), 0, (size_t)K * sizeof(int32_t));
            for (int i = 0; i < m; ++i) {
                int key = par[i] * 3 + (int)dig[(size_t)i * n + col];
                cnt[key]++;
            }
            int acc = 0;
            for (int k = 0; k < K; ++k) { pos[k] = acc; acc += cnt[k]; }
            for (int i = 0; i < m; ++i) {
                int key = par[i] * 3 + (int)dig[(size_t)i * n + col];
                idx[pos[key]++] = i;
            }
            for (int g = 0; g < ng; ++g) sumsq[g] = 0.0;
            int nc = 0, r = 0;
            while (r < m) {
                int i0 = idx[r];
                int key = par[i0] * 3 + (int)dig[(size_t)i0 * n + col];
                double cw = 0.0;
                int e = r;
                while (e < m) {
                    int i = idx[e];
                    int key2 = par[i] * 3 + (int)dig[(size_t)i * n + col];
                    if (key2 != key) break;
                    cw += p[i];
                    nxt[i] = nc;
                    ++e;
                }
                newmass[nc] = cw;
                sumsq[key / 3] += cw * cw;
                ++nc;
                r = e;
            }
            double ECsum = 0.0;
            for (int g = 0; g < ng; ++g) {
                double gm = mass[g];
                if (gm <= 0.0) continue;
                double C = sumsq[g] / (gm * gm);
                if (C < 1.0 / 3.0) C = 1.0 / 3.0;
                if (C > 1.0) C = 1.0;
                Ephi += gm * phi_val(C);
                Eneg += gm * (-std::log(C));
                ECsum += gm * C;
            }
            if (ECsum > 0.0) sumLogEC += -std::log(ECsum);
            par.swap(nxt);
            mass.swap(newmass);
            ng = nc;
        }
        out[0] = Ephi - D.target;
        out[1] = Eneg - D.target;
        out[2] = sumLogEC - D.target;
    }
};

static bool load_data(const char* path, Data& D) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    f.read((char*)&D.m, 4);
    f.read((char*)&D.n, 4);
    f.read((char*)&D.target, 8);
    if (!f) return false;
    size_t md = (size_t)D.m * D.n;
    D.dig.resize(md);
    f.read((char*)D.dig.data(), (std::streamsize)md);
    D.p.resize(D.m);
    f.read((char*)D.p.data(), (std::streamsize)(D.m * sizeof(double)));
    return (bool)f;
}

static std::vector<int> identity_order(int n) {
    std::vector<int> o(n);
    std::iota(o.begin(), o.end(), 0);
    return o;
}

static std::vector<int> random_move(std::mt19937_64& rng, const std::vector<int>& o, int kind) {
    int n = (int)o.size();
    std::vector<int> r = o;
    if (kind == 0) { // transposition
        int i = (int)(rng() % n), j = (int)(rng() % n);
        if (i == j) j = (j + 1) % n;
        std::swap(r[i], r[j]);
    } else if (kind == 1) { // insertion (move i to position j)
        int i = (int)(rng() % n), j = (int)(rng() % n);
        if (i == j) j = (j + 1) % n;
        int v = r[i];
        r.erase(r.begin() + i);
        r.insert(r.begin() + (i < j ? j - 1 : j), v);
    } else if (kind == 2) { // reversal
        int i = (int)(rng() % n), j = (int)(rng() % n);
        if (i > j) std::swap(i, j);
        if (i == j) { j = (j + 1) % n; if (i > j) std::swap(i, j); }
        std::reverse(r.begin() + i, r.begin() + j + 1);
    } else if (kind == 3) { // block swap: two adjacent blocks [a,b) and [b,c)
        int a = (int)(rng() % n), b = (int)(rng() % n), c = (int)(rng() % n);
        int t[3] = {a, b, c};
        std::sort(t, t + 3);
        if (t[0] == t[1] || t[1] == t[2]) { t[1] = std::min(n, t[0] + 1 + (int)(rng() % std::max(1, n - t[0] - 1))); t[2] = std::min(n, t[1] + 1 + (int)(rng() % std::max(1, n - t[1]))); }
        if (t[0] < t[1] && t[1] < t[2]) {
            std::vector<int> out;
            out.reserve(n);
            out.insert(out.end(), r.begin(), r.begin() + t[0]);
            out.insert(out.end(), r.begin() + t[1], r.begin() + t[2]);
            out.insert(out.end(), r.begin() + t[0], r.begin() + t[1]);
            out.insert(out.end(), r.begin() + t[2], r.end());
            r.swap(out);
        }
    } else { // adjacent swap
        int i = (int)(rng() % (n - 1));
        std::swap(r[i], r[i + 1]);
    }
    return r;
}

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: eval|search\n"); return 2; }
    std::string mode = argv[1];
    Data D;
    if (!load_data(argv[2], D)) { std::fprintf(stderr, "cannot load %s\n", argv[2]); return 2; }
    Evaluator E(D);
    int n = D.n;
    if (mode == "eval") {
        if (argc < 4) { std::fprintf(stderr, "need orders file\n"); return 2; }
        std::ifstream f(argv[3]);
        std::vector<int> o(n);
        while (true) {
            for (int i = 0; i < n; ++i) { if (!(f >> o[i])) return 0; }
            double out[3];
            E.eval(o, out);
            std::printf("%.17g %.17g %.17g\n", out[0], out[1], out[2]);
        }
    }
    // search
    uint64_t seed = (argc > 3) ? std::stoull(argv[3]) : 1;
    int steps = (argc > 4) ? std::stoi(argv[4]) : 5000;
    std::string outpath = (argc > 5) ? argv[5] : "search_out.json";
    std::mt19937_64 rng(seed ^ 0x9E3779B97F4A7C15ULL);
    long long nev = 0;
    double bestout[3];
    std::vector<int> best = identity_order(n);
    E.eval(best, bestout); nev++;
    double idout[3];
    std::memcpy(idout, bestout, sizeof(idout));
    std::vector<int> idorder = best;
    // exhaustive single-move families
    struct Fam { std::string name; std::vector<int> best; double bestv; double bestR2, bestRJ; long long count, better_than_id; };
    std::vector<Fam> fams;
    auto run_family = [&](const std::string& name, const std::function<std::vector<std::vector<int>>()>& gen) {
        Fam fa; fa.name = name; fa.bestv = idout[0]; fa.best = idorder; fa.bestR2 = idout[1]; fa.bestRJ = idout[2]; fa.count = 0; fa.better_than_id = 0;
        auto orders = gen();
        for (auto& o : orders) {
            double out[3];
            E.eval(o, out); nev++; fa.count++;
            if (out[0] < fa.bestv - 1e-15) { fa.bestv = out[0]; fa.best = o; fa.bestR2 = out[1]; fa.bestRJ = out[2]; }
            if (out[0] < idout[0] - 1e-12) fa.better_than_id++;
        }
        fams.push_back(fa);
    };
    run_family("adjacent_swaps", [&]() {
        std::vector<std::vector<int>> v;
        for (int i = 0; i + 1 < n; ++i) { auto o = idorder; std::swap(o[i], o[i + 1]); v.push_back(o); }
        return v;
    });
    run_family("transpositions", [&]() {
        std::vector<std::vector<int>> v;
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) { auto o = idorder; std::swap(o[i], o[j]); v.push_back(o); }
        return v;
    });
    run_family("insertions", [&]() {
        std::vector<std::vector<int>> v;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            auto o = idorder; int x = o[i]; o.erase(o.begin() + i); o.insert(o.begin() + (i < j ? j - 1 : j), x); v.push_back(o);
        }
        return v;
    });
    run_family("reversals", [&]() {
        std::vector<std::vector<int>> v;
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) { auto o = idorder; std::reverse(o.begin() + i, o.begin() + j + 1); v.push_back(o); }
        return v;
    });
    run_family("block_swaps_len_1_2", [&]() {
        // swap adjacent blocks A=[a,b), B=[b,c) with |A|,|B| in {1,2}
        std::vector<std::vector<int>> v;
        for (int a = 0; a < n; ++a) for (int la = 1; la <= 2; ++la) for (int lb = 1; lb <= 2; ++lb) {
            int b = a + la, c = b + lb;
            if (c > n) continue;
            auto o = idorder; std::vector<int> out(o.begin(), o.begin() + a);
            out.insert(out.end(), o.begin() + b, o.begin() + c);
            out.insert(out.end(), o.begin() + a, o.begin() + b);
            out.insert(out.end(), o.begin() + c, o.end());
            v.push_back(out);
        }
        return v;
    });

    // SA + ILS from best-of-(identity and exhaustive) for several chains
    std::vector<int> gbest = best;
    double gbestv = bestout[0];
    struct Chain { uint64_t seed; int steps; double best; std::vector<int> order; long long evals; };
    std::vector<Chain> chains;
    std::vector<uint64_t> seeds = {seed, seed + 101, seed + 202, seed + 303, seed + 404, seed + 505, seed + 606, seed + 707};
    int nchains = (int)seeds.size();
    int per = steps / nchains;
    for (int ci = 0; ci < nchains; ++ci) {
        std::mt19937_64 r(seeds[ci] ^ 0xD1B54A32D192ED03ULL);
        std::vector<int> cur = gbest;
        double curout[3];
        E.eval(cur, curout); nev++;
        double curT = 0.02;
        double Tmin = 1e-6;
        double cool = std::pow(Tmin / curT, 1.0 / std::max(1, per));
        Chain ch; ch.seed = seeds[ci]; ch.steps = per; ch.best = curout[0]; ch.order = cur; ch.evals = 0;
        for (int st = 0; st < per; ++st) {
            int kind = (int)(r() % 5);
            auto cand = random_move(r, cur, kind);
            double out[3];
            E.eval(cand, out); nev++; ch.evals++;
            double d = out[0] - curout[0];
            bool acc = (d <= 0) || (r() / (double)UINT64_MAX < std::exp(-d / curT));
            if (acc) { cur = cand; std::memcpy(curout, out, sizeof(out)); }
            if (out[0] < ch.best - 1e-15) { ch.best = out[0]; ch.order = cand; }
            if (out[0] < gbestv - 1e-15) { gbestv = out[0]; gbest = cand; }
            curT *= cool;
            if ((st + 1) % 500 == 0) {
                // ILS restart from the global best with fresh temperature if not improving
                if (curout[0] > ch.best + 1e-12) { cur = ch.order; E.eval(cur, curout); }
            }
        }
        chains.push_back(ch);
    }
    // final polish: greedy descent on gbest by all transpositions and insertions
    bool changed = true;
    double gout[3];
    E.eval(gbest, gout); nev++;
    while (changed) {
        changed = false;
        double base = gout[0];
        for (int i = 0; i < n && !changed; ++i) for (int j = i + 1; j < n && !changed; ++j) {
            auto o = gbest; std::swap(o[i], o[j]);
            double out[3]; E.eval(o, out); nev++;
            if (out[0] < gout[0] - 1e-15) { gbest = o; std::memcpy(gout, out, sizeof(out)); changed = true; }
        }
        if (!changed) {
            for (int i = 0; i < n && !changed; ++i) for (int j = 0; j < n && !changed; ++j) {
                if (i == j) continue;
                auto o = gbest; int x = o[i]; o.erase(o.begin() + i); o.insert(o.begin() + (i < j ? j - 1 : j), x);
                double out[3]; E.eval(o, out); nev++;
                if (out[0] < gout[0] - 1e-15) { gbest = o; std::memcpy(gout, out, sizeof(out)); changed = true; }
            }
        }
    }
    std::ofstream of(outpath);
    of << std::setprecision(17);
    of << "{\n";
    of << " \"n\": " << n << ", \"m\": " << D.m << ", \"seed\": " << seed << ", \"steps_total\": " << steps << ",\n";
    of << " \"n_evals\": " << nev << ",\n";
    of << " \"identity\": {\"Rphi\": " << idout[0] << ", \"R2\": " << idout[1] << ", \"RJ\": " << idout[2] << ", \"order\": [";
    for (int i = 0; i < n; ++i) of << (i ? "," : "") << idorder[i];
    of << "]},\n";
    of << " \"best\": {\"Rphi\": " << gout[0] << ", \"R2\": " << gout[1] << ", \"RJ\": " << gout[2] << ", \"order\": [";
    for (int i = 0; i < n; ++i) of << (i ? "," : "") << gbest[i];
    of << "]},\n";
    of << " \"families\": [\n";
    for (size_t fi = 0; fi < fams.size(); ++fi) {
        auto& fa = fams[fi];
        of << "  {\"name\": \"" << fa.name << "\", \"count\": " << fa.count << ", \"better_than_identity_1e-12\": " << fa.better_than_id
           << ", \"best_Rphi\": " << fa.bestv << ", \"best_R2\": " << fa.bestR2 << ", \"best_RJ\": " << fa.bestRJ << ", \"best_order\": [";
        for (int i = 0; i < n; ++i) of << (i ? "," : "") << fa.best[i];
        of << "]}" << (fi + 1 < fams.size() ? "," : "") << "\n";
    }
    of << " ],\n \"chains\": [\n";
    for (size_t ci = 0; ci < chains.size(); ++ci) {
        auto& ch = chains[ci];
        of << "  {\"seed\": " << ch.seed << ", \"steps\": " << ch.steps << ", \"evals\": " << ch.evals << ", \"best_Rphi\": " << ch.best << ", \"best_order\": [";
        for (int i = 0; i < n; ++i) of << (i ? "," : "") << ch.order[i];
        of << "]}" << (ci + 1 < chains.size() ? "," : "") << "\n";
    }
    of << " ]\n}\n";
    of.close();
    std::printf("best Rphi %.17g (identity %.17g) evals %lld -> %s\n", gout[0], idout[0], nev, outpath.c_str());
    return 0;
}
