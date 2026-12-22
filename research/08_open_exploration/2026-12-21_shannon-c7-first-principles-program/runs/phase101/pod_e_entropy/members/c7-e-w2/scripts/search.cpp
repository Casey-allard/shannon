// p101-w2 independent heuristic search (coordinate ascent + ILS) for
//   max p_+(t) = sum_pairs q_i [<t,v_i> in {1,6}]         (t in F7^d)
//   max G_A(t) = delta_A p_+ - loss2_A p_2 - loss3_A p_3
// over the D_B signed-ternary kernel subset (B=n21,n24new,n30new).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#include <numeric>
#include <random>
#include <chrono>
#include <fstream>
#include <iomanip>
using namespace std;
struct Inst {
    int d, M;
    vector<uint8_t> v;  // M*d
    vector<double> q;
    vector<int> w;
};

static Inst load(const string& path) {
    ifstream in(path);
    Inst I; in >> I.d >> I.M;
    I.v.resize((size_t)I.M * I.d); I.q.resize(I.M); I.w.resize(I.M);
    for (int i = 0; i < I.M; i++) {
        in >> I.w[i] >> I.q[i];
        for (int j = 0; j < I.d; j++) { int x; in >> x; I.v[(size_t)i * I.d + j] = (uint8_t)x; }
    }
    return I;
}

struct Eval { double p0, p1, p2, p3, pp, G21, G12; };

// p1,p2,p3 are the +/- symmetric probabilities (p_{+-k} = p_k + p_{7-k})
static inline Eval evaluate(const Inst& I, const int* t) {
    int d = I.d, M = I.M;
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    const uint8_t* v = I.v.data();
    const double* q = I.q.data();
    for (int i = 0; i < M; i++, v += d) {
        int r = 0;
        for (int j = 0; j < d; j++) r += t[j] * v[j];
        r %= 7;
        if (r == 0) s0 += q[i];
        else if (r == 1 || r == 6) s1 += q[i];
        else if (r == 2 || r == 5) s2 += q[i];
        else s3 += q[i];
    }
    Eval e;
    e.p1 = s1; e.p2 = s2; e.p3 = s3;
    e.pp = s1;
    e.G21 = 0.0005953362599038391942498867357669559662406273107438504453391897100041032865 * s1
          - 0.07895234525637385 * s2 - 0.12407636167606295 * s3;
    e.G12 = 0.0035518952554371985 * s1 - 0.09552743160466637 * s2 - 0.12033793581884877 * s3;
    e.p0 = 1.0 - s1 - s2 - s3; // includes zero row mass 1/Z
    return e;
}

static inline double score(const Eval& e, int mode) {
    if (mode == 0) return e.pp;
    if (mode == 1) return e.G21;
    return e.G12;
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: search inst mode seed seconds [report]\n"); return 1; }
    string path = argv[1];
    int mode = atoi(argv[2]);
    uint64_t seed = strtoull(argv[3], nullptr, 10);
    double budget = atof(argv[4]);
    string report = argc > 5 ? argv[5] : "";
    Inst I = load(path);
    int d = I.d;
    mt19937_64 rng(seed);
    auto t0 = chrono::steady_clock::now();
    auto elapsed = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };

    auto climb = [&](vector<int>& t) -> Eval {
        Eval cur = evaluate(I, t.data());
        double cs = score(cur, mode);
        bool improved = true;
        vector<int> ord(d); iota(ord.begin(), ord.end(), 0);
        while (improved) {
            improved = false;
            shuffle(ord.begin(), ord.end(), rng);
            for (int j : ord) {
                int bestval = t[j]; double bestsc = cs + 1e-18; Eval beste = cur;
                int old = t[j];
                for (int c = 0; c < 7; c++) {
                    if (c == old) continue;
                    t[j] = c;
                    Eval e = evaluate(I, t.data());
                    double s = score(e, mode);
                    if (s > bestsc) { bestsc = s; bestval = c; beste = e; }
                }
                t[j] = bestval;
                if (bestval != old) { improved = true; cur = beste; cs = bestsc; }
                else t[j] = old;
            }
        }
        return cur;
    };

    Eval best{}; vector<int> bestt(d, 0); double bestsc = -1e9; long long restarts = 0, moves_total = 0;
    // seed unit vectors first
    for (int j = 0; j < d && elapsed() < budget; j++) {
        vector<int> t(d, 0); t[j] = 1;
        Eval e = climb(t); restarts++;
        double s = score(e, mode);
        if (s > bestsc) { bestsc = s; best = e; bestt = t; }
    }
    uniform_int_distribution<int> U7(0, 6);
    vector<int> cur(d);
    while (elapsed() < budget) {
        // new random start sometimes, else perturb best
        if (restarts % 4 == 0 || bestsc < -1e8) { for (int j = 0; j < d; j++) cur[j] = U7(rng); }
        else {
            cur = bestt;
            int k = 1 + (int)(rng() % min(d, 3));
            for (int a = 0; a < k; a++) cur[rng() % d] = U7(rng);
        }
        Eval e = climb(cur); restarts++;
        double s = score(e, mode);
        if (s > bestsc) { bestsc = s; best = e; bestt = cur; }
    }
    Eval e = evaluate(I, bestt.data());
    printf("mode=%d seed=%llu sec=%.2f restarts=%lld best=%.15g\n", mode, (unsigned long long)seed, elapsed(), restarts, bestsc);
    printf("t= "); for (int j = 0; j < d; j++) printf("%d ", bestt[j]); printf("\n");
    printf("p0=%.15g p1=%.15g p2=%.15g p3=%.15g pp=%.15g G21=%.15g G12=%.15g\n",
           e.p0, e.p1, e.p2, e.p3, e.pp, e.G21, e.G12);
    if (!report.empty()) {
        ofstream f(report);
        f << "{\n \"inst\": \"" << path << "\", \"mode\": " << mode << ", \"seed\": " << seed
          << ", \"seconds\": " << elapsed() << ", \"restarts\": " << restarts << ",\n \"t\": [";
        for (int j = 0; j < d; j++) f << (j ? "," : "") << bestt[j];
        f << "],\n \"p0\": " << setprecision(17) << e.p0 << ", \"p1\": " << e.p1 << ", \"p2\": " << e.p2
          << ", \"p3\": " << e.p3 << ", \"pp\": " << e.pp << ", \"G21\": " << e.G21 << ", \"G12\": " << e.G12 << "\n}\n";
    }
    return 0;
}
