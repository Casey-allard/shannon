// Multi-threaded simulated annealing / local search over coordinate orders.
#include "fast_eval.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <mutex>
#include <random>
#include <thread>
#include <unordered_set>
#include <vector>

int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage: %s Dsig p meta seconds threads [seed] [start_file]\n", argv[0]); return 1; }
    int m = 7721, n = 21;
    std::vector<uint8_t> D((size_t)m*n);
    { std::ifstream f(argv[1], std::ios::binary); f.read((char*)D.data(), D.size()); }
    std::vector<double> p(m);
    { std::ifstream f(argv[2], std::ios::binary); f.read((char*)p.data(), m*sizeof(double)); }
    double target = 4.413672744300883; // overwritten below if meta read
    { std::ifstream f(argv[3]); std::string s((std::istreambuf_iterator<char>(f)), {});
      size_t pos = s.find("\"target\""); if (pos != std::string::npos) { pos = s.find(':', pos); target = std::stod(s.substr(pos+1)); } }
    double seconds = atof(argv[4]);
    int threads = atoi(argv[5]);
    unsigned seed = argc > 6 ? (unsigned)atoi(argv[6]) : 12345;
    std::string start_file = argc > 7 ? argv[7] : "";

    auto t_start = std::chrono::steady_clock::now();
    std::atomic<double> best(1e300);
    std::atomic<long long> evals(0);
    std::mutex mtx;
    std::vector<int32_t> best_order(n);
    std::vector<std::vector<int32_t>> results(threads);

    auto worker = [&](int tid) {
        std::mt19937_64 rng(seed + 7919ull * tid);
        std::uniform_real_distribution<double> U(0.0,1.0);
        EvalScratch sc; sc.init(m);
        int32_t cur[21], cand[21], bestloc[21];
        if (!start_file.empty()) {
            std::ifstream f(start_file);
            for (int i=0;i<n;i++) f >> cur[i];
        } else {
            for (int i=0;i<n;i++) cur[i]=i;
            // random-ish start per thread except thread 0 starts identity
            if (tid != 0) { for (int i=n-1;i>0;i--) std::swap(cur[i], cur[rng()%(i+1)]); }
        }
        double curR = eval_order(D.data(), p.data(), m, n, cur, target, nullptr, sc);
        double bestR = curR;
        memcpy(bestloc, cur, sizeof(cur));
        long long local_evals = 1;
        // Temperature schedule: high enough to cross barriers of ~1e-3..1e-2?
        // Objective per coordinate contribution ~ 0.1-0.4; differences typically 1e-4..1e-2.
        double T0 = 0.002, T1 = 1e-8;
        auto last_report = std::chrono::steady_clock::now();
        long long iters_since_restart = 0;
        while (true) {
            auto now = std::chrono::steady_clock::now();
            double el = std::chrono::duration<double>(now - t_start).count();
            if (el >= seconds) break;
            // restart cycle every 4e5 evals or on stagnation
            double frac = el / seconds;
            // sawtooth temperature with restarts
            long long cyc = local_evals % 300000;
            double cfrac = (double)cyc / 300000.0;
            double T = T0 * std::pow(T1/T0, cfrac);
            // propose move
            memcpy(cand, cur, sizeof(cur));
            int r = (int)(rng() % 100);
            if (r < 40) { // swap
                int a = rng()%n, b = rng()%n; if (a==b) b=(b+1)%n; std::swap(cand[a],cand[b]);
            } else if (r < 75) { // insertion move
                int a = rng()%n, b = rng()%n; if (a==b) b=(b+1)%n;
                int v = cand[a];
                if (a < b) { for (int k=a;k<b;k++) cand[k]=cand[k+1]; cand[b]=v; }
                else { for (int k=a;k>b;k--) cand[k]=cand[k-1]; cand[b]=v; }
            } else if (r < 90) { // reverse segment
                int a=rng()%n, b=rng()%n; if(a>b) std::swap(a,b); std::reverse(cand+a,cand+b+1);
            } else { // block swap / rotation: swap two segments
                int a=rng()%n, b=rng()%n; if(a>b) std::swap(a,b);
                if (a==b) { int c=rng()%n; std::swap(cand[a],cand[c]); }
                else std::rotate(cand+a, cand+a+1, cand+b+1);
            }
            double R = eval_order(D.data(), p.data(), m, n, cand, target, nullptr, sc);
            local_evals++;
            double d = R - curR;
            if (d < 0 || U(rng) < std::exp(-d / T)) {
                memcpy(cur, cand, sizeof(cur)); curR = R;
                if (R < bestR) { bestR = R; memcpy(bestloc, cur, sizeof(cur)); }
            }
            if (cyc == 299999) { // restart from bestloc
                memcpy(cur, bestloc, sizeof(cur)); curR = bestR;
            }
            if (local_evals % 20000 == 0) {
                std::lock_guard<std::mutex> lk(mtx);
                if (bestR < best.load()) {
                    best.store(bestR);
                    for (int i=0;i<n;i++) best_order[i]=bestloc[i];
                    printf("[t=%.1fs tid=%d evals=%lld] new best %.15f order:", el, tid, local_evals, bestR);
                    for (int i=0;i<n;i++) printf(" %d", bestloc[i]);
                    printf("\n"); fflush(stdout);
                }
            }
        }
        results[tid].assign(bestloc, bestloc+n);
        evals.fetch_add(local_evals);
        std::lock_guard<std::mutex> lk(mtx);
        printf("thread %d done bestR=%.15f evals=%lld\n", tid, bestR, local_evals); fflush(stdout);
        if (bestR < best.load()) { best.store(bestR); for(int i=0;i<n;i++) best_order[i]=bestloc[i]; }
    };
    std::vector<std::thread> ts;
    for (int t=0;t<threads;t++) ts.emplace_back(worker,t);
    for (auto& t: ts) t.join();
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now()-t_start).count();
    // final eval R2 for best
    EvalScratch sc; sc.init(m); double r2=0;
    double r = eval_order(D.data(), p.data(), m, n, best_order.data(), target, &r2, sc);
    printf("FINAL Rphi=%.17g R2=%.17g target=%.17g evals=%lld seconds=%.1f\n", r, r2, target, evals.load(), el);
    printf("ORDER:");
    for (int x: best_order) printf(" %d", x);
    printf("\n");
    return 0;
}
