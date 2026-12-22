// p92-w2: exact subset DP over coordinate orders for n21 D7721.
//
// Key exact compression: two prefix sets S,S' that induce the same partition
// of D by coordinate values have identical remaining cost structure, and any
// coordinate constant on the blocks of P_S is a zero-cost read that never
// refines any descendant.  Therefore the DP is exact on the closure lattice
// of S -> Cl(S) = {j : P_{S u {j}} = P_S}, which here has only ~108k states
// instead of 2^21.  Edge S --j--> Cl(S u {j}) costs
//   sum_{blocks B of P_S} mass(B) * phi( sum_c (mass(B_c)/mass(B))^2 ),
// phi(C) = min Shannon entropy over 7-symbol laws with collision sum p_i^2 = C.
// In addition, the program can run the full 2^21-subset DP over the Boolean
// lattice using the same exact edge-cost oracle as a cross-check (mode full).
//
// Build: clang++ -O3 -std=c++17 -pthread dp_closed.cpp -o dp_closed
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <queue>
#include <string>
#include <thread>
#include <vector>
using namespace std;

#ifndef NVAL
#define NVAL 21
#endif
static const int N = NVAL;
static const double PI = 3.14159265358979323846264338327950288;
static int M;
static vector<uint8_t> DIG;      // M*N digits 0,1,2 (= value+1)
static vector<double> PROB;      // probability p_i = u^{wt_i} / Z
static double TARGET;
static double U1;
static double LNU;               // ln(1/u)

static inline double phi_val(double C) {
    if (C >= 1.0) return 0.0;
    if (C <= 1.0 / 3.0) return 0.549306144334054845697622618461262852; // ln 3
    double best = 1e300;
    for (int mm = 2; mm <= 3; ++mm) {
        double V = (double)mm * C - 1.0;
        if (V < -1e-14) continue;
        if (V < 0.0) V = 0.0;
        for (int k = 1; k < mm; ++k) {
            int l = mm - k;
            double dd = sqrt(V / ((double)k * (double)l));
            double a = (1.0 - (double)k * dd) / (double)mm;
            if (a < 0.0) {
                if (a < -1e-12) continue;
                a = 0.0;
            }
            double b = a + dd;
            if (b <= 0.0) continue;
            double H = -(double)k * b * log(b);
            if (a > 1e-300) H -= (double)l * a * log(a);
            if (H < best) best = H;
        }
    }
    if (best > 1e299) return 0.0;
    return best;
}

static inline int popc(uint32_t x) { return __builtin_popcount(x); }

int main(int argc, char** argv) {
    string dataPath = argc > 1 ? argv[1] : "outputs/D21.txt";
    string outPath = argc > 2 ? argv[2] : "outputs/dp_closed_result.json";
    int nthreads = argc > 3 ? atoi(argv[3]) : (int)thread::hardware_concurrency();
    int cutoff = argc > 4 ? atoi(argv[4]) : 3;
    if (nthreads < 1) nthreads = 1;
    auto t_start = chrono::steady_clock::now();
    auto elapsed = [&]() {
        return chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
    };
    // ---------- load D ----------
    ifstream in(dataPath);
    int ncols;
    in >> M >> ncols;
    if (ncols != N) { cerr << "bad ncols\n"; return 1; }
    DIG.resize((size_t)M * N);
    vector<int> wt(M, 0);
    for (int i = 0; i < M; ++i) {
        for (int c = 0; c < N; ++c) {
            int v; in >> v;
            DIG[(size_t)i * N + c] = (uint8_t)(v + 1);
            if (v != 0) wt[i]++;
        }
    }
    U1 = 1.0 / (2.0 * cos(PI / 7.0));
    LNU = log(1.0 / U1);
    PROB.resize(M);
    vector<double> wts(M);
    double Z = 0.0, Zc = 0.0;
    for (int i = 0; i < M; ++i) {
        wts[i] = exp((double)wt[i] * log(U1));
        // Kahan summation of Z
        double y = wts[i] - Zc;
        double t = Z + y;
        Zc = (t - Z) - y;
        Z = t;
    }
    TARGET = 0.0;
    double Tc = 0.0;
    for (int i = 0; i < M; ++i) {
        PROB[i] = wts[i] / Z;
        double term = PROB[i] * (double)wt[i] * LNU;
        double y = term - Tc;
        double t = TARGET + y;
        Tc = (t - TARGET) - y;
        TARGET = t;
    }
    fprintf(stderr, "[%.2fs] loaded M=%d Z=%.17g target=%.17g\n", elapsed(), M, Z, TARGET);

    // ---------- agreement masks and closure via superset AND transform ----------
    const uint32_t FULL = (1u << N) - 1u;
    const size_t NM = (size_t)1u << N;
    vector<uint32_t> Cl(NM, FULL);
    // pair loop computing agreement masks
    fill(Cl.begin(), Cl.end(), FULL);
    for (int i = 0; i < M; ++i) {
        const uint8_t* ri = &DIG[(size_t)i * N];
        for (int j = i + 1; j < M; ++j) {
            const uint8_t* rj = &DIG[(size_t)j * N];
            uint32_t mask = 0;
            for (int c = 0; c < N; ++c)
                if (ri[c] == rj[c]) mask |= (1u << c);
            Cl[mask] = mask;
        }
    }
    fprintf(stderr, "[%.2fs] pair agreement masks done\n", elapsed());
    for (int b = 0; b < N; ++b) {
        uint32_t step = 1u << b;
        for (uint32_t base = 0; base < NM; base += step << 1) {
            uint32_t* lo = &Cl[base];
            uint32_t* hi = &Cl[base + step];
            for (uint32_t o = 0; o < step; ++o) lo[o] &= hi[o];
        }
    }
    fprintf(stderr, "[%.2fs] superset AND transform done\n", elapsed());
    // ---------- enumerate closed sets ----------
    vector<int32_t> id(NM, -1);
    vector<uint32_t> masks;
    masks.reserve(120000);
    for (uint32_t mask = 0; mask < NM; ++mask)
        if (Cl[mask] == mask) {
            id[mask] = (int32_t)masks.size();
            masks.push_back(mask);
        }
    int NS = (int)masks.size();
    fprintf(stderr, "[%.2fs] closed states NS=%d (root id=%d full id=%d)\n", elapsed(), NS,
            id[0], id[FULL]);
    if (id[0] != 0 || id[FULL] != NS - 1) { cerr << "root/full id assumption broken\n"; return 1; }

    // ---------- edge offsets (candidate coords in increasing order) ----------
    vector<uint32_t> off(NS + 1, 0);
    for (int s = 0; s < NS; ++s) off[s + 1] = off[s] + (uint32_t)(N - popc(masks[s]));
    uint32_t E = off[NS];
    fprintf(stderr, "[%.2fs] edges E=%u\n", elapsed(), E);
    vector<uint32_t> edgeTarget(E);
    vector<uint8_t> edgeCoord(E);
    vector<double> edgeCost(E, 0.0);

    // ---------- BFS spanning tree of closed lattice ----------
    vector<int32_t> par(NS, -1);
    vector<uint8_t> pcoord(NS, 0);
    vector<uint8_t> tdepth(NS, 0);
    vector<int32_t> bfsorder;
    bfsorder.reserve(NS);
    par[0] = 0;
    bfsorder.push_back(0);
    for (size_t qi = 0; qi < bfsorder.size(); ++qi) {
        int s = bfsorder[qi];
        uint32_t S = masks[s];
        uint32_t rem = FULL & ~S;
        while (rem) {
            int j = __builtin_ctz(rem);
            rem &= rem - 1;
            uint32_t T = Cl[S | (1u << j)];
            int t = id[T];
            if (t < 0) { cerr << "closure target not closed!\n"; return 1; }
            if (par[t] == -1) {
                par[t] = s;
                pcoord[t] = (uint8_t)j;
                tdepth[t] = (uint8_t)(tdepth[s] + 1);
                bfsorder.push_back(t);
            }
        }
    }
    if ((int)bfsorder.size() != NS) {
        cerr << "BFS visited " << bfsorder.size() << " of " << NS << "\n";
        return 1;
    }
    // children CSR
    vector<uint32_t> cstart(NS + 1, 0);
    for (int t = 1; t < NS; ++t) cstart[par[t] + 1]++;
    for (int s = 0; s < NS; ++s) cstart[s + 1] += cstart[s];
    vector<uint32_t> cpos(cstart.begin(), cstart.end());
    vector<uint32_t> childState(NS - 1);
    vector<uint8_t> childCoord(NS - 1);
    for (int t = 1; t < NS; ++t) {
        int p = par[t];
        uint32_t pos = cpos[p]++;
        childState[pos] = (uint32_t)t;
        childCoord[pos] = pcoord[t];
    }
    int maxdepth = 0;
    for (int s = 0; s < NS; ++s) maxdepth = max(maxdepth, (int)tdepth[s]);
    fprintf(stderr, "[%.2fs] BFS tree built maxdepth=%d\n", elapsed(), maxdepth);

    // ---------- partition buffers ----------
    struct Buf {
        vector<uint16_t> roworder;
        vector<uint32_t> start;
        vector<double> mass;
        Buf() {
            roworder.resize((size_t)(N + 2) * M);
            start.resize((size_t)(N + 2) * (M + 1));
            mass.resize((size_t)(N + 2) * (M + 1));
        }
    };
    auto root_init = [&](Buf& b) {
        b.start[0] = 0;
        b.start[1] = (uint32_t)M;
        b.mass[0] = 1.0;
        for (int i = 0; i < M; ++i) b.roworder[i] = (uint16_t)i;
    };
    // refine partition at depth d (ng groups) by coordinate coord into depth d+1
    auto refine = [&](Buf& b, int d, int ng, int coord) -> int {
        const uint16_t* pr = &b.roworder[(size_t)d * M];
        const uint32_t* pst = &b.start[(size_t)d * (M + 1)];
        const double* pm = &b.mass[(size_t)d * (M + 1)];
        uint16_t* cr = &b.roworder[(size_t)(d + 1) * M];
        uint32_t* cst = &b.start[(size_t)(d + 1) * (M + 1)];
        double* cm = &b.mass[(size_t)(d + 1) * (M + 1)];
        int nc = 0;
        for (int g = 0; g < ng; ++g) {
            uint32_t l = pst[g], r = pst[g + 1];
            int cnt[3] = {0, 0, 0};
            for (uint32_t idx = l; idx < r; ++idx) {
                int row = pr[idx];
                cnt[DIG[(size_t)row * N + coord]]++;
            }
            int pos[3] = {(int)l, (int)(l + cnt[0]), (int)(l + cnt[0] + cnt[1])};
            double msum[3] = {0.0, 0.0, 0.0};
            for (uint32_t idx = l; idx < r; ++idx) {
                int row = pr[idx];
                int dd = DIG[(size_t)row * N + coord];
                cr[pos[dd]++] = (uint16_t)row;
                msum[dd] += PROB[row];
            }
            (void)pm;
            for (int dd = 0; dd < 3; ++dd) {
                if (cnt[dd] > 0) {
                    cst[nc] = (uint32_t)(dd == 0 ? l : (dd == 1 ? l + cnt[0] : l + cnt[0] + cnt[1]));
                    cm[nc] = msum[dd];
                    ++nc;
                }
            }
        }
        cst[nc] = (uint32_t)M;
        return nc;
    };

    // compute all edge costs for state s (mask S) at partition depth d / ng
    auto computeEdges = [&](Buf& b, int s, int d, int ng) {
        uint32_t S = masks[s];
        uint32_t rem = FULL & ~S;
        int cand[N];
        int r = 0;
        while (rem) {
            int j = __builtin_ctz(rem);
            rem &= rem - 1;
            cand[r++] = j;
        }
        double ec[N];
        for (int t = 0; t < r; ++t) ec[t] = 0.0;
        if (r > 0) {
            const uint16_t* ro = &b.roworder[(size_t)d * M];
            const uint32_t* st = &b.start[(size_t)d * (M + 1)];
            const double* ms = &b.mass[(size_t)d * (M + 1)];
            for (int g = 0; g < ng; ++g) {
                uint32_t l = st[g], rr = st[g + 1];
                if (rr - l < 2) continue;
                double gm = ms[g];
                double invgm2 = 1.0 / (gm * gm);
                double acc[3 * N];
                for (int q = 0; q < 3 * r; ++q) acc[q] = 0.0;
                for (uint32_t idx = l; idx < rr; ++idx) {
                    int row = ro[idx];
                    double pi = PROB[row];
                    const uint8_t* rd = &DIG[(size_t)row * N];
                    for (int t = 0; t < r; ++t) acc[3 * t + rd[cand[t]]] += pi;
                }
                for (int t = 0; t < r; ++t) {
                    double a0 = acc[3 * t], a1 = acc[3 * t + 1], a2 = acc[3 * t + 2];
                    double C = (a0 * a0 + a1 * a1 + a2 * a2) * invgm2;
                    if (C > 1.0) C = 1.0;
                    ec[t] += gm * phi_val(C);
                }
            }
        }
        uint32_t base = off[s];
        for (int t = 0; t < r; ++t) {
            int j = cand[t];
            edgeCoord[base + t] = (uint8_t)j;
            edgeTarget[base + t] = (uint32_t)id[Cl[S | (1u << j)]];
            edgeCost[base + t] = ec[t];
        }
    };

    // ---------- phase 1: compute costs for shallow nodes, collect tasks ----------
    vector<pair<int, vector<uint8_t>>> tasks; // node id, path coords from root
    Buf mainbuf;
    root_init(mainbuf);
    long long statesDone = 0;
    // shallow DFS (only nodes with tdepth <= cutoff); collect nodes at depth==cutoff
    auto shallow = [&](auto&& self, int s, int d, int ng) -> void {
        if ((int)tdepth[s] == cutoff && cutoff > 0) {
            // record task path
            vector<uint8_t> path;
            int cur = s;
            while (cur != 0) {
                path.push_back(pcoord[cur]);
                cur = par[cur];
            }
            reverse(path.begin(), path.end());
            tasks.push_back({s, std::move(path)});
            return;
        }
        computeEdges(mainbuf, s, d, ng);
        statesDone++;
        for (uint32_t e = cstart[s]; e < cstart[s + 1]; ++e) {
            int t = (int)childState[e];
            int c = childCoord[e];
            int ngc = refine(mainbuf, d, ng, c);
            self(self, t, d + 1, ngc);
        }
    };
    shallow(shallow, 0, 0, 1);
    fprintf(stderr, "[%.2fs] shallow states=%lld tasks=%zu\n", elapsed(), statesDone, tasks.size());

    // ---------- parallel DFS over task subtrees ----------
    atomic<size_t> taskIdx{0};
    atomic<long long> doneStates{statesDone};
    vector<thread> threads;
    for (int tid = 0; tid < nthreads; ++tid) {
        threads.emplace_back([&]() {
            auto* b = new Buf();
            auto dfs = [&](auto&& self, int s, int d, int ng) -> void {
                computeEdges(*b, s, d, ng);
                doneStates.fetch_add(1, std::memory_order_relaxed);
                for (uint32_t e = cstart[s]; e < cstart[s + 1]; ++e) {
                    int t = (int)childState[e];
                    int c = childCoord[e];
                    int ngc = refine(*b, d, ng, c);
                    self(self, t, d + 1, ngc);
                }
            };
            while (true) {
                size_t ti = taskIdx.fetch_add(1, std::memory_order_relaxed);
                if (ti >= tasks.size()) break;
                int s = tasks[ti].first;
                const vector<uint8_t>& path = tasks[ti].second;
                root_init(*b);
                int ng = 1;
                for (size_t p = 0; p < path.size(); ++p)
                    ng = refine(*b, (int)p, ng, path[p]);
                dfs(dfs, s, (int)path.size(), ng);
            }
            delete b;
        });
    }
    for (auto& th : threads) th.join();
    fprintf(stderr, "[%.2fs] all edge costs done states=%lld\n", elapsed(), doneStates.load());

    // ---------- DP on closed lattice (ascending mask = topological) ----------
    const double INF = 1e300;
    vector<double> dist(NS, INF);
    vector<int32_t> peState(NS, -1);
    vector<uint32_t> peIdx(NS, 0);
    dist[0] = 0.0;
    for (int s = 0; s < NS; ++s) {
        double ds = dist[s];
        if (ds >= INF) continue;
        for (uint32_t e = off[s]; e < off[s + 1]; ++e) {
            int t = (int)edgeTarget[e];
            double nd = ds + edgeCost[e];
            if (nd < dist[t]) {
                dist[t] = nd;
                peState[t] = s;
                peIdx[t] = e;
            }
        }
    }
    int fullId = id[FULL];
    double optRphi = dist[fullId] - TARGET;
    fprintf(stderr, "[%.2fs] closed-lattice DP opt total=%.17g Rphi=%.17g\n", elapsed(),
            dist[fullId], optRphi);

    // ---------- direct cost of identity order (from the same edge-cost oracle) ----------
    auto orderCost = [&](const vector<int>& ord) -> pair<double, double> {
        uint32_t S = 0;
        double sum = 0.0, comp = 0.0;
        for (int step = 0; step < N; ++step) {
            int j = ord[step];
            uint32_t T = Cl[S];
            int s = id[T];
            double c = 0.0;
            if (!(T & (1u << j))) {
                bool found = false;
                for (uint32_t e = off[s]; e < off[s + 1]; ++e) {
                    if ((int)edgeCoord[e] == j) { c = edgeCost[e]; found = true; break; }
                }
                if (!found) { cerr << "edge not found for identity order\n"; exit(1); }
            }
            double y = c - comp;
            double t = sum + y;
            comp = (t - sum) - y;
            sum = t;
            S |= (1u << j);
        }
        return {sum, sum - TARGET};
    };
    vector<int> idOrder(N);
    for (int i = 0; i < N; ++i) idOrder[i] = i;
    auto [idTotal, idRphi] = orderCost(idOrder);
    fprintf(stderr, "[%.2fs] identity total=%.17g Rphi=%.17g  DPopt-id=%.3g\n", elapsed(),
            idTotal, idRphi, dist[fullId] - idTotal);

    // ---------- backward DP and slack analysis ----------
    vector<double> bwd(NS, INF);
    bwd[fullId] = 0.0;
    for (int s = NS - 1; s >= 0; --s) {
        double best = (s == fullId) ? 0.0 : INF;
        for (uint32_t e = off[s]; e < off[s + 1]; ++e) {
            int t = (int)edgeTarget[e];
            double v = edgeCost[e] + bwd[t];
            if (v < best) best = v;
        }
        bwd[s] = best;
    }
    double optTot = dist[fullId];
    double minNonTightSlack = 0.0;
    const int NT = 12;
    long long stTight[NT] = {0}, edTight[NT] = {0};
    double thr[NT] = {0.0, 1e-15, 1e-14, 1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5};
    vector<uint32_t> tightEdgeIdx;
    for (int s = 0; s < NS; ++s) {
        double slack = dist[s] + bwd[s] - optTot;
        for (int k = 1; k < NT; ++k)
            if (slack <= thr[k]) stTight[k]++;
        for (uint32_t e = off[s]; e < off[s + 1]; ++e) {
            int t = (int)edgeTarget[e];
            double es = dist[s] + edgeCost[e] + bwd[t] - optTot;
            for (int k = 1; k < NT; ++k)
                if (es <= thr[k]) edTight[k]++;
            if (es <= 1e-7) tightEdgeIdx.push_back(e);
        }
    }
    fprintf(stderr, "[slack] states <= thr(1e-15..1e-5):");
    for (int k = 1; k < NT; ++k) fprintf(stderr, " %lld", stTight[k]);
    fprintf(stderr, "\n[slack] edges  <= thr:");
    for (int k = 1; k < NT; ++k) fprintf(stderr, " %lld", edTight[k]);
    fprintf(stderr, "\n[slack] dumped edges <=1e-7: %zu\n", tightEdgeIdx.size());
    {
        string tag = (N == 21) ? string("") : ("_n" + to_string(N));
        ofstream tf("outputs/tight_edges" + tag + ".txt");
        tf.precision(17);
        tf << "# state_id mask coord target_id target_mask cost fwd bwd slack\n";
        for (uint32_t e : tightEdgeIdx) {
            // locate source state by scanning off (E small enough? do binary search)
            int lo = 0, hi = NS - 1;
            while (lo < hi) {
                int mid = (lo + hi + 1) >> 1;
                if (off[mid] <= e) lo = mid; else hi = mid - 1;
            }
            int s = lo, t = (int)edgeTarget[e];
            tf << s << " " << masks[s] << " " << (int)edgeCoord[e] << " " << t << " "
               << masks[t] << " " << edgeCost[e] << " " << dist[s] << " " << bwd[t] << " "
               << (dist[s] + edgeCost[e] + bwd[t] - optTot) << "\n";
        }
        tf.close();
        ofstream sf("outputs/tight_states" + tag + ".txt");
        sf.precision(17);
        sf << "# state_id mask fwd bwd slack\n";
        for (int s = 0; s < NS; ++s) {
            double slack = dist[s] + bwd[s] - optTot;
            if (slack <= 1e-7)
                sf << s << " " << masks[s] << " " << dist[s] << " " << bwd[s] << " " << slack << "\n";
        }
        sf.close();
    }
    // count exact-tight closed chains (double equality with tolerance 0)
    vector<unsigned long long> ways(NS, 0);
    ways[0] = 1;
    for (int s = 0; s < NS; ++s) {
        if (ways[s] == 0) continue;
        for (uint32_t e = off[s]; e < off[s + 1]; ++e) {
            int t = (int)edgeTarget[e];
            double lhs = dist[s] + edgeCost[e];
            if (lhs <= dist[t] + 0.0 && fabs(lhs - dist[t]) <= 1e-14)
                ways[t] += ways[s];
        }
    }
    fprintf(stderr, "[ties] approx number of closed chains within 1e-14 of dp distance at full: %llu\n",
            ways[fullId]);
    // minimum slack among non-tight edges
    {
        double minSlack = INF;
        int bs = -1, bj = -1;
        for (int s = 0; s < NS; ++s)
            for (uint32_t e = off[s]; e < off[s + 1]; ++e) {
                int t = (int)edgeTarget[e];
                double es = dist[s] + edgeCost[e] + bwd[t] - optTot;
                if (es > 1e-12 && es < minSlack) { minSlack = es; bs = s; bj = edgeCoord[e]; }
            }
        fprintf(stderr, "[slack] minimum slack among non-tight edges = %.17g (state %d mask %u coord %d)\n",
                minSlack, bs, bs >= 0 ? masks[bs] : 0u, bj);
        minNonTightSlack = minSlack;
    }

    // ---------- full 2^21 Boolean-lattice subset DP using the exact edge oracle ----------
    vector<double> costTable((size_t)NS * N, INF);
    for (int s = 0; s < NS; ++s)
        for (uint32_t e = off[s]; e < off[s + 1]; ++e)
            costTable[(size_t)s * N + edgeCoord[e]] = edgeCost[e];
    vector<int32_t> cid(NM);
    for (uint32_t S = 0; S < NM; ++S) cid[S] = id[Cl[S]];
    vector<double> df(NM, INF);
    vector<unsigned long long> wf(NM, 0);
    df[0] = 0.0;
    wf[0] = 1;
    const double TOL = 1e-11;
    for (uint32_t S = 0; S < NM; ++S) {
        double ds = df[S];
        if (ds >= INF) continue;
        int s = cid[S];
        uint32_t T = Cl[S];
        uint32_t rem = FULL & ~S;
        while (rem) {
            int j = __builtin_ctz(rem);
            rem &= rem - 1;
            double c = (T & (1u << j)) ? 0.0 : costTable[(size_t)s * N + j];
            uint32_t nv = S | (1u << j);
            double nd = ds + c;
            if (nd < df[nv] - TOL) {
                df[nv] = nd;
                wf[nv] = wf[S];
            } else if (fabs(nd - df[nv]) <= TOL) {
                if (wf[nv] > ULLONG_MAX - wf[S]) wf[nv] = ULLONG_MAX;
                else wf[nv] += wf[S];
            }
        }
    }
    long long full_opt_match = 0;
    fprintf(stderr, "[full] 2^21 subset DP opt total=%.17g Rphi=%.17g (closed diff=%.3g) ; optimal orders count=%llu\n",
            df[FULL], df[FULL] - TARGET, df[FULL] - dist[fullId], wf[FULL]);
    fprintf(stderr, "[full] optimal coordinate permutations counted (tol 1e-11): %llu\n", wf[FULL]);

    // ---------- reconstruct coordinate order ----------
    vector<pair<int, int>> path; // (source state, coord)
    {
        int cur = fullId;
        while (cur != 0) {
            int ps = peState[cur];
            if (ps < 0) { cerr << "no parent in DP path\n"; return 1; }
            uint32_t e = peIdx[cur];
            path.push_back({ps, (int)edgeCoord[e]});
            cur = ps;
        }
        reverse(path.begin(), path.end());
    }
    vector<int> order;
    uint32_t S = 0;
    for (auto& pr : path) {
        int ps = pr.first, j = pr.second;
        if (masks[ps] != S) { cerr << "DP path state mismatch\n"; return 1; }
        uint32_t T = Cl[S | (1u << j)];
        if (id[T] != -1) { /* closed */ }
        order.push_back(j);
        uint32_t extra = T & ~(S | (1u << j));
        for (int k = 0; k < N; ++k)
            if (extra & (1u << k)) order.push_back(k);
        S = T;
    }
    if ((int)order.size() != N) {
        cerr << "reconstructed order size " << order.size() << "\n";
        return 1;
    }
    {
        vector<int> seen(N, 0);
        for (int x : order) seen[x]++;
        for (int k = 0; k < N; ++k)
            if (seen[k] != 1) { cerr << "order not a permutation\n"; return 1; }
    }
    auto t_end = chrono::steady_clock::now();
    double secs = chrono::duration<double>(t_end - t_start).count();

    // ---------- write JSON ----------
    ofstream out(outPath);
    out.precision(17);
    out << "{\n";
    out << "  \"program\": \"dp_closed.cpp\",\n";
    out << "  \"n\": " << N << ", \"D_size\": " << M << ",\n";
    out << "  \"states_closed\": " << NS << ", \"edges\": " << E << ",\n";
    out << "  \"target\": " << TARGET << ",\n";
    out << "  \"opt_total\": " << dist[fullId] << ",\n";
    out << "  \"opt_Rphi\": " << optRphi << ",\n";
    out << "  \"identity_total\": " << idTotal << ",\n";
    out << "  \"identity_Rphi\": " << idRphi << ",\n";
    out << "  \"dpopt_minus_identity_total\": " << (dist[fullId] - idTotal) << ",\n";
    out << "  \"tight_states_1e-11\": " << stTight[5] << ",\n";
    out << "  \"tight_edges_1e-11\": " << edTight[5] << ",\n";
    out << "  \"min_non_tight_slack\": " << minNonTightSlack << ",\n";
    out << "  \"full_subset_dp_opt_total\": " << df[FULL] << ",\n";
    out << "  \"full_subset_dp_opt_Rphi\": " << (df[FULL] - TARGET) << ",\n";
    out << "  \"full_subset_dp_optimal_permutation_count\": " << wf[FULL] << ",\n";
    out << "  \"opt_order\": [";
    for (int i = 0; i < N; ++i) out << (i ? ", " : "") << order[i];
    out << "],\n";
    out << "  \"tree_max_depth\": " << maxdepth << ",\n";
    out << "  \"closed_chain\": [";
    {
        S = 0;
        for (size_t i = 0; i < path.size(); ++i) {
            if (i) out << ", ";
            out << "[" << masks[path[i].first] << ", " << path[i].second << "]";
        }
    }
    out << "],\n";
    out << "  \"seconds\": " << secs << ",\n";
    out << "  \"threads\": " << nthreads << "\n";
    out << "}\n";
    out.close();
    printf("OPT_RPHI %.17g\nORDER", optRphi);
    for (int x : order) printf(" %d", x);
    printf("\nSECONDS %.3f\n", secs);
    return 0;
}
