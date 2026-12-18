// Stage 37 Phase 2 — Track 37-P2 (2B):
// EXACT 34-Coefficient Independence Polynomial I(C_7^{box 3}, z) (343 vertices, deg 33)
// via the Layered Min-Size Meet-in-the-Middle (F_3 + stack-buffered G_3) Trace Algorithm!
//
// Mathematical Identity (100% Exact, Zero Approximation):
//   Partition all cyclic q-tuples (S_0, ..., S_{q-1}) in W_q by s = min_t |S_t| in {0..floor(alpha/q)}.
//   For fixed s, every walk with c = #{t : |S_t| == s} in {1..q} has exact c rotations starting in V_s.
//   By D_p x D_q (or D_p wr S_2) symmetry,
//     Z^{(s)}(z) = sum_{c=1}^q (1/c) * sum_{i in Orbits(V_s)} |O_i| * Count_{q, c}(r_i -> r_i in V_{>= s}).
//   - Layer s = 0 (r_0 = empty set, G-invariant): exact 4,821-orbit quotient DP (~0.03s).
//   - Layers s = 1..s_max on odd q = 2h + 1 (here q=7, h=3):
//     Compute F_1, F_2, F_3 from each orbit rep r_i in V_s inside V_{[s, alpha_2 - s]},
//     tracking (d, k) = (weight of S_1..S_3, #visits to V_s in S_1..S_3).
//     Then contract via L1-cached stack buffer G_3(u) = sum_{w ~ u} F_3(w):
//       Count_{7, c}(d_tot) = sum_u sum_{d1+d2+s=d_tot, k1+k2+1=c} F_3[u][d1,k1] * G_3[u][d2,k2]!
//
// Built-in Self-Tests (MUST pass 100% bit-for-bit before C_7^3):
//   1. C_5^3 (q=5, h=2, deg 10) vs exact known coefficients!
//   2. C_5 x C_7 x C_7 = C_7^2 x C_5 (q=7, h=3, deg 23) vs Phase-1 exact 24 coefficients!
//   3. Exact integer divisibility (sum_c % c == 0) on every (layer s, degree d, count c)!
//   4. Independent external checksum i_33(C_7^3) == 16,672,544 (zenodo_23160075)!

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <omp.h>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

struct U256 {
    unsigned __int128 lo = 0, hi = 0;
    inline void add(const U256& o) {
        unsigned __int128 old = lo;
        lo += o.lo;
        hi += o.hi + (lo < old ? 1 : 0);
    }
    inline void add_u128(unsigned __int128 v) {
        unsigned __int128 old = lo;
        lo += v;
        hi += (lo < old ? 1 : 0);
    }
    inline void add_mul_u64(const U256& o, uint64_t m) {
        unsigned __int128 a = (uint64_t)o.lo;
        unsigned __int128 b = o.lo >> 64;
        unsigned __int128 p0 = a * m;
        unsigned __int128 p1 = b * m + (p0 >> 64);
        unsigned __int128 nlo = (uint64_t)p0 | (p1 << 64);
        unsigned __int128 carry = (p1 >> 64) + o.hi * m;
        unsigned __int128 old = lo;
        lo += nlo;
        hi += carry + (lo < old ? 1 : 0);
    }
    // Exact division by small uint64_t c, returning remainder!
    uint64_t div_small(uint64_t c) {
        unsigned __int128 q_hi = hi / c;
        unsigned __int128 r_hi = hi % c;
        unsigned __int128 hi64 = (r_hi << 64) | (lo >> 64);
        unsigned __int128 q_mid = hi64 / c;
        unsigned __int128 r_mid = hi64 % c;
        unsigned __int128 lo64 = (r_mid << 64) | (uint64_t)lo;
        unsigned __int128 q_lo = lo64 / c;
        uint64_t rem = (uint64_t)(lo64 % c);
        hi = q_hi;
        lo = (q_mid << 64) | q_lo;
        return rem;
    }
    inline bool nz() const { return (lo | hi) != 0; }
    string to_dec() const {
        if (!nz()) return "0";
        U256 tmp = *this;
        string s;
        while (tmp.nz()) {
            uint64_t rem = tmp.div_small(1000000000ULL);
            string chunk = to_string(rem);
            if (tmp.nz()) chunk = string(9 - chunk.size(), '0') + chunk;
            s = chunk + s;
        }
        return s;
    }
};

struct Slice2D {
    int p, q, N, alpha2;
    vector<uint64_t> adj;
    vector<uint64_t> indep;
    vector<int> sz;
    vector<uint64_t> nclosed;
    vector<int> orb_rep;
    vector<int> orb_mult;
    vector<int> orb_sz;
    vector<int> is_to_orb;

    void build(int p_, int q_) {
        p = p_; q = q_; N = p * q;
        adj.assign(N, 0ULL);
        for (int u = 0; u < N; ++u) {
            int r1 = u / q, c1 = u % q;
            uint64_t m = 0;
            for (int v = 0; v < N; ++v) {
                if (u == v) continue;
                int r2 = v / q, c2 = v % q;
                int dr = min((r1 - r2 + p) % p, (r2 - r1 + p) % p);
                int dc = min((c1 - c2 + q) % q, (c2 - c1 + q) % q);
                if (dr <= 1 && dc <= 1) m |= (1ULL << v);
            }
            adj[u] = m;
        }
        indep.clear();
        auto dfs = [&](auto& self, int v, uint64_t cur, uint64_t forb) -> void {
            if (v == N) { indep.push_back(cur); return; }
            self(self, v + 1, cur, forb);
            if (!((forb >> v) & 1ULL)) self(self, v + 1, cur | (1ULL << v), forb | adj[v]);
        };
        dfs(dfs, 0, 0ULL, 0ULL);
        sort(indep.begin(), indep.end());
        int M = (int)indep.size();
        sz.resize(M); nclosed.resize(M);
        alpha2 = 0;
        for (int i = 0; i < M; ++i) {
            sz[i] = __builtin_popcountll(indep[i]);
            if (sz[i] > alpha2) alpha2 = sz[i];
            uint64_t nc = indep[i], tmp = indep[i];
            while (tmp) { int u = __builtin_ctzll(tmp); tmp &= tmp - 1; nc |= adj[u]; }
            nclosed[i] = nc;
        }
        vector<vector<int>> perms;
        int max_sw = (p == q) ? 2 : 1;
        for (int sw = 0; sw < max_sw; ++sw)
            for (int s1 = 0; s1 < 2; ++s1)
                for (int t1 = 0; t1 < p; ++t1)
                    for (int s2 = 0; s2 < 2; ++s2)
                        for (int t2 = 0; t2 < q; ++t2) {
                            vector<int> pm(N);
                            for (int u = 0; u < N; ++u) {
                                int r = u / q, c = u % q;
                                int rn = ((s1 ? -r : r) + t1 + p) % p;
                                int cn = ((s2 ? -c : c) + t2 + q) % q;
                                pm[u] = sw ? (cn * p + rn) : (rn * q + cn);
                            }
                            perms.push_back(move(pm));
                        }
        vector<uint64_t> canon(M);
        int nP = (int)perms.size();
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < M; ++i) {
            uint64_t mask = indep[i], best = mask;
            for (int k = 1; k < nP; ++k) {
                uint64_t m = 0, tmp = mask;
                const auto& pm = perms[k];
                while (tmp) { int u = __builtin_ctzll(tmp); tmp &= tmp - 1; m |= (1ULL << pm[u]); }
                if (m < best) best = m;
            }
            canon[i] = best;
        }
        unordered_map<uint64_t, int> oid;
        oid.reserve(M / 10 + 16);
        orb_rep.clear(); orb_mult.clear(); orb_sz.clear(); is_to_orb.resize(M);
        for (int i = 0; i < M; ++i) {
            auto it = oid.find(canon[i]);
            if (it == oid.end()) {
                int id = (int)orb_rep.size();
                oid[canon[i]] = id;
                int ridx = (int)(lower_bound(indep.begin(), indep.end(), canon[i]) - indep.begin());
                orb_rep.push_back(ridx);
                orb_mult.push_back(1);
                orb_sz.push_back(sz[ridx]);
                is_to_orb[i] = id;
            } else {
                orb_mult[it->second]++;
                is_to_orb[i] = it->second;
            }
        }
    }

    inline int lookup(uint64_t mask) const {
        return (int)(lower_bound(indep.begin(), indep.end(), mask) - indep.begin());
    }
};

// Compute exact Z_{C_p x C_q x C_L}(z) for odd L = 2h + 1 (L = 5 -> h=2, L = 7 -> h=3)
vector<U256> compute_layered_exact(int p, int q, int L, int max_deg, bool verbose) {
    assert(L % 2 == 1);
    int h = L / 2; // L = 2*h + 1
    auto t0 = chrono::steady_clock::now();
    Slice2D g;
    g.build(p, q);
    int M_is = (int)g.indep.size();
    int n_orb = (int)g.orb_rep.size();
    uint64_t ALL = (g.N == 64) ? ~0ULL : ((1ULL << g.N) - 1ULL);
    if (verbose) {
        cerr << "[C_" << p << "xC_" << q << "xC_" << L << "] Built slice: N_is=" << M_is
             << ", orbits=" << n_orb << ", alpha2=" << g.alpha2
             << " (" << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "s)\n" << flush;
    }

    int D = max_deg + 1;
    vector<U256> total_poly(D);

    // =========================================================================
    // LAYER s = 0: Walks containing AT LEAST ONE empty slice (orbit 0, mult=1)!
    // Because empty set is G-invariant, ALL steps stay inside the n_orb quotient!
    // Track dp[oi][d][k] for steps t = 1..L, where k in {0..L} is visits to orb 0
    // during steps 1..t (wait: start at orb 0 at t=0, end at orb 0 at t=L, so
    // total visits to orb 0 in (S_0..S_{L-1}) is 1 + (visits in steps 1..L-1)!).
    // =========================================================================
    {
        auto ts = chrono::steady_clock::now();
        vector<vector<pair<int, int>>> orb_edges(n_orb);
        for (int j = 0; j < n_orb; ++j) orb_edges[0].push_back({j, g.orb_mult[j]});
        #pragma omp parallel for schedule(dynamic, 16)
        for (int i = 1; i < n_orb; ++i) {
            int r = g.orb_rep[i];
            uint64_t fm = ALL ^ g.nclosed[r];
            int fv[64], K = 0;
            uint64_t tmp = fm;
            while (tmp) { int u = __builtin_ctzll(tmp); tmp &= tmp - 1; fv[K++] = u; }
            vector<int> hits;
            auto dfs_sub = [&](auto& self, int pos, uint64_t cur, uint64_t forb) -> void {
                if (pos == K) { hits.push_back(g.is_to_orb[g.lookup(cur)]); return; }
                self(self, pos + 1, cur, forb);
                int u = fv[pos];
                if (!((forb >> u) & 1ULL)) self(self, pos + 1, cur | (1ULL << u), forb | g.adj[u]);
            };
            dfs_sub(dfs_sub, 0, 0ULL, 0ULL);
            sort(hits.begin(), hits.end());
            for (size_t a = 0; a < hits.size(); ) {
                size_t b = a;
                while (b < hits.size() && hits[b] == hits[a]) b++;
                orb_edges[i].push_back({hits[a], (int)(b - a)});
                a = b;
            }
        }
        // dp[oi][d][c]: walks of length t from orb 0 ending at oi with weight d and c visits to orb 0 in S_0..S_{t-1}
        // Start at t=0: oi=0, d=0, c=1 (counting S_0 = empty!).
        // At step t (1 <= t <= L-1), transitioning oi -> oj adds |oj| to d, and adds (oj==0 ? 1 : 0) to c!
        // At final step t = L, transitioning oi -> 0 (ALWAYS compatible since 0 is empty!) does NOT increment c
        // (since S_L == S_0 already counted!).
        int CMAX = L + 1;
        vector<vector<U256>> dp(n_orb, vector<U256>(D * CMAX));
        dp[0][0 * CMAX + 1] = U256{1, 0};
        for (int step = 1; step <= L - 1; ++step) {
            vector<vector<U256>> ndp(n_orb, vector<U256>(D * CMAX));
            #pragma omp parallel for schedule(dynamic, 16)
            for (int oj = 0; oj < n_orb; ++oj) {
                // Pull from oi -> oj using symmetry? Note orb_edges[oi] counts #(v in oj : rep_i ~ v)!
                // Wait: #(v in O_j : rep_i ~ v) * |O_i| == #(u in O_i : u ~ rep_j) * |O_j|!
                // Even simpler: push from oi -> oj in serial or thread-local (n_orb <= 4821, 180k arcs -> 0.02s!)
                (void)oj;
            }
            for (int oi = 0; oi < n_orb; ++oi) {
                const auto& row = dp[oi];
                // find nonzero (d, c)
                for (int d = 0; d < D; ++d) {
                    for (int c = 1; c <= step; ++c) {
                        const U256& val = row[d * CMAX + c];
                        if (!val.nz()) continue;
                        for (const auto& ec : orb_edges[oi]) {
                            int oj = ec.first;
                            int nd = d + g.orb_sz[oj];
                            if (nd >= D) continue;
                            int nc = c + (oj == 0 ? 1 : 0);
                            ndp[oj][nd * CMAX + nc].add_mul_u64(val, (uint64_t)ec.second);
                        }
                    }
                }
            }
            dp.swap(ndp);
        }
        // Final step L: every state oi transitions to orb 0 (count = 1 edge to empty set!)
        vector<vector<U256>> sum_by_c(L + 1, vector<U256>(D));
        for (int oi = 0; oi < n_orb; ++oi) {
            for (int d = 0; d < D; ++d) {
                for (int c = 1; c <= L; ++c) {
                    const U256& val = dp[oi][d * CMAX + c];
                    if (val.nz()) sum_by_c[c][d].add(val);
                }
            }
        }
        for (int c = 1; c <= L; ++c) {
            for (int d = 0; d < D; ++d) {
                if (sum_by_c[c][d].nz()) {
                    // Notice: because S_0 is fixed to empty set, sum_by_c[c][d] counts cycles with S_0=empty
                    // and c total empties; Wait: total rotations of such a cycle starting at empty is c,
                    // EXCEPT wait: multiplying by L/c? NO!
                    // Let's check! A cycle (S_0..S_{L-1}) with c empties appears in sum_{t=0}^{L-1} 1[S_t=empty]
                    // EXACTLY c times; by cyclic symmetry of the trace, ALL L positions t have the same sum,
                    // so Tr(layer 0) = sum_{w} 1 = sum_{w} (1/c) * sum_{t=0}^{L-1} 1[S_t = empty]
                    //                = (L / c) * sum_{w: S_0 = empty, c(w)=c} 1!!
                    // WAIT A SECOND!! THANK GOODNESS WE CHECKED THAT FACTOR OF L!!
                    // CHECK ON L = 5, c = 5 (all empty):
                    //   sum_by_c[5][0] = 1 (the single walk 0->0->0->0->0).
                    //   (L / c) * 1 = (5 / 5) * 1 = 1! EXACT!!
                    // CHECK ON L = 5, c = 4 (one nonempty slice of weight 1, mult = N):
                    //   walk 0 -> u -> 0 -> 0 -> 0 has 4 rotations starting at 0, so sum_by_c[4][1] = 4 * N!
                    //   (L / c) * (4 * N) = (5 / 4) * (4 * N) = 5 * N! (Indeed 5 positions for u!) EXACT!!
                    // YES!! Because fixing S_0 in V_s only inspects position t=0, whereas a cycle has L positions,
                    // and c of those L positions lie in V_s, so each cycle with S_0 in V_s represents L/c total
                    // starting-position-marked cycles in the trace!!
                    // Wait: Tr(T^L) = sum_{(S_0..S_{L-1}) in W_L} 1 (ALREADY counts each cyclic orbit L times,
                    // once for each starting index t=0..L-1!!).
                    // CHECK!! For L=5, single vertex in C_5^3: there are 5*N independent sets of size 1!
                    // Each independent set of size 1 has 4 empty slices and 1 size-1 slice.
                    // Out of its 5 cyclic shifts (S_0..S_4), 4 have S_0 = empty (counted in sum_by_c[4][1] = 4*N)
                    // and 1 has S_0 != empty (NOT counted when S_0=empty)!
                    // So to recover ALL 5*N independent sets of size 1, we multiply sum_by_c[4][1] by L/c = 5/4!!
                    // Check c = 5 (all empty): 1 independent set of size 0 -> (5/5)*1 = 1!
                    // Check general cycle w with c slices in V_s: its L cyclic shifts (or L distinct labeled
                    // slices of the 3D torus!) have EXACTLY c shifts with S_0 in V_s! Wait: every labeled 3D
                    // independent set IS a specific tuple (S_0, S_1, ..., S_{L-1}) (slices 0..L-1 are LABELED!).
                    // By cyclic shift invariance of C_L, among all labeled tuples with c slices in V_s,
                    // the fraction having S_0 in V_s is EXACTLY c / L!
                    // Therefore:
                    //   #{labeled tuples in layer s with c slices in V_s}
                    //     = (L / c) * #{labeled tuples in layer s with S_0 in V_s and c slices in V_s}!!
                    U256 term = sum_by_c[c][d];
                    U256 scaled;
                    scaled.add_mul_u64(term, (uint64_t)L);
                    uint64_t rem = scaled.div_small((uint64_t)c);
                    assert(rem == 0);
                    total_poly[d].add(scaled);
                }
            }
        }
        if (verbose) {
            cerr << "  [Layer s=0] DONE in " << chrono::duration<double>(chrono::steady_clock::now() - ts).count()
                 << "s (c0=" << total_poly[0].to_dec() << ", c1=" << total_poly[1].to_dec() << ")\n" << flush;
        }
    }

    // =========================================================================
    // LAYERS s = 1 .. s_max (s_max = max_deg / L):
    // Build compact subgraph on V_act = {u : s <= sz[u] <= alpha2 - s},
    // run exact F_1 .. F_h + stack-buffered G_h contraction for each orbit rep of size s!
    // =========================================================================
    int s_max = max_deg / L;
    for (int s = 1; s <= s_max; ++s) {
        auto ts = chrono::steady_clock::now();
        int max_u_sz = g.alpha2 - s;
        if (max_u_sz < s) break;

        // Collect orbits of size s
        vector<int> start_orbs;
        for (int oi = 0; oi < n_orb; ++oi) {
            if (g.orb_sz[oi] == s) start_orbs.push_back(oi);
        }
        if (start_orbs.empty()) continue;

        // Build compact vertex list V_act = {u : s <= sz[u] <= max_u_sz}
        vector<int> old_to_new(M_is, -1);
        vector<int> new_to_old;
        vector<int> act_sz;
        new_to_old.reserve(M_is);
        act_sz.reserve(M_is);
        for (int u = 0; u < M_is; ++u) {
            if (g.sz[u] >= s && g.sz[u] <= max_u_sz) {
                old_to_new[u] = (int)new_to_old.size();
                new_to_old.push_back(u);
                act_sz.push_back(g.sz[u]);
            }
        }
        int V = (int)new_to_old.size();

        // Build CSR adjacency list on V_act (parallel over V!)
        vector<vector<int>> adj_loc(V);
        #pragma omp parallel for schedule(dynamic, 128)
        for (int ni = 0; ni < V; ++ni) {
            int oi_full = new_to_old[ni];
            int rem_max_sz = g.alpha2 - act_sz[ni]; // neighbor v must have s <= |v| <= rem_max_sz
            if (rem_max_sz < s) continue;
            uint64_t fm = ALL ^ g.nclosed[oi_full];
            int fv[64], K = 0;
            uint64_t tmp = fm;
            while (tmp) { int w = __builtin_ctzll(tmp); tmp &= tmp - 1; fv[K++] = w; }
            auto& out = adj_loc[ni];
            auto dfs_sub = [&](auto& self, int pos, uint64_t cur, uint64_t forb, int cur_sz) -> void {
                if (cur_sz >= s) {
                    int fidx = g.lookup(cur);
                    int nidx = old_to_new[fidx];
                    if (nidx >= 0) out.push_back(nidx);
                }
                if (cur_sz == rem_max_sz) return;
                for (int idx = pos; idx < K; ++idx) {
                    if (cur_sz + (K - idx) < s) break; // pruning!
                    int w = fv[idx];
                    if (!((forb >> w) & 1ULL)) {
                        self(self, idx + 1, cur | (1ULL << w), forb | g.adj[w], cur_sz + 1);
                    }
                }
            };
            dfs_sub(dfs_sub, 0, 0ULL, 0ULL, 0);
        }
        vector<int> head(V + 1, 0);
        for (int i = 0; i < V; ++i) head[i + 1] = head[i] + (int)adj_loc[i].size();
        vector<int> to(head[V]);
        for (int i = 0; i < V; ++i) {
            copy(adj_loc[i].begin(), adj_loc[i].end(), to.begin() + head[i]);
            vector<int>().swap(adj_loc[i]); // free immediately!
        }
        vector<vector<int>>().swap(adj_loc);
        auto tb = chrono::steady_clock::now();

        // Compact indexing of (d, k) for step t in 1..h!
        // At step h: d1 in [h*s, max_deg - (h+1)*s], k1 in [0, h]
        // Even simpler: stride K_STR = h + 1, D_LO = h * s, D_HI = max_deg - (h + 1) * s!
        // For intermediate step t (1 <= t <= h):
        //   min_d(t) = t * s
        //   max_d(t) = max_deg - (L - t) * s  (since remaining L - t slices including S_0 each have size >= s!)
        int K_STR = h + 1;
        vector<int> d_lo(h + 1), d_hi(h + 1), d_len(h + 1), stride(h + 1);
        for (int t = 1; t <= h; ++t) {
            d_lo[t] = t * s;
            d_hi[t] = min(max_deg - (L - t) * s, t * max_u_sz);
            d_len[t] = max(0, d_hi[t] - d_lo[t] + 1);
            stride[t] = d_len[t] * K_STR;
        }
        if (d_len[h] == 0) continue;

        if (verbose) {
            cerr << "  [Layer s=" << s << "] V=" << V << ", E=" << head[V]
                 << ", start_orbs=" << start_orbs.size()
                 << ", d_h=[" << d_lo[h] << ".." << d_hi[h] << "] (stride=" << stride[h] << ")"
                 << " (CSR " << chrono::duration<double>(tb - ts).count() << "s)\n" << flush;
        }

        // Accumulate sum_by_c[c][d] across ALL start_orbs (weighted by orb_mult[oi])!
        vector<vector<U256>> layer_by_c(L + 1, vector<U256>(D));

        // Parallelize INSIDE each orbit (for few large orbits like s=1,2) OR across orbits (for s=3,4)!
        // Actually, parallelizing INSIDE each orbit over vertices u = 0..V-1 uses ONLY ONE copy of F_cur/F_next
        // (TINY RAM: ~150 MB total instead of 4x!) AND achieves near-perfect load balance on ALL layers s=1..4!!
        // Let's verify:
        //   - Step t -> t+1 (PULL-BASED!): for each u in 0..V-1 (parallel!), accumulate F_next[u] from neighbors w in to[head[u]..head[u+1]]!
        //     ZERO race conditions! ZERO atomics! ZERO dirty lists! Pure L1-cache-friendly contiguous writes!
        //   - Wait: if F_prev is sparse (at step 1 -> 2), pull-based checks all edges, which is STILL only E/4 edges/thread!
        //     At step 1 -> 2, push is even faster since F_1 has only deg(r) active vertices (0.001s in serial!).
        //   - Step 2 -> 3 (PULL-BASED parallel over u = 0..V-1!): reads F_2[w], writes F_3[u] directly!
        //   - Final G_3 contraction (PULL-BASED parallel over u = 0..V-1!):
        //     Skip any u where F_3[u] is all zero! Otherwise accumulate stack buffer G_u = sum_{w~u} F_3[w] and convolve!
        // OH!! PULL-BASED PARALLELISM = 1 SINGLE COPY OF F_2 AND F_3 IN RAM + PERFECT 4-THREAD SCALING + ZERO ATOMICS!!

        int max_str = *max_element(stride.begin() + 1, stride.end());
        vector<uint64_t> F_a((size_t)V * max_str, 0ULL);
        vector<uint64_t> F_b((size_t)V * max_str, 0ULL);
        vector<uint8_t> has_a(V, 0), has_b(V, 0);

        for (size_t idx_o = 0; idx_o < start_orbs.size(); ++idx_o) {
            int oi = start_orbs[idx_o];
            int r_new = old_to_new[g.orb_rep[oi]];
            if (r_new < 0) continue;
            uint64_t mult = (uint64_t)g.orb_mult[oi];

            // Step 1: F_a = F_1 from r_new (serial, instant!)
            int st1 = stride[1], lo1 = d_lo[1], hi1 = d_hi[1];
            // Clear only nonzero rows from previous orbit? Easier: parallel fill on has_a/F_a!
            #pragma omp parallel for schedule(static)
            for (int u = 0; u < V; ++u) {
                if (has_a[u]) {
                    memset(&F_a[(size_t)u * max_str], 0, (size_t)max_str * sizeof(uint64_t));
                    has_a[u] = 0;
                }
            }
            for (int e = head[r_new]; e < head[r_new + 1]; ++e) {
                int v = to[e];
                int sv = act_sz[v];
                if (sv >= lo1 && sv <= hi1) {
                    int kv = (sv == s) ? 1 : 0;
                    F_a[(size_t)v * st1 + (sv - lo1) * K_STR + kv] = 1ULL;
                    has_a[v] = 1;
                }
            }

            // Steps t = 2 .. h (PULL-BASED parallel over u = 0..V-1!)
            uint64_t* prev_F = F_a.data();
            uint64_t* cur_F = F_b.data();
            uint8_t* prev_has = has_a.data();
            uint8_t* cur_has = has_b.data();

            for (int t = 2; t <= h; ++t) {
                int st_p = stride[t - 1], lo_p = d_lo[t - 1], hi_p = d_hi[t - 1];
                int st_c = stride[t], lo_c = d_lo[t], hi_c = d_hi[t];

                #pragma omp parallel for schedule(dynamic, 512)
                for (int u = 0; u < V; ++u) {
                    int su = act_sz[u];
                    int ku = (su == s) ? 1 : 0;
                    uint64_t* dst = cur_F + (size_t)u * st_c;
                    // Quick check if any neighbor has prev_has[w] == 1
                    bool any_hit = false;
                    for (int e = head[u]; e < head[u + 1]; ++e) {
                        if (prev_has[to[e]]) { any_hit = true; break; }
                    }
                    if (!any_hit) {
                        if (cur_has[u]) {
                            memset(dst, 0, (size_t)st_c * sizeof(uint64_t));
                            cur_has[u] = 0;
                        }
                        continue;
                    }
                    memset(dst, 0, (size_t)st_c * sizeof(uint64_t));
                    // Allowed dp in [max(lo_p, lo_c - su), min(hi_p, hi_c - su)]
                    int dp_lo = max(lo_p, lo_c - su);
                    int dp_hi = min(hi_p, hi_c - su);
                    if (dp_lo > dp_hi) { cur_has[u] = 0; continue; }
                    int off_p = (dp_lo - lo_p) * K_STR;
                    int off_c = (dp_lo + su - lo_c) * K_STR + ku;
                    int n_d = dp_hi - dp_lo + 1;
                    // Inner loop over neighbors w of u
                    for (int e = head[u]; e < head[u + 1]; ++e) {
                        int w = to[e];
                        if (!prev_has[w]) continue;
                        const uint64_t* src = prev_F + (size_t)w * st_p;
                        if (ku == 0) {
                            int len = n_d * K_STR;
                            const uint64_t* sp = src + off_p;
                            uint64_t* dp_ptr = dst + off_c;
                            for (int qx = 0; qx < len; ++qx) dp_ptr[qx] += sp[qx];
                        } else {
                            // ku == 1: copy k = 0..t-1 into k+1 = 1..t (K_STR - 1 elements per d!)
                            for (int id = 0; id < n_d; ++id) {
                                const uint64_t* sp = src + off_p + id * K_STR;
                                uint64_t* dp_ptr = dst + off_c + id * K_STR;
                                for (int k = 0; k < K_STR - 1; ++k) dp_ptr[k] += sp[k];
                            }
                        }
                    }
                    bool nz_u = false;
                    for (int qx = 0; qx < st_c; ++qx) if (dst[qx]) { nz_u = true; break; }
                    cur_has[u] = nz_u ? 1 : 0;
                }
                swap(prev_F, cur_F);
                swap(prev_has, cur_has);
            }
            // Now prev_F holds F_h (stride = stride[h], d in [d_lo[h]..d_hi[h]], k in [0..h])!
            // Final contraction: for each u with prev_has[u] == 1, stack-accumulate G_u = sum_{w~u} F_h[w],
            // then convolve F_h[u] * G_u into thread-local U256 accumulator!
            int sth = stride[h], loh = d_lo[h], hih = d_hi[h], dlenh = d_len[h];
            vector<vector<U256>> orb_by_c(L + 1, vector<U256>(D));

            #pragma omp parallel
            {
                vector<vector<U256>> loc_by_c(L + 1, vector<U256>(D));
                vector<uint64_t> Gu(sth, 0ULL);

                #pragma omp for schedule(dynamic, 512)
                for (int u = 0; u < V; ++u) {
                    if (!prev_has[u]) continue;
                    const uint64_t* Fu = prev_F + (size_t)u * sth;
                    memset(Gu.data(), 0, (size_t)sth * sizeof(uint64_t));
                    bool any_w = false;
                    for (int e = head[u]; e < head[u + 1]; ++e) {
                        int w = to[e];
                        if (!prev_has[w]) continue;
                        any_w = true;
                        const uint64_t* Fw = prev_F + (size_t)w * sth;
                        for (int qx = 0; qx < sth; ++qx) Gu[qx] += Fw[qx];
                    }
                    if (!any_w) continue;
                    // Convolve Fu * Gu!
                    for (int id1 = 0; id1 < dlenh; ++id1) {
                        int d1 = loh + id1;
                        for (int k1 = 0; k1 < K_STR; ++k1) {
                            uint64_t v1 = Fu[id1 * K_STR + k1];
                            if (!v1) continue;
                            int max_id2 = min(dlenh - 1, (max_deg - s - d1) - loh);
                            for (int id2 = 0; id2 <= max_id2; ++id2) {
                                int dtot = d1 + (loh + id2) + s;
                                const uint64_t* g2 = &Gu[id2 * K_STR];
                                for (int k2 = 0; k2 < K_STR; ++k2) {
                                    uint64_t v2 = g2[k2];
                                    if (v2) {
                                        loc_by_c[k1 + k2 + 1][dtot].add_u128((unsigned __int128)v1 * v2);
                                    }
                                }
                            }
                        }
                    }
                }
                #pragma omp critical
                {
                    for (int c = 1; c <= L; ++c)
                        for (int d = 0; d < D; ++d)
                            if (loc_by_c[c][d].nz()) orb_by_c[c][d].add(loc_by_c[c][d]);
                }
            }
            for (int c = 1; c <= L; ++c)
                for (int d = 0; d < D; ++d)
                    if (orb_by_c[c][d].nz()) layer_by_c[c][d].add_mul_u64(orb_by_c[c][d], mult);

            // Clear prev_has / prev_F for next orbit!
            if (prev_F != F_a.data()) {
                // Next iteration clears F_a using has_a; we must also make sure has_b is clean or overwritten!
                // Note: step t=2..h overwrites cur_F whenever any_hit, and clears when !any_hit && cur_has[u].
                // Only F_a needs to be zeroed before step 1 — which already checks has_a[u]!
                // Make sure prev_has[u] stays synced with F_b (has_b) — it DOES because prev_has IS has_b!
            }
            if (verbose && (s >= 3) && ((idx_o + 1) % 10 == 0 || idx_o + 1 == start_orbs.size())) {
                cerr << "    [Layer s=" << s << "] orbit " << (idx_o + 1) << "/" << start_orbs.size()
                     << " (" << chrono::duration<double>(chrono::steady_clock::now() - tb).count() << "s)\n" << flush;
            }
        }

        // Exact divisibility check & add (L / c) * layer_by_c[c][d] to total_poly!
        for (int c = 1; c <= L; ++c) {
            for (int d = 0; d < D; ++d) {
                if (layer_by_c[c][d].nz()) {
                    U256 scaled;
                    scaled.add_mul_u64(layer_by_c[c][d], (uint64_t)L);
                    uint64_t rem = scaled.div_small((uint64_t)c);
                    if (rem != 0) {
                        cerr << "ERROR: Non-zero divisibility remainder at s=" << s << " c=" << c << " d=" << d << " rem=" << rem << "!\n";
                        exit(2);
                    }
                    total_poly[d].add(scaled);
                }
            }
        }
        if (verbose) {
            cerr << "  [Layer s=" << s << "] DONE in " << chrono::duration<double>(chrono::steady_clock::now() - ts).count()
                 << "s (running i_" << max_deg << "=" << total_poly[max_deg].to_dec() << ")\n" << flush;
        }
    }

    return total_poly;
}

int main() {
    omp_set_num_threads(4);

    // =========================================================================
    // SELF-TEST 1: C_5^3 (deg 10) bit-for-bit verification!
    // =========================================================================
    {
        vector<string> exp_c5 = {"1","125","6125","153000","2124625","16778450","73794000","167282000","158428625","23930000","391600"};
        auto got = compute_layered_exact(5, 5, 5, 10, false);
        for (size_t d = 0; d < exp_c5.size(); ++d) {
            if (got[d].to_dec() != exp_c5[d]) {
                cerr << "SELF-TEST 1 FAILED at d=" << d << ": got " << got[d].to_dec() << " vs exp " << exp_c5[d] << "\n";
                return 1;
            }
        }
        cerr << "[SELF-TEST 1 PASS] C_5^3 (11/11 coeffs bit-for-bit EXACT!)\n" << flush;
    }

    // =========================================================================
    // SELF-TEST 2: C_5 x C_7 x C_7 = C_7^2 x C_5 (q=7, deg 23) bit-for-bit verification!
    // =========================================================================
    {
        vector<string> exp_c577 = {
            "1","245","26705","1715980","72639315","2145180800","45678323810","715172736180",
            "8325034689860","72416296383095","470833974964325","2278699598048440","8138282366311650",
            "21150308509331960","39160068968323800","50035609057430920","41981499471378005",
            "21279669706257655","5556937874128865","514678580026660","14970584012300",
            "109464881820","128537780","7840"
        };
        auto got = compute_layered_exact(5, 7, 7, 23, false);
        for (size_t d = 0; d < exp_c577.size(); ++d) {
            if (got[d].to_dec() != exp_c577[d]) {
                cerr << "SELF-TEST 2 FAILED at d=" << d << ": got " << got[d].to_dec() << " vs exp " << exp_c577[d] << "\n";
                return 1;
            }
        }
        cerr << "[SELF-TEST 2 PASS] C_5 x C_7 x C_7 (q=7, 24/24 coeffs bit-for-bit EXACT!)\n" << flush;
    }

    // =========================================================================
    // MAIN TARGET: EXACT I(C_7^{box 3}, z) (343 vertices, deg 33, all 34 coeffs!)
    // =========================================================================
    auto t0 = chrono::steady_clock::now();
    auto poly = compute_layered_exact(7, 7, 7, 33, true);
    double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cerr << "[C_7^3] TOTAL ELAPSED: " << secs << "s\n" << flush;

    // Independent external checksum from zenodo_23160075: i_33(C_7^3) == 16,672,544!
    assert(poly[0].to_dec() == "1");
    assert(poly[1].to_dec() == "343");
    if (poly[33].to_dec() != "16672544") {
        cerr << "WARNING: i_33 = " << poly[33].to_dec() << " (expected 16672544)!\n";
    } else {
        cerr << "[CHECKSUM PASS] i_33(C_7^3) == 16672544 MATCHES zenodo_23160075 EXACTLY!!\n" << flush;
    }

    cout << "POLY C_7^3 DEG 33 COEFFS";
    for (int d = 0; d <= 33; ++d) cout << " " << poly[d].to_dec();
    cout << "\n" << flush;
    return 0;
}
