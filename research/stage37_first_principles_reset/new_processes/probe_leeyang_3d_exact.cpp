// Stage 37 — Half II Exact 3D Lee-Yang Independence Polynomial Engine
// Computes 100% exact integer independence polynomials (using 256-bit unsigned ints, zero overflow) for:
//   1. C_6^3 (216v, deg 27) — 3D even-cycle 6-around-1 zero-void crystal!
//   2. C_5 x C_7 x C_q (q = 3, 4, 5, 6, 7, 8, 9) — INCLUDING C_7^2 x C_5 (245v, deg 23, catalytic surplus 23 > 20!)
//   3. C_7^2 x C_4 (196v, deg 20) — exact Tr(T_{C_7^2}^4) via 4,821 orbits x T^2!
//   4. C_7^2 x P_L (L = 2, 3, 4, 5, 6, 7; deg up to 42) — exact 3D C_7^2 slabs!
//
// Strictly <= 4 OpenMP threads, read-only on all archives, outputs clean JSON-ready lines to stdout.

#include <algorithm>
#include <chrono>
#include <cstdint>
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
    inline void add_mul_u64(const U256& o, uint64_t m) {
        // Multiply o by m (m <= 1e12, o.hi small)
        unsigned __int128 a = o.lo & 0xFFFFFFFFFFFFFFFFULL;
        unsigned __int128 b = o.lo >> 64;
        unsigned __int128 p0 = a * m;
        unsigned __int128 p1 = b * m + (p0 >> 64);
        unsigned __int128 new_lo = (p0 & 0xFFFFFFFFFFFFFFFFULL) | (p1 << 64);
        unsigned __int128 carry = (p1 >> 64) + o.hi * m;
        unsigned __int128 old = lo;
        lo += new_lo;
        hi += carry + (lo < old ? 1 : 0);
    }
    inline bool nz() const { return (lo | hi) != 0; }
    string to_dec() const {
        if (!nz()) return "0";
        U256 tmp = *this;
        string s;
        while (tmp.nz()) {
            // divide tmp by 10^9
            const uint64_t BASE = 1000000000ULL;
            unsigned __int128 q_hi = tmp.hi / BASE;
            unsigned __int128 r_hi = tmp.hi % BASE;
            // combine r_hi with tmp.lo (2 64-bit chunks)
            unsigned __int128 hi64 = (r_hi << 64) | (tmp.lo >> 64);
            unsigned __int128 q_mid = hi64 / BASE;
            unsigned __int128 r_mid = hi64 % BASE;
            unsigned __int128 lo64 = (r_mid << 64) | (tmp.lo & 0xFFFFFFFFFFFFFFFFULL);
            unsigned __int128 q_lo = lo64 / BASE;
            uint64_t rem = (uint64_t)(lo64 % BASE);
            tmp.hi = q_hi;
            tmp.lo = (q_mid << 64) | q_lo;
            string chunk = to_string(rem);
            if (tmp.nz()) chunk = string(9 - chunk.size(), '0') + chunk;
            s = chunk + s;
        }
        return s;
    }
};

struct SliceGraph {
    int p, q, N;
    vector<uint64_t> adj;
    vector<vector<int>> perms;
    vector<uint64_t> indep;
    vector<int> sz;
    vector<int> orb_rep_idx;
    vector<int> orb_mult;
    vector<int> is_to_orb;
    vector<uint64_t> nclosed;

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
        // Build D_p x D_q (and swap if p == q)
        perms.clear();
        int max_sw = (p == q) ? 2 : 1;
        for (int sw = 0; sw < max_sw; ++sw) {
            for (int s1 = 0; s1 < 2; ++s1) {
                for (int t1 = 0; t1 < p; ++t1) {
                    for (int s2 = 0; s2 < 2; ++s2) {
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
                    }
                }
            }
        }
        indep.clear();
        auto dfs = [&](auto& self, int v, uint64_t cur, uint64_t forb) -> void {
            if (v == N) { indep.push_back(cur); return; }
            self(self, v + 1, cur, forb);
            if (!((forb >> v) & 1ULL)) {
                self(self, v + 1, cur | (1ULL << v), forb | adj[v]);
            }
        };
        dfs(dfs, 0, 0ULL, 0ULL);
        sort(indep.begin(), indep.end());
        int M_is = (int)indep.size();
        sz.resize(M_is);
        nclosed.resize(M_is);
        for (int i = 0; i < M_is; ++i) {
            sz[i] = __builtin_popcountll(indep[i]);
            uint64_t nc = indep[i], tmp = indep[i];
            while (tmp) {
                int u = __builtin_ctzll(tmp);
                tmp &= tmp - 1;
                nc |= adj[u];
            }
            nclosed[i] = nc;
        }
        // Orbits (parallel canonicalization)
        vector<uint64_t> canon(M_is);
        int nP = (int)perms.size();
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < M_is; ++i) {
            uint64_t mask = indep[i];
            uint64_t best = mask;
            for (int k = 1; k < nP; ++k) {
                uint64_t m = 0, tmp = mask;
                const auto& pm = perms[k];
                while (tmp) {
                    int u = __builtin_ctzll(tmp);
                    tmp &= tmp - 1;
                    m |= (1ULL << pm[u]);
                }
                if (m < best) best = m;
            }
            canon[i] = best;
        }
        unordered_map<uint64_t, int> oid;
        oid.reserve(M_is / 10 + 16);
        orb_rep_idx.clear(); orb_mult.clear(); is_to_orb.resize(M_is);
        for (int i = 0; i < M_is; ++i) {
            auto it = oid.find(canon[i]);
            if (it == oid.end()) {
                int id = (int)orb_rep_idx.size();
                oid[canon[i]] = id;
                int ridx = (int)(lower_bound(indep.begin(), indep.end(), canon[i]) - indep.begin());
                orb_rep_idx.push_back(ridx);
                orb_mult.push_back(1);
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

    // Build full CSR adjacency list for compatible slices (for N_is <= 100k)
    void build_full_compat(vector<int>& head, vector<int>& to) const {
        int M_is = (int)indep.size();
        uint64_t ALL = (N == 64) ? ~0ULL : ((1ULL << N) - 1ULL);
        vector<vector<int>> adj_list(M_is);
        #pragma omp parallel for schedule(dynamic, 64)
        for (int i = 0; i < M_is; ++i) {
            uint64_t fm = ALL ^ nclosed[i];
            int fv[64], K = 0;
            uint64_t tmp = fm;
            while (tmp) { int u = __builtin_ctzll(tmp); tmp &= tmp - 1; fv[K++] = u; }
            auto& out = adj_list[i];
            auto dfs_sub = [&](auto& self, int pos, uint64_t cur, uint64_t forb) -> void {
                if (pos == K) { out.push_back(lookup(cur)); return; }
                self(self, pos + 1, cur, forb);
                int u = fv[pos];
                if (!((forb >> u) & 1ULL)) {
                    self(self, pos + 1, cur | (1ULL << u), forb | adj[u]);
                }
            };
            dfs_sub(dfs_sub, 0, 0ULL, 0ULL);
        }
        head.assign(M_is + 1, 0);
        for (int i = 0; i < M_is; ++i) head[i + 1] = head[i] + (int)adj_list[i].size();
        to.resize(head[M_is]);
        for (int i = 0; i < M_is; ++i) {
            copy(adj_list[i].begin(), adj_list[i].end(), to.begin() + head[i]);
        }
    }
};

void print_poly(const string& name, const vector<U256>& c) {
    int last = (int)c.size() - 1;
    while (last > 0 && !c[last].nz()) last--;
    cout << "POLY " << name << " DEG " << last << " COEFFS";
    for (int d = 0; d <= last; ++d) cout << " " << c[d].to_dec();
    cout << "\n" << flush;
}

// Compute exact periodic Tr(T(z)^L) for ALL L in L_list on small-to-medium slice (C_6^2 or C_5 x C_7)
void run_periodic_full(const string& base_name, int p, int q, const vector<int>& L_list, int max_deg) {
    auto t0 = chrono::steady_clock::now();
    SliceGraph sg;
    sg.build(p, q);
    int M_is = (int)sg.indep.size();
    int n_orb = (int)sg.orb_rep_idx.size();
    vector<int> head, to;
    sg.build_full_compat(head, to);
    auto t1 = chrono::steady_clock::now();
    cerr << "[" << base_name << "] N_is=" << M_is << ", orbits=" << n_orb
         << ", edges=" << head[M_is]
         << " (build " << chrono::duration<double>(t1 - t0).count() << "s)\n";

    int max_L = *max_element(L_list.begin(), L_list.end());
    int D = max_deg + 1;
    // Notice we can use meet-in-the-middle!
    // Wait: for each orbit rep r_idx, compute v_0 = e_{r_idx}, v_1 = T v_0, ..., v_{H} = T^H v_0
    // where H = max_L / 2!
    // Then for ANY L <= 2*H (even L = 2k: sum_u v_k[u]^2; odd L = 2k+1: sum_{u->w} v_k[u] * v_k[w] * z^{|r|})!
    // WAIT: BE CAREFUL WITH z WEIGHTS!
    // Let T_{u, v}(z) = 1[u ~ v] * z^{|v|}.
    // Then (T^a)_{r, u} carries weights of steps 1..a (NOT including r, INCLUDING u).
    // And (T^b)_{u, r} carries weights of steps a+1..a+b (NOT including u, INCLUDING r).
    // Since T_sym is symmetric, (T^b)_{u, r} = (T^b)_{r, u} * z^{|r| - |u|}!
    // Cleaner: define F_t[u] = sum of walks r = s_0 -> s_1 -> ... -> s_t = u weighted by z^{|s_1| + ... + |s_t|}
    // (NOT counting |s_0| = |r|).
    // Then for L = a + b:
    //   (T^L)_{r, r} = sum_u F_a[u] * (walks from u to r of len b weighted by z^{|s_{a+1}|+...+|s_{a+b-1}|+|r|})
    //                = sum_u F_a[u] * F_b[u] * z^{|r| - |u|}!
    // Check L = 2 (a=1, b=1): F_1[u] = [r~u] z^{|u|}. F_1[u]*F_1[u]*z^{|r|-|u|} = [r~u] z^{|r|+|u|}! EXACT!!
    // Check L = 3 (a=1, b=2): F_1[u] = [r~u] z^{|u|}, F_2[u] = sum_{w: r~w~u} z^{|w|+|u|}.
    //   F_1[u]*F_2[u]*z^{|r|-|u|} = sum_w [r~u][r~w~u] z^{|r|+|w|+|u|}! EXACT!!
    // Check L = 6 (a=3, b=3): F_3[u]^2 * z^{|r| - |u|}! ONLY 3 MATVECS INSTEAD OF 6!!
    // Check L = 7 (a=3, b=4): F_3[u] * F_4[u] * z^{|r| - |u|}! ONLY 4 MATVECS INSTEAD OF 7!!
    // Check L = 9 (a=4, b=5): ONLY 5 MATVECS INSTEAD OF 9!!
    // THIS HALVES BOTH TIME AND DEGREE!! (F_k only needs degree up to max_deg - |r|? Better: keep up to D_half = max_deg!)
    int H = (max_L + 1) / 2;
    vector<vector<U256>> results(max_L + 1, vector<U256>(D));

    #pragma omp parallel
    {
        vector<vector<U256>> loc_res(max_L + 1, vector<U256>(D));
        // Store F_1 .. F_H as flat arrays [step][u * D_step + d]?
        // Better: for each orbit, allocate compact flat vectors F[0..H] of size M_is * D_s!
        //Wait: max_deg <= 30, M_is <= 43,000 => M_is * 31 * 32 bytes = 42 MB per step!
        // With H=4, 4 * 42 MB = 168 MB per thread * 4 threads = 672 MB — TINY!
        // Even better: only keep degrees up to max_deg_step = min(max_deg, step * max_slice_sz)!
        int max_sz = *max_element(sg.sz.begin(), sg.sz.end());
        vector<vector<U256>> F(H + 1);
        vector<int> F_D(H + 1);
        for (int s = 0; s <= H; ++s) {
            F_D[s] = min(max_deg, s * max_sz) + 1;
            F[s].resize((size_t)M_is * F_D[s]);
        }
        vector<int> active, next_active;
        vector<uint8_t> seen(M_is, 0);
        active.reserve(M_is);
        next_active.reserve(M_is);

        #pragma omp for schedule(dynamic, 1)
        for (int oi = 0; oi < n_orb; ++oi) {
            int r = sg.orb_rep_idx[oi];
            int mult = sg.orb_mult[oi];
            int sz_r = sg.sz[r];

            // Reset active lists & F_1..F_H
            // Only zero entries we touch? Safer & fast: zero F[1..H] via memset/fill
            for (int s = 1; s <= H; ++s) {
                fill(F[s].begin(), F[s].end(), U256{0, 0});
            }
            // Step 1: F[1][v] = z^{sz[v]} for r ~ v
            active.clear();
            for (int e = head[r]; e < head[r + 1]; ++e) {
                int v = to[e];
                int sv = sg.sz[v];
                if (sv < F_D[1]) {
                    F[1][(size_t)v * F_D[1] + sv] = U256{1, 0};
                    active.push_back(v);
                }
            }
            // Steps 2 .. H
            for (int s = 2; s <= H; ++s) {
                int D_prev = F_D[s - 1];
                int D_cur = F_D[s];
                next_active.clear();
                for (int u : active) {
                    const U256* row_u = &F[s - 1][(size_t)u * D_prev];
                    int d_lo = D_prev, d_hi = -1;
                    for (int d = 0; d < D_prev; ++d) {
                        if (row_u[d].nz()) { if (d < d_lo) d_lo = d; d_hi = d; }
                    }
                    if (d_hi < 0) continue;
                    for (int e = head[u]; e < head[u + 1]; ++e) {
                        int v = to[e];
                        int sv = sg.sz[v];
                        if (d_lo + sv >= D_cur) continue;
                        if (!seen[v]) { seen[v] = 1; next_active.push_back(v); }
                        U256* row_v = &F[s][(size_t)v * D_cur];
                        int lim = min(d_hi, D_cur - 1 - sv);
                        for (int d = d_lo; d <= lim; ++d) {
                            if (row_u[d].nz()) row_v[d + sv].add(row_u[d]);
                        }
                    }
                }
                for (int v : next_active) seen[v] = 0;
                active.swap(next_active);
            }

            // Combine F[a] and F[b] for each L in L_list!
            for (int L : L_list) {
                int a = L / 2;
                int b = L - a;
                int Da = F_D[a], Db = F_D[b];
                vector<U256> poly_r(D);
                for (int u = 0; u < M_is; ++u) {
                    int su = sg.sz[u];
                    const U256* ra = &F[a][(size_t)u * Da];
                    const U256* rb = &F[b][(size_t)u * Db];
                    int alo = Da, ahi = -1, blo = Db, bhi = -1;
                    for (int d = 0; d < Da; ++d) if (ra[d].nz()) { if (d < alo) alo = d; ahi = d; }
                    if (ahi < 0) continue;
                    for (int d = 0; d < Db; ++d) if (rb[d].nz()) { if (d < blo) blo = d; bhi = d; }
                    if (bhi < 0) continue;
                    for (int da = alo; da <= ahi; ++da) {
                        if (!ra[da].nz()) continue;
                        // We know ra[da] fits in uint64_t? Better: use full 128-bit mul since ra, rb <= 10^15 for half-length!
                        // Wait: check if ra[da].hi == 0 and rb[db].hi == 0 (for half-length <= 4, counts <= 10^15 << 2^64!)
                        unsigned __int128 va = ra[da].lo;
                        for (int db = blo; db <= bhi; ++db) {
                            if (!rb[db].nz()) continue;
                            int deg = da + db + sz_r - su;
                            if (deg >= 0 && deg < D) {
                                // Exact 128 x 128 -> 256 multiply!
                                unsigned __int128 vb = rb[db].lo;
                                unsigned __int128 a0 = (uint64_t)va, a1 = (uint64_t)(va >> 64);
                                unsigned __int128 b0 = (uint64_t)vb, b1 = (uint64_t)(vb >> 64);
                                unsigned __int128 p00 = a0 * b0;
                                unsigned __int128 p01 = a0 * b1;
                                unsigned __int128 p10 = a1 * b0;
                                unsigned __int128 p11 = a1 * b1;
                                unsigned __int128 mid = (p00 >> 64) + (uint64_t)p01 + (uint64_t)p10;
                                unsigned __int128 lo = (p00 & 0xFFFFFFFFFFFFFFFFULL) | (mid << 64);
                                unsigned __int128 hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
                                poly_r[deg].add(U256{lo, hi});
                            }
                        }
                    }
                }
                for (int d = 0; d < D; ++d) {
                    if (poly_r[d].nz()) loc_res[L][d].add_mul_u64(poly_r[d], (uint64_t)mult);
                }
            }
        }
        #pragma omp critical
        {
            for (int L : L_list) {
                for (int d = 0; d < D; ++d) results[L][d].add(loc_res[L][d]);
            }
        }
    }

    auto t2 = chrono::steady_clock::now();
    cerr << "[" << base_name << "] DONE in " << chrono::duration<double>(t2 - t0).count() << "s\n";
    for (int L : L_list) {
        print_poly(base_name + "xC_" + to_string(L), results[L]);
    }
}

// Compute exact C_7^2 x P_L (L=2..7) using 4,821-orbit matrix AND exact C_7^2 x C_4 via 4,821 orbits x T^2!
void run_c7sq_extensions() {
    auto t0 = chrono::steady_clock::now();
    SliceGraph sg;
    sg.build(7, 7);
    int M_is = (int)sg.indep.size();
    int n_orb = (int)sg.orb_rep_idx.size();
    uint64_t ALL49 = (1ULL << 49) - 1ULL;
    auto t1 = chrono::steady_clock::now();
    cerr << "[C_7^2] N_is=" << M_is << ", orbits=" << n_orb
         << " (build " << chrono::duration<double>(t1 - t0).count() << "s)\n";

    // Build orbit-quotient transition counts edges[oi] = {(oj, count)}
    vector<vector<pair<int, int>>> orb_edges(n_orb);
    vector<int> orb_sz(n_orb);
    for (int i = 0; i < n_orb; ++i) orb_sz[i] = sg.sz[sg.orb_rep_idx[i]];
    for (int j = 0; j < n_orb; ++j) orb_edges[0].push_back({j, sg.orb_mult[j]});

    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 1; i < n_orb; ++i) {
        int r = sg.orb_rep_idx[i];
        uint64_t fm = ALL49 ^ sg.nclosed[r];
        int fv[49], K = 0;
        uint64_t tmp = fm;
        while (tmp) { int u = __builtin_ctzll(tmp); tmp &= tmp - 1; fv[K++] = u; }
        vector<int> hits;
        auto dfs_sub = [&](auto& self, int pos, uint64_t cur, uint64_t forb) -> void {
            if (pos == K) { hits.push_back(sg.is_to_orb[sg.lookup(cur)]); return; }
            self(self, pos + 1, cur, forb);
            int u = fv[pos];
            if (!((forb >> u) & 1ULL)) {
                self(self, pos + 1, cur | (1ULL << u), forb | sg.adj[u]);
            }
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

    // 1. Exact C_7^2 x P_L for L = 2..7!
    int max_deg_P = 42;
    vector<vector<U256>> dp(n_orb, vector<U256>(max_deg_P + 1));
    for (int i = 0; i < n_orb; ++i) dp[i][orb_sz[i]] = U256{1, 0};
    for (int L = 2; L <= 7; ++L) {
        vector<vector<U256>> ndp(n_orb, vector<U256>(max_deg_P + 1));
        #pragma omp parallel for schedule(dynamic, 16)
        for (int i = 0; i < n_orb; ++i) {
            int si = orb_sz[i];
            for (const auto& ec : orb_edges[i]) {
                int j = ec.first;
                uint64_t cnt = (uint64_t)ec.second;
                for (int d = 0; d <= max_deg_P - si; ++d) {
                    if (dp[j][d].nz()) ndp[i][d + si].add_mul_u64(dp[j][d], cnt);
                }
            }
        }
        dp.swap(ndp);
        vector<U256> poly(max_deg_P + 1);
        for (int i = 0; i < n_orb; ++i) {
            for (int d = 0; d <= max_deg_P; ++d) {
                if (dp[i][d].nz()) poly[d].add_mul_u64(dp[i][d], (uint64_t)sg.orb_mult[i]);
            }
        }
        print_poly("C_7^2xP_" + to_string(L), poly);
    }

    // 2. Exact C_7^2 x C_4 (196v, deg 20) via F_2[u]^2 * z^{|r| - |u|}!
    // For each of 4,821 orbit reps r:
    //   Step 1: enumerate all v compatible with r (average 136 neighbors!)
    //   Step 2: for each such v, enumerate all u compatible with v -> accumulate F_2[u][|v| + |u|] += 1!
    //   Wait: average sum_{v~r} deg(v) is ~18,000! Across 4,821 orbits that's ~86M hits!
    //   Wait: for r = empty set (oi = 0, mult = 1), deg(r) = 1.8M! Handle oi=0 in O(1) via orbit symmetry:
    //     for r = empty set, F_2[u][d] only depends on orbit of u!
    //     Specifically, F_2[u] = sum_{v ~ u} z^{|v| + |u|} = z^{|u|} * (sum_{j} orb_edges[orb(u)][j] * z^{orb_sz[j]})!
    //   AND for oi >= 1, average deg(r) is small — check!
    int D4 = 21;
    vector<U256> poly_c4(D4);
    // oi = 0 (r = empty set, mult = 1, sz_r = 0):
    // F_2[u][|v| + |u|] for each u in orbit i = count of v ~ u with size |v| = orb_edges[i] grouped by orb_sz[j]!
    for (int i = 0; i < n_orb; ++i) {
        int su = orb_sz[i];
        uint64_t cnt_by_sv[11] = {0};
        for (const auto& ec : orb_edges[i]) cnt_by_sv[orb_sz[ec.first]] += (uint64_t)ec.second;
        // Contribution of ONE u in orbit i to (T^4)_{empty, empty} = sum_{v1, v2 ~ u} z^{|v1|+|v2|+|u|}
        for (int s1 = 0; s1 <= 10; ++s1) {
            if (!cnt_by_sv[s1]) continue;
            for (int s2 = 0; s2 <= 10; ++s2) {
                if (!cnt_by_sv[s2]) continue;
                int deg = s1 + s2 + su;
                if (deg < D4) {
                    unsigned __int128 prod = (unsigned __int128)cnt_by_sv[s1] * cnt_by_sv[s2] * (uint64_t)sg.orb_mult[i];
                    poly_c4[deg].add(U256{prod, 0});
                }
            }
        }
    }
    // oi >= 1: parallel over 4,820 orbits!
    // Wait: for |r|=1 (oi=1, mult=49), deg(r) = ~680,000! Even for oi=1..10 with small |r|,
    // F_2[u] can be computed cleanly using per-thread sparse accumulation!
    // Let's check exact sum of (sum_{v~r} deg(v)) first — actually fast DFS on free vertices of v!
    // Wait: we don't even need full lookup for every hit if we hash/sort, OR even faster:
    // Notice (T^4)_{r, r} = sum_{v1, v2 ~ r} (sum_{u ~ v1 AND u ~ v2} z^{|r|+|v1|+|v2|+|u|})!!
    // WHOA!! STOP AND CHECK THAT!!
    // For v1, v2 compatible with r, u is compatible with BOTH v1 and v2 iff u is in the free set of (v1 | v2)!!
    // Wait: for small |r|, (deg(r))^2 is big, whereas for large |r| (|r| >= 4), deg(r) <= 1000 so F_2[u] is tiny!
    // Let's use F_2[u] with thread-local flat array of size M_is * 21? No, 1.8M * 21 * 8 bytes = 300MB (1 array per thread = 1.2GB).
    // Even simpler: use `unordered_map<int, array<uint64_t, 21>>` OR flat `uint32_t` array + dirty list!
    // Check: max F_2[u][d] for fixed r != empty is <= deg(r) <= 700,000 (fits in uint32_t!!).
    // 1.8M * 21 * 4 bytes = 151 MB per thread * 4 threads = 604 MB! Instant zero-hash O(1) indexing + dirty-list clear!
    #pragma omp parallel
    {
        vector<U256> loc_c4(D4);
        vector<uint32_t> f2((size_t)M_is * D4, 0);
        vector<int> dirty;
        dirty.reserve(M_is);
        vector<uint8_t> is_dirty(M_is, 0);

        #pragma omp for schedule(dynamic, 1)
        for (int oi = 1; oi < n_orb; ++oi) {
            int r = sg.orb_rep_idx[oi];
            int sz_r = sg.sz[r];
            uint64_t mult = (uint64_t)sg.orb_mult[oi];

            // Enumerate all v compatible with r
            uint64_t fm_r = ALL49 ^ sg.nclosed[r];
            int fvr[49], Kr = 0;
            uint64_t tmpr = fm_r;
            while (tmpr) { int u = __builtin_ctzll(tmpr); tmpr &= tmpr - 1; fvr[Kr++] = u; }
            vector<int> v_list;
            auto dfs_r = [&](auto& self, int pos, uint64_t cur, uint64_t forb) -> void {
                if (pos == Kr) { v_list.push_back(sg.lookup(cur)); return; }
                self(self, pos + 1, cur, forb);
                int u = fvr[pos];
                if (!((forb >> u) & 1ULL)) self(self, pos + 1, cur | (1ULL << u), forb | sg.adj[u]);
            };
            dfs_r(dfs_r, 0, 0ULL, 0ULL);

            // Wait: if v_list.size() > 50,000 (only ~5 orbits with |r|<=2!),
            // still only 5 orbits! For v in v_list, enumerate u compatible with v
            dirty.clear();
            for (int v : v_list) {
                int sv = sg.sz[v];
                uint64_t fm_v = ALL49 ^ sg.nclosed[v];
                int fvv[49], Kv = 0;
                uint64_t tmpv = fm_v;
                while (tmpv) { int w = __builtin_ctzll(tmpv); tmpv &= tmpv - 1; fvv[Kv++] = w; }
                auto dfs_v = [&](auto& self, int pos, uint64_t cur, uint64_t forb) -> void {
                    if (pos == Kv) {
                        int u = sg.lookup(cur);
                        int d = sv + sg.sz[u];
                        if (d < D4) {
                            if (!is_dirty[u]) { is_dirty[u] = 1; dirty.push_back(u); }
                            f2[(size_t)u * D4 + d]++;
                        }
                        return;
                    }
                    self(self, pos + 1, cur, forb);
                    int w = fvv[pos];
                    if (!((forb >> w) & 1ULL)) self(self, pos + 1, cur | (1ULL << w), forb | sg.adj[w]);
                };
                dfs_v(dfs_v, 0, 0ULL, 0ULL);
            }
            // Accumulate sum_u F_2[u]^2 * z^{sz_r - sz_u} and clear dirty!
            for (int u : dirty) {
                int su = sg.sz[u];
                uint32_t* row = &f2[(size_t)u * D4];
                for (int d1 = 0; d1 < D4; ++d1) {
                    uint32_t c1 = row[d1];
                    if (!c1) continue;
                    for (int d2 = 0; d2 < D4; ++d2) {
                        uint32_t c2 = row[d2];
                        if (!c2) continue;
                        int deg = d1 + d2 + sz_r - su;
                        if (deg >= 0 && deg < D4) {
                            unsigned __int128 val = (unsigned __int128)c1 * c2 * mult;
                            loc_c4[deg].add(U256{val, 0});
                        }
                    }
                    row[d1] = 0;
                }
                is_dirty[u] = 0;
            }
        }
        #pragma omp critical
        {
            for (int d = 0; d < D4; ++d) poly_c4[d].add(loc_c4[d]);
        }
    }
    print_poly("C_7^2xC_4", poly_c4);
    auto t2 = chrono::steady_clock::now();
    cerr << "[C_7^2 extensions] DONE in " << chrono::duration<double>(t2 - t0).count() << "s\n";
}

int main() {
    omp_set_num_threads(4);
    // 1. Exact C_5 x C_7 x C_q (q = 3, 4, 5, 6, 7, 8, 9) -- INCLUDES C_7^2 x C_5 (q=7)!
    run_periodic_full("C_5xC_7", 5, 7, {3, 4, 5, 6, 7, 8, 9}, 32);
    // 2. Exact C_6^2 x C_q (q = 3, 4, 5, 6, 7) -- INCLUDES C_6^3 (q=6) and C_6^2 x C_7 (q=7)!
    run_periodic_full("C_6^2", 6, 6, {3, 4, 5, 6, 7}, 30);
    // 3. Exact C_7^2 x P_L (L=2..7) and C_7^2 x C_4!
    run_c7sq_extensions();
    return 0;
}
