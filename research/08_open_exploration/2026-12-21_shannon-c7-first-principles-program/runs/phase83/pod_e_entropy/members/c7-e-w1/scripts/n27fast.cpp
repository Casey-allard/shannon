// n27fast.cpp -- Phase83 c7-e-w1 fast exact evaluators for n27 r9 codes.
//   hit_bad      : pivot-restricted exact bad-coefficient count.
//   hit_tables   : exact E[j] tables (bad + single-hit coefficient rows).
//   buildD_stats : MITM signed kernel D (13+14) + exact trie stats.
//   order_eval_signed : exact order-sensitive trie stats on a fixed D.
// D rows use digits {0,1,6} (0, +1, -1 mod 7).
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>

static const int AVAL[5] = {0, 1, 2, 5, 6};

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

// ---------------- hit_bad ----------------
struct HitBadCtx {
    const int8_t* R; int r, n, nf;
    int freecol[32];
    long long bad0;
};
static void hitbad_dfs(HitBadCtx& c, int depth, int* s) {
    if (depth == c.r) {
        for (int k = 0; k < c.nf; ++k) {
            int v = s[k];
            if (v == 3 || v == 4) return;
        }
        c.bad0++;
        return;
    }
    int ns[32];
    const int8_t* row = c.R + (size_t)depth * c.n;
    for (int a = 0; a < 5; ++a) {
        int val = AVAL[a];
        if (val == 0) {
            for (int k = 0; k < c.nf; ++k) ns[k] = s[k];
        } else {
            for (int k = 0; k < c.nf; ++k) {
                int v = s[k] + val * (int)row[c.freecol[k]];
                ns[k] = v % 7;
            }
        }
        hitbad_dfs(c, depth + 1, ns);
    }
}

extern "C" long long hit_bad(const int8_t* R, int r, int n, const int32_t* piv) {
    int ispiv[64]; for (int j = 0; j < n; ++j) ispiv[j] = 0;
    for (int i = 0; i < r; ++i) ispiv[piv[i]] = 1;
    HitBadCtx c; c.R = R; c.r = r; c.n = n; c.nf = 0; c.bad0 = 0;
    for (int j = 0; j < n; ++j) if (!ispiv[j]) c.freecol[c.nf++] = j;
    int s[32]; for (int k = 0; k < c.nf; ++k) s[k] = 0;
    hitbad_dfs(c, 0, s);
    return c.bad0 - 1;  // exclude zero coefficient vector
}

// ---------------- hit_tables ----------------
struct ETab {
    int r, n;
    std::vector<std::vector<std::array<int8_t, 16>>> A;
    std::vector<std::vector<int8_t>> cj;
    long long bad0;
};

static void etab_free_dfs(ETab& t, const int8_t* R, const int* freecol, int nf,
                          int depth, int* s, int8_t* coeff) {
    if (depth == t.r) {
        int hitk = -1, nhit = 0;
        for (int k = 0; k < nf; ++k) {
            int v = s[k];
            if (v == 3 || v == 4) { nhit++; hitk = k; if (nhit > 1) break; }
        }
        if (nhit == 0) { t.bad0++; return; }
        if (nhit == 1) {
            int j = freecol[hitk];
            std::array<int8_t, 16> row; row.fill(0);
            for (int i = 0; i < t.r; ++i) row[i] = coeff[i];
            t.A[j].push_back(row);
            t.cj[j].push_back((int8_t)s[hitk]);
        }
        return;
    }
    const int8_t* rowp = R + (size_t)depth * t.n;
    int ns[32];
    for (int a = 0; a < 5; ++a) {
        int val = AVAL[a];
        coeff[depth] = (int8_t)val;
        if (val == 0) {
            for (int k = 0; k < nf; ++k) ns[k] = s[k];
        } else {
            for (int k = 0; k < nf; ++k) {
                int v = s[k] + val * (int)rowp[freecol[k]];
                ns[k] = v % 7;
            }
        }
        etab_free_dfs(t, R, freecol, nf, depth + 1, ns, coeff);
    }
}

static void etab_piv_dfs(ETab& t, const int8_t* R, const int* freecol, int nf,
                         int pslot, int depth, int* s, int8_t* coeff) {
    if (depth == t.r) {
        for (int k = 0; k < nf; ++k) {
            int v = s[k];
            if (v == 3 || v == 4) return;
        }
        int j = (int)coeff[16]; // store target col in coeff[16]
        std::array<int8_t, 16> row; row.fill(0);
        for (int i = 0; i < t.r; ++i) row[i] = coeff[i];
        t.A[j].push_back(row);
        t.cj[j].push_back(coeff[pslot]);
        return;
    }
    const int8_t* rowp = R + (size_t)depth * t.n;
    int ns[32];
    if (depth == pslot) {
        for (int val = 3; val <= 4; ++val) {
            coeff[depth] = (int8_t)val;
            for (int k = 0; k < nf; ++k) {
                int v = s[k] + val * (int)rowp[freecol[k]];
                ns[k] = v % 7;
            }
            etab_piv_dfs(t, R, freecol, nf, pslot, depth + 1, ns, coeff);
        }
    } else {
        for (int a = 0; a < 5; ++a) {
            int val = AVAL[a];
            coeff[depth] = (int8_t)val;
            if (val == 0) {
                for (int k = 0; k < nf; ++k) ns[k] = s[k];
            } else {
                for (int k = 0; k < nf; ++k) {
                    int v = s[k] + val * (int)rowp[freecol[k]];
                    ns[k] = v % 7;
                }
            }
            etab_piv_dfs(t, R, freecol, nf, pslot, depth + 1, ns, coeff);
        }
    }
}

// Returns bad count (>=0) on success, -1 if any column exceeds maxrows,
// -2 on other error. counts has length n+1 (offsets); Aout row-major r bytes,
// cjout 1 byte per row.
extern "C" long long hit_tables(const int8_t* R, int r, int n, const int32_t* piv,
                                int8_t* Aout, int8_t* cjout, int64_t* counts,
                                int64_t maxrows) {
    ETab t; t.r = r; t.n = n; t.A.resize(n); t.cj.resize(n); t.bad0 = 0;
    int ispiv[64]; for (int j = 0; j < n; ++j) ispiv[j] = 0;
    for (int i = 0; i < r; ++i) ispiv[piv[i]] = 1;
    int freecol[32], nf = 0;
    for (int j = 0; j < n; ++j) if (!ispiv[j]) freecol[nf++] = j;
    int s[32]; int8_t coeff[32]; std::memset(coeff, 0, sizeof(coeff));
    for (int k = 0; k < nf; ++k) s[k] = 0;
    etab_free_dfs(t, R, freecol, nf, 0, s, coeff);
    long long bad = t.bad0 - 1;
    for (int i = 0; i < r; ++i) {
        int j = piv[i];
        coeff[16] = (int8_t)j;
        for (int k = 0; k < nf; ++k) s[k] = 0;
        etab_piv_dfs(t, R, freecol, nf, i, 0, s, coeff);
    }
    int overflow = 0;
    int64_t off = 0;
    for (int j = 0; j < n; ++j) {
        counts[j] = off;
        if ((int64_t)t.A[j].size() > maxrows) overflow = 1;
        off += (int64_t)t.A[j].size();
    }
    counts[n] = off;
    if (overflow) return -1;
    if (Aout) {
        for (int j = 0; j < n; ++j) {
            int64_t m = (int64_t)t.A[j].size();
            int64_t st = counts[j];
            for (int64_t q = 0; q < m; ++q) {
                std::memcpy(Aout + (st + q) * r, t.A[j][q].data(), r);
                cjout[st + q] = t.cj[j][q];
            }
        }
    }
    return bad;
}

// ---------------- order-sensitive trie stats ----------------
// D: m x n int8 digits in {0,1,6}. p: m doubles. target given.
// returns Ephi - target; optionally R2=Eneg-target and RJ=-sum ln(EC)-target.
extern "C" double order_eval_signed(const int8_t* D, const double* p, int m, int n,
                                    const int32_t* order, double target, int want_r2,
                                    double* r2_out, double* rj_out, double* ec_out) {
    static thread_local std::vector<int32_t> par, nxt, idx, cnt, pos;
    static thread_local std::vector<double> mass, newmass, sumsq;
    par.resize(m); nxt.resize(m); idx.resize(m);
    cnt.resize(3 * m + 8); pos.resize(3 * m + 8);
    mass.resize(m + 2); newmass.resize(m + 2); sumsq.resize(m + 2);
    for (int i = 0; i < m; ++i) par[i] = 0;
    mass[0] = 1.0;
    int ng = 1;
    double Ephi = 0.0, Eneg = 0.0, sumlinEC = 0.0;
    for (int lev = 0; lev < n; ++lev) {
        const int col = order[lev];
        const int K = 3 * ng;
        std::memset(cnt.data(), 0, (size_t)K * sizeof(int32_t));
        for (int i = 0; i < m; ++i) {
            int8_t dv = D[(size_t)i * n + col];
            int dig = (dv == 0) ? 1 : ((dv == 1) ? 2 : 0);
            int key = par[i] * 3 + dig;
            cnt[key]++;
        }
        int acc = 0;
        for (int k = 0; k < K; ++k) { pos[k] = acc; acc += cnt[k]; }
        for (int i = 0; i < m; ++i) {
            int8_t dv = D[(size_t)i * n + col];
            int dig = (dv == 0) ? 1 : ((dv == 1) ? 2 : 0);
            int key = par[i] * 3 + dig;
            idx[pos[key]++] = i;
        }
        for (int g = 0; g < ng; ++g) sumsq[g] = 0.0;
        int nc = 0;
        int r = 0;
        while (r < m) {
            int i0 = idx[r];
            int8_t dv0 = D[(size_t)i0 * n + col];
            int dig0 = (dv0 == 0) ? 1 : ((dv0 == 1) ? 2 : 0);
            int key = par[i0] * 3 + dig0;
            double cw = 0.0, ccomp = 0.0;
            int e = r;
            while (e < m) {
                int i = idx[e];
                int8_t dv = D[(size_t)i * n + col];
                int dig = (dv == 0) ? 1 : ((dv == 1) ? 2 : 0);
                int key2 = par[i] * 3 + dig;
                if (key2 != key) break;
                double yy = p[i] - ccomp;
                double tt = cw + yy;
                ccomp = (tt - cw) - yy;
                cw = tt;
                nxt[i] = nc;
                ++e;
            }
            newmass[nc] = cw;
            int pa = key / 3;
            sumsq[pa] += cw * cw;
            ++nc;
            r = e;
        }
        double EC = 0.0, ecomp = 0.0, ncomp = 0.0, ccomp2 = 0.0;
        for (int g = 0; g < ng; ++g) {
            double gm = mass[g];
            if (gm <= 0.0) continue;
            double C = sumsq[g] / (gm * gm);
            double ve = gm * phi_val(C);
            { double yy = ve - ecomp; double tt = Ephi + yy; ecomp = (tt - Ephi) - yy; Ephi = tt; }
            if (want_r2) {
                double vn = gm * (-std::log(C));
                { double yy = vn - ncomp; double tt = Eneg + yy; ncomp = (tt - Eneg) - yy; Eneg = tt; }
                double vc = gm * C;
                { double yy = vc - ccomp2; double tt = EC + yy; ccomp2 = (tt - EC) - yy; EC = tt; }
            }
        }
        if (want_r2) {
            if (ec_out) ec_out[lev] = EC;
            sumlinEC += std::log(EC);
        }
        par.swap(nxt);
        mass.swap(newmass);
        ng = nc;
    }
    if (r2_out) *r2_out = Eneg - target;
    if (rj_out) *rj_out = -sumlinEC - target;
    return Ephi - target;
}

// ---------------- MITM signed kernel ----------------
struct KV { uint32_t key; uint32_t idx; };

struct MitmCtx {
    const int8_t* K; int r, n, k, off; uint32_t pw[16]; std::vector<KV>* out;
    int s[16];
};
static void enum_half2(MitmCtx& c, int depth, uint32_t idx, const int* ps) {
    if (depth == c.k) {
        uint64_t key = 0;
        for (int i = 0; i < c.r; ++i) key += (uint64_t)ps[i] * c.pw[i];
        c.out->push_back(KV{(uint32_t)key, idx});
        return;
    }
    int col = c.off + depth;
    int ns[16];
    // digit 0
    // ps unchanged
    enum_half2(c, depth + 1, idx * 3 + 0, ps);
    // digit +1
    for (int i = 0; i < c.r; ++i) ns[i] = (ps[i] + (int)c.K[i * c.n + col]) % 7;
    enum_half2(c, depth + 1, idx * 3 + 1, ns);
    // digit -1 (value 6)
    for (int i = 0; i < c.r; ++i) ns[i] = (ps[i] + 6 * (int)c.K[i * c.n + col]) % 7;
    enum_half2(c, depth + 1, idx * 3 + 2, ns);
}

static void radix_sort_kv(std::vector<KV>& a, std::vector<KV>& tmp) {
    size_t n = a.size();
    tmp.resize(n);
    for (int shift = 0; shift <= 18; shift += 9) {
        size_t cnt[512]; std::memset(cnt, 0, sizeof(cnt));
        for (size_t i = 0; i < n; ++i) cnt[(a[i].key >> shift) & 511u]++;
        size_t pos[512]; size_t acc = 0;
        for (int b = 0; b < 512; ++b) { pos[b] = acc; acc += cnt[b]; }
        for (size_t i = 0; i < n; ++i) tmp[pos[(a[i].key >> shift) & 511u]++] = a[i];
        a.swap(tmp);
    }
}

static void decode_idx(uint32_t idx, int k, int8_t* out) {
    for (int j = k - 1; j >= 0; --j) {
        uint32_t d = idx % 3; idx /= 3;
        out[j] = (d == 0) ? 0 : ((d == 1) ? 1 : 6);
    }
}

// Build D (split 13+14) and compute identity-order stats.
// stats_out: [R_phi, R2, R_J, R_full, E_a, target, C_full, Z, m, 0]
// Returns 0 on success; -1 if m > maxm (m_out set); -2 enumeration error.
extern "C" int buildD_stats(const int8_t* K, int r, int n, int8_t* Dout,
                            int64_t maxm, int64_t* m_out, double* stats_out,
                            double* seconds_out) {
    int nL = (n - 1) / 2, nR = n - nL;
    MitmCtx cL; cL.K = K; cL.r = r; cL.n = n; cL.k = nL; cL.off = 0;
    for (int i = 0; i < r; ++i) cL.pw[i] = (uint32_t)std::pow(7.0, r - 1 - i);
    std::vector<KV> L; L.reserve((size_t)std::pow(3.0, nL));
    cL.out = &L;
    int zero[16]; for (int i = 0; i < r; ++i) zero[i] = 0;
    enum_half2(cL, 0, 0, zero);
    MitmCtx cR; cR.K = K; cR.r = r; cR.n = n; cR.k = nR; cR.off = nL;
    for (int i = 0; i < r; ++i) cR.pw[i] = (uint32_t)std::pow(7.0, r - 1 - i);
    std::vector<KV> Rv; Rv.reserve((size_t)std::pow(3.0, nR));
    cR.out = &Rv;
    enum_half2(cR, 0, 0, zero);
    // right keys must be negated: rebuild keys from stored key = sR -> -sR mod7
    // We instead enumerated right with +s; convert key by digit-wise negation.
    {
        uint32_t pw[16];
        for (int i = 0; i < r; ++i) pw[i] = (uint32_t)std::pow(7.0, r - 1 - i);
        for (size_t t = 0; t < Rv.size(); ++t) {
            uint32_t kk = Rv[t].key;
            uint32_t nk = 0;
            for (int i = 0; i < r; ++i) {
                uint32_t p = pw[i];
                uint32_t d = (kk / p) % 7;
                uint32_t nd = (7 - d) % 7;
                nk += nd * p;
            }
            Rv[t].key = nk;
        }
    }
    std::vector<KV> tmpL, tmpR;
    radix_sort_kv(L, tmpL);
    radix_sort_kv(Rv, tmpR);
    size_t i = 0, j = 0;
    long long m = 0;
    std::vector<int8_t> D;
    D.reserve((size_t)200000 * n);
    int8_t rowbuf[64];
    while (i < L.size() && j < Rv.size()) {
        uint32_t kl = L[i].key, kr = Rv[j].key;
        if (kl < kr) { ++i; continue; }
        if (kl > kr) { ++j; continue; }
        size_t i2 = i + 1; while (i2 < L.size() && L[i2].key == kl) ++i2;
        size_t j2 = j + 1; while (j2 < Rv.size() && Rv[j2].key == kr) ++j2;
        for (size_t a = i; a < i2; ++a) {
            decode_idx(L[a].idx, nL, rowbuf);
            for (size_t b = j; b < j2; ++b) {
                decode_idx(Rv[b].idx, nR, rowbuf + nL);
                m++;
                if (m > maxm) { *m_out = m; return -1; }
                D.insert(D.end(), rowbuf, rowbuf + n);
            }
        }
        i = i2; j = j2;
    }
    *m_out = m;
    int M = (int)m;
    double u = 1.0 / (2.0 * std::cos(M_PI / 7.0));
    double ln1u = std::log(1.0 / u);
    std::vector<double> p(M);
    std::vector<int> wt(M);
    double Z = 0.0, zc = 0.0;
    for (int q = 0; q < M; ++q) {
        int w = 0;
        for (int c = 0; c < n; ++c) if (D[(size_t)q * n + c] != 0) w++;
        wt[q] = w;
        p[q] = std::pow(u, (double)w);
        double yy = p[q] - zc; double tt = Z + yy; zc = (tt - Z) - yy; Z = tt;
    }
    double Ea = 0.0, eac = 0.0;
    for (int q = 0; q < M; ++q) {
        p[q] /= Z;
        double yy = p[q] * wt[q] - eac; double tt = Ea + yy; eac = (tt - Ea) - yy; Ea = tt;
    }
    double target = Ea * ln1u;
    double Cfull = 0.0, cfc = 0.0;
    for (int q = 0; q < M; ++q) {
        double vv = p[q] * p[q];
        double yy = vv - cfc; double tt = Cfull + yy; cfc = (tt - Cfull) - yy; Cfull = tt;
    }
    std::vector<int32_t> order(n);
    for (int c = 0; c < n; ++c) order[c] = c;
    double r2 = 0.0, rj = 0.0;
    double rphi = order_eval_signed(D.data(), p.data(), M, n, order.data(), target,
                                    1, &r2, &rj, nullptr);
    stats_out[0] = rphi;
    stats_out[1] = r2;
    stats_out[2] = rj;
    stats_out[3] = -std::log(Cfull) - target;
    stats_out[4] = Ea;
    stats_out[5] = target;
    stats_out[6] = Cfull;
    stats_out[7] = Z;
    stats_out[8] = (double)M;
    if (Dout) {
        std::memcpy(Dout, D.data(), (size_t)M * n);
    }
    return 0;
}
