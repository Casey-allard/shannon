// n27fast.cpp -- fast exact tools for rank-9 length-27 codes over F7 (Phase83 Pod E w2).
//  * hitting_bad_pivot: reduced exact bad-word count over a in S^9\{0}, S={0,1,2,5,6}
//  * hitting_bad_full : full 7^9-1 enumeration (independent scalar/odometer)
//  * build_D          : exact signed kernel D(K) via RREF nonpivot split 13+5 MITM
//  * order_eval       : exact R_phi (and optional R2) prefix-trie statistic (n27 phi7)
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace {

const int R = 9;
const int N = 27;
const int MNP = 18;   // nonpivots
const int LN = 13;    // left nonpivot group
const int RN = 5;     // right nonpivot group
const int NS = 19683; // 3^9
const int NND = 1953124; // 5^9 - 1
const int HTB = 22;
const int HTS = 1 << HTB;
const int P7[11] = {1,7,49,343,2401,16807,117649,823543,5764801,40353607,282475249};

int8_t* gND = nullptr;      // NND x 9
uint8_t* gU = nullptr;      // NS x 9
uint8_t* gUw = nullptr;     // NS
int32_t* gHT = nullptr;     // HTS
int32_t* gNext = nullptr;   // 3^LN
int32_t* gEkey = nullptr;
uint32_t* gEpack = nullptr;
uint8_t* gEwt = nullptr;
bool gInit = false;

void init_tables() {
  if (gInit) return;
  gND = (int8_t*)malloc((size_t)NND * 9);
  const int s5[5] = {0, 1, 2, 5, 6};
  int idx = 0;
  int d[9];
  for (int t = 0; t < 1953125; ++t) {
    int z = t;
    for (int i = 0; i < 9; ++i) { d[i] = s5[z % 5]; z /= 5; }
    if (t == 0) continue;
    for (int i = 0; i < 9; ++i) gND[(size_t)idx * 9 + i] = (int8_t)d[i];
    ++idx;
  }
  gU = (uint8_t*)malloc((size_t)NS * 9);
  gUw = (uint8_t*)malloc((size_t)NS);
  const int s3[3] = {0, 1, 6};
  for (int t = 0; t < NS; ++t) {
    int z = t, w = 0;
    for (int i = 0; i < 9; ++i) {
      int v = s3[z % 3]; z /= 3;
      gU[(size_t)t * 9 + i] = (uint8_t)v;
      if (v) ++w;
    }
    gUw[t] = (uint8_t)w;
  }
  gHT = (int32_t*)malloc((size_t)HTS * sizeof(int32_t));
  gNext = (int32_t*)malloc((size_t)1594323 * sizeof(int32_t));
  gEkey = (int32_t*)malloc((size_t)1594323 * sizeof(int32_t));
  gEpack = (uint32_t*)malloc((size_t)1594323 * sizeof(uint32_t));
  gEwt = (uint8_t*)malloc((size_t)1594323);
  gInit = true;
}

struct Builder {
  const int8_t* R; // 9 x 27
  int npr[MNP];
  int ne = 0;
  int nsyn[243][9];
  int nwt[243];
  uint32_t npack[243];
  int8_t* out; int8_t* owt;
  long long cap; long long cnt;
  int overflow;
  int pow3[14];

  inline int hsh(int32_t key) const {
    uint32_t h = ((uint32_t)key * 2654435761u) >> (32 - HTB);
    return (int)h;
  }
  void insert(int32_t key, uint32_t pack, uint8_t wt) {
    int h = hsh(key);
    while (true) {
      int32_t e = gHT[h];
      if (e == -1) {
        gHT[h] = ne; gEkey[ne] = key; gEpack[ne] = pack; gEwt[ne] = wt; gNext[ne] = -1;
        ++ne; return;
      }
      if (gEkey[e] == key) {
        gNext[ne] = e; gEkey[ne] = key; gEpack[ne] = pack; gEwt[ne] = wt;
        gHT[h] = ne; ++ne; return;
      }
      h = (h + 1) & (HTS - 1);
    }
  }
  void dfsL(int idx, int syn[9], int wt, uint32_t pack) {
    if (idx == LN) {
      int32_t key = 0;
      for (int i = 0; i < 9; ++i) key += syn[i] * P7[i];
      insert(key, pack, (uint8_t)wt);
      return;
    }
    int c = npr[idx];
    dfsL(idx + 1, syn, wt, pack);
    int ns[9];
    const int8_t* col = R + c;
    for (int i = 0; i < 9; ++i) {
      int v = syn[i] + col[i * N];
      if (v >= 7) v -= 7;
      ns[i] = v;
    }
    dfsL(idx + 1, ns, wt + 1, pack + (uint32_t)pow3[idx]);
    for (int i = 0; i < 9; ++i) {
      int v = syn[i] - col[i * N];
      if (v < 0) v += 7;
      ns[i] = v;
    }
    dfsL(idx + 1, ns, wt + 1, pack + 2u * (uint32_t)pow3[idx]);
  }
  void dfsR(int idx, int syn[9], int wt, uint32_t pack) {
    if (idx == RN) {
      for (int i = 0; i < 9; ++i) nsyn[cnt][i] = syn[i];
      nwt[cnt] = wt; npack[cnt] = pack; ++cnt; return;
    }
    int c = npr[LN + idx];
    dfsR(idx + 1, syn, wt, pack);
    int ns[9];
    const int8_t* col = R + c;
    for (int i = 0; i < 9; ++i) { int v = syn[i] + col[i * N]; if (v >= 7) v -= 7; ns[i] = v; }
    dfsR(idx + 1, ns, wt + 1, pack + (uint32_t)pow3[idx]);
    for (int i = 0; i < 9; ++i) { int v = syn[i] - col[i * N]; if (v < 0) v += 7; ns[i] = v; }
    dfsR(idx + 1, ns, wt + 1, pack + 2u * (uint32_t)pow3[idx]);
  }
  long long run(const int8_t* R_, const int32_t* piv, int8_t* out_, int8_t* owt_, long long cap_) {
    R = R_; out = out_; owt = owt_; cap = cap_; cnt = 0; overflow = 0;
    int np = 0;
    for (int c = 0; c < N; ++c) {
      bool isp = false;
      for (int i = 0; i < 9; ++i) if (piv[i] == c) { isp = true; break; }
      if (!isp) npr[np++] = c;
    }
    if (np != MNP) return -2;
    pow3[0] = 1; for (int i = 1; i <= 13; ++i) pow3[i] = pow3[i - 1] * 3;
    memset(gHT, 0xFF, (size_t)HTS * sizeof(int32_t));
    ne = 0;
    int syn[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    dfsL(0, syn, 0, 0u);
    long long nr = 0;
    int zero[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    int saved_ne = ne;
    (void)saved_ne;
    // reuse cnt for right count then reset
    dfsR(0, zero, 0, 0u);
    long long nright = cnt; cnt = 0;
    for (long long rr = 0; rr < nright; ++rr) {
      int nsr[9];
      for (int i = 0; i < 9; ++i) nsr[i] = (7 - nsyn[rr][i]) % 7;
      for (int u = 0; u < NS; ++u) {
        int32_t key = 0;
        const uint8_t* urow = gU + (size_t)u * 9;
        for (int i = 0; i < 9; ++i) {
          int t = urow[i] + nsr[i];
          if (t >= 7) t -= 7;
          key += t * P7[i];
        }
        int h = hsh(key);
        while (true) {
          int32_t e = gHT[h];
          if (e == -1) break;
          if (gEkey[e] == key) {
            for (int32_t q = e; q != -1; q = gNext[q]) {
              if (cnt >= cap) { overflow = 1; break; }
              uint8_t* row = (uint8_t*)(out + cnt * N);
              memset(row, 0, N);
              uint32_t pk = gEpack[q];
              for (int idx = 0; idx < LN; ++idx) {
                int d3 = pk % 3; pk /= 3;
                if (d3) row[npr[idx]] = (d3 == 1) ? 1 : 6;
              }
              pk = npack[rr];
              for (int idx = 0; idx < RN; ++idx) {
                int d3 = pk % 3; pk /= 3;
                if (d3) row[npr[LN + idx]] = (d3 == 1) ? 1 : 6;
              }
              for (int i = 0; i < 9; ++i) row[piv[i]] = (uint8_t)((7 - (int)urow[i]) % 7);
              int w = gUw[u] + gEwt[q] + nwt[rr];
              owt[cnt] = (int8_t)w;
              ++cnt;
            }
            break;
          }
          h = (h + 1) & (HTS - 1);
        }
      }
    }
    return cnt;
  }
};

} // namespace

extern "C" {

long long n27_build_D(const int8_t* R, const int32_t* piv, int8_t* out, int8_t* owt, long long cap) {
  init_tables();
  static Builder* B = nullptr;
  if (!B) B = new Builder();
  return B->run(R, piv, out, owt, cap);
}

// Reduced exact bad count: a in S^9 \ {0}. R is RREF (pivot coords give a_i in S).
long long n27_hitting_bad_pivot(const int8_t* R) {
  init_tables();
  long long bad = 0;
  for (int t = 0; t < NND; ++t) {
    const int8_t* a = gND + (size_t)t * 9;
    bool hit = false;
    for (int c = 0; c < N; ++c) {
      int s = 0;
      for (int i = 0; i < 9; ++i) s += (int)a[i] * (int)R[i * N + c];
      s %= 7;
      if (s == 3 || s == 4) { hit = true; break; }
    }
    if (!hit) ++bad;
  }
  return bad;
}

// Full 7^9-1 enumeration; updates hit-coordinate count incrementally.
long long n27_hitting_bad_full(const int8_t* R) {
  int a[9]; int v[27];
  for (int i = 0; i < 9; ++i) a[i] = 0;
  for (int c = 0; c < 27; ++c) v[c] = 0;
  long long bad = 0;
  for (int t = 1; t < 40353607; ++t) {
    // increment base-7 odometer
    for (int p = 0; p < 9; ++p) {
      if (a[p] < 6) {
        ++a[p];
        for (int c = 0; c < 27; ++c) {
          int x = v[c] + (int)R[p * 27 + c];
          if (x >= 7) x -= 7;
          v[c] = x;
        }
        break;
      } else {
        a[p] = 0;
        for (int c = 0; c < 27; ++c) {
          int x = v[c] - 6 * (int)R[p * 27 + c];
          x %= 7; if (x < 0) x += 7;
          v[c] = x;
        }
      }
    }
    bool hit = false;
    for (int c = 0; c < 27; ++c) if (v[c] == 3 || v[c] == 4) { hit = true; break; }
    if (!hit) ++bad;
  }
  return bad;
}

static inline double phi_val(double C) {
  if (C >= 1.0 - 1e-15) return 0.0;
  if (C <= 1.0 / 7.0 + 1e-15) return std::log(7.0);
  double best = 1e300;
  for (int m = 2; m <= 7; ++m) {
    const double dm = (double)m;
    for (int k = 1; k < m; ++k) {
      const int l = m - k;
      const double V = dm * C - 1.0;
      if (V < -1e-14) continue;
      const double Vp = V > 0.0 ? V : 0.0;
      const double d = std::sqrt(Vp / ((double)k * (double)l));
      double aa0 = (1.0 - (double)k * d) / dm;
      double bb = aa0 + d;
      if (aa0 < -1e-12 || bb > 1.0 + 1e-12) continue;
      const double aa = aa0 > 0.0 ? aa0 : 0.0;
      const double b = bb < 1.0 ? bb : 1.0;
      double H = 0.0;
      if (b > 0.0) H -= (double)k * b * std::log(b);
      if (aa > 0.0) H -= (double)l * aa * std::log(aa);
      if (H < best) best = H;
    }
  }
  if (best > 1e299) return C > 0.0 ? -std::log(C) : 0.0;
  return best;
}

// Dsig: m x 27 uint8 digits in {0,1,2} (= signed digit {-1,0,+1} + 1).
// p: m doubles. order: 27 ints. Returns R_phi, optionally R2 via *r2_out.
extern "C" double order_eval(const uint8_t* Dsig, const double* p, int m, int n,
                             const int32_t* order, double target, int want_r2,
                             double* r2_out) {
  std::vector<int32_t> par(m), idx(m), cnt(3 * m + 4), pos(3 * m + 4);
  std::vector<double> mass(m + 2), newmass(m + 2), sumsq(m + 2);
  for (int i = 0; i < m; ++i) par[i] = 0;
  mass[0] = 1.0;
  int ng = 1;
  double Ephi = 0.0, Eneg = 0.0, cE = 0.0, cN = 0.0;
  for (int lev = 0; lev < n; ++lev) {
    const int col = order[lev];
    const int K = 3 * ng;
    std::memset(cnt.data(), 0, (size_t)K * sizeof(int32_t));
    for (int i = 0; i < m; ++i) cnt[par[i] * 3 + (int)Dsig[(size_t)i * n + col]]++;
    int acc = 0;
    for (int k = 0; k < K; ++k) { pos[k] = acc; acc += cnt[k]; }
    for (int i = 0; i < m; ++i) {
      const int key = par[i] * 3 + (int)Dsig[(size_t)i * n + col];
      idx[pos[key]++] = i;
    }
    for (int g = 0; g < ng; ++g) sumsq[g] = 0.0;
    int newg = 0, off = 0;
    for (int key = 0; key < K; ++key) {
      const int c = cnt[key];
      if (c == 0) continue;
      double w = 0.0;
      for (int t = 0; t < c; ++t) w += p[idx[off + t]];
      const int g = key / 3;
      sumsq[g] += w * w;
      newmass[newg] = w;
      for (int t = 0; t < c; ++t) par[idx[off + t]] = newg;
      newg++; off += c;
    }
    for (int g = 0; g < ng; ++g) {
      const double gm = mass[g];
      if (gm <= 0.0) continue;
      const double C = sumsq[g] / (gm * gm);
      double te = gm * phi_val(C);
      double ye = te - cE; double tt = Ephi + ye; cE = (tt - Ephi) - ye; Ephi = tt;
      if (want_r2 && C > 0.0) { double tn = gm * (-std::log(C)); double yn = tn - cN; double tn2 = Eneg + yn; cN = (tn2 - Eneg) - yn; Eneg = tn2; }
    }
    for (int g = 0; g < newg; ++g) mass[g] = newmass[g];
    ng = newg;
  }
  if (want_r2 && r2_out) *r2_out = (double)(Eneg - target);
  return (double)(Ephi - target);
}
}
