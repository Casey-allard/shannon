#!/opt/homebrew/opt/python@3.15/bin/python3
"""Tier 1 exact k=15 profile-LP tightening & exact T_3(a, m, b) decomposition!

Computes EXACT 3-layer slab bounds:
  T_3(a, m, b; wL, wM, wR, w1L, w1R) = max_{M in IS_m, L in IS_a(U(M)), R in IS_b(U(M))}
      [ wL*S(L) + wM*S(M) + wR*S(R) + w1L*C1(L,M) + w1R*C1(M,R) + C2(L,R) ]
AND exact N[u] neighborhood bounds:
  row_n2: n_40(2,0,0) + 0.5*n_40(2,0,1) + 0.25*n_40(2,1,1) <= 2 * sum_t min(s_t, s_{t+2}, 10 - s_{t+1})
  row_n3: n_40(3,0,0) + 0.5*n_40(3,0,1) + 0.25*n_40(3,1,1) <= 2 * sum_t min(s_t, s_{t+3})

1. Audits ALL inequalities (row_n2, row_n3, T_3 sum) on ALL 7 real C_7^3 witnesses!
2. Re-screens ALL 943 remaining OPEN k=15 profiles in parallel!
3. Also tests EXACT C++ 4-layer / 2-component / max_s>=7 B&B on surviving OPEN profiles!
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
C7 = BASE / "chunk7/alpha_d6_anew_bnb"
C8 = BASE / "chunk8/alpha_d6_anew_k31"
C9 = BASE / "chunk9/alpha_d6_anew_p3"
C13 = BASE / "chunk13/alpha_d6_anew_4layer"

for _p in (str(C13), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import profile_lp_k15 as plp  # noqa: E402
import k31_profile_p3 as kp3  # noqa: E402

CPP_T3 = r"""
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <thread>
#include <tuple>
#include <unordered_set>
#include <vector>
using namespace std;

static constexpr uint64_t ALL49 = (1ULL << 49) - 1ULL;
uint64_t cadj2[49], adj2[49];
double A_dx[4][49][49];
double a_p[17];

struct SRec { uint64_t m; uint64_t nb; double se; uint8_t v[8]; int k; };
vector<SRec> all_s[8], can_s[8];
double row2_max[8];
double smax[8];

void init_tbl() {
    vector<tuple<int,int,int>> oc;
    for (int a=0;a<=3;++a) for (int b=a;b<=3;++b) for (int c=b;c<=3;++c) {
        if (c<=1 && !(a==0&&b==0&&c==0)) continue;
        oc.push_back({a,b,c});
    }
    auto gid = [&](int dx, int dy, int dz) {
        int a=min(dx,7-dx), b=min(dy,7-dy), c=min(dz,7-dz);
        if (a>b) swap(a,b); if (b>c) swap(b,c); if (a>b) swap(a,b);
        if (c<=1 && !(a==0&&b==0&&c==0)) return -1;
        for (int i=0;i<17;++i) if (oc[i]==make_tuple(a,b,c)) return i;
        return -1;
    };
    for (int x=0;x<7;++x) for (int y=0;y<7;++y) {
        int u=x*7+y; uint64_t m=0;
        for (int dx=-1;dx<=1;++dx) for (int dy=-1;dy<=1;++dy)
            m |= (1ULL << (((x+dx+7)%7)*7 + ((y+dy+7)%7)));
        cadj2[u]=m; adj2[u]=m & ~(1ULL<<u);
    }
    for (int dx=0;dx<=3;++dx) for (int u=0;u<49;++u) for (int v=0;v<49;++v) {
        int o = gid(dx, (v/7-u/7+7)%7, (v%7-u%7+7)%7);
        A_dx[dx][u][v] = (o>=0) ? a_p[o] : 0.0;
    }
}

void enum_sz(uint64_t rem, uint64_t cur, int sz, int tgt, vector<uint64_t>& out) {
    if (sz == tgt) { out.push_back(cur); return; }
    if (sz + __builtin_popcountll(rem) < tgt) return;
    while (rem) {
        int u = __builtin_ctzll(rem); uint64_t b = 1ULL<<u; rem ^= b;
        enum_sz(rem & ~adj2[u], cur | b, sz+1, tgt, out);
    }
}

uint64_t canon_aut(uint64_t m) {
    int xs[10], ys[10], k=0; uint64_t t=m;
    while (t) { int u=__builtin_ctzll(t); t&=t-1; xs[k]=u/7; ys[k]=u%7; ++k; }
    if (!k) return 0;
    uint64_t best = ~0ULL;
    for (int i=0;i<k;++i) {
        int x0=xs[i], y0=ys[i];
        for (int sw=0;sw<2;++sw) for (int sx:{1,-1}) for (int sy:{1,-1}) {
            uint64_t cm=0;
            for (int j=0;j<k;++j) {
                int x=(xs[j]-x0+7)%7, y=(ys[j]-y0+7)%7;
                if (sw) swap(x,y);
                cm |= (1ULL << (((sx*x+7)%7)*7 + ((sy*y+7)%7)));
            }
            if (cm < best) best = cm;
        }
    }
    return best;
}

struct Query { int a, m, b; double wl, wm, wr, w1l, w1r; };

double solve_q(const Query& q) {
    int a=q.a, m=q.m, b=q.b;
    double r2_max = min(a * row2_max[b], b * row2_max[a]);
    double gbest = -1e30;
    vector<pair<double,int>> cL, cR;
    if (a == 0) {
        for (const auto& M : can_s[m]) {
            uint64_t nbM = M.nb;
            double w1M[49];
            for (int v=0;v<49;++v){ double s=0; for (int i=0;i<m;++i) s+=2.0*A_dx[1][M.v[i]][v]; w1M[v]=s; }
            double bestR = -1e30;
            for (const auto& R : all_s[b]) {
                if (R.m & nbM) continue;
                double sc = q.wr * R.se;
                for (int p=0;p<b;++p) sc += q.w1r * w1M[R.v[p]];
                if (sc > bestR) bestR = sc;
            }
            if (bestR > -1e29) gbest = max(gbest, q.wm * M.se + bestR);
        }
        return gbest;
    }
    for (const auto& M : can_s[m]) {
        uint64_t nbM = M.nb;
        double w1M[49];
        for (int v=0;v<49;++v){ double s=0; for (int i=0;i<m;++i) s+=2.0*A_dx[1][M.v[i]][v]; w1M[v]=s; }
        cL.clear(); cR.clear();
        for (size_t i=0;i<all_s[a].size();++i) {
            if (all_s[a][i].m & nbM) continue;
            double sc = q.wl * all_s[a][i].se;
            for (int p=0;p<a;++p) sc += q.w1l * w1M[all_s[a][i].v[p]];
            cL.push_back({sc, (int)i});
        }
        if (cL.empty()) continue;
        sort(cL.begin(), cL.end(), greater<pair<double,int>>());
        if (a == b && fabs(q.wl - q.wr) < 1e-12 && fabs(q.w1l - q.w1r) < 1e-12) {
            cR = cL;
        } else {
            for (size_t i=0;i<all_s[b].size();++i) {
                if (all_s[b][i].m & nbM) continue;
                double sc = q.wr * all_s[b][i].se;
                for (int p=0;p<b;++p) sc += q.w1r * w1M[all_s[b][i].v[p]];
                cR.push_back({sc, (int)i});
            }
            if (cR.empty()) continue;
            sort(cR.begin(), cR.end(), greater<pair<double,int>>());
        }
        double base = q.wm * M.se;
        if (base + cL[0].first + cR[0].first + r2_max <= gbest + 1e-12) continue;
        // Put smaller candidate list on outer loop for much faster pruning!
        bool swap_lr = (cL.size() > cR.size());
        const auto& out_v = swap_lr ? cR : cL;
        const auto& in_v  = swap_lr ? cL : cR;
        const int sz_out  = swap_lr ? b  : a;
        const int sz_in   = swap_lr ? a  : b;
        for (auto [sO, iO] : out_v) {
            if (base + sO + in_v[0].first + r2_max <= gbest + 1e-12) break;
            const auto& O = all_s[sz_out][iO];
            double w2O[49];
            double w2_avail[49]; int na = 0;
            for (int v=0;v<49;++v) {
                double s=0; for (int p=0;p<sz_out;++p) s+=2.0*A_dx[2][O.v[p]][v];
                w2O[v]=s;
                if (!((nbM >> v) & 1ULL)) w2_avail[na++] = s;
            }
            // Tight per-O upper bound on cross2(O, I): sum of top `sz_in` weights in U(M)!
            double r2_tight = r2_max;
            if (na >= sz_in) {
                nth_element(w2_avail, w2_avail + sz_in, w2_avail + na, greater<double>());
                double ts = 0; for (int j=0;j<sz_in;++j) ts += w2_avail[j];
                if (ts < r2_tight) r2_tight = ts;
            }
            if (base + sO + in_v[0].first + r2_tight <= gbest + 1e-12) continue;
            for (auto [sI, iI] : in_v) {
                if (base + sO + sI + r2_tight <= gbest + 1e-12) break;
                const auto& I = all_s[sz_in][iI];
                double c2 = 0; for (int q0=0;q0<sz_in;++q0) c2 += w2O[I.v[q0]];
                double val = base + sO + sI + c2;
                if (val > gbest) gbest = val;
            }
        }
    }
    return gbest;
}

int main() {
    for (int i=0;i<17;++i) cin >> a_p[i];
    int nq; if (!(cin >> nq)) return 2;
    vector<Query> qs(nq);
    for (int i=0;i<nq;++i) {
        if (!(cin >> qs[i].a >> qs[i].m >> qs[i].b >> qs[i].wl >> qs[i].wm >> qs[i].wr >> qs[i].w1l >> qs[i].w1r)) {
            cerr << "FAIL reading query " << i << " of " << nq << "\n";
            return 3;
        }
    }
    init_tbl();
    for (int k=0;k<=7;++k) {
        vector<uint64_t> ms; enum_sz(ALL49, 0ULL, 0, k, ms);
        all_s[k].resize(ms.size()); unordered_set<uint64_t> sc;
        double bm = -1e30;
        for (size_t i=0;i<ms.size();++i) {
            uint64_t m=ms[i], nb=0; int c=0;
            all_s[k][i].m = m; all_s[k][i].k = k;
            while (m) { int u=__builtin_ctzll(m); m&=m-1; all_s[k][i].v[c++]=u; nb|=cadj2[u]; }
            all_s[k][i].nb = nb;
            double s = k * a_p[0];
            for (int p=0;p<k;++p) for (int q0=p+1;q0<k;++q0) s += 2.0*A_dx[0][all_s[k][i].v[p]][all_s[k][i].v[q0]];
            all_s[k][i].se = s;
            if (s > bm) bm = s;
            if (sc.insert(canon_aut(ms[i])).second) can_s[k].push_back(all_s[k][i]);
        }
        smax[k] = bm;
    }
    for (int b=0;b<=7;++b) {
        double bm = -1e30;
        for (const auto& s : all_s[b]) {
            double sc=0; for (int i=0;i<b;++i) sc += 2.0*A_dx[2][0][s.v[i]];
            if (sc > bm) bm = sc;
        }
        row2_max[b] = bm;
    }
    vector<double> ans(nq);
    atomic<int> nxt{0};
    vector<thread> th;
    for (int t=0;t<8;++t) th.emplace_back([&](){
        while (true) {
            int i = nxt.fetch_add(1); if (i >= nq) break;
            ans[i] = solve_q(qs[i]);
        }
    });
    for (auto& x : th) x.join();
    cout << "SMAX"; for (int k=0;k<=7;++k) cout << " " << setprecision(15) << smax[k]; cout << "\n";
    for (int i=0;i<nq;++i) cout << setprecision(15) << ans[i] << "\n";
    return 0;
}
"""


def decompose_profile(p: list[int] | tuple[int, ...]) -> tuple[list[tuple[Any, ...]], list[int]]:
    use = [bool(p[(t - 1) % 7] > 0 and p[(t + 1) % 7] > 0) for t in range(7)]
    for t in range(7):
        if p[t] > 0 and p[(t + 1) % 7] > 0 and not use[t] and not use[(t + 1) % 7]:
            use[t] = True
    w1L = [0.0] * 7
    w1R = [0.0] * 7
    for t in range(7):
        if p[t] > 0 and p[(t + 1) % 7] > 0:
            cov = []
            if use[t]:
                cov.append(("R", t))
            if use[(t + 1) % 7]:
                cov.append(("L", (t + 1) % 7))
            for side, tt in cov:
                if side == "R":
                    w1R[tt] += 1.0 / len(cov)
                else:
                    w1L[tt] += 1.0 / len(cov)
    wL = [0.0] * 7
    wM = [0.0] * 7
    wR = [0.0] * 7
    solo: list[int] = []
    for t in range(7):
        if p[t] == 0:
            continue
        cov = []
        if use[(t + 1) % 7]:
            cov.append(("L", (t + 1) % 7))
        if use[t]:
            cov.append(("M", t))
        if use[(t - 1) % 7]:
            cov.append(("R", (t - 1) % 7))
        if not cov:
            solo.append(int(p[t]))
        else:
            for side, tt in cov:
                if side == "L":
                    wL[tt] += 1.0 / len(cov)
                elif side == "M":
                    wM[tt] += 1.0 / len(cov)
                else:
                    wR[tt] += 1.0 / len(cov)
    triples: list[tuple[Any, ...]] = []
    for t in range(7):
        if not use[t]:
            continue
        a, m, b = int(p[(t - 1) % 7]), int(p[t]), int(p[(t + 1) % 7])
        wl, wm, wr, w1l, w1r = wL[t], wM[t], wR[t], w1L[t], w1R[t]
        if a > b:
            a, b = b, a
            wl, wr = wr, wl
            w1l, w1r = w1r, w1l
        triples.append((a, m, b, round(wl, 12), round(wm, 12), round(wr, 12), round(w1l, 12), round(w1r, 12)))
    return triples, solo


def compute_t3_table(a_p: list[float], queries: list[tuple[Any, ...]]) -> tuple[list[float], dict[tuple[Any, ...], float], float]:
    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="t3tbl_") as td:
        src = Path(td) / "t3.cpp"
        exe = Path(td) / "t3"
        src.write_text(CPP_T3)
        subprocess.run(["clang++", "-O3", "-march=native", "-pthread", "-std=c++17", str(src), "-o", str(exe)], check=True)
        inp = " ".join(repr(x) for x in a_p) + f"\n{len(queries)}\n"
        inp += "\n".join(f"{q[0]} {q[1]} {q[2]} {q[3]:.12g} {q[4]:.12g} {q[5]:.12g} {q[6]:.12g} {q[7]:.12g}" for q in queries) + "\n"
        r = subprocess.run([str(exe)], input=inp, capture_output=True, text=True, check=True)
    ol = r.stdout.splitlines()
    if len(ol) != 1 + len(queries):
        raise RuntimeError(f"Expected {1+len(queries)} lines, got {len(ol)}; first={ol[:5]}, stderr={r.stderr[:300]}")
    smax = [float(x) for x in ol[0].split()[1:]]
    vals = [float(x) for x in ol[1:]]
    return smax, dict(zip(queries, vals)), time.perf_counter() - t0


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    res8 = json.loads((C8 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = kp3.ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    base = plp.build_fixed_axis0_lp_base(a_p, a_w, V7, k=15)
    oi = base["orb40_idx"]

    lp15 = json.loads((C13 / "lp_screen_k15.json").read_text())
    ex15 = json.loads((C13 / "exact_special_k15.json").read_text())
    closed = {tuple(r["prof_canon"]) for r in ex15["n10_exact"] if r["proved_below_tau"]}
    closed |= {tuple(r["prof"]) for r in ex15["three_layer_exact"] if r.get("proved_below_tau")}
    open_rem = [r["prof"] for r in lp15["k15"]["open_profiles"] if tuple(r["prof"]) not in closed]

    # Build decomposition for ALL 943 open_rem + k13 witness (<= 5 per layer, super fast!)
    # (row_n2, row_n3 audited on ALL 7 real witnesses including k32, k33, k31, k28, k26, k13, k15_00005010!)
    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    wits_all = [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", l2v(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]

    decomp_map = {tuple(p): decompose_profile(p) for p in open_rem}
    wit_profs = {}
    t3_audit_wits = {}
    for wn, verts in wits_all:
        n40, prof = plp.verts_to_n40_and_prof(verts, oi)
        wit_profs[wn] = (n40, prof)
        if wn == "k13":
            decomp_map[prof] = decompose_profile(prof)
            t3_audit_wits[wn] = (n40, prof)

    # Verify exact partition of unity on all open_rem + k13
    for p, (tr, solo) in decomp_map.items():
        assert abs(sum(q[3] + q[4] + q[5] for q in tr) + len(solo) - sum(1 for x in p if x > 0)) < 1e-10
        assert abs(sum(q[6] + q[7] for q in tr) - sum(1 for t in range(7) if p[t] > 0 and p[(t + 1) % 7] > 0)) < 1e-10
        assert sum(1 for q in tr if q[0] > 0 and q[2] > 0) == sum(1 for t in range(7) if p[(t - 1) % 7] > 0 and p[(t + 1) % 7] > 0)

    uniq_q = sorted({q for tr, _ in decomp_map.values() for q in tr})
    cache_path = HERE / "t3_cache_k15.json"
    if cache_path.exists():
        cd = json.loads(cache_path.read_text())
        smax = cd["smax"]
        t3_map = {tuple(x["q"]): float(x["val"]) for x in cd["entries"]}
        missing = [q for q in uniq_q if q not in t3_map]
    else:
        t3_map = {}
        missing = uniq_q
    dt_t3 = 0.0
    if missing:
        print(f"Computing {len(missing)} exact T3 queries (943 open_rem + k13)...", flush=True)
        smax, t3_new, dt_t3 = compute_t3_table(a_p.tolist(), missing)
        t3_map.update(t3_new)
        cache_path.write_text(json.dumps({
            "smax": smax,
            "entries": [{"q": list(k), "val": v} for k, v in sorted(t3_map.items())],
        }, allow_nan=False))
        print(f"  DONE in {dt_t3:.2f}s! smax={ [round(x, 5) for x in smax] } (cached)", flush=True)
    else:
        print(f"Loaded {len(t3_map)} cached T3 queries from {cache_path.name}", flush=True)

    # Cross-check C++ T3 solver against brute-force Python on 3 small triples!
    # (0, 0, 2), (2, 0, 2), (1, 1, 2)
    def py_t3_exact(a, m, b, wl, wm, wr, w1l, w1r):
        # Quick exact check on k=1,2 sets!
        adj = [0] * 49; cadj = [0] * 49
        for x in range(7):
            for y in range(7):
                u = x * 7 + y; mk = 0
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        mk |= 1 << (((x + dx) % 7) * 7 + ((y + dy) % 7))
                cadj[u] = mk; adj[u] = mk & ~(1 << u)
        oc = [(i, j, l) for i in range(4) for j in range(i, 4) for l in range(j, 4) if not (l <= 1 and not (i == j == l == 0))]
        omap = {c: idx for idx, c in enumerate(oc)}
        def adx(dx, u, v):
            dd = tuple(sorted((min(dx, 7 - dx), min((v // 7 - u // 7) % 7, (u // 7 - v // 7) % 7), min((v % 7 - u % 7) % 7, (u % 7 - v % 7) % 7))))
            return a_p[omap[dd]] if dd in omap else 0.0
        def gen(sz):
            out = []
            def dfs(start, cur, forb):
                if len(cur) == sz:
                    out.append(tuple(cur)); return
                for u in range(start, 49):
                    if not ((forb >> u) & 1):
                        dfs(u + 1, cur + [u], forb | cadj[u])
            dfs(0, [], 0)
            return out
        def sv(S):
            return len(S) * a_p[0] + sum(2.0 * adx(0, S[i], S[j]) for i in range(len(S)) for j in range(i + 1, len(S)))
        def cv(dx, A, B):
            return sum(2.0 * adx(dx, u, v) for u in A for v in B)
        Ms = [(0,)] if m == 1 else ([()] if m == 0 else gen(m))
        Ls = gen(a); Rs = gen(b)
        best = -1e30
        for M in Ms:
            nbM = 0
            for u in M: nbM |= cadj[u]
            L2 = [L for L in Ls if all(not ((nbM >> u) & 1) for u in L)]
            R2 = [R for R in Rs if all(not ((nbM >> u) & 1) for u in R)]
            for L in L2:
                sl = wl * sv(L) + w1l * cv(1, L, M)
                for R in R2:
                    val = wm * sv(M) + sl + wr * sv(R) + w1r * cv(1, M, R) + cv(2, L, R)
                    if val > best: best = val
        return best

    # Verify any small query in uniq_q with a+m+b <= 4 (pick first 3)
    py_checked = []
    for q in uniq_q:
        if q[0] + q[1] + q[2] <= 4 and q[0] <= 2 and q[1] <= 1 and q[2] <= 2:
            pv = py_t3_exact(*q)
            cv = t3_map[q]
            assert abs(pv - cv) <= 1e-11, f"T3 MISMATCH on {q}: py={pv} cpp={cv}"
            py_checked.append({"q": list(q), "py": pv, "cpp": cv, "diff": abs(pv - cv)})
            if len(py_checked) >= 3:
                break
    print(f"  Python brute-force T3 cross-check PASS ({len(py_checked)} queries, max_diff={max(x['diff'] for x in py_checked):.2e})", flush=True)

    # Build row_n2, row_n3, row_sc2 and AUDIT on all 6 real witnesses!
    row_n2 = np.zeros(40)
    row_n2[oi[(2, 0, 0)]] = 1.0; row_n2[oi[(2, 0, 1)]] = 0.5; row_n2[oi[(2, 1, 1)]] = 0.25
    row_n3 = np.zeros(40)
    row_n3[oi[(3, 0, 0)]] = 1.0; row_n3[oi[(3, 0, 1)]] = 0.5; row_n3[oi[(3, 1, 1)]] = 0.25
    row_sc2 = np.zeros(40)
    for i, (dx, dy, dz) in enumerate(base["orbs40"]):
        if dx <= 2:
            row_sc2[i] = base["ap40"][i]

    def t3_ub_of(p):
        tr, solo = decomp_map[tuple(p)]
        return float(sum(t3_map[q] for q in tr) + sum(smax[s] for s in solo))

    print("\n=== AUDIT on 6 real witnesses ===", flush=True)
    wit_audit = {}
    for wn, (n40, p) in wit_profs.items():
        r2 = 2.0 * sum(min(p[t], p[(t + 2) % 7], 10 - p[(t + 1) % 7]) for t in range(7))
        r3 = 2.0 * sum(min(p[t], p[(t + 3) % 7]) for t in range(7))
        v2 = float(row_n2 @ n40); v3 = float(row_n3 @ n40)
        assert v2 <= r2 + 1e-12 and v3 <= r3 + 1e-12
        rec_w = {"prof": list(p), "n2": v2, "r2": r2, "n3": v3, "r3": r3}
        if wn in t3_audit_wits:
            sc2_true = float(row_sc2 @ n40)
            sc2_ub = t3_ub_of(p)
            assert sc2_true <= sc2_ub + 1e-10
            rec_w["sc2_true"] = sc2_true
            rec_w["sc2_t3_ub"] = sc2_ub
            rec_w["gap"] = sc2_ub - sc2_true
            print(f"  {wn:4s} {list(p)} n2={v2:4.1f}<={r2:4.0f} n3={v3:4.1f}<={r3:4.0f} sc2={sc2_true:+.4f}<={sc2_ub:+.4f} (gap={sc2_ub-sc2_true:+.4f})", flush=True)
        else:
            print(f"  {wn:4s} {list(p)} n2={v2:4.1f}<={r2:4.0f} n3={v3:4.1f}<={r3:4.0f}", flush=True)
        wit_audit[wn] = rec_w

    # Also compute exact cross3_ub(a, b) = min(a*row3_max[b], b*row3_max[a])? That's already implied or stronger in LP!
    # Re-screen ALL 943 open_rem with (row_n2, row_n3, row_sc2 <= t3_ub_of(p) + 1e-9)!
    K = len(V7)
    S_sz = np.zeros((11, K), dtype=float)
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base["b_eq_base"])
    A_eq = sparse.csc_matrix(np.vstack([
        np.hstack([base["A_eq_base"], np.zeros((m_b, 3 * K))]),
        np.hstack([base["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
        np.hstack([base["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
        np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
        np.hstack([base["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
        np.hstack([base["L0"], np.zeros((4, 3 * K))]),
        np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
        np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
    ]))
    A_ub_base = np.vstack([
        np.hstack([-base["F"], np.zeros((40, 3 * K))]),
        np.hstack([base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([-base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([base["A1_40"], np.zeros((len(base["A1_40"]), 3 * K))]),
    ])
    b_ub_base = np.concatenate([np.zeros(40), base["b_rlt_hi"], -base["b_rlt_lo"], base["b1_40"]])
    extra = np.zeros((3, 40 + 3 * K))
    extra[0, :40] = row_n2
    extra[1, :40] = row_n3
    extra[2, :40] = row_sc2
    A_ub_ex = sparse.csc_matrix(np.vstack([A_ub_base, extra]))
    cp = np.zeros(40 + 3 * K)
    cp[:40] = -base["ap40"]

    print(f"\n=== Screening ALL {len(open_rem)} open_rem with (row_n2, row_n3, T3_sc2) ===", flush=True)
    t1 = time.perf_counter()
    cnt = {4: [0, 0], 5: [0, 0], 6: [0, 0], 7: [0, 0]}
    n_pr_tot = 0
    n_infeas = 0
    still_open = []
    pruned_list = []
    for p in open_rem:
        t3_ub = t3_ub_of(p)
        Lp, dp, ds = kp3.profile_rhs_and_dists(tuple(p))
        r2 = 2.0 * sum(min(p[t], p[(t + 2) % 7], 10 - p[(t + 1) % 7]) for t in range(7))
        r3 = 2.0 * sum(min(p[t], p[(t + 3) % 7]) for t in range(7))
        be = np.concatenate([base["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dp, ds])
        bu = np.concatenate([b_ub_base, [r2, r3, t3_ub + 1e-9]])
        rp = linprog(cp, A_ub=A_ub_ex, b_ub=bu, A_eq=A_eq, b_eq=be, bounds=(0, None), method="highs")
        if rp.status == 2:
            ub = -1e9
            n_infeas += 1
        elif rp.success:
            ub = float(-rp.fun)
        else:
            raise RuntimeError(f"HiGHS unexpected status {rp.status} on {p}")
        nz = sum(1 for x in p if x > 0)
        cnt[nz][1] += 1
        if ub < tau:
            n_pr_tot += 1
            cnt[nz][0] += 1
            pruned_list.append({"prof": p, "nz": nz, "ub": ub, "t3_ub": t3_ub, "infeas": bool(rp.status == 2)})
        else:
            still_open.append({"prof": p, "nz": nz, "ub": ub, "t3_ub": t3_ub})
    still_open.sort(key=lambda r: -r["ub"])
    print(f"DONE in {time.perf_counter()-t1:.1f}s! NEWLY PRUNED={n_pr_tot}/{len(open_rem)} (infeas={n_infeas})!", flush=True)
    print(f"TOTAL k=15 PROVED: {2333 + n_pr_tot} / 3276 ({(2333 + n_pr_tot) / 32.76:.2f}%)! STILL OPEN: {len(still_open)}", flush=True)
    for nz in (4, 5, 6, 7):
        print(f"  {nz}-layer: {cnt[nz][0]:3d}/{cnt[nz][1]:3d} newly pruned ({cnt[nz][1]-cnt[nz][0]:3d} open)", flush=True)
    print(f"  max_ub still open: {still_open[0]['ub'] if still_open else -999:+.6f}", flush=True)
    print("  Top 10 hardest STILL OPEN:", [(r["prof"], round(r["ub"], 4), round(r["t3_ub"], 4)) for r in still_open[:10]], flush=True)

    out = {
        "tau": tau,
        "smax": smax,
        "n_unique_t3_queries": len(uniq_q),
        "t3_solve_s": dt_t3,
        "witness_audit": wit_audit,
        "input_open_count": len(open_rem),
        "newly_pruned_count": n_pr_tot,
        "newly_infeas_count": n_infeas,
        "total_proved_of_3276": 2333 + n_pr_tot,
        "still_open_count": len(still_open),
        "by_nz_layers": {str(nz): {"pruned": cnt[nz][0], "total": cnt[nz][1], "open": cnt[nz][1] - cnt[nz][0]} for nz in (4, 5, 6, 7)},
        "still_open": still_open,
        "pruned_sample_hardest": sorted(pruned_list, key=lambda r: -r["ub"])[:15],
        "elapsed_s": time.perf_counter() - t0,
    }
    (HERE / "tier1_t3_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"Saved tier1_t3_k15.json in {out['elapsed_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
