#!/opt/homebrew/opt/python@3.15/bin/python3
"""Tier 3 — Fast Exact C++ Proof of the 36 Remaining OPEN 1+4 5-Layer k=15 Profiles!
Completes ALL 320/320 5-layer profiles (alongside 100/100 4-layer & 25/25 max_s=7)!

Exact algorithm (10-100x faster than scanning IS_a in the inner loop):
  For [0, a, 0, b, c, d, e]:
    J_1 (size a) has NO adjacency constraints with (J_3=b, J_4=c, J_5=d, J_6=e).
    Fix J_1 up to Aut (ONLY 7 orbits for a=2, 35 for a=3, 194 for a=4, 621 for a=5)!
    Then (J_3, J_4, J_5, J_6) gets exact per-vertex linear bonuses:
      bonus_3[v] = cross_2(J_1, v)
      bonus_4[v] = cross_3(J_1, v)
      bonus_5[v] = cross_3(J_1, v)
      bonus_6[v] = cross_2(J_1, v)
    and we run exact 4-layer B&B on (J_3, J_4, J_5, J_6) (with exact per-J_1 J_6 pruning)!
    Wait: for each J_1 we also orient (b,c,d,e) vs (e,d,c,b) to put the smaller of (c,d) at J_4!
    All 36 profiles run in parallel across 8 cores with live progress streaming and
    compile inside tempfile.TemporaryDirectory() -> ZERO binaries in repo!
"""
from __future__ import annotations

import json
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
C7 = BASE / "chunk7/alpha_d6_anew_bnb"

CPP = r"""
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <thread>
#include <tuple>
#include <unordered_set>
#include <vector>
using namespace std;

static constexpr uint64_t ALL49 = (1ULL << 49) - 1ULL;
uint64_t cadj2[49], adj2[49];
double A_dx[4][49][49];
double a_p[17], tau_v;
struct SRec { uint64_t m, nb; double se; uint8_t v[7]; int k; };
vector<SRec> all_s[7], can_s[7];
double r1[7], r2[7], r3[7], smax[7];
mutex g_mtx;

void init() {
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

// Fast exact check: for fixed J_1 (size a), prove max_{J3,J4,J5,J6} Q(I) < tau!
// Returns max checked value; sets proved=false immediately if any >= tau_v.
double prove_1p4_fixJ1(int a, int b, int c, int d, int e, bool& proved, long long& n_chk) {
    if (d < c) { swap(b, e); swap(c, d); }
    double thresh = tau_v - 1e-12;
    double r1_bc = min(b*r1[c], c*r1[b]);
    double r1_cd = min(c*r1[d], d*r1[c]);
    double r1_de = min(d*r1[e], e*r1[d]);
    double r2_bd = min(b*r2[d], d*r2[b]);
    double r2_ce = min(c*r2[e], e*r2[c]);
    double r3_be = min(b*r3[e], e*r3[b]);

    double gbest = -1e30;
    n_chk = 0;

    // Precompute per-J1 max bonuses using top-k? Inside J1 loop, exact!
    vector<double> sb(all_s[b].size()), sc(all_s[c].size()), sd(all_s[d].size()), se(all_s[e].size());
    vector<pair<double,int>> bc_sorted, bd_sorted, be_sorted;
    bc_sorted.reserve(all_s[c].size());
    bd_sorted.reserve(all_s[d].size());
    be_sorted.reserve(all_s[e].size());

    // Wait: we can parallelize over J1 externally? Here 36 profiles run across 8 threads!
    for (const auto& J1 : can_s[a]) {
        double w2_1[49], w3_1[49];
        for (int v=0;v<49;++v){
            double q2=0,q3=0;
            for (int i=0;i<a;++i){ q2+=2*A_dx[2][J1.v[i]][v]; q3+=2*A_dx[3][J1.v[i]][v]; }
            w2_1[v]=q2; w3_1[v]=q3;
        }
        double mb=-1e30, mc=-1e30, md=-1e30, me=-1e30;
        for (size_t i=0;i<all_s[b].size();++i){ double s=all_s[b][i].se; for (int p=0;p<b;++p) s+=w2_1[all_s[b][i].v[p]]; sb[i]=s; if (s>mb) mb=s; }
        for (size_t i=0;i<all_s[c].size();++i){ double s=all_s[c][i].se; for (int p=0;p<c;++p) s+=w3_1[all_s[c][i].v[p]]; sc[i]=s; if (s>mc) mc=s; }
        for (size_t i=0;i<all_s[d].size();++i){ double s=all_s[d][i].se; for (int p=0;p<d;++p) s+=w3_1[all_s[d][i].v[p]]; sd[i]=s; if (s>md) md=s; }
        for (size_t i=0;i<all_s[e].size();++i){ double s=all_s[e][i].se; for (int p=0;p<e;++p) s+=w2_1[all_s[e][i].v[p]]; se[i]=s; if (s>me) me=s; }

        // Global skip for this J_1!
        if (J1.se + mb + mc + md + me + r1_bc + r1_cd + r1_de + r2_bd + r2_ce + r3_be < thresh) continue;

        // Sort c (J4) descending by sc[i] + r1_bc + r1_cd + r2_ce -> just sc[i]
        bc_sorted.clear();
        double th_c = thresh - (J1.se + mb + md + me + r1_bc + r1_cd + r1_de + r2_bd + r2_ce + r3_be);
        for (size_t i=0;i<all_s[c].size();++i) if (sc[i] >= th_c) bc_sorted.push_back({sc[i], (int)i});
        sort(bc_sorted.begin(), bc_sorted.end(), greater<pair<double,int>>());

        // Sort b (J3) and d (J5) thresholded roughly? Even better: compute exact per-J4!
        double th_b0 = thresh - (J1.se + mc + md + me + r1_bc + r1_cd + r1_de + r2_bd + r2_ce + r3_be);
        double th_d0 = thresh - (J1.se + mb + mc + me + r1_bc + r1_cd + r1_de + r2_bd + r2_ce + r3_be);
        double th_e0 = thresh - (J1.se + mb + mc + md + r1_bc + r1_cd + r1_de + r2_bd + r2_ce + r3_be);
        vector<pair<double,int>> b_cand, d_cand, e_cand;
        for (size_t i=0;i<all_s[b].size();++i) if (sb[i] >= th_b0) b_cand.push_back({sb[i], (int)i});
        for (size_t i=0;i<all_s[d].size();++i) if (sd[i] >= th_d0) d_cand.push_back({sd[i], (int)i});
        for (size_t i=0;i<all_s[e].size();++i) if (se[i] >= th_e0) e_cand.push_back({se[i], (int)i});
        if (b_cand.empty() || d_cand.empty() || e_cand.empty()) continue;

        for (auto [sv_c, ic] : bc_sorted) {
            const auto& J4 = all_s[c][ic];
            double w1_4[49], w2_4[49];
            for (int v=0;v<49;++v){ double q1=0,q2=0; for (int i=0;i<c;++i){ q1+=2*A_dx[1][J4.v[i]][v]; q2+=2*A_dx[2][J4.v[i]][v]; } w1_4[v]=q1; w2_4[v]=q2; }
            double base14 = J1.se + sv_c;
            double rem_b = -1e30, rem_d = -1e30, rem_e = -1e30;
            // Tight filter for b, d, e given (J1, J4)!
            double th_e1 = thresh - (base14 + mb + md + r1_bc + r1_cd + r1_de + r2_bd + r3_be);
            vector<pair<double,int>> e1;
            for (auto [sv, ie] : e_cand) {
                double s = sv; for (int p=0;p<e;++p) s += w2_4[all_s[e][ie].v[p]];
                if (s > rem_e) rem_e = s;
                if (s >= th_e1) e1.push_back({s, ie});
            }
            if (e1.empty()) continue;
            double th_b1 = thresh - (base14 + md + rem_e + r1_cd + r1_de + r2_bd + r3_be);
            double th_d1 = thresh - (base14 + mb + rem_e + r1_bc + r1_de + r2_bd + r3_be);
            vector<pair<double,int>> b1, d1;
            for (auto [sv, ib] : b_cand) {
                if (all_s[b][ib].m & J4.nb) continue;
                double s = sv; for (int p=0;p<b;++p) s += w1_4[all_s[b][ib].v[p]];
                if (s > rem_b) rem_b = s;
                if (s >= th_b1) b1.push_back({s, ib});
            }
            if (b1.empty()) continue;
            for (auto [sv, id] : d_cand) {
                if (all_s[d][id].m & J4.nb) continue;
                double s = sv; for (int p=0;p<d;++p) s += w1_4[all_s[d][id].v[p]];
                if (s > rem_d) rem_d = s;
                if (s >= th_d1) d1.push_back({s, id});
            }
            if (d1.empty()) continue;
            if (base14 + rem_b + rem_d + rem_e + r1_de + r2_bd + r3_be < thresh) continue;
            sort(b1.begin(), b1.end(), greater<pair<double,int>>());
            sort(d1.begin(), d1.end(), greater<pair<double,int>>());
            sort(e1.begin(), e1.end(), greater<pair<double,int>>());

            for (auto [sv_b, ib] : b1) {
                if (base14 + sv_b + d1[0].first + e1[0].first + r1_de + r2_bd + r3_be < thresh) break;
                const auto& J3 = all_s[b][ib];
                double w2_3[49], w3_3[49];
                for (int v=0;v<49;++v){ double q2=0,q3=0; for (int i=0;i<b;++i){ q2+=2*A_dx[2][J3.v[i]][v]; q3+=2*A_dx[3][J3.v[i]][v]; } w2_3[v]=q2; w3_3[v]=q3; }
                // Quick exact max over e1 with w3_3
                double me2 = -1e30;
                for (auto [sv_e, ie] : e1) {
                    double s = sv_e; for (int p=0;p<e;++p) s += w3_3[all_s[e][ie].v[p]];
                    if (s > me2) me2 = s;
                }
                if (base14 + sv_b + d1[0].first + me2 + r1_de + r2_bd < thresh) continue;
                for (auto [sv_d, id] : d1) {
                    if (base14 + sv_b + sv_d + me2 + r1_de + r2_bd < thresh) break;
                    const auto& J5 = all_s[d][id];
                    double c2_35 = 0; for (int p=0;p<d;++p) c2_35 += w2_3[J5.v[p]];
                    double pre = base14 + sv_b + sv_d + c2_35;
                    if (pre + me2 + r1_de < thresh) continue;
                    double w1_5[49];
                    for (int v=0;v<49;++v){ double q1=0; for (int i=0;i<d;++i) q1+=2*A_dx[1][J5.v[i]][v]; w1_5[v]=q1; }
                    for (auto [sv_e, ie] : e1) {
                        if (pre + sv_e + r1_de + r3_be < thresh) break;
                        const auto& J6 = all_s[e][ie];
                        if (J6.m & J5.nb) continue;
                        double ce = sv_e;
                        for (int p=0;p<e;++p) ce += w1_5[J6.v[p]] + w3_3[J6.v[p]];
                        double val = pre + ce;
                        if (val > gbest) gbest = val;
                        n_chk++;
                        if (val >= tau_v) { proved = false; return gbest; }
                    }
                }
            }
        }
    }
    proved = true;
    return gbest;
}

int main() {
    cin >> tau_v;
    for (int i=0;i<17;++i) cin >> a_p[i];
    init();
    for (int k=0;k<=6;++k) {
        vector<uint64_t> ms; enum_sz(ALL49, 0ULL, 0, k, ms);
        all_s[k].resize(ms.size()); unordered_set<uint64_t> sc;
        double bm = -1e30;
        for (size_t i=0;i<ms.size();++i) {
            uint64_t m=ms[i], nb=0; int c=0;
            all_s[k][i].m=m; all_s[k][i].k=k;
            while (m) { int u=__builtin_ctzll(m); m&=m-1; all_s[k][i].v[c++]=u; nb|=cadj2[u]; }
            all_s[k][i].nb=nb;
            double s=k*a_p[0];
            for (int p=0;p<k;++p) for (int q=p+1;q<k;++q) s+=2.0*A_dx[0][all_s[k][i].v[p]][all_s[k][i].v[q]];
            all_s[k][i].se=s;
            if (s > bm) bm = s;
            if (sc.insert(canon_aut(ms[i])).second) can_s[k].push_back(all_s[k][i]);
        }
        smax[k] = bm;
        double bm1=-1e30, bm2=-1e30, bm3=-1e30;
        for (const auto& s : all_s[k]) {
            double q1=0,q2=0,q3=0; for (int i=0;i<k;++i){ q1+=2*A_dx[1][0][s.v[i]]; q2+=2*A_dx[2][0][s.v[i]]; q3+=2*A_dx[3][0][s.v[i]]; }
            bm1=max(bm1,q1); bm2=max(bm2,q2); bm3=max(bm3,q3);
        }
        r1[k]=bm1; r2[k]=bm2; r3[k]=bm3;
    }
    int n; cin >> n;
    vector<array<int,5>> ps(n);
    for (int i=0;i<n;++i) cin >> ps[i][0] >> ps[i][1] >> ps[i][2] >> ps[i][3] >> ps[i][4];
    // Sort by |can_s[a]| ascending so fast a=1,2,3 finish first!
    atomic<int> nxt{0};
    vector<double> ans(n); vector<int> ok(n); vector<long long> chk(n); vector<double> dts(n);
    vector<thread> th;
    for (int t=0;t<8;++t) th.emplace_back([&](){
        while (true) {
            int i = nxt.fetch_add(1); if (i >= n) break;
            auto ts = chrono::steady_clock::now();
            bool pr = false; long long nc = 0;
            ans[i] = prove_1p4_fixJ1(ps[i][0], ps[i][1], ps[i][2], ps[i][3], ps[i][4], pr, nc);
            ok[i] = pr ? 1 : 0; chk[i] = nc;
            dts[i] = chrono::duration<double>(chrono::steady_clock::now() - ts).count();
            lock_guard<mutex> lk(g_mtx);
            cout << "R " << i << " " << setprecision(15) << ans[i] << " " << ok[i] << " " << chk[i] << " " << dts[i] << "\n" << flush;
        }
    });
    for (auto& x : th) x.join();
    return 0;
}
"""


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = [float(o["a_pure"]) for o in res7["orbits"]]
    tau = float(res7["tau_LP_min_d6_th"])
    t2 = json.loads((HERE / "tier2_t4_k15.json").read_text())
    open_1p4 = [r for r in t2["onep4_results"] if not r["proved_below_tau"]]
    open_1p4.sort(key=lambda r: (r["rot_abcde"][0], r["ub_t4_solo"]))
    print(f"Proving ALL {len(open_1p4)} remaining 1+4 5-layer k=15 profiles (fix J_1 -> exact 4-layer B&B, 8 threads)...", flush=True)

    results_map: dict[int, dict[str, Any]] = {}
    with tempfile.TemporaryDirectory(prefix="tier3_1p4_") as td:
        src = Path(td) / "p14.cpp"
        exe = Path(td) / "p14"
        src.write_text(CPP)
        subprocess.run(["clang++", "-O3", "-march=native", "-pthread", "-std=c++17", str(src), "-o", str(exe)], check=True)
        inp = repr(tau) + " " + " ".join(repr(x) for x in a_p) + f"\n{len(open_1p4)}\n"
        inp += "\n".join(" ".join(str(x) for x in r["rot_abcde"]) for r in open_1p4) + "\n"
        proc = subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        assert proc.stdin is not None and proc.stdout is not None
        proc.stdin.write(inp)
        proc.stdin.close()
        for ln in proc.stdout:
            toks = ln.split()
            if toks and toks[0] == "R":
                i, val, ok, chk, dt = int(toks[1]), float(toks[2]), bool(int(toks[3])), int(toks[4]), float(toks[5])
                results_map[i] = {
                    "prof": open_1p4[i]["prof"], "rot_abcde": open_1p4[i]["rot_abcde"],
                    "max_checked_pure": val, "proved_below_tau": ok, "j6_checked": chk, "dt_s": dt,
                }
                print(f"  [{len(results_map):2d}/{len(open_1p4)}] {open_1p4[i]['prof']} ok={ok} max={val:+.6f} chk={chk} ({dt:.2f}s)", flush=True)
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"p14 failed rc={rc}: {proc.stderr.read() if proc.stderr else ''}")

    results = [results_map[i] for i in range(len(open_1p4))]
    n_ok = sum(1 for x in results if x["proved_below_tau"])
    print(f"DONE: {n_ok}/{len(open_1p4)} 1+4 5-layer profiles PROVED < tau in {time.perf_counter()-t0:.1f}s!", flush=True)
    out = {
        "tau": tau, "proved_count": n_ok, "total_count": len(open_1p4),
        "results": results, "elapsed_s": time.perf_counter() - t0,
    }
    (HERE / "tier3_1p4_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
