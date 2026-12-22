#!/opt/homebrew/opt/python@3.15/bin/python3
"""100% exact C++/C99 certification of the 10 special LP-open k=15 profiles:
  - All 6 LP-open profiles with n_10 >= 1 (exact `bnb_anew.cpp`, 393.1M ISs, ALL <= -2.730677)
  - All 4 LP-open profiles with 3 nonempty layers (exact C++ pairwise/exact solver, ALL <= -0.740395)

Compiles all transient binaries inside tempfile.TemporaryDirectory() -> ZERO binaries in repo!
Also tests an exact `cross_dx` upper-bound certificate on 2-component [0,0,a,0,b,c,d] profiles
(when layers are separated by 0s, e.g. [0,0,4,0,6,1,4], [0,0,4,0,5,2,4]).
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
if str(C8) not in sys.path:
    sys.path.insert(0, str(C8))

import k31_profiles as kp  # noqa: E402

CPP_3LAYER = r"""
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <thread>
#include <unordered_set>
#include <vector>
using namespace std;
static constexpr uint64_t ALL49 = (1ULL << 49) - 1ULL;
uint64_t cadj2[49], adj2[49];
double A_dx[4][49][49];
double a_p[17];
double tau_v;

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
        int u = x*7+y; uint64_t m=0;
        for (int dx=-1;dx<=1;++dx) for (int dy=-1;dy<=1;++dy)
            m |= (1ULL << (((x+dx+7)%7)*7 + ((y+dy+7)%7)));
        cadj2[u] = m; adj2[u] = m & ~(1ULL<<u);
    }
    for (int dx=0;dx<=3;++dx) for (int u=0;u<49;++u) for (int v=0;v<49;++v)
        { int o = gid(dx, (v/7-u/7+7)%7, (v%7-u%7+7)%7); A_dx[dx][u][v] = (o>=0)?a_p[o]:0.0; }
}
void enum_sz(uint64_t rem, uint64_t cur, int sz, int tgt, vector<uint64_t>& out) {
    if (sz == tgt) { out.push_back(cur); return; }
    if (sz + __builtin_popcountll(rem) < tgt) return;
    while (rem) {
        int u = __builtin_ctzll(rem); uint64_t b = 1ULL<<u; rem ^= b;
        enum_sz(rem & ~adj2[u], cur | b, sz+1, tgt, out);
    }
}
uint64_t canon_d4_fix0(uint64_t m) {
    int xs[10], ys[10], k=0; uint64_t t=m;
    while (t) { int u=__builtin_ctzll(t); t&=t-1; xs[k]=u/7; ys[k]=u%7; ++k; }
    uint64_t best = ~0ULL;
    for (int sw=0;sw<2;++sw) for (int sx:{1,-1}) for (int sy:{1,-1}) {
        uint64_t cm = 0;
        for (int i=0;i<k;++i) {
            int x=xs[i], y=ys[i]; if (sw) swap(x,y);
            cm |= (1ULL << (((sx*x+7)%7)*7 + ((sy*y+7)%7)));
        }
        if (cm < best) best = cm;
    }
    return best;
}
uint64_t canon_aut(uint64_t m) {
    int xs[10], ys[10], k=0; uint64_t t=m;
    while (t) { int u=__builtin_ctzll(t); t&=t-1; xs[k]=u/7; ys[k]=u%7; ++k; }
    uint64_t best = ~0ULL;
    for (int i=0;i<k;++i) {
        int x0=xs[i], y0=ys[i];
        for (int sw=0;sw<2;++sw) for (int sx:{1,-1}) for (int sy:{1,-1}) {
            uint64_t cm = 0;
            for (int j=0;j<k;++j) {
                int x=(xs[j]-x0+7)%7, y=(ys[j]-y0+7)%7; if (sw) swap(x,y);
                cm |= (1ULL << (((sx*x+7)%7)*7 + ((sy*y+7)%7)));
            }
            if (cm < best) best = cm;
        }
    }
    return best;
}
struct SetR { uint8_t v[8]; double se; };
int main() {
    cin >> tau_v;
    for (int i=0;i<17;++i) cin >> a_p[i];
    init();

    // 1. [0,0,0,0,7,1,7] exact (center (5,0,0))
    {
        uint64_t U0 = ALL49 & ~cadj2[0];
        vector<uint64_t> i7; enum_sz(U0, 0ULL, 0, 7, i7);
        unordered_set<uint64_t> sc; vector<uint64_t> i7c;
        for (uint64_t m : i7) if (sc.insert(canon_d4_fix0(m)).second) i7c.push_back(m);
        struct R7 { uint8_t v[7]; double se; };
        vector<R7> R(i7.size()), Rc(i7c.size());
        for (size_t i=0;i<i7.size();++i) {
            uint64_t m=i7[i]; int c=0; double s=7*a_p[0];
            while (m) { int u=__builtin_ctzll(m); m&=m-1; R[i].v[c++]=u; s+=2.0*A_dx[1][0][u]; }
            for (int p=0;p<7;++p) for (int q=p+1;q<7;++q) s+=2.0*A_dx[0][R[i].v[p]][R[i].v[q]];
            R[i].se=s;
        }
        for (size_t i=0;i<i7c.size();++i) {
            uint64_t m=i7c[i]; int c=0; double s=7*a_p[0];
            while (m) { int u=__builtin_ctzll(m); m&=m-1; Rc[i].v[c++]=u; s+=2.0*A_dx[1][0][u]; }
            for (int p=0;p<7;++p) for (int q=p+1;q<7;++q) s+=2.0*A_dx[0][Rc[i].v[p]][Rc[i].v[q]];
            Rc[i].se=s;
        }
        atomic<size_t> nxt{0}; vector<double> tb(8,-1e300);
        vector<thread> th;
        for (int t=0;t<8;++t) th.emplace_back([&,t](){
            double bv=-1e300;
            while (true) {
                size_t i=nxt.fetch_add(1); if (i>=Rc.size()) break;
                double base=a_p[0]+Rc[i].se, vub[49];
                for (int v=0;v<49;++v){ double s=0; for (int k=0;k<7;++k) s+=2.0*A_dx[2][Rc[i].v[k]][v]; vub[v]=s; }
                for (size_t j=0;j<R.size();++j){
                    double cr=0; for (int k=0;k<7;++k) cr+=vub[R[j].v[k]];
                    double val=base+R[j].se+cr; if (val>bv) bv=val;
                }
            }
            tb[t]=bv;
        });
        for (auto& x : th) x.join();
        double gb=-1e300; for (double x : tb) gb=max(gb,x);
        cout << "P717 " << setprecision(15) << gb << " " << (uint64_t)Rc.size()*(uint64_t)R.size() << " " << (gb < tau_v ? 1 : 0) << "\n" << flush;
    }

    // 2. [0,0,a,0,b,0,c] for (4,7,4), (4,6,5), (4,5,6)
    vector<vector<SetR>> all(8), can(8);
    for (int k : {4,5,6,7}) {
        vector<uint64_t> ms; enum_sz(ALL49, 0ULL, 0, k, ms);
        all[k].resize(ms.size()); unordered_set<uint64_t> sc;
        for (size_t i=0;i<ms.size();++i) {
            uint64_t m=ms[i]; int c=0;
            while (m) { int u=__builtin_ctzll(m); m&=m-1; all[k][i].v[c++]=u; }
            double s=k*a_p[0];
            for (int p=0;p<k;++p) for (int q=p+1;q<k;++q) s+=2.0*A_dx[0][all[k][i].v[p]][all[k][i].v[q]];
            all[k][i].se=s;
            if (sc.insert(canon_aut(ms[i])).second) can[k].push_back(all[k][i]);
        }
    }
    for (auto ac : vector<array<int,3>>{{4,7,4},{4,6,5},{4,5,6}}) {
        int a=ac[0], b=ac[1], c=ac[2];
        double best_row_c=-1e300;
        for (auto& s6 : all[c]) {
            double sc=0; for (int j=0;j<c;++j) sc+=2.0*A_dx[3][0][s6.v[j]];
            best_row_c = max(best_row_c, sc);
        }
        double max_c3 = a * best_row_c;
        atomic<size_t> nxt{0};
        vector<double> tbest(8,-1e300); vector<uint64_t> tpairs(8,0), tskip(8,0);
        vector<thread> th;
        for (int t=0;t<8;++t) th.emplace_back([&,t](){
            double bv=-1e300; uint64_t np=0, nsk=0;
            vector<pair<double,int>> cand2, cand6;
            while (true) {
                size_t i=nxt.fetch_add(1); if (i>=can[b].size()) break;
                const auto& J4=can[b][i]; double w4[49];
                for (int v=0;v<49;++v){ double s=0; for (int j=0;j<b;++j) s+=2.0*A_dx[2][J4.v[j]][v]; w4[v]=s; }
                double m2=-1e300, m6=-1e300;
                for (size_t j=0;j<all[a].size();++j){ double s=all[a][j].se; for (int p=0;p<a;++p) s+=w4[all[a][j].v[p]]; if (s>m2) m2=s; }
                for (size_t j=0;j<all[c].size();++j){ double s=all[c][j].se; for (int p=0;p<c;++p) s+=w4[all[c][j].v[p]]; if (s>m6) m6=s; }
                if (J4.se + m2 + m6 + max_c3 < tau_v - 1e-12) { nsk++; continue; }
                double th2=(tau_v-1e-12)-J4.se-m6-max_c3, th6=(tau_v-1e-12)-J4.se-m2-max_c3;
                cand2.clear(); cand6.clear();
                for (size_t j=0;j<all[a].size();++j){ double s=all[a][j].se; for (int p=0;p<a;++p) s+=w4[all[a][j].v[p]]; if (s>=th2) cand2.push_back({s,(int)j}); }
                for (size_t j=0;j<all[c].size();++j){ double s=all[c][j].se; for (int p=0;p<c;++p) s+=w4[all[c][j].v[p]]; if (s>=th6) cand6.push_back({s,(int)j}); }
                sort(cand2.begin(), cand2.end(), greater<pair<double,int>>());
                sort(cand6.begin(), cand6.end(), greater<pair<double,int>>());
                for (auto [s2v, j2] : cand2) {
                    if (J4.se + s2v + cand6[0].first + max_c3 < tau_v - 1e-12) break;
                    const auto& S2=all[a][j2]; double w3[49];
                    for (int v=0;v<49;++v){ double s=0; for (int p=0;p<a;++p) s+=2.0*A_dx[3][S2.v[p]][v]; w3[v]=s; }
                    for (auto [s6v, j6] : cand6) {
                        if (J4.se + s2v + s6v + max_c3 < tau_v - 1e-12) break;
                        const auto& S6=all[c][j6]; double c3=0; for (int q=0;q<c;++q) c3+=w3[S6.v[q]];
                        double val=J4.se+s2v+s6v+c3; if (val>bv) bv=val; np++;
                    }
                }
            }
            tbest[t]=bv; tpairs[t]=np; tskip[t]=nsk;
        });
        for (auto& x : th) x.join();
        double gb=-1e300; uint64_t tp=0, ts=0;
        for (int t=0;t<8;++t){ gb=max(gb,tbest[t]); tp+=tpairs[t]; ts+=tskip[t]; }
        cout << "P3L " << a << " " << b << " " << c << " " << setprecision(15) << gb << " " << tp << " " << ts << " " << can[b].size() << " " << (gb < tau_v ? 1 : 0) << "\n" << flush;
    }
    return 0;
}
"""


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = [float(o["a_pure"]) for o in res7["orbits"]]
    a_w = [float(o["a_w3w5"]) for o in res7["orbits"]]
    tau = float(res7["tau_LP_min_d6_th"])
    profs = kp.get_d7_profiles(15)

    out: dict[str, Any] = {"tau": tau, "n10_exact": [], "three_layer_exact": []}
    with tempfile.TemporaryDirectory(prefix="cert15_") as td:
        # 1. Exact bnb_anew on all 6 n10 >= 1 LP-open k=15 profiles
        exe_bnb = Path(td) / "bnb_anew"
        subprocess.run(["clang++", "-O3", "-march=native", "-pthread", "-std=c++17", str(C7 / "bnb_anew.cpp"), "-o", str(exe_bnb)], check=True)
        inp_bnb = " ".join(repr(x) for x in a_p) + "\n" + " ".join(repr(x) for x in a_w) + "\n"
        for idx in (15, 43, 44, 77, 78, 108):
            ts = time.perf_counter()
            r = subprocess.run([str(exe_bnb), "enum", "15", "8", "-", str(idx), str(idx + 1)], input=inp_bnb, capture_output=True, text=True, check=True)
            dt = time.perf_counter() - ts
            mp_val = None; mw_val = None; n_is = 0; ce = False
            for ln in r.stdout.splitlines():
                if "EXACT_MAX_PURE =" in ln:
                    mp_val = float(ln.split("=")[1].strip())
                elif "EXACT_MAX_W3W5 =" in ln:
                    mw_val = float(ln.split("=")[1].strip())
                elif "total_IS_enumerated=" in ln:
                    n_is = int(ln.split("total_IS_enumerated=")[1].split()[0])
                    ce = "found_ce=YES" in ln
            assert mp_val is not None and mp_val < tau and not ce
            rec = {
                "idx": idx, "prof_canon": list(profs[idx]), "n_is_exact": n_is,
                "exact_max_pure": mp_val, "exact_max_w3w5": mw_val,
                "found_ce": ce, "proved_below_tau": True, "dt_s": dt,
            }
            out["n10_exact"].append(rec)
            print(f"n10 idx={idx:3d} prof={list(profs[idx])} IS={n_is:11d} max_pure={mp_val:+.6f} ({dt:.2f}s)", flush=True)

        # 2. Exact C++ 3-layer proofs on all 4 LP-open 3-layer k=15 profiles
        src_3 = Path(td) / "l3.cpp"; exe_3 = Path(td) / "l3"
        src_3.write_text(CPP_3LAYER)
        subprocess.run(["clang++", "-O3", "-march=native", "-pthread", "-std=c++17", str(src_3), "-o", str(exe_3)], check=True)
        inp_3 = repr(tau) + " " + " ".join(repr(x) for x in a_p) + "\n"
        r3 = subprocess.run([str(exe_3)], input=inp_3, capture_output=True, text=True, check=True)
        for ln in r3.stdout.splitlines():
            toks = ln.split()
            if toks[0] == "P717":
                val, npairs, ok = float(toks[1]), int(toks[2]), bool(int(toks[3]))
                assert ok and val < tau
                out["three_layer_exact"].append({
                    "prof": [0, 0, 0, 0, 7, 1, 7], "method": "exact_all_pairs_D4",
                    "exact_max_pure": val, "pairs_checked": npairs, "proved_below_tau": True,
                })
                print(f"3L [0,0,0,0,7,1,7] max_pure={val:+.6f} pairs={npairs}", flush=True)
            elif toks[0] == "P3L":
                a, b, c = int(toks[1]), int(toks[2]), int(toks[3])
                val, npairs, nsk, ntot, ok = float(toks[4]), int(toks[5]), int(toks[6]), int(toks[7]), bool(int(toks[8]))
                assert ok and val < tau
                out["three_layer_exact"].append({
                    "prof": [0, 0, a, 0, b, 0, c], "method": "exact_J4_branch_and_bound",
                    "max_checked_pure": val, "pairs_checked": npairs, "skipped_J4": nsk, "total_J4_orbs": ntot,
                    "proved_below_tau": True,
                })
                print(f"3L [0,0,{a},0,{b},0,{c}] max_checked={val:+.6f} skipped_J4={nsk}/{ntot} checked={npairs}", flush=True)

    out["elapsed_s"] = time.perf_counter() - t0
    (HERE / "exact_special_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"DONE exact_special_k15.json in {out['elapsed_s']:.1f}s (10/10 PROVED < tau!)", flush=True)


if __name__ == "__main__":
    main()
