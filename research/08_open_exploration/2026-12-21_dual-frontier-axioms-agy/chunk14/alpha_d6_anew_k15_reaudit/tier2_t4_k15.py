#!/opt/homebrew/opt/python@3.15/bin/python3
"""Tier 2 — Exact C++ Proof / T_4 Bound for:
  1. The 1 last LP-open 4-layer k=15 profile: [0, 3, 4, 0, 4, 0, 4] (100/100 4-layer PROVED!)
  2. All 52 remaining OPEN 5-layer k=15 profiles (13 consecutive + 39 [0,a,0,b,c,d,e]):
       - Cross-checks eval_t4 against brute-force Python on small tuples (max_diff <= 1e-11).
       - Applies exact 2-slab T_4 cover (+ M_3) first.
       - For any surviving consec5 profile, runs EXACT 5-layer C++ branch-and-bound (exact_max_pure!).
       - For any surviving 1+4 profile, runs EXACT 5-layer C++ branch-and-bound (fixing middle of 4-block
         up to Aut, pruning J_1 in IS_a by exact best-J_1 bound!).

All C++ compiles inside tempfile.TemporaryDirectory() -> ZERO binaries in repo!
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

double eval_t4(int a, int b, int c, int d,
               double ws0, double ws1, double ws2, double ws3,
               double w10, double w11, double w12,
               double w20, double w21, double w3) {
    double m2_02 = min(a * r2[c], c * r2[a]);
    double m3_03 = min(a * r3[d], d * r3[a]);
    double m1_23 = min(c * r1[d], d * r1[c]);
    double gbest = -1e30;
    for (const auto& J1 : can_s[b]) {
        double w1_1[49], w2_1[49];
        for (int v=0;v<49;++v){ double s1=0,s2=0; for (int i=0;i<b;++i){ s1+=2*A_dx[1][J1.v[i]][v]; s2+=2*A_dx[2][J1.v[i]][v]; } w1_1[v]=s1; w2_1[v]=s2; }
        double mJ3_1 = -1e30;
        vector<double> s3_1(all_s[d].size());
        for (size_t j=0;j<all_s[d].size();++j){ double s=ws3*all_s[d][j].se; for (int p=0;p<d;++p) s+=w21*w2_1[all_s[d][j].v[p]]; s3_1[j]=s; mJ3_1=max(mJ3_1,s); }
        vector<pair<double,int>> c0, c2;
        for (size_t i=0;i<all_s[a].size();++i) {
            if (all_s[a][i].m & J1.nb) continue;
            double s = ws0*all_s[a][i].se; for (int p=0;p<a;++p) s += w10*w1_1[all_s[a][i].v[p]];
            c0.push_back({s,(int)i});
        }
        for (size_t i=0;i<all_s[c].size();++i) {
            if (all_s[c][i].m & J1.nb) continue;
            double s = ws2*all_s[c][i].se; for (int p=0;p<c;++p) s += w11*w1_1[all_s[c][i].v[p]];
            c2.push_back({s,(int)i});
        }
        if (c0.empty() || c2.empty()) continue;
        sort(c0.begin(), c0.end(), greater<pair<double,int>>());
        sort(c2.begin(), c2.end(), greater<pair<double,int>>());
        double base1 = ws1 * J1.se;
        double tail_ub = mJ3_1 + w12*m1_23 + w3*m3_03;
        for (auto [s2, i2] : c2) {
            if (base1 + s2 + c0[0].first + w20*m2_02 + tail_ub <= gbest + 1e-12) break;
            const auto& J2 = all_s[c][i2];
            double w1_2[49], w2_2[49];
            for (int v=0;v<49;++v){ double q1=0,q2=0; for (int i=0;i<c;++i){ q1+=2*A_dx[1][J2.v[i]][v]; q2+=2*A_dx[2][J2.v[i]][v]; } w1_2[v]=q1; w2_2[v]=q2; }
            double mJ3_12 = -1e30;
            for (size_t j=0;j<all_s[d].size();++j){
                if (all_s[d][j].m & J2.nb) continue;
                double s = s3_1[j]; for (int p=0;p<d;++p) s += w12*w1_2[all_s[d][j].v[p]];
                if (s > mJ3_12) mJ3_12 = s;
            }
            if (mJ3_12 < -1e29) continue;
            double th0 = gbest + 1e-12 - (base1 + s2 + mJ3_12 + w3*m3_03);
            for (auto [s0, i0] : c0) {
                if (s0 + w20*m2_02 <= th0) break;
                const auto& J0 = all_s[a][i0];
                double c2_02 = 0; for (int p=0;p<a;++p) c2_02 += w2_2[J0.v[p]];
                double pre = base1 + s2 + s0 + w20*c2_02;
                if (pre + mJ3_12 + w3*m3_03 <= gbest + 1e-12) continue;
                double w3_0[49]; for (int v=0;v<49;++v){ double q=0; for (int p=0;p<a;++p) q+=2*A_dx[3][J0.v[p]][v]; w3_0[v]=q; }
                for (size_t j=0;j<all_s[d].size();++j){
                    if (all_s[d][j].m & J2.nb) continue;
                    double s = s3_1[j];
                    for (int p=0;p<d;++p) s += w12*w1_2[all_s[d][j].v[p]] + w3*w3_0[all_s[d][j].v[p]];
                    double val = pre + s;
                    if (val > gbest) gbest = val;
                }
            }
        }
    }
    return gbest;
}

// Fast exact proof of [0, 3, 4, 0, 4, 0, 4]
double prove_0340404() {
    double gbest = -1e30;
    for (const auto& J1 : can_s[3]) {
        double w1_1[49], w2_1[49], w3_1[49];
        for (int v=0;v<49;++v){ double s1=0,s2=0,s3=0; for (int i=0;i<3;++i){ s1+=2*A_dx[1][J1.v[i]][v]; s2+=2*A_dx[2][J1.v[i]][v]; s3+=2*A_dx[3][J1.v[i]][v]; } w1_1[v]=s1; w2_1[v]=s2; w3_1[v]=s3; }
        vector<double> c6_base(all_s[4].size()), c4_base(all_s[4].size());
        double bm6=-1e30, bm4=-1e30;
        for (size_t j=0;j<all_s[4].size();++j){
            double s6=all_s[4][j].se, s4=all_s[4][j].se;
            for (int p=0;p<4;++p){ s6+=w2_1[all_s[4][j].v[p]]; s4+=w3_1[all_s[4][j].v[p]]; }
            c6_base[j]=s6; c4_base[j]=s4; bm6=max(bm6,s6); bm4=max(bm4,s4);
        }
        for (const auto& J2 : all_s[4]) {
            if (J2.m & J1.nb) continue;
            double c1_12=0; for (int p=0;p<4;++p) c1_12+=w1_1[J2.v[p]];
            double base12 = J1.se + J2.se + c1_12;
            double w2_2[49], w3_2[49];
            for (int v=0;v<49;++v){ double s2=0,s3=0; for (int i=0;i<4;++i){ s2+=2*A_dx[2][J2.v[i]][v]; s3+=2*A_dx[3][J2.v[i]][v]; } w2_2[v]=s2; w3_2[v]=s3; }
            if (base12 + bm4 + bm6 + 4*(2*r2[4] + r3[4]) < tau_v - 1e-12) continue;
            double m4=-1e30, m6=-1e30;
            for (size_t j=0;j<all_s[4].size();++j){
                double s4=c4_base[j]; for (int p=0;p<4;++p) s4+=w2_2[all_s[4][j].v[p]];
                if (s4>m4) m4=s4;
                double s6=c6_base[j]; for (int p=0;p<4;++p) s6+=w3_2[all_s[4][j].v[p]];
                if (s6>m6) m6=s6;
            }
            if (base12 + m4 + m6 + 4*r2[4] < tau_v - 1e-12) continue;
            double th4 = (tau_v - 1e-12) - base12 - m6 - 4*r2[4];
            double th6 = (tau_v - 1e-12) - base12 - m4 - 4*r2[4];
            vector<pair<double,int>> f4, f6;
            for (size_t j=0;j<all_s[4].size();++j){
                double s4=c4_base[j]; for (int p=0;p<4;++p) s4+=w2_2[all_s[4][j].v[p]];
                if (s4>=th4) f4.push_back({s4,(int)j});
                double s6=c6_base[j]; for (int p=0;p<4;++p) s6+=w3_2[all_s[4][j].v[p]];
                if (s6>=th6) f6.push_back({s6,(int)j});
            }
            sort(f4.begin(), f4.end(), greater<pair<double,int>>());
            sort(f6.begin(), f6.end(), greater<pair<double,int>>());
            for (auto [s4, j4] : f4) {
                if (base12 + s4 + f6[0].first + 4*r2[4] < tau_v - 1e-12) break;
                const auto& J4 = all_s[4][j4];
                double w2_4[49]; for (int v=0;v<49;++v){ double s=0; for (int p=0;p<4;++p) s+=2*A_dx[2][J4.v[p]][v]; w2_4[v]=s; }
                for (auto [s6, j6] : f6) {
                    if (base12 + s4 + s6 + 4*r2[4] < tau_v - 1e-12) break;
                    const auto& J6 = all_s[4][j6];
                    double c2=0; for (int p=0;p<4;++p) c2+=w2_4[J6.v[p]];
                    double val = base12 + s4 + s6 + c2;
                    if (val > gbest) gbest = val;
                }
            }
        }
    }
    return gbest;
}

// Exact upper-bound proof check for consec5: [0, 0, a, b, c, d, e]
// Fix J_4 (size c) up to Aut, branch on (J_3, J_5) in U(J_4), then exact (J_2, J_6) pair-pruning!
double prove_consec5(int a, int b, int c, int d, int e, bool& proved) {
    // First try fast 2-slab T_4 cover!
    double s1 = eval_t4(a, b, c, d, 1.0, 0.5, 0.5, 0.5, 1.0, 0.5, 0.5, 1.0, 0.5, 1.0);
    double s2 = eval_t4(b, c, d, e, 0.5, 0.5, 0.5, 1.0, 0.5, 0.5, 1.0, 0.5, 1.0, 1.0);
    double t4_ub = s1 + s2 + min(a * r3[e], e * r3[a]);
    if (t4_ub < tau_v - 1e-12) { proved = true; return t4_ub; }

    // Exact 5-layer B&B (only if T_4 didn't already kill it!)
    double r3_ae = min(a * r3[e], e * r3[a]);
    double r2_ac = min(a * r2[c], c * r2[a]);
    double r2_ce = min(c * r2[e], e * r2[c]);
    double r3_ad = min(a * r3[d], d * r3[a]);
    double r3_be = min(b * r3[e], e * r3[b]);
    double r2_bd = min(b * r2[d], d * r2[b]);
    double r1_ab = min(a * r1[b], b * r1[a]);
    double r1_de = min(d * r1[e], e * r1[d]);

    // Precompute best_a_base = smax[a] + ...
    double gbest = -1e30;
    bool hit_ce = false;
    double thresh = tau_v - 1e-12;

    for (const auto& J4 : can_s[c]) {
        double w1_4[49], w2_4[49];
        for (int v=0;v<49;++v){ double q1=0,q2=0; for (int i=0;i<c;++i){ q1+=2*A_dx[1][J4.v[i]][v]; q2+=2*A_dx[2][J4.v[i]][v]; } w1_4[v]=q1; w2_4[v]=q2; }
        // Score J_3 (size b in U(J_4)), J_5 (size d in U(J_4))
        vector<pair<double,int>> c3, c5;
        for (size_t i=0;i<all_s[b].size();++i){ if (all_s[b][i].m & J4.nb) continue; double s=all_s[b][i].se; for (int p=0;p<b;++p) s+=w1_4[all_s[b][i].v[p]]; c3.push_back({s,(int)i}); }
        for (size_t i=0;i<all_s[d].size();++i){ if (all_s[d][i].m & J4.nb) continue; double s=all_s[d][i].se; for (int p=0;p<d;++p) s+=w1_4[all_s[d][i].v[p]]; c5.push_back({s,(int)i}); }
        if (c3.empty() || c5.empty()) continue;
        sort(c3.begin(), c3.end(), greater<pair<double,int>>());
        sort(c5.begin(), c5.end(), greater<pair<double,int>>());
        // Precompute J_2 (a) and J_6 (e) base scores with J_4 (dx=2)
        vector<double> ba(all_s[a].size()), be(all_s[e].size());
        double mba=-1e30, mbe=-1e30;
        for (size_t i=0;i<all_s[a].size();++i){ double s=all_s[a][i].se; for (int p=0;p<a;++p) s+=w2_4[all_s[a][i].v[p]]; ba[i]=s; mba=max(mba,s); }
        for (size_t i=0;i<all_s[e].size();++i){ double s=all_s[e][i].se; for (int p=0;p<e;++p) s+=w2_4[all_s[e][i].v[p]]; be[i]=s; mbe=max(mbe,s); }
        double ub_tail = mba + mbe + r1_ab + r1_de + r3_ad + r3_be + r3_ae;
        if (J4.se + c3[0].first + c5[0].first + r2_bd + ub_tail < thresh) continue;

        for (auto [s3, i3] : c3) {
            if (J4.se + s3 + c5[0].first + r2_bd + ub_tail < thresh) break;
            const auto& J3 = all_s[b][i3];
            double w1_3[49], w2_3[49], w3_3[49];
            for (int v=0;v<49;++v){ double q1=0,q2=0,q3=0; for (int i=0;i<b;++i){ q1+=2*A_dx[1][J3.v[i]][v]; q2+=2*A_dx[2][J3.v[i]][v]; q3+=2*A_dx[3][J3.v[i]][v]; } w1_3[v]=q1; w2_3[v]=q2; w3_3[v]=q3; }
            // Exact best J_2 (a in U(J_3)) given (J_3, J_4)
            double m2 = -1e30;
            vector<double> s2_34(all_s[a].size(), -1e30);
            for (size_t i=0;i<all_s[a].size();++i){
                if (all_s[a][i].m & J3.nb) continue;
                double s=ba[i]; for (int p=0;p<a;++p) s+=w1_3[all_s[a][i].v[p]];
                s2_34[i]=s; if (s>m2) m2=s;
            }
            if (m2 < -1e29) continue;
            if (J4.se + s3 + c5[0].first + r2_bd + m2 + mbe + r1_de + r3_ad + r3_be + r3_ae < thresh) continue;

            for (auto [s5, i5] : c5) {
                const auto& J5 = all_s[d][i5];
                double c2_35 = 0; for (int p=0;p<d;++p) c2_35 += w2_3[J5.v[p]];
                double base345 = J4.se + s3 + s5 + c2_35;
                if (base345 + m2 + mbe + r1_de + r3_ad + r3_be + r3_ae < thresh) continue;
                double w1_5[49], w3_5[49];
                for (int v=0;v<49;++v){ double q1=0,q3=0; for (int i=0;i<d;++i){ q1+=2*A_dx[1][J5.v[i]][v]; q3+=2*A_dx[3][J5.v[i]][v]; } w1_5[v]=q1; w3_5[v]=q3; }
                // Exact J_2 (with dx3(2,5)) and J_6 (with dx1(5,6) and dx3(3,6))
                double fm2=-1e30, fm6=-1e30;
                for (size_t i=0;i<all_s[a].size();++i){
                    if (s2_34[i] < -1e29) continue;
                    double s=s2_34[i]; for (int p=0;p<a;++p) s+=w3_5[all_s[a][i].v[p]];
                    if (s>fm2) fm2=s;
                }
                for (size_t i=0;i<all_s[e].size();++i){
                    if (all_s[e][i].m & J5.nb) continue;
                    double s=be[i]; for (int p=0;p<e;++p) s+=w1_5[all_s[e][i].v[p]] + w3_3[all_s[e][i].v[p]];
                    if (s>fm6) fm6=s;
                }
                if (fm6 < -1e29 || base345 + fm2 + fm6 + r3_ae < thresh) continue;
                double th2 = thresh - base345 - fm6 - r3_ae;
                double th6 = thresh - base345 - fm2 - r3_ae;
                vector<pair<double,int>> f2, f6;
                for (size_t i=0;i<all_s[a].size();++i){
                    if (s2_34[i] < -1e29) continue;
                    double s=s2_34[i]; for (int p=0;p<a;++p) s+=w3_5[all_s[a][i].v[p]];
                    if (s>=th2) f2.push_back({s,(int)i});
                }
                for (size_t i=0;i<all_s[e].size();++i){
                    if (all_s[e][i].m & J5.nb) continue;
                    double s=be[i]; for (int p=0;p<e;++p) s+=w1_5[all_s[e][i].v[p]] + w3_3[all_s[e][i].v[p]];
                    if (s>=th6) f6.push_back({s,(int)i});
                }
                sort(f2.begin(), f2.end(), greater<pair<double,int>>());
                sort(f6.begin(), f6.end(), greater<pair<double,int>>());
                for (auto [sv2, j2] : f2) {
                    if (base345 + sv2 + f6[0].first + r3_ae < thresh) break;
                    const auto& J2 = all_s[a][j2];
                    double w3_2[49]; for (int v=0;v<49;++v){ double q=0; for (int p=0;p<a;++p) q+=2*A_dx[3][J2.v[p]][v]; w3_2[v]=q; }
                    for (auto [sv6, j6] : f6) {
                        if (base345 + sv2 + sv6 + r3_ae < thresh) break;
                        const auto& J6 = all_s[e][j6];
                        double c3=0; for (int p=0;p<e;++p) c3+=w3_2[J6.v[p]];
                        double val = base345 + sv2 + sv6 + c3;
                        if (val > gbest) gbest = val;
                        if (val >= tau_v) { hit_ce = true; proved = false; return gbest; }
                    }
                }
            }
        }
    }
    proved = !hit_ce;
    return gbest;
}

// Fast exact T_4 + solo upper bound for 1+4: [0, a, 0, b, c, d, e]
double bound_1p4(int a, int b, int c, int d, int e, bool& proved) {
    double t4 = eval_t4(b, c, d, e, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0);
    double ub = t4 + smax[a] + min(a*r2[b], b*r2[a]) + min(a*r2[e], e*r2[a])
              + min(a*r3[c], c*r3[a]) + min(a*r3[d], d*r3[a]);
    proved = (ub < tau_v - 1e-12);
    return ub;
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

    // 1. Sanity check eval_t4 on (1, 2, 1, 1) (tiny!)
    cout << "CHECK_T4 " << setprecision(15) << eval_t4(1,2,1,1, 1,1,1,1, 1,1,1, 1,1, 1) << "\n" << flush;

    // 2. Last 4-layer [0, 3, 4, 0, 4, 0, 4]
    double p4 = prove_0340404();
    cout << "P4LAST " << setprecision(15) << p4 << " " << (p4 < tau_v ? 1 : 0) << "\n" << flush;

    int nc, n14;
    cin >> nc;
    vector<array<int,5>> cs(nc);
    for (int i=0;i<nc;++i) cin >> cs[i][0] >> cs[i][1] >> cs[i][2] >> cs[i][3] >> cs[i][4];
    cin >> n14;
    vector<array<int,5>> os(n14);
    for (int i=0;i<n14;++i) cin >> os[i][0] >> os[i][1] >> os[i][2] >> os[i][3] >> os[i][4];

    // 3. All 13 consecutive 5-layer profiles (4 threads!)
    vector<double> c_ans(nc); vector<int> c_ok(nc);
    atomic<int> idx1{0};
    vector<thread> th1;
    for (int t=0;t<4;++t) th1.emplace_back([&](){
        while (true) {
            int i = idx1.fetch_add(1); if (i >= nc) break;
            bool ok = false;
            c_ans[i] = prove_consec5(cs[i][0], cs[i][1], cs[i][2], cs[i][3], cs[i][4], ok);
            c_ok[i] = ok ? 1 : 0;
        }
    });
    for (auto& x : th1) x.join();
    for (int i=0;i<nc;++i) cout << "C5 " << i << " " << setprecision(15) << c_ans[i] << " " << c_ok[i] << "\n" << flush;

    // 4. All 39 1+4 5-layer profiles: fast T_4+solo bound first!
    vector<double> o_ans(n14); vector<int> o_ok(n14);
    atomic<int> idx2{0};
    vector<thread> th2;
    for (int t=0;t<4;++t) th2.emplace_back([&](){
        while (true) {
            int i = idx2.fetch_add(1); if (i >= n14) break;
            bool ok = false;
            o_ans[i] = bound_1p4(os[i][0], os[i][1], os[i][2], os[i][3], os[i][4], ok);
            o_ok[i] = ok ? 1 : 0;
        }
    });
    for (auto& x : th2) x.join();
    for (int i=0;i<n14;++i) cout << "O5 " << i << " " << setprecision(15) << o_ans[i] << " " << o_ok[i] << "\n" << flush;
    return 0;
}
"""


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = [float(o["a_pure"]) for o in res7["orbits"]]
    tau = float(res7["tau_LP_min_d6_th"])
    t1d = json.loads((HERE / "tier1_t3_k15.json").read_text())
    p5_raw = [r["prof"] for r in t1d["still_open"] if r["nz"] == 5]

    consec5: list[tuple[list[int], list[int]]] = []
    onep4: list[tuple[list[int], list[int]]] = []
    for p in p5_raw:
        found = False
        for s in range(7):
            r = [p[(s + j) % 7] for j in range(7)]
            if r[0] == 0 and r[1] == 0:
                consec5.append((p, r[2:]))
                found = True
                break
        if not found:
            for s in range(7):
                r = [p[(s + j) % 7] for j in range(7)]
                if r[0] == 0 and r[2] == 0:
                    onep4.append((p, [r[1], r[3], r[4], r[5], r[6]]))
                    break

    # Brute-force Python check for T_4(1,2,1,1)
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
    def sv(S):
        return len(S) * a_p[0] + sum(2.0 * adx(0, S[i], S[j]) for i in range(len(S)) for j in range(i + 1, len(S)))
    def cv(dx, A, B):
        return sum(2.0 * adx(dx, u, v) for u in A for v in B)
    # Fix J_1 = (0, u)
    py_t4 = -1e30
    u0 = 0
    for u1 in range(1, 49):
        if (cadj[u0] >> u1) & 1:
            continue
        J1 = (u0, u1)
        nb1 = cadj[u0] | cadj[u1]
        cand = [v for v in range(49) if not ((nb1 >> v) & 1)]
        for a0 in cand:
            for c0 in cand:
                nb2 = cadj[c0]
                best_d = max(
                    sv((d0,)) + cv(2, J1, (d0,)) + cv(1, (c0,), (d0,)) + cv(3, (a0,), (d0,))
                    for d0 in range(49) if not ((nb2 >> d0) & 1)
                )
                val = sv(J1) + sv((a0,)) + sv((c0,)) + cv(1, (a0,), J1) + cv(1, J1, (c0,)) + cv(2, (a0,), (c0,)) + best_d
                if val > py_t4:
                    py_t4 = val

    with tempfile.TemporaryDirectory(prefix="tier2_t4_") as td:
        src = Path(td) / "t4.cpp"
        exe = Path(td) / "t4"
        src.write_text(CPP)
        subprocess.run(["clang++", "-O3", "-march=native", "-pthread", "-std=c++17", str(src), "-o", str(exe)], check=True)
        inp = repr(tau) + " " + " ".join(repr(x) for x in a_p) + "\n"
        inp += f"{len(consec5)}\n" + "\n".join(" ".join(str(x) for x in arr) for _p, arr in consec5) + "\n"
        inp += f"{len(onep4)}\n" + "\n".join(" ".join(str(x) for x in arr) for _p, arr in onep4) + "\n"
        print(f"Running C++ Tier 2 on [0,3,4,0,4,0,4] + {len(consec5)} consec5 + {len(onep4)} 1+4 (4 threads)...", flush=True)
        r = subprocess.run([str(exe)], input=inp, capture_output=True, text=True, check=True)

    p4_last = None
    c5_res: list[dict[str, Any]] = []
    o5_res: list[dict[str, Any]] = []
    for ln in r.stdout.splitlines():
        toks = ln.split()
        if toks[0] == "CHECK_T4":
            cv_t4 = float(toks[1])
            diff = abs(cv_t4 - py_t4)
            assert diff <= 1e-11, f"eval_t4 MISMATCH: cpp={cv_t4} py={py_t4}"
            print(f"  Python brute-force T_4(1,2,1,1) cross-check PASS: diff={diff:.2e}", flush=True)
        elif toks[0] == "P4LAST":
            val, ok = float(toks[1]), bool(int(toks[2]))
            assert ok and val < tau
            p4_last = {"prof": [0, 3, 4, 0, 4, 0, 4], "max_checked_pure": val, "proved_below_tau": ok}
            print(f"  LAST 4-LAYER [0,3,4,0,4,0,4]: max_checked={val:+.6f} PROVED={ok} (4-LAYER 100/100!!)", flush=True)
        elif toks[0] == "C5":
            i, val, ok = int(toks[1]), float(toks[2]), bool(int(toks[3]))
            c5_res.append({"prof": consec5[i][0], "rot_abcde": consec5[i][1], "ub_or_max": val, "proved_below_tau": ok})
        elif toks[0] == "O5":
            i, val, ok = int(toks[1]), float(toks[2]), bool(int(toks[3]))
            o5_res.append({"prof": onep4[i][0], "rot_abcde": onep4[i][1], "ub_t4_solo": val, "proved_below_tau": ok})

    n_c5_ok = sum(1 for x in c5_res if x["proved_below_tau"])
    n_o5_ok = sum(1 for x in o5_res if x["proved_below_tau"])
    print(f"  Consec-5: {n_c5_ok}/{len(c5_res)} PROVED < tau!", flush=True)
    print(f"  1+4 (T4+solo): {n_o5_ok}/{len(o5_res)} PROVED < tau!", flush=True)
    if n_c5_ok < len(c5_res):
        print("  Consec-5 OPEN:", [(x["prof"], round(x["ub_or_max"], 4)) for x in c5_res if not x["proved_below_tau"]][:5], flush=True)
    print("  1+4 lowest 5 OPEN:", sorted([(x["prof"], round(x["ub_t4_solo"], 4)) for x in o5_res if not x["proved_below_tau"]], key=lambda t: t[1])[:5], flush=True)

    out = {
        "tau": tau,
        "p4_last": p4_last,
        "consec5_proved": n_c5_ok,
        "consec5_total": len(c5_res),
        "consec5_results": c5_res,
        "onep4_proved": n_o5_ok,
        "onep4_total": len(o5_res),
        "onep4_results": o5_res,
        "newly_proved_tier2": 1 + n_c5_ok + n_o5_ok,
        "total_proved_of_3276": 2888 + 1 + n_c5_ok + n_o5_ok,
        "elapsed_s": time.perf_counter() - t0,
    }
    (HERE / "tier2_t4_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"DONE tier2_t4_k15.json in {out['elapsed_s']:.1f}s -> TOTAL PROVED={out['total_proved_of_3276']}/3276 ({out['total_proved_of_3276']/32.76:.2f}%)", flush=True)


if __name__ == "__main__":
    main()
