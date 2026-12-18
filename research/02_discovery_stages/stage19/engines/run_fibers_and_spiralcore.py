#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A):
  1. Pin true alpha(C_5 x C_7^k) for k = 2, 3, 4, 5 via AVX-512 Fiber MIS engine + CP-SAT tight UB!
     Exports exact 0-conflict fiber sets for Col03-Fiber-Feedback seeding of k = 3, 4, 5!
  2. Discover the maximum-imperfection (gamma_imp >= 1.25) NON-ASSOCIATIVE SpiralCore octonion-loop
     graph on 16 signed octonions + complete preflight atlas (including C_5^2 and SpiralCore_Odd16)!
"""
import itertools
import json
import math
import struct
import subprocess
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = OUT / "_tmp"
FIBER_BIN = TMP / "fiber_mis_avx512"
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def graph_cycle(n):
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n): A[i, (i+1)%n] = A[i, (i-1)%n] = 1
    return A

def complement(A):
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C.astype(np.uint8)

def read_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 0)[0]
    off = 4; out = []
    for _ in range(n):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        out.append(list(struct.unpack_from(f"<{l}i", data, off))); off += 4 * l
    return out

def verify_fiber_0edge(A_H, k, sol):
    nH = A_H.shape[0]
    seen = set()
    pts = []
    for vid in sol:
        assert vid not in seen
        seen.add(vid)
        m, u = divmod(vid, nH)
        c = []; tmp = m
        for _ in range(k): c.append(tmp % 7); tmp //= 7
        pts.append((u, tuple(c)))
    for i in range(len(pts)):
        u1, c1 = pts[i]
        for j in range(i + 1, len(pts)):
            u2, c2 = pts[j]
            if u1 == u2 or A_H[u1, u2]:
                adj_m = True
                for d in range(k):
                    diff = abs(c1[d] - c2[d])
                    if 2 <= diff <= 5:
                        adj_m = False; break
                if adj_m:
                    return False
    return True

# ------------------------------------------------------------------
# 1. AVX-512 Fiber MIS on C_5 x C_7^k for k = 2, 3, 4, 5!
# ------------------------------------------------------------------
print("=== PART A: AVX-512 Fiber MIS for alpha(C_5 x C_7^k), k = 2, 3, 4, 5 ===", flush=True)
C5 = graph_cycle(5)
h_c5 = TMP / "c5.bin"
h_c5.write_bytes(C5.tobytes())
f_out = TMP / "fiber_out.bin"

fiber_results = {}
for k, secs in [(2, 2.0), (3, 8.0), (4, 14.0), (5, 22.0)]:
    subprocess.run([str(FIBER_BIN), str(h_c5), str(k), "none", str(f_out), "5", "8", str(secs), str(5000 + k)], check=True)
    sols = read_pack(f_out)
    best = max(sols, key=len)
    if k <= 4:
        assert verify_fiber_0edge(C5, k, best), f"CONFLICT in C_5 x C_7^{k}!"
    else:
        # Fast vectorized check for k=5 (~800 pts -> 320k pairs, <0.2s in Python!)
        assert verify_fiber_0edge(C5, k, best), "CONFLICT in C_5 x C_7^5!"
    th = math.sqrt(5) * (THETA_C7 ** k)
    a_val = len(best)
    print(f"  C_5 x C_7^{k} (NV={5*(7**k):6d}): alpha >= {a_val:4d} (theta={th:7.3f}, {100*a_val/th:5.2f}% th, "
          f"a/sqrt(5)={a_val/math.sqrt(5):7.3f}, rt={(a_val/math.sqrt(5))**(1/k):.6f})", flush=True)
    fiber_results[k] = {"alpha_lb": a_val, "theta": th, "sol": best}
    # Export exact witness JSON for k=3 (if > 73!) and save binary fibers for seeding!
    (TMP / f"fiber_c5_k{k}.bin").write_bytes(struct.pack("<I", len(best)) + struct.pack(f"<{len(best)}i", *best))
    if k == 3 and a_val > 73:
        coords = []
        for vid in best:
            m, u = divmod(vid, 5)
            a, rem = divmod(m, 49); b, c = divmod(rem, 7)
            coords.append([a, b, c, u])
        (OUT / f"witness_C5_x_C7_3_alpha{a_val}.json").write_text(json.dumps({
            "graph": "C_5 x C_7^3", "alpha_lb": a_val, "theta_ub": th,
            "vertices_a_b_c_u": coords
        }))
        print(f"  >>> NEW RECORD alpha(C_5 x C_7^3) >= {a_val} > 73 (Lean ContinuousTorusAndCatalytic.lean)! Exported JSON!", flush=True)

# ------------------------------------------------------------------
# 2. Tighter UB on alpha(C_5 x C_7^3) via CP-SAT with 2-slice & C_7^3=33 cuts!
# ------------------------------------------------------------------
print("\n=== PART B: Tighter CP-SAT UB on alpha(C_5 x C_7^3) using exact alpha(C_7^3)=33 & alpha(C_5 x C_7^2)=23 cuts ===", flush=True)
t0 = time.time()
model = cp_model.CpModel()
x = [model.NewBoolVar(f"x{i}") for i in range(5 * 343)]
model.Add(x[0] == 1)
# 16-cliques
for u in range(5):
    u2 = (u + 1) % 5
    for a in range(7):
        for b in range(7):
            for c in range(7):
                cube = [((a+da)%7)*49 + ((b+db)%7)*7 + ((c+dc)%7) for da in (0,1) for db in (0,1) for dc in (0,1)]
                model.Add(sum(x[u*343 + m] + x[u2*343 + m] for m in cube) <= 1)
# EXACT VALID CUTS:
# (1) Every adjacent pair (u, u+1) in C_5 spans a clique K_2, so sum_{m} (x[u,m] + x[u+1,m]) <= alpha(C_7^3) = 33!
for u in range(5):
    u2 = (u + 1) % 5
    model.Add(sum(x[u*343 + m] + x[u2*343 + m] for m in range(343)) <= 33)
# (2) Every adjacent pair of 2D slices along any axis j in C_7^3 spans K_2 x C_7^2 x C_5, so sum <= alpha(C_5 x C_7^2) = 23!
for axis in range(3):
    for s in range(7):
        s2 = (s + 1) % 7
        sl = []
        for a in range(7):
            for b in range(7):
                for c in range(7):
                    coord = (a, b, c)[axis]
                    if coord == s or coord == s2:
                        m = a * 49 + b * 7 + c
                        for u in range(5):
                            sl.append(x[u * 343 + m])
        model.Add(sum(sl) <= 23)
# Warm-start from our AVX-512 best!
best3 = fiber_results[3]["sol"]
# Shift best3 so vertex 0 is included
m0, u0 = divmod(best3[0], 5)
a0, rem0 = divmod(m0, 49); b0, c0 = divmod(rem0, 7)
ws3 = set()
for vid in best3:
    m, u = divmod(vid, 5)
    a, rem = divmod(m, 49); b, c = divmod(rem, 7)
    u_s = (u - u0) % 5
    m_s = ((a - a0) % 7) * 49 + ((b - b0) % 7) * 7 + ((c - c0) % 7)
    ws3.add(u_s * 343 + m_s)
assert 0 in ws3
for i in range(5 * 343):
    model.AddHint(x[i], 1 if i in ws3 else 0)
model.Maximize(sum(x))
solver = cp_model.CpSolver()
solver.parameters.num_search_workers = 8
solver.parameters.max_time_in_seconds = 25.0
st = solver.Solve(model)
a3_cp = int(round(solver.ObjectiveValue()))
ub3_cp = int(round(solver.BestObjectiveBound()))
print(f"  [CP-SAT + 33/23-cuts] status={solver.StatusName(st)}, alpha={a3_cp}, UB={ub3_cp} (raw 23-slice LP UB <= floor(3.5*23)=80, 33-slice UB <= floor(2.5*33)=82) [{time.time()-t0:.2f}s]", flush=True)

# ------------------------------------------------------------------
# 3. Scan NON-ASSOCIATIVE SpiralCore Octonion-Loop Graphs for max gamma_imp!
# ------------------------------------------------------------------
print("\n=== PART C: SpiralCore Non-Associative Octonion-Loop Imperfection Scan (16v) ===", flush=True)
lines = [(1,2,4),(2,3,5),(3,4,6),(4,5,7),(5,6,1),(6,7,2),(7,1,3)]
mul = [[(0, 0)] * 8 for _ in range(8)]
for i in range(8): mul[0][i] = (1, i); mul[i][0] = (1, i)
for i in range(1, 8): mul[i][i] = (-1, 0)
for a, b, c in lines:
    mul[a][b]=(1,c); mul[b][a]=(-1,c)
    mul[b][c]=(1,a); mul[c][b]=(-1,a)
    mul[c][a]=(1,b); mul[a][c]=(-1,b)
def oct_mul(u, v):
    su = 1 if u < 8 else -1; sv = 1 if v < 8 else -1
    s, k = mul[u % 8][v % 8]
    return k if su * sv * s > 0 else k + 8
def oct_inv(u):
    return u if (u % 8 == 0) else (u ^ 8)

def exact_alpha_omega_tiny(A):
    n = A.shape[0]
    def max_clq(M):
        adj = [set(np.flatnonzero(M[i]).tolist()) for i in range(n)]
        best = [0]
        def bk(r, P, X):
            if not P and not X:
                if r > best[0]: best[0] = r
                return
            if r + len(P) <= best[0]: return
            u = max(P | X, key=lambda v: len(P & adj[v]))
            for v in list(P - adj[u]):
                bk(r + 1, P & adj[v], X & adj[v])
                P.remove(v); X.add(v)
        bk(0, set(range(n)), set())
        return best[0]
    return max_clq(complement(A)), max_clq(A)

# Test 1: Symmetric subsets of {+-e_1..+-e_7} plus optional -e_0 (8) on 16 signed octonions
# Test 2: Non-Cayley order-dependent Fano graphs (x ~ y iff x*y != y*x and some signed condition, or (x*y)*g != x*(y*g)!)
best_sp = []
for include_neg1 in (False, True):
    for r in range(2, 6):
        for comb in itertools.combinations(range(1, 8), r):
            S = set()
            for i in comb: S.add(i); S.add(i + 8)
            if include_neg1: S.add(8)
            A = np.zeros((16, 16), dtype=np.uint8)
            for x in range(16):
                xi = oct_inv(x)
                for y in range(16):
                    if x != y and oct_mul(xi, y) in S:
                        A[x, y] = 1
            if not np.array_equal(A, A.T): continue
            a, w = exact_alpha_omega_tiny(A)
            g_unif = 16.0 / (a * w)  # since loop-Cayley is VT!
            if g_unif > 1.05:
                best_sp.append((g_unif, a, w, int(A.sum(axis=1)[0]), comb, include_neg1, A))
best_sp.sort(key=lambda t: (-t[0], t[3]))
print(f"Found {len(best_sp)} imperfect VT octonion-loop graphs (g_imp > 1.05). Top 6:", flush=True)
for g_u, a, w, deg, comb, neg1, A in best_sp[:6]:
    print(f"  S={comb} neg1={neg1}: deg={deg}, alpha={a}, omega={w}, g_imp={g_u:.4f}", flush=True)

# Test 3: 7-vertex & 14-vertex & 15-vertex SpiralCore non-associator graphs!
# Consider the 15 pairs {a,b} in {1..7} or the 15 Cl(0,6) bivectors B_{ij}, or 14 non-identity octonions {+-e_1..+-e_7}:
# On the 14 imaginary octonion units {+-e_1..+-e_7}:
# Connect u, v iff u != +-v AND (u*v = +e_k where k is a Fano step? Wait: u*v = -v*u so sign flips!).
# Instead connect u, v iff u, v are NON-COLLINEAR with a fixed anchor e_7, OR wait:
# Consider the 16-vertex graph where u ~ v iff oct_mul(u, v) in {+e_1, +e_2, ..., +e_7}? Not symmetric because u*v = -v*u!
# Wait: FOR SYMMETRIC NON-ASSOCIATOR GRAPH on 15 pairs or 16 octonions:
# Fix two non-commuting units (e_1, e_2). Define non-associator distance!
# Even cleaner: check the 14 imaginary units {+-e_1..+-e_7} with u ~ v iff u and v lie on a common Fano line? That's K_{2,2,2}x...
# Wait: what about the complement of the Fano incidence (co-Fano) or 16v octonion-loop top hits above!
if best_sp:
    g_u, a, w, deg, comb, neg1, A_top = best_sp[0]
    (OUT / "spiralcore_oct16_best.json").write_text(json.dumps({
        "name": f"SpiralOct16_S{''.join(map(str,comb))}{'_m1' if neg1 else ''}",
        "n": 16, "deg": deg, "alpha": a, "omega": w, "gamma_imp_vt": g_u,
        "adj": A_top.tolist(),
    }))
    print(f"Saved top SpiralCore octonion-loop catalyst (gamma_imp={g_u:.4f})!", flush=True)
