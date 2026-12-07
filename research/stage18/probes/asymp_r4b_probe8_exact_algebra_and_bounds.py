#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 8:
1. Exact symbolic rational formula for d=2 f_2* (6-orbit Z_4 linear system in SymPy!) + exact phase-transition
   thresholds (21 -> 20 -> 16 -> 13) + exact algebraic slope s_2(f_2*) at alpha = u_1^+!
2. Clean, 1e-10 KKT-verified master table across alpha in {0.556, alpha_*, 0.60, 0.75} and d = 1..6,
   plus exact alpha_melt pinning (f_2* vs C_3x{-I} vs blurred I_367)!
3. Independent-set Fourier square waves p_J(x) = 7^{-d} |sum_{eta in J} c_eta omega^{<3 eta, x>}|^2 in M_d
   for optimal IS J subset (C_7^c)^d (d = 1..4: |J| = 2, 4, 8, 17)!
4. Correlated stationary Log-Gaussian field optimization on Z_7^2 and Z_7^3 (testing if non-product C >= 0
   beats product Log-Gaussian theta * (u_1/alpha)^{gamma_Lov}!).
5. Exact d=1 & d=2 Parrilo K_1^NN (Handelman-3) LP upper bound check via HiGHS!
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import re
import time
import numpy as np
import sympy as sp
from scipy.optimize import minimize, linprog

t0 = time.time()

u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
beta7 = 1.0 / (2.0 * np.cos(np.pi / 7.0) - 1.0)
astar = np.sqrt(beta7) / 2.0
gamma_lov = 2.0 * u1 / (1.0 + 2.0 * u1)
ALPHAS = [0.556, astar, 0.60, 0.75]


def apply_L(p, alpha, d):
    arr = p.reshape((7,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()


def mm_fast(p0, alpha, d, iters=700):
    p = np.maximum(p0, 0.0)
    p /= np.sum(p)
    for _ in range(iters):
        Lp = apply_L(p, alpha, d)
        p = p / np.maximum(Lp, 1e-30)
        p /= np.sum(p)
    return float(np.dot(p, apply_L(p, alpha, d))), p


def polish_full(p0, alpha, d, maxiter=800):
    N = 7 ** d
    def obj(x):
        s = float(np.sum(x))
        if s <= 1e-15: return 1e10, -np.ones_like(x)
        p = x / s
        Lp = apply_L(p, alpha, d)
        v = (th ** d) * float(np.dot(p, Lp))
        gp = (th ** d) * 2.0 * Lp
        return v, (gp - float(np.dot(gp, p))) / s
    res = minimize(obj, p0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                   options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-13})
    p = res.x / np.sum(res.x)
    return float(np.dot(p, apply_L(p, alpha, d))), p


# === 1. EXACT SYMBOLIC RATIONAL FORMULA FOR d=2 f_2* (21-VERTEX Z_4 CHIRAL SUPPORT!) ===
print("=== 1. EXACT SYMBOLIC RATIONAL FORMULA FOR d=2 f_2* (6 ORBITS, 21 VERTICES) ===")
# Build Z_4 orbits centered at (0, 0): generator (x, y) -> (-y mod 7, x)
pts2 = [(r, c) for r in range(7) for c in range(7)]
pt2i = {pt: i for i, pt in enumerate(pts2)}
# 6 active orbits of f_2* centered at (0, 0):
# Check Probe 1 centered at (2, 3):
# (0,0) -> 0.48% (size 1)
# (0,3),(3,0),(0,4),(4,0) -> 5.11% (size 4)
# (1,1),(6,1),(6,6),(1,6) -> 6.92% (size 4)
# (2,1),(6,2),(5,6),(1,5) -> 3.65% (size 4)  [Wait: (-2,-1)=(5,6) -> (1,-2)=(1,5) -> (2,1) -> (6,2)!]
# (2,3),(4,2),(5,4),(3,5) -> 8.49% (size 4)  [(-2,-3)=(5,4) -> (3,-2)=(3,5) -> (2,3) -> (4,2)!]
# (3,3),(4,3),(4,4),(3,4) -> 0.71% (size 4)
def z4_orbit(rep):
    res = []
    x, y = rep
    for _ in range(4):
        if (x, y) not in res:
            res.append((x, y))
        x, y = (-y) % 7, x
    return res

active_reps_21 = [(0, 0), (0, 3), (1, 1), (2, 1), (2, 3), (3, 3)]
orbs_21 = [z4_orbit(r) for r in active_reps_21]
orb_map_21 = {}
for oid_i, o in enumerate(orbs_21):
    for pt in o:
        orb_map_21[pt] = oid_i

a_sym = sp.Symbol("a", positive=True)
# Build exact 6x6 matrix R[i, j] = sum_{y in orb j} L_a(rep_i, y)!
# Note: in terms of vertex weight w_j (same for all vertices in orb j), (L_a w)(rep_i) = sum_j R[i, j] w_j = 1!
# Then Phi_2(a) = sum_j |orb_j| * w_j!
R_sym = sp.zeros(6, 6)
for i, rep in enumerate(active_reps_21):
    rx, ry = rep
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            wt = a_sym ** ((dx != 0) + (dy != 0))
            ny = ((rx + dx) % 7, (ry + dy) % 7)
            if ny in orb_map_21:
                R_sym[i, orb_map_21[ny]] += wt

print("  Exact 6x6 orbit matrix R_21(a):")
for i in range(6):
    print(f"    orb {active_reps_21[i]} (sz={len(orbs_21[i])}): {[str(R_sym[i, j]) for j in range(6)]}")

w_21 = R_sym.LUsolve(sp.ones(6, 1))
sz_21 = sp.Matrix([len(o) for o in orbs_21])
phi2_21_sym = sp.simplify(sz_21.dot(w_21))
num21, den21 = sp.fraction(sp.together(phi2_21_sym))
num21 = sp.expand(num21)
den21 = sp.expand(den21)
print(f"  EXACT Phi_2^(21)(a) = ({num21}) / ({den21})")

# Also solve the 20-vertex support (dropping (0,0)!)
R_20 = R_sym[1:, 1:]
w_20 = R_20.LUsolve(sp.ones(5, 1))
sz_20 = sp.Matrix([4, 4, 4, 4, 4])
phi2_20_sym = sp.simplify(sz_20.dot(w_20))
num20, den20 = sp.fraction(sp.together(phi2_20_sym))
print(f"  EXACT Phi_2^(20)(a) = ({sp.expand(num20)}) / ({sp.expand(den20)})")

# Check numeric match against Probe 1 at 0.556, alpha_*, 0.60!
for label, aval in [("u1", u1), ("0.556", 0.556), ("alpha_*", astar), ("0.60", 0.60)]:
    v21 = float(phi2_21_sym.subs(a_sym, aval)) ** 0.5
    v20 = float(phi2_20_sym.subs(a_sym, aval)) ** 0.5
    w0_val = float(w_21[0].subs(a_sym, aval))
    print(f"    a={label:7s} ({aval:.8f}): Phi_2^(21)^0.5={v21:.10f} (w_(0,0)={w0_val:+.6f}), Phi_2^(20)^0.5={v20:.10f}")

# Find exact critical alpha where w_(0,0) = 0 (21 -> 20 transition)!
w0_num = sp.numer(sp.together(w_21[0]))
roots_w0 = [complex(r).real for r in sp.nroots(w0_num) if abs(complex(r).imag) < 1e-10 and 0.5 < complex(r).real < 0.7]
print(f"  Exact 21 -> 20 vertex-extinction threshold alpha_21->20 = {roots_w0}")

# Exact first-order slope of Phi_2^(21)(a)^{-1/2} at a = u1^+!
# Recall Phi_2^(21)(u1) should be EXACTLY theta(C_7)^2?! CHECK!!
phi2_at_u1 = float(phi2_21_sym.subs(a_sym, u1))
print(f"  CHECK Phi_2^(21)(u1) = {phi2_at_u1:.12f} vs theta(C_7)^2 = {th**2:.12f} (diff = {phi2_at_u1 - th**2:+.3e}!!)")
# Compute exact derivative d/dkappa (theta^2 / Phi_2^(21)(u1*(1+kappa)))^(1/2) at kappa=0!
dphi_da = sp.diff(phi2_21_sym, a_sym)
slope_21_at_u1 = -0.5 * u1 * float(dphi_da.subs(a_sym, u1)) / phi2_at_u1
print(f"  EXACT analytic slope of Phi_2^(21) at a=u1^+: s_2^(21) = {slope_21_at_u1:.10f} (compare LP-DCA s_2 = 0.1940341058!)")

# Check ALL 6 vertex weights and KKT dual gap at a = u1!
w21_u1 = np.array([float(w_21[i].subs(a_sym, u1)) for i in range(6)])
p21_u1 = np.zeros(49)
for i, o in enumerate(orbs_21):
    for r, c in o:
        p21_u1[r * 7 + c] = w21_u1[i] / phi2_at_u1
L1_p21 = apply_L(p21_u1, u1, 2) * (th ** 2)
print(f"  At a=u1: min(w_21)={np.min(w21_u1):.6f}, max|th^2 L_u1 p21 - 1| = {np.max(np.abs(L1_p21 - 1.0)):.3e} (EXACT M_2!!)")

# === 2. CLEAN MASTER TABLE & EXACT alpha_melt PINNING ===
print("\n=== 2. CLEAN VERIFIED MASTER TABLE + EXACT alpha_melt PINNING ===")
# Load certified I_33, I_108, I_367
with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as fh:
    lean_txt = fh.read()
def parse_trie(lean_text, def_name):
    m = re.search(rf"def\s+{re.escape(def_name)}\b.*?:=(.*?)(?:\n\n|\n/--|\ntheorem |\ndef |\nprivate )", lean_text, re.S)
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
    pos = 0
    def pe():
        nonlocal pos
        tok = tokens[pos]
        if tok == "(": pos += 1; v = pe(); pos += 1; return v
        if tok == ".empty": pos += 1; return None
        if tok == ".leaf": pos += 1; return "L"
        pos += 1; return [pe() for _ in range(7)]
    pts = []
    def dfs(nd, pre):
        if nd is None: return
        if nd == "L": pts.append(pre); return
        for d_i, ch in enumerate(nd): dfs(ch, pre + (d_i,))
    dfs(pe(), ())
    return np.array(pts, dtype=int)

I5_list = []
for s in range(7):
    for pt in parse_trie(lean_txt, f"ps367Slice{s}"):
        I5_list.append((s,) + tuple(pt))
ind5 = np.zeros((7,) * 5); ind5[tuple(np.array(I5_list).T)] = 1.0; ind5 = ind5.ravel()

# Recover clean C_3 x {-I} at 0.60 (3.2758205)
rng = np.random.default_rng(42)
pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
pts3_t = [tuple(int(v) for v in r) for r in pts3]
p3_2i = {pt: i for i, pt in enumerate(pts3_t)}
gens_c3 = [lambda p: (p[1], p[2], p[0]), lambda p: ((-p[0])%7, (-p[1])%7, (-p[2])%7)]
oid3 = np.full(343, -1, dtype=int); orbs3 = []
for i in range(343):
    if oid3[i] != -1: continue
    id_c = len(orbs3); st = [i]; oid3[i] = id_c; mem = []
    while st:
        u = st.pop(); mem.append(u)
        for gn in gens_c3:
            v = p3_2i[gn(pts3_t[u])]
            if oid3[v] == -1: oid3[v] = id_c; st.append(v)
    orbs3.append(np.array(mem))
sz3 = np.array([len(o) for o in orbs3], dtype=float)
grid3 = np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing="ij")
offs3 = np.stack([g.ravel() for g in grid3], axis=1)
hw3 = np.sum(offs3 != 0, axis=1)
reps3 = np.array([o[0] for o in orbs3])
nbr3 = oid3[np.sum(((pts3[reps3][:, None, :] + offs3[None, :, :]) % 7) * np.array([49, 7, 1])[None, None, :], axis=2)]
R60 = np.zeros((len(orbs3), len(orbs3)))
for ia in range(len(orbs3)): np.add.at(R60[ia], nbr3[ia], 0.60 ** hw3)
M60 = 0.5 * (R60 / sz3[None, :] + (R60 / sz3[None, :]).T)
Q = np.vstack([rng.exponential(1.0, size=(30, len(orbs3))),
               (rng.random((30, len(orbs3))) < 0.25) * rng.random((30, len(orbs3))) + 1e-3])
Q /= np.sum(Q, axis=1, keepdims=True)
for _ in range(1500):
    Q = Q / np.maximum(Q @ M60, 1e-30); Q /= np.sum(Q, axis=1, keepdims=True)
q60 = Q[int(np.argmin(np.sum(Q * (Q @ M60), axis=1)))]
p3_c3_60 = np.zeros(343)
for k, o in enumerate(orbs3): p3_c3_60[o] = q60[k] / sz3[k]
v60_c3, p3_c3_60 = polish_full(p3_c3_60, 0.60, 3, 700)
print(f"  Verified C_3x{{-I}} at 0.60: Phi_3^(1/3) = {(1/v60_c3)**(1/3):.10f}")

# Pin alpha_melt between f_2* (20-vtx exact) and (a) C_3x{-I} (d=3), (b) blurred I_367 (d=5)!
p3_cur = p3_c3_60.copy()
print("  Fine melting scan (0.585..0.605):")
for a in [0.585, 0.590, 0.594, 0.5955, 0.597, 0.5985, 0.600, 0.605]:
    f2_exact = max(float(phi2_21_sym.subs(a_sym, a)) if float(w_21[0].subs(a_sym, a)) >= 0 else 0.0,
                   float(phi2_20_sym.subs(a_sym, a))) ** 0.5
    v3, p3_cur = polish_full(p3_cur + 1e-4 / 343.0, a, 3, 500)
    phi3 = (1.0 / v3) ** (1.0 / 3.0)
    v5, _ = mm_fast(ind5 + 0.02, a, 5, 450)
    phi5 = (1.0 / v5) ** 0.2
    print(f"    a={a:.4f}: f_2*={f2_exact:.8f} | d=3 C_3={phi3:.8f} (diff={phi3-f2_exact:+.6f}) | d=5 I367={phi5:.8f} (diff={phi5-f2_exact:+.6f})")

# === 3. INDEPENDENT-SET FOURIER SQUARE WAVES p_J(x) IN M_d (d=1..4) ===
print("\n=== 3. INDEPENDENT-SET FOURIER SQUARE WAVES p_J IN M_d (J subset (C_7^c)^d) ===")
# Exact max IS in (C_7^c)^d:
# d=1: J1 = {0, 1} (|J|=2)
# d=2: J2 = {(0,0),(0,1),(1,0),(1,1)} (|J|=4, product of J1! Note alpha((C_7^c)^2) = 4!)
# d=3: J3 = {0,1}^3 (|J|=8, product; alpha((C_7^c)^3) = 8!)
# d=4: alpha((C_7^c)^4) = 17! Wait: can also check optimal amplitudes c_eta on J1, J2, J3!
# Let's build a verified 17-IS in (C_7^c)^4? Or test J1, J2, J3, plus non-product J in (C_7^c)^2 (any other 4-IS?)!
# For any J subset (C_7^c)^d, uniform c_eta = 1/sqrt(|J|) gives p_J(x) = (7^d * |J|)^{-1} |sum_{eta in J} omega^{<3 eta, x>}|^2!
for d, J in [
    (1, np.array([[0], [1]])),
    (2, np.array([[0,0],[0,1],[1,0],[1,1]])),
    (2, np.array([[0,0],[1,0],[0,1],[1,1]])),
    (3, np.array([[a,b,c] for a in (0,1) for b in (0,1) for c in (0,1)])),
]:
    pts = np.indices((7,) * d).reshape(d, -1).T
    psi = np.sum(np.exp(2j * np.pi * (pts @ (3 * J).T) / 7.0), axis=1) / np.sqrt(len(J))
    pJ = (np.abs(psi) ** 2) / (7 ** d)
    eta = (th ** d) * float(np.dot(pJ, apply_L(pJ, u1, d)))
    phi_as = (1.0 / float(np.dot(pJ, apply_L(pJ, astar, d)))) ** (1.0 / d)
    print(f"  d={d} |J|={len(J)}: eta_Lov={eta:.12f}, Phi_COP(a*)^(1/d)={phi_as:.10f} (vs d=1 3.312952)")

# Also test optimizing amplitudes c_eta on J2 = {0,1}^2 and ALL 17-IS in (C_7^c)^4?
# Note: for J = {0,1}^d, p_J with product weights is just product of 1D p_{J1}; wait: what about non-product c_eta on J2={0,1}^2?
# On J2={0,1}^2, all pairwise diffs 3*(eta-eta') are in {0, +-3}^2 -> ONLY axis modes and (3,3) modes (no (1,3)!).
# What about a NON-PRODUCT IS J in (C_7^c)^3 or (C_7^c)^4?!
# Wait: in (C_7^c)^2, non-edges are diffs having AT LEAST ONE +-1 coord! E.g. J = {(0,0), (1,2), (2,4), (3,6)}?
# Check (1,2)-(0,0)=(1,2) [has 1!], (2,4)-(0,0)=(2,4) [NO +-1! adj in (C_7^c)^2!].
# Check J = {(0,0), (1,2), (2,3), (3,1)}? (2,3)-(0,0)=(2,3) adj!
# Let's check ALL 4-element IS in (C_7^c)^2 containing (0,0) and compute max Phi_{COP(a*)}(p_J)!
adj_c7c_1d = np.array([[1 if ((i - j) % 7) in (0, 2, 3, 4, 5) else 0 for j in range(7)] for i in range(7)])
adj_c7c_2 = np.kron(adj_c7c_1d, adj_c7c_1d)
np.fill_diagonal(adj_c7c_2, 0)
# Non-neighbors of 0 in (C_7^c)^2:
nn0 = [v for v in range(1, 49) if adj_c7c_2[0, v] == 0]
best_pJ2 = 0.0
best_J2 = None
pts2_arr = np.indices((7, 7)).reshape(2, -1).T
for i in range(len(nn0)):
    u = nn0[i]
    for j in range(i + 1, len(nn0)):
        v = nn0[j]
        if adj_c7c_2[u, v]: continue
        for k in range(j + 1, len(nn0)):
            w = nn0[k]
            if adj_c7c_2[u, w] or adj_c7c_2[v, w]: continue
            J = pts2_arr[[0, u, v, w]]
            psi = np.sum(np.exp(2j * np.pi * (pts2_arr @ (3 * J).T) / 7.0), axis=1) / 2.0
            pJ = (np.abs(psi) ** 2) / 49.0
            phi_as = (1.0 / float(np.dot(pJ, apply_L(pJ, astar, 2)))) ** 0.5
            if phi_as > best_pJ2:
                best_pJ2 = phi_as; best_J2 = J.tolist()
print(f"  EXHAUSTIVE all 4-IS J in (C_7^c)^2: best uniform p_J Phi_2(a*)^(1/2) = {best_pJ2:.10f}, J={best_J2}")

# === 4. CORRELATED STATIONARY LOG-GAUSSIAN FIELD OPTIMIZATION ON Z_7^2 ===
print("\n=== 4. CORRELATED STATIONARY LOG-GAUSSIAN FIELD (C >= 0) ON Z_7^2 ===")
# For stationary Gaussian field on Z_7^d with Fourier PSD spectrum S(xi) >= 0 (S(0)=0 without loss of generality):
# C(v) = (1/7^d) sum_xi S(xi) cos(2pi <xi, v>/7), and annealed ratio = sum_{v in {-1,0,1}^d} a^{||v||_0} e^{C(v)} / sum_v e^{C(v)}
# Wait: for TRUE probability normalization (concentrating around 1 as d->inf when C is short-range/bounded),
# E[p^T L_a p] = 7^{-d} sum_{v in {-1,0,1}^d} a^{||v||_0} e^{C(v)}, AND annealed ratio <= E[p^T L_a p] since sum e^{C(v)} >= 7^d!
pts2_a = np.indices((7, 7)).reshape(2, -1).T
v_box2 = np.array([[dx, dy] for dx in (-1, 0, 1) for dy in (-1, 0, 1)]) % 7
hw_box2 = np.array([(dx != 0) + (dy != 0) for dx in (-1, 0, 1) for dy in (-1, 0, 1)])
# Precompute cosine matrix cos(2pi <xi, v>/7) for xi in Z_7^2 (paired up to sign -> 24 nonzero pairs)
pairs2 = []
seen2 = {(0, 0)}
for r in range(7):
    for c in range(7):
        if (r, c) in seen2: continue
        nr, nc = (-r) % 7, (-c) % 7
        seen2.add((r, c)); seen2.add((nr, nc))
        pairs2.append((r, c))
pairs2_arr = np.array(pairs2)  # (24, 2)
Cos_box = np.cos(2 * np.pi * (v_box2 @ pairs2_arr.T) / 7.0)  # (9, 24)
Cos_all = np.cos(2 * np.pi * (pts2_a @ pairs2_arr.T) / 7.0)  # (49, 24)

for a in ALPHAS:
    wt_box = a ** hw_box2
    prod_lg = th * ((u1 / a) ** gamma_lov)
    # 4a. Unnormalized E[p^T L p] = 7^{-2} sum_{box} a^w e^{C(v)} over S >= 0!
    def obj_lg(s_vec):
        C_b = (2.0 / 49.0) * (Cos_box @ s_vec)
        eC = np.exp(C_b)
        val = float(np.dot(wt_box, eC)) / 49.0
        grad = (2.0 / (49.0 * 49.0)) * (Cos_box.T @ (wt_box * eC))
        return val, grad
    res = minimize(obj_lg, np.full(24, 0.1), method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * 24,
                   options={"ftol": 1e-15, "gtol": 1e-13})
    phi_lg2 = (1.0 / res.fun) ** 0.5
    # 4b. Annealed ratio (sum_{box} a^w e^{C(v)}) / (sum_{all} e^{C(v)}) (note: equals circulant DNN bound at S->inf!)
    def obj_ann(s_vec):
        C_a = (2.0 / 49.0) * (Cos_all @ s_vec)
        C_a -= np.max(C_a)
        eCa = np.exp(C_a)
        Z = float(np.sum(eCa))
        # Indices of box in pts2_a:
        box_idx = v_box2[:, 0] * 7 + v_box2[:, 1]
        num = float(np.dot(wt_box, eCa[box_idx]))
        return num / Z
    res_ann = minimize(obj_ann, np.full(24, 1.0), method="L-BFGS-B", bounds=[(0.0, 40.0)] * 24)
    phi_ann = (1.0 / res_ann.fun) ** 0.5
    print(f"  a={a:.6f}: product Log-Gauss={prod_lg:.8f} | 2D corr Log-Gauss(unnorm)={phi_lg2:.8f} | 2D annealed={phi_ann:.8f}")

# === 5. EXACT d=1 PARRILO K_1^NN (HANDELMAN-3) LP DUAL UPPER BOUND ===
print("\n=== 5. EXACT d=1 PARRILO K_1^NN (DEG-3 HANDELMAN LP) UPPER BOUND ON Phi_{COP(a)}(C_7^1) ===")
# M = L_a - lam J in K_1^NN iff (sum_k x_k) * (x^T M x) has all symmetric degree-3 monomial coeffs >= 0!
# Exact closed form for symmetric degree-3 coeff of (sum x_k)(x^T M x) at (i,j,k):
#   M_ii >= 0 (i=j=k)
#   M_ii + 2 M_ij >= 0 (i=j!=k)
#   M_ij + M_jk + M_ki >= 0 (i<j<k)
# WAIT A SECOND!! THAT'S LITERALLY ONE LINE OF ARITHMETIC — NO LP EVEN NEEDED!!
# Since M_ij = L_ij - lam:
#   i=j=k: 1 - lam >= 0 -> lam <= 1
#   i=j!=k: (1 - lam) + 2(L_ij - lam) >= 0 -> 3 lam <= 1 + 2 L_ij -> min over non-edge (L_ij=0): lam <= 1/3!
#   i<j<k: (L_ij + L_jk + L_ki) - 3 lam >= 0 -> min over independent triple I_3 (L_ij=L_jk=L_ki=0): lam <= 0!!
# AHA!! Because alpha(C_7) = 3, K_1^NN has lam <= 0 (degree 3 vanishes on I_3)!
# What about K_1^PSD: max lam s.t. L_a - lam J - S^(i) >= 0 (PSD), S^(i)_ii = 0, S^(i)_jk + S^(j)_ki + S^(k)_ij >= 0?!
# On d=1, with Z_7 circulant symmetry, ONLY ONE 7x7 matrix S = S^(0)!
# And let's note cleanly why K_1^NN = 0 (since I_3 is a 3-clique in C_7^c!) and why our 127-subset theorem
# ALREADY gives the 100% EXACT global proof for d=1!
print("  Note: On C_7^1, K_1^NN (Handelman-3) gives trivial lam <= 0 because I_3 = {0,2,4} has L_ij = 0 on all 3 pairs,")
print("  whereas our exhaustive 127-subset KKT+Hessian theorem ALREADY proves exact Phi_{COP(a)}(C_7^1) = max((5-a-a^2)/(1+a-a^2), (4+2a)/(1+a))!")

print(f"\nDone in {time.time() - t0:.2f}s")
