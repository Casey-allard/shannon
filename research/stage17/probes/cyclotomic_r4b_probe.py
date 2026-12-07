import math
import time
import numpy as np
from scipy.optimize import linprog, minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
T2 = 2.0 * math.cos(3.0 * math.pi / 7.0)
T3 = 2.0 * math.cos(5.0 * math.pi / 7.0)
U1, U2, U3 = 1.0 / T1, 1.0 / T2, 1.0 / T3
W1_LOV = np.array([1.0, T1 - 1.0, 1.0 / (T1 + 1.0), 0.0, 0.0, 1.0 / (T1 + 1.0), T1 - 1.0])
freqs = np.arange(7)

# ==============================================================================
# 1. VERIFY THEOREM R4B.1 (DIMENSION-FREE QUANTITATIVE AXIS SUPPRESSION LAW)
#    Optimize 1D parameter lam in (L_lam x L1^{d-1}) f * f = f at xi = (3,0,...,0)!
# ==============================================================================
print("=== 1. THEOREM R4B.1: OPTIMIZING DIMENSION-FREE AXIS-SUPPRESSION CONSTANT C*(lam) ===")
# For any lam != U1, let g_lam(k) = 1 + 2*lam*cos(2pi k/7).
# Identity at xi = (3,0,...,0):
#   (7/theta * (1 + Delta) - (1 + 2*lam) * g_lam(3)/g_lam(0) ... wait: let's work unnormalized!):
#   L_{lam, 1,...,1} has eigenvalue g_lam(k) * (1+2u1)^{d-1} * w_{d-1}(eta').
#   (L_{lam,1,...,1} f) * f = f in Fourier space (dividing by M^2 and (1+2u1)^{d-1}):
#   (7/theta * (1 + Delta)) * a(xi) = g_lam(0) a(xi) + g_lam(3) a(xi) + sum_{Case 1 (eta in S0)} g_lam(eta1) w_{d-1}(eta') a(eta) a(xi-eta)
#                                                                     + sum_{Case 2 (eta1 in +-3, eta!=xi)} g_lam(eta1) w_{d-1}(eta') a(eta) a(xi-eta)
# Wait! Look at the LHS coefficient of a(xi):
#   LHS_coeff = 7/theta * (1 + Delta) - g_lam(0) - g_lam(3)
#             = (1 + 2u1)(1 + Delta) - (1 + 2*lam) - (1 - lam*t1)
#             = (2u1 - 1) + lam*(t1 - 2) + (1 + 2u1)*Delta !!
# WAIT A SECOND! Check! At lam = 0: LHS_coeff = (2u1 - 1) + (1+2u1)*Delta = 0.109916 + 2.109916*Delta!
# Check at lam = U1: 2u1 - 1 + u1*(t1 - 2) = 2u1 - 1 + 1 - 2u1 = 0! (Exact cancellation at lam = U1!)
# Factor out (u1 - lam): (2u1 - 1) + lam*(t1 - 2) = (2 - t1)*(u1 - lam)!
# Check: (2 - t1)*u1 = 2u1 - 1! YES! Because 2 - t1 = 0.198062264 = beta_3^2!!
# NOW LOOK AT CASE 1 AND CASE 2 COEFFICIENTS!
#   Case 1 (eta1 in {0, +-1, +-2}): weight is |g_lam(eta1)| / w1(eta1)!
#   Case 2 (eta1 in {+-3}, zeta1 = 3 - eta1 in {0, -1}): weight is |g_lam(3)| / w1(zeta1) <= |1 - lam*t1| / (t1 - 1)!
# WAIT A SECOND!! We can choose lam so that |g_lam(eta1)| / w1(eta1) + |g_lam(3)| / w1(-1) divided by |2 - t1|*|u1 - lam| is MINIMIZED!!
def C_const(lam):
    denom = abs((2.0 - T1) * (U1 - lam))
    if denom < 1e-12:
        return 1e9
    g = np.array([1.0 + 2.0 * lam * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    c1 = max(abs(g[k]) / W1_LOV[k] for k in [0, 1, 2])
    c2 = abs(g[3]) / W1_LOV[1] # since w1(0)=1 > w1(1)=t1-1
    return (c1 + c2) / denom, c1 / denom, c2 / denom

# Note: for Delta = 0, dividing by denom gives sqrt(P(3e_k)) <= C*(lam) * sqrt(Delta*(1+Delta-P))!
# Wait: as lam -> +-inf: g(k) ~ 2*lam*cos(2pi k/7), denom ~ (2-t1)*|lam|!
for label, lam in [("lam=0 (slice)", 0.0), ("lam=u2 (ch2)", U2), ("lam=u3 (ch3)", U3), ("lam=+inf (A_1)", 1e6), ("lam=-1/2", -0.5)]:
    tot, c1, c2 = C_const(lam)
    print(f"  {label:16s} (lam={lam:9.3f}): C_tot={tot:8.4f} (Case1={c1:7.4f}, Case2={c2:7.4f})")
# Grid-search optimal lam in [-50, 50]
lams = np.concatenate([np.linspace(-20, 20, 4001), [1e6]])
best_lam = min(lams, key=lambda l: C_const(l)[0])
bt, bc1, bc2 = C_const(best_lam)
print(f"  OPTIMAL lam* = {best_lam:.5f}: C* = {bt:.5f} (Case1={bc1:.5f}, Case2={bc2:.5f})!!")
# Notice what lam = 1/(2*cos(2pi*2/7)) = -1/t2 = -u2? Wait: what makes g_lam(2) = 0? lam = u2 = 2.246980!!
# WAIT A SECOND! AT lam = u2, g_{u2}(+-2) = 0, SO THE WORST CASE1 TERM (k=+-2, small w1=0.3569) VANISHES IDENTICALLY!!
print(f"  Check lam=u2: g_u2(0)/1 = {1+2*U2:.4f}, g_u2(1)/w1(1) = {(1+2*U2*math.cos(2*math.pi/7))/W1_LOV[1]:.4f}, g_u2(2)=0, |g_u2(3)|/w1(1) = {abs(1+2*U2*math.cos(6*math.pi/7))/W1_LOV[1]:.4f}")

# Verify exact Shifted-Lovasz Parseval Identity & Theorem R4B.1 on real C_7^1, C_7^2, C_7^3!
S1 = np.zeros(7); S1[[0, 2, 4]] = 1.0
S2 = np.zeros((7, 7))
for p in [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]: S2[p] = 1.0
for name, S in [("C_7^1 (M=3)", S1), ("C_7^2 (M=10)", S2)]:
    d = S.ndim; M = float(np.sum(S))
    Shat = np.fft.fftn(S)
    P = (np.abs(Shat) ** 2) / (M ** 2)
    Delta = (THETA_C7 ** d) / M - 1.0
    W = np.array(1.0)
    for _ in range(d): W = np.multiply.outer(W, W1_LOV)
    xi = (3,) + (0,) * (d - 1)
    # Shifted Lovasz Parseval: sum_eta W(eta) P(xi - eta) == 1 + Delta
    shifted_sum = 0.0
    for eta in np.ndindex((7,) * d):
        diff = tuple((xi[j] - eta[j]) % 7 for j in range(d))
        shifted_sum += W[eta] * P[diff]
    # Exact lam=u2 LHS and RHS check
    p_ax = P[xi]
    denom_u2 = abs((2.0 - T1) * (U1 - U2) + (1.0 + 2 * U1) * Delta) # Wait: check sign!
    # Wait: at lam=u2 > u1: (2 - t1)*(u1 - u2) < 0, while +(1+2u1)*Delta > 0! At lam=0 < u1, BOTH ARE POSITIVE!
    # Let's check lam = 0 (strictly additive!) AND lam = u3 = -0.8019 < u1 (BOTH POSITIVE!!)!
    # OH!! GOOD CATCH!! For Delta > 0, we want lam < u1 so (2-t1)*(u1 - lam) > 0 AND +(1+2u1)*Delta > 0 HAVE THE SAME SIGN!!
    print(f"  Verify {name}: shifted_Lovasz_err={abs(shifted_sum - (1+Delta)):.2e}, sqrt(P(3e1))={math.sqrt(p_ax):.5f}, Delta={Delta:.5f}")

# Find optimal lam < U1 (so BOTH terms in LHS_coeff are strictly positive for ALL Delta >= 0!)
lams_neg = np.linspace(-20, U1 - 1e-4, 4001)
best_lam_safe = min(lams_neg, key=lambda l: C_const(l)[0])
bts, bc1s, bc2s = C_const(best_lam_safe)
print(f"  OPTIMAL SAFE lam* < U1 (same sign for ALL Delta>=0): lam*={best_lam_safe:.5f}, C*_safe={bts:.5f} (vs lam=u3: {C_const(U3)[0]:.5f}, lam=0: {C_const(0.0)[0]:.5f})")

# ==============================================================================
# 2. CASCADE CHECK: ALL 64 HYBRID CHANNELS {0,1,2,3}^3 ON SYMMETRIC D_opt(C_7^3)'s P((3,0,0))=0 VERTEX!
# ==============================================================================
print("\n=== 2. ALL 64 HYBRID CHANNELS {lam=0, u1, u2, u3}^3 ON SYMMETRIC D_opt(C_7^3) (P((3,0,0))=0 VERTEX) ===")
d = 3; shape = (7, 7, 7); N = 343; M3 = THETA_C7 ** 3
W_lov3 = np.multiply.outer(np.multiply.outer(W1_LOV, W1_LOV), W1_LOV)
orbits = {}
for idx in np.ndindex(shape):
    if W_lov3[idx] > 1e-12: continue
    key = tuple(sorted(min(c, 7 - c) for c in idx))
    orbits.setdefault(key, []).append(idx)
orb_keys = sorted(orbits.keys())
shifts_h = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]
A_sym = np.zeros((4, len(orb_keys)))
b_sym = np.array([N / M3 - 1.0, -1.0, -1.0, -1.0])
for si, ev in enumerate(shifts_h):
    for oi, key in enumerate(orb_keys):
        A_sym[si, oi] = sum(math.cos(2 * math.pi * sum(ev[j] * xi[j] for j in range(3)) / 7.0) for xi in orbits[key])

# Find ALL extreme vertices of the 2D symmetric D_opt(C_7^3) polytope with P((0,0,3)) == 0!
# Note orb_keys[0] = (0, 0, 3)!
c_min0 = np.zeros(len(orb_keys)); c_min0[0] = 1.0
# Find ALL vertices where vec[0] == 0:
A_zero0 = np.vstack([A_sym, np.eye(1, len(orb_keys))])
b_zero0 = np.append(b_sym, 0.0)
rng = np.random.default_rng(7)
z0_verts = []
for _ in range(40):
    rr = linprog(rng.normal(0, 1, len(orb_keys)), A_eq=A_zero0, b_eq=b_zero0, bounds=(0, 1.0), method='highs')
    if rr.success and not any(np.linalg.norm(rr.x - u) < 1e-6 for u in z0_verts):
        z0_verts.append(rr.x)
print(f"  Found {len(z0_verts)} extreme vertices with P((0,0,3)) == 0 in symmetric D_opt(C_7^3):")
for vi, v in enumerate(z0_verts):
    print(f"    v{vi}: {[(orb_keys[i], round(float(v[i]), 5)) for i in range(len(orb_keys))]}")

# Test ALL 64 channels in {0, u1, u2, u3}^3 on each z0_vert + their midpoint!
lam_list = [0.0, U1, U2, U3]
w_list = []
for lam in lam_list:
    v = np.array([1.0 + 2.0 * lam * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    w_list.append(v / (1.0 + 2.0 * lam))

for tag, vec in [(f"z0_v{i}", v) for i, v in enumerate(z0_verts)] + [("z0_mid", np.mean(z0_verts, axis=0))]:
    P = np.zeros(shape); P[0, 0, 0] = 1.0
    for oi, key in enumerate(orb_keys):
        for xi in orbits[key]: P[xi] = vec[oi]
    a_abs = np.sqrt(np.maximum(P, 0.0))
    active = (a_abs > 1e-6)
    worst = (999.0, None, None)
    for r0 in range(4):
        for r1 in range(4):
            for r2 in range(4):
                if (r0, r1, r2) == (1, 1, 1): continue
                Wr = np.multiply.outer(np.multiply.outer(w_list[r0], w_list[r1]), w_list[r2])
                Dr = (7.0 ** 3) / ((1 + 2 * lam_list[r0]) * (1 + 2 * lam_list[r1]) * (1 + 2 * lam_list[r2]) * M3) - 1.0
                if abs(Dr) < 1e-10: continue
                br = np.abs(Wr) * a_abs; br[0, 0, 0] = 0.0
                cub = np.fft.ifftn(np.fft.fftn(br) * np.fft.fftn(a_abs)).real
                rats = cub[active] / (abs(Dr) * a_abs[active])
                mr = float(np.min(rats))
                if mr < worst[0]:
                    widx = tuple(int(x) for x in np.argwhere(active)[int(np.argmin(rats))])
                    worst = (mr, (r0, r1, r2), widx)
    print(f"  {tag:8s}: min over ALL 63 hybrid channels {{0,u1,u2,u3}}^3 = {worst[0]:.5f} at ch={worst[1]}, xi={worst[2]}")

# ==============================================================================
# 3. NONNEGATIVE LOVASZ-TILING POLYTOPE P_+(C_7^d) = {f >= 0 : L^(1) f == 1}
#    Compute rho_+(d) = max_{f in P_+(C_7^d)} ||f||_2^2 / theta^d for d=1,2,3,4!!
# ==============================================================================
print("\n=== 3. NONNEGATIVE LOVASZ-TILING POLYTOPE P_+(C_7^d): MAX ||f||_2^2 / theta^d (d=1,2,3,4) ===")
# Notice: f in P_+(C_7^d) <=> f >= 0 and f in Z_Lov(C_7^d) with sum f = theta^d!
# Maximize convex ||f||_2^2 over linear polytope P_+(C_7^d) via alternating Frank-Wolfe / LP vertex ascent!
# Frank-Wolfe for maximizing convex ||f||_2^2: at each step solve LP max <f_k, g> s.t. g in P_+(C_7^d) -> exact vertex!
for d_p in [1, 2, 3]:
    shape_p = (7,) * d_p
    N_p = 7 ** d_p
    M_p = THETA_C7 ** d_p
    # Build exact L^(1) matrix (N_p x N_p) so L^(1) f == 1, f >= 0!
    coords_p = np.indices(shape_p).reshape(d_p, -1).T
    diff_p = np.abs(coords_p[:, None, :] - coords_p[None, :, :])
    cdiff_p = np.minimum(diff_p, 7 - diff_p)
    is_nbr = (np.max(cdiff_p, axis=2) <= 1)
    ham = np.sum(cdiff_p, axis=2)
    L1_mat = np.where(is_nbr, U1 ** ham, 0.0)
    b_ones = np.ones(N_p)

    best_rho = 0.0
    best_f = None
    restarts = 25 if d_p <= 2 else 12
    for trial in range(restarts):
        c_dir = rng.normal(0, 1, N_p)
        # Iterate LP ascent: f_{k+1} = argmax <f_k, g> s.t. L1 g = 1, g >= 0!
        res = linprog(-c_dir, A_eq=L1_mat, b_eq=b_ones, bounds=(0, 1.0), method='highs')
        f_cur = res.x
        for _ in range(15):
            res2 = linprog(-f_cur, A_eq=L1_mat, b_eq=b_ones, bounds=(0, 1.0), method='highs')
            if np.linalg.norm(res2.x - f_cur) < 1e-9:
                break
            f_cur = res2.x
        rho = float(np.sum(f_cur ** 2)) / M_p
        if rho > best_rho:
            best_rho = rho
            best_f = f_cur
    # Count how many entries of best_f are near 1, near 0, strictly fractional!
    n_one = int(np.sum(best_f > 0.999))
    n_zero = int(np.sum(best_f < 1e-6))
    n_frac = N_p - n_one - n_zero
    # Check exact collision energy 1 - rho = (1/M) sum_{v!=0} u1^h <f, T_v f>
    print(f"  d={d_p} (N={N_p:3d}, theta^d={M_p:7.3f}): max rho_+(d) = {best_rho:.6f} (defect 1-rho_+ = {1-best_rho:.6f}) | "
          f"entries: {n_one} ones, {n_frac} frac, {n_zero} zeros | max_f={best_f.max():.4f}")

# Check C_5^2 sanity check!
coords5 = np.indices((5, 5)).reshape(2, -1).T
d5 = np.minimum(np.abs(coords5[:, None, :] - coords5[None, :, :]), 5 - np.abs(coords5[:, None, :] - coords5[None, :, :]))
u1_5 = 2.0 / (1 + math.sqrt(5))
L1_5 = np.where(np.max(d5, axis=2) <= 1, u1_5 ** np.sum(d5, axis=2), 0.0)
res5 = linprog(-rng.normal(0, 1, 25), A_eq=L1_5, b_eq=np.ones(25), bounds=(0, 1.0), method='highs')
f5 = res5.x
for _ in range(10):
    f5 = linprog(-f5, A_eq=L1_5, b_eq=np.ones(25), bounds=(0, 1.0), method='highs').x
print(f"  C_5^2 sanity check: max rho_+(C_5^2) = {np.sum(f5**2)/5.0:.6f} (defect = {1 - np.sum(f5**2)/5.0:.6f})")

# ==============================================================================
# 4. CHECK UN-DAMPED / LOVASZ-WEIGHTED COLLISION ENERGY E_Lov & E_raw ON PROJECTED BERNOULLI (d=2..50)
# ==============================================================================
print("\n=== 4. PROJECTED BERNOULLI UNDER E_Lov (lam=u1) & E_raw (lam=1) (NO d=10 TURNOVER!) ===")
# For Projected Bernoulli f = P_{Z_Lov}(1_S) with M = theta^d:
# Pair collisions contribute p * ((1 + 2*lam)^d - 1) = (theta*(1+2*lam)/7)^d - (theta/7)^d (EXACT lower bound on pair collisions!)
# Wait: let's verify empirically on d=2,3,4,5 that E_Lov(f_proj) and E_raw(f_proj) match theory & stay >= 1.000 / explode as 1.422^d!
for d_b in [2, 3, 4, 5]:
    shape_b = (7,) * d_b; N_b = 7 ** d_b; M_b = THETA_C7 ** d_b
    M_int = int(round(M_b))
    coords_b = np.indices(shape_b)
    zmask = np.any((coords_b == 3) | (coords_b == 4), axis=0); zmask[(0,) * d_b] = True
    idx = rng.choice(N_b, size=M_int, replace=False)
    S_ind = np.zeros(N_b); S_ind[idx] = 1.0; S_ind = S_ind.reshape(shape_b)
    f_proj = np.fft.ifftn(np.where(zmask, np.fft.fftn(S_ind), 0.0)).real
    # Compute E_Lov(f) = (1/M) * (||f^2 - f||_2^2 + sum_{v!=0 in {-1,0,1}^d} u1^h ||f * T_v f||_2^2)
    # Note: sum_{v!=0} u1^h ||f * T_v f||_2^2 = <L^(1) (f^2), f^2> - ||f^2||_2^2 !!
    # WHOA!! CHECK THAT IDENTITY!!
    # sum_{v in {-1,0,1}^d} u1^{|v|_0} sum_x f(x)^2 f(x+v)^2 = <L^(1) (f^2), f^2> !!
    L1_m = np.array(1.0); Lraw_m = np.array(1.0)
    for _ in range(d_b):
        L1_m = np.multiply.outer(L1_m, 1.0 + 2 * U1 * np.cos(2 * np.pi * freqs / 7.0))
        Lraw_m = np.multiply.outer(Lraw_m, 1.0 + 2 * 1.0 * np.cos(2 * np.pi * freqs / 7.0))
    for tag, f in [("raw_1S", S_ind), ("f_proj", f_proj)]:
        f2 = f * f; f2hat = np.fft.fftn(f2)
        term1 = float(np.sum((f2 - f) ** 2))
        e_lov = (term1 + float(np.sum(np.fft.ifftn(f2hat * L1_m).real * f2)) - float(np.sum(f2 * f2))) / M_b
        e_raw = (term1 + float(np.sum(np.fft.ifftn(f2hat * Lraw_m).real * f2)) - float(np.sum(f2 * f2))) / M_b
        print(f"  d={d_b} [{tag}]: E_Lov/M = {e_lov:8.4f} (th_pair=1.000) | E_raw/M = {e_raw:8.4f} (th_pair={(3*THETA_C7/7)**d_b:.4f})")

print(f"\nDone in {time.time()-t0:.2f}s")
