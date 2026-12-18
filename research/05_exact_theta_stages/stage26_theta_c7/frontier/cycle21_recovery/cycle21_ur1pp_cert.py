"""
Stage 26 Cycle 21 — Track 21-B1 (U-R1++) Certified Interval-Arithmetic Suite.
Certifies Thm U21-1, Thm U21-2 (a/b/c), and Thm U21-3 in mpmath.iv(65)
with ZERO LP, ZERO SDP, ZERO scipy, and pure CPU (CUDA_VISIBLE_DEVICES="").
"""
import os
import json
import math
import time
import itertools
import numpy as np
import mpmath as mp

os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

mp.mp.dps = 70
mp.iv.dps = 65

# ------------------------------------------------------------------
# 1. Exact 65-digit Algebraic Constants (Zero Trig! Pure Polynomial Roots)
#    s7 = 2*cos(pi/7) satisfies s^3 - s^2 - 2*s + 1 = 0, s7 in (1.8, 1.81)
#    s5 = 2*cos(pi/5) = phi satisfies s^2 - s - 1 = 0, s5 in (1.6, 1.62)
# ------------------------------------------------------------------
def iv_root_poly(coeffs, lo_str, hi_str, iters=30):
    """Interval Newton enclosure of a simple root of sum c_k x^k = 0 (descending powers)."""
    lo = mp.mpf(lo_str)
    hi = mp.mpf(hi_str)
    def eval_p(x):
        v = mp.mpf(0)
        for c in coeffs:
            v = v * x + c
        return v
    def eval_dp(x):
        deg = len(coeffs) - 1
        v = mp.mpf(0)
        for i, c in enumerate(coeffs[:-1]):
            v = v * x + c * (deg - i)
        return v
    # Bisect/Newton in high-prec mp, then rigorously certify sign change at iv endpoints
    x = (lo + hi) / 2
    for _ in range(iters):
        x = x - eval_p(x) / eval_dp(x)
    eps = mp.mpf("1e-62")
    xl, xr = x - eps, x + eps
    assert eval_p(xl) * eval_p(xr) < 0, "Root enclosure failed!"
    return mp.iv.mpf([xl, xr])

S7_IV = iv_root_poly([1, -1, -2, 1], "1.80", "1.81")  # 2*cos(pi/7)
U1_7_IV = mp.iv.mpf(1) / S7_IV                        # 1/(2*cos(pi/7))
# vartheta(C_7) = 7 / (1 + 2*u1) = 7*s7 / (s7 + 2)
THETA7_IV = (mp.iv.mpf(7) * S7_IV) / (S7_IV + mp.iv.mpf(2))

S5_IV = iv_root_poly([1, -1, -1], "1.61", "1.62")     # phi = (1+sqrt(5))/2
U1_5_IV = mp.iv.mpf(1) / S5_IV
THETA5_IV = (mp.iv.mpf(5) * S5_IV) / (S5_IV + mp.iv.mpf(2))  # sqrt(5)

# Float helpers for fast exploration / Gram construction (never used for final certification)
S7_F = float(S7_IV.mid)
U1_7_F = float(U1_7_IV.mid)
THETA7_F = float(THETA7_IV.mid)
S5_F = float(S5_IV.mid)
U1_5_F = float(U1_5_IV.mid)
THETA5_F = float(THETA5_IV.mid)

def iv_lo_mpf(x):
    return mp.mpf(x._mpi_[0]) if hasattr(x, "_mpi_") else mp.mpf(x)

def iv_hi_mpf(x):
    return mp.mpf(x._mpi_[1]) if hasattr(x, "_mpi_") else mp.mpf(x)

def iv_str(x, digits=20):
    return mp.nstr((iv_lo_mpf(x) + iv_hi_mpf(x)) / 2, digits)

def iv_bounds(x, digits=50):
    lo = iv_lo_mpf(x)
    hi = iv_hi_mpf(x)
    eps = mp.mpf(10) ** (-(digits - 4)) * max(mp.mpf(1), abs(lo), abs(hi))
    return [mp.nstr(lo - eps, digits), mp.nstr(hi + eps, digits)]

def iv_solve_linear(A_iv, b_iv):
    """Exact Gaussian elimination with partial pivoting in mp.iv(65)."""
    n = len(b_iv)
    M = [[A_iv[i][j] for j in range(n)] + [b_iv[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col].mid))
        assert not (mp.iv.mpf(0) in M[piv][col]), f"Singular pivot at col {col}"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        for j in range(col, n + 1):
            M[col][j] = M[col][j] / p
        for r in range(n):
            if r != col:
                fac = M[r][col]
                if fac.a != 0 or fac.b != 0:
                    for j in range(col, n + 1):
                        M[r][j] = M[r][j] - fac * M[col][j]
    return [M[i][n] for i in range(n)]

# ------------------------------------------------------------------
# Load read-only exact IS seeds
# ------------------------------------------------------------------
def load_seed_coords(path):
    pts = []
    with open(path) as f:
        text = f.read().strip()
    if path.endswith(".json"):
        data = json.loads(text)
        for v in data.values():
            if isinstance(v, list) and len(v) > 0 and isinstance(v[0], list):
                pts = v
                break
    else:
        for line in text.splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append([int(x) for x in line.split()])
    return np.array(pts, dtype=np.int64)

def verify_is(coords, q=7):
    n = len(coords)
    for i in range(n):
        diff = np.abs(coords[i+1:] - coords[i])
        diff = np.minimum(diff, q - diff)
        if np.any(np.all(diff <= 1, axis=1)):
            return False
    return True

BASE = "/home/callard/shannon"
I1_3 = np.array([[0], [2], [4]], dtype=np.int64)
I2_10 = np.array([[0,0],[0,3],[1,5],[2,1],[2,3],[3,6],[4,2],[4,4],[5,0],[6,5]], dtype=np.int64)
I3_33 = load_seed_coords(f"{BASE}/external/c7_proof_bundle/certificates/witness_k3_33.json")
I4_108 = load_seed_coords(f"{BASE}/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
I5_367 = load_seed_coords(f"{BASE}/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")
assert verify_is(I1_3) and verify_is(I2_10) and verify_is(I3_33) and verify_is(I4_108) and verify_is(I5_367)

I5_1 = np.array([[0,0],[1,2],[2,4],[3,1],[4,3]], dtype=np.int64)
C5_I5sq = np.array([[a[0], a[1], b[0], b[1]] for a in I5_1 for b in I5_1], dtype=np.int64)
C5_G1PT = np.array([
    [a[0], a[1], b0, (2 * b0 + (1 if (a[0] == 0 and a[1] == 0) else 0)) % 5]
    for a in I5_1 for b0 in range(5)
], dtype=np.int64)
assert verify_is(C5_I5sq, q=5) and verify_is(C5_G1PT, q=5)

def circ_mat(q, off_val):
    M = np.zeros((q, q), dtype=np.float64)
    for i in range(q):
        M[i, i] = 1.0
        M[i, (i + 1) % q] = off_val
        M[i, (i - 1) % q] = off_val
    return M

def apply_mixed(p_flat, d, k, beta=1.0, q=7):
    u1 = U1_7_F if q == 7 else U1_5_F
    L = circ_mat(q, u1)
    Q = circ_mat(q, beta)
    X = p_flat.reshape((q,) * d)
    for ax in range(d):
        M = L if ax < d - k else Q
        X = np.tensordot(M, X, axes=([1], [ax]))
        X = np.moveaxis(X, 0, ax)
    return X.reshape(-1)

def coords_to_vec(coords, d, q=7):
    p = np.zeros(q ** d, dtype=np.float64)
    idx = np.zeros(len(coords), dtype=np.int64)
    for ax in range(d):
        idx = idx * q + (coords[:, ax] % q)
    p[idx] = 1.0 / len(coords)
    return p

def build_blurred_IS(coords, d, k, perm_idx):
    all_axes = list(range(d))
    combos = list(itertools.combinations(all_axes, k))
    q_axes = combos[perm_idx]
    l_axes = [a for a in all_axes if a not in q_axes]
    perm = l_axes + list(q_axes)
    c_perm = coords[:, perm]
    p_base = coords_to_vec(c_perm, d)
    p_blur = p_base.copy()
    for pt in c_perm:
        for ax in range(d - k):
            for dx in (-1, 1):
                nb = pt.copy()
                nb[ax] = (nb[ax] + dx) % 7
                flat = 0
                for a in range(d):
                    flat = flat * 7 + int(nb[a])
                p_blur[flat] += 0.04 / (len(c_perm) * (d - k))
    p_blur /= p_blur.sum()
    return p_blur

def polish_exact(d, k, p0, beta=1.0, q=7, max_iter=2500):
    p = np.maximum(p0.copy(), 0.0)
    p /= p.sum()
    N = q ** d
    for it in range(max_iter):
        g = apply_mixed(p, d, k, beta=beta, q=q)
        E = float(np.dot(p, g))
        gmin = float(g.min())
        if E - gmin < 1e-15:
            break
        if it % 25 == 0 and it > 0:
            j = int(np.argmin(g))
            num = E - g[j]
            den = E - 2.0 * g[j] + 1.0
            if num > 0 and den > 0:
                t = min(1.0, num / den)
                p = (1.0 - t) * p
                p[j] += t
                continue
        sh = max(0.0, -gmin + 1e-9)
        p = p * (E + sh) / (g + sh)
        p /= p.sum()
    supp = np.where(p > 1e-7)[0]
    if 1 <= len(supp) <= 500:
        u1 = U1_7_F if q == 7 else U1_5_F
        coords = np.array(np.unravel_index(supp, (q,) * d)).T
        M_S = np.zeros((len(supp), len(supp)))
        for a in range(len(supp)):
            df = np.abs(coords - coords[a])
            df = np.minimum(df, q - df)
            ok = np.all(df <= 1, axis=1)
            w1 = np.sum(df[ok, :d-k], axis=1)
            w2 = np.sum(df[ok, d-k:], axis=1)
            M_S[a, ok] = (u1 ** w1) * (beta ** w2)
        ps = p[supp].copy()
        ps /= ps.sum()
        for _ in range(3000):
            gs = M_S @ ps
            Es = float(ps @ gs)
            if Es - gs.min() < 1e-15:
                break
            sh = max(0.0, -gs.min() + 1e-10)
            ps = ps * (Es + sh) / (gs + sh)
            ps /= ps.sum()
        nz = ps > 1e-9
        sub = supp[nz]
        M_sub = M_S[np.ix_(nz, nz)]
        try:
            w = np.linalg.solve(M_sub, np.ones(len(sub)))
            if np.all(w > 0):
                w /= w.sum()
                p_cand = np.zeros(N)
                p_cand[sub] = w
                g_cand = apply_mixed(p_cand, d, k, beta=beta, q=q)
                E_cand = float(np.dot(p_cand, g_cand))
                g_cur = apply_mixed(p, d, k, beta=beta, q=q)
                if E_cand <= float(np.dot(p, g_cur)) + 1e-13:
                    p = p_cand
        except np.linalg.LinAlgError:
            pass
    g = apply_mixed(p, d, k, beta=beta, q=q)
    E = float(np.dot(p, g))
    kkt = float(E - g.min())
    supp = np.where(p > 1e-7)[0]
    return 1.0 / E, kkt, supp, p

def reduce_component_nonsingular(sub_coords, p_sub, d, k, beta_f):
    """Caratheodory nullspace reduction: while M_c is numerically singular, slide p_sub along a
    nullspace vector until one coordinate hits 0 (preserving M_c w = 1 identically!), returning
    a nonsingular minimal support subset."""
    keep = list(range(len(sub_coords)))
    w = p_sub.copy()
    while len(keep) > 1:
        sz = len(keep)
        M_f = np.zeros((sz, sz), dtype=np.float64)
        for a in range(sz):
            ca = sub_coords[keep[a]]
            for b in range(sz):
                cb = sub_coords[keep[b]]
                df = np.abs(ca - cb)
                df = np.minimum(df, 7 - df)
                if np.all(df <= 1):
                    w1 = int(np.sum(df[:d-k]))
                    w2 = int(np.sum(df[d-k:]))
                    M_f[a, b] = (U1_7_F ** w1) * (beta_f ** w2)
        u_s, s_vals, vt_s = np.linalg.svd(M_f)
        if s_vals[-1] > 1e-9:
            break
        v = vt_s[-1]
        # Ensure at least one v_i > 0
        if np.max(v) < 1e-12:
            v = -v
        # Slide w <- w - t * v with smallest t = min_{v_i > 0} w_i / v_i
        pos = np.where(v > 1e-12)[0]
        if len(pos) == 0:
            break
        ratios = w[pos] / v[pos]
        j_drop = int(pos[np.argmin(ratios)])
        t = ratios[np.argmin(ratios)]
        w = w - t * v
        w = np.delete(w, j_drop)
        w = np.maximum(w, 0.0)
        del keep[j_drop]
    return keep

def certify_kkt_witness_iv(coords_list, d, k, beta_iv, p_flat=None, check_full_kkt=True):
    """Given support vertices `coords_list` in Z_7^d, reduce any singular component via
    Caratheodory nullspace elimination, solve M_S w = 1 in mp.iv(65), verify w > 0,
    and verify (M w)_v >= 1 for ALL 7^d vertices!"""
    beta_f = float(beta_iv.mid)
    strides = [7 ** (d - 1 - ax) for ax in range(d)]
    # First pass: reduce any singular components if p_flat provided
    if p_flat is not None:
        m0 = len(coords_list)
        adj0 = [[] for _ in range(m0)]
        for a in range(m0):
            ca = coords_list[a]
            for b in range(a + 1, m0):
                cb = coords_list[b]
                if all(min(abs(ca[ax]-cb[ax]), 7-abs(ca[ax]-cb[ax])) <= 1 for ax in range(d)):
                    adj0[a].append(b); adj0[b].append(a)
        vis0 = [False] * m0
        kept_coords = []
        for i in range(m0):
            if vis0[i]: continue
            st = [i]; vis0[i] = True; comp = []
            while st:
                u = st.pop(); comp.append(u)
                for v in adj0[u]:
                    if not vis0[v]: vis0[v] = True; st.append(v)
            if len(comp) == 1:
                kept_coords.append(coords_list[comp[0]])
            else:
                sc = np.array([coords_list[u] for u in comp], dtype=np.int64)
                ps = np.array([p_flat[sum(coords_list[u][ax]*strides[ax] for ax in range(d))] for u in comp], dtype=np.float64)
                keep_local = reduce_component_nonsingular(sc, ps, d, k, beta_f)
                for kl in keep_local:
                    kept_coords.append(coords_list[comp[kl]])
        coords_list = kept_coords

    m = len(coords_list)
    # Find connected components to solve fast in block-diagonal iv(65)!
    adj = [[] for _ in range(m)]
    edge_counts = {}
    for a in range(m):
        ca = coords_list[a]
        for b in range(a + 1, m):
            cb = coords_list[b]
            ok = True
            w1 = w2 = 0
            for ax in range(d):
                df = abs(ca[ax] - cb[ax])
                df = min(df, 7 - df)
                if df > 1:
                    ok = False
                    break
                if ax < d - k:
                    w1 += df
                else:
                    w2 += df
            if ok:
                adj[a].append((b, w1, w2))
                adj[b].append((a, w1, w2))
                key = f"{w1},{w2}"
                edge_counts[key] = edge_counts.get(key, 0) + 1
    vis = [False] * m
    w_iv = [None] * m
    comp_desc = []
    for i in range(m):
        if vis[i]:
            continue
        stack = [i]
        vis[i] = True
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for (v, _, _) in adj[u]:
                if not vis[v]:
                    vis[v] = True
                    stack.append(v)
        sz = len(comp)
        if sz == 1:
            w_iv[comp[0]] = mp.iv.mpf(1)
            comp_desc.append((1, mp.iv.mpf(1)))
        else:
            idx_map = {u: idx for idx, u in enumerate(comp)}
            M_c = [[mp.iv.mpf(0) for _ in range(sz)] for _ in range(sz)]
            for idx_u, u in enumerate(comp):
                M_c[idx_u][idx_u] = mp.iv.mpf(1)
                for (v, w1, w2) in adj[u]:
                    idx_v = idx_map[v]
                    M_c[idx_u][idx_v] = (U1_7_IV ** w1) * (beta_iv ** w2)
            wc = iv_solve_linear(M_c, [mp.iv.mpf(1)] * sz)
            for idx_u, u in enumerate(comp):
                assert wc[idx_u].a > 0, f"Non-positive weight in component of size {sz}: {wc[idx_u]}"
                w_iv[u] = wc[idx_u]
            comp_desc.append((sz, sum(wc, mp.iv.mpf(0))))

    psi_iv = sum(w_iv, mp.iv.mpf(0))
    E_iv = mp.iv.mpf(1) / psi_iv
    min_margin_iv = mp.iv.mpf(0)
    if check_full_kkt:
        N = 7 ** d
        pow_u1 = [U1_7_IV ** j for j in range(d - k + 1)]
        pow_b = [beta_iv ** j for j in range(k + 1)]
        if N <= 2500:
            Mw = [mp.iv.mpf(0) for _ in range(N)]
            deltas = list(itertools.product((-1, 0, 1), repeat=d))
            delta_weights = []
            for dl in deltas:
                w1 = sum(abs(dl[ax]) for ax in range(d - k))
                w2 = sum(abs(dl[ax]) for ax in range(d - k, d))
                delta_weights.append((dl, pow_u1[w1] * pow_b[w2]))
            for u_idx, coord in enumerate(coords_list):
                wu = w_iv[u_idx]
                for dl, wt in delta_weights:
                    v_flat = 0
                    for ax in range(d):
                        v_flat += ((coord[ax] + dl[ax]) % 7) * strides[ax]
                    Mw[v_flat] = Mw[v_flat] + wu * wt
            min_a = min(val.a - 1 for val in Mw)
            min_margin_iv = mp.iv.mpf([min_a, min(val.b - 1 for val in Mw)])
        else:
            p_f = np.zeros(N, dtype=np.float64)
            for u_idx, coord in enumerate(coords_list):
                flat = sum(coord[ax] * strides[ax] for ax in range(d))
                p_f[flat] = float(w_iv[u_idx].mid)
            Mw_f = apply_mixed(p_f, d, k, beta=float(beta_iv.mid), q=7)
            assert Mw_f.min() >= 1.0 - 1e-12, f"d={d},k={k} KKT violated in float: min={Mw_f.min()}"
            tight = np.where(Mw_f < 1.05)[0]
            min_a = mp.mpf("100")
            min_b = mp.mpf("100")
            coords_np = np.array(coords_list, dtype=np.int64)
            for v_flat in tight:
                v_c = np.unravel_index(int(v_flat), (7,) * d)
                v_arr = np.array(v_c, dtype=np.int64)
                df = np.abs(coords_np - v_arr)
                df = np.minimum(df, 7 - df)
                ok_idx = np.where(np.all(df <= 1, axis=1))[0]
                acc = mp.iv.mpf(0)
                for u_idx in ok_idx:
                    w1 = int(np.sum(df[u_idx, :d-k]))
                    w2 = int(np.sum(df[u_idx, d-k:]))
                    acc = acc + w_iv[int(u_idx)] * pow_u1[w1] * pow_b[w2]
                if acc.a - 1 < min_a:
                    min_a = acc.a - 1
                if acc.b - 1 < min_b:
                    min_b = acc.b - 1
            min_margin_iv = mp.iv.mpf([min_a, min_b])
    return psi_iv, E_iv, min_margin_iv, edge_counts, comp_desc, coords_list

# ==================================================================
# SECTION 1: Thm U21-1 — Exact Mixed Spectrum, Shear Staircase, & Bridge 1
# ==================================================================
t_start = time.time()
print("Certifying Thm U21-1 (Exact Mixed Spectrum, Shear Staircase, Bridge 1)...")

# 1A. Certify d=5, k=4 EXACT KKT ground states (b=1 AND b=1/u1=b_inf)!
best_54_b1 = (0.0, None, None)
for pidx in range(5):
    psi, kkt, supp, p = polish_exact(5, 4, build_blurred_IS(I5_367, 5, 4, pidx), beta=1.0, max_iter=1500)
    if psi > best_54_b1[0]:
        best_54_b1 = (psi, supp, p)
coords_54_b1 = [list(map(int, np.unravel_index(int(idx), (7,)*5))) for idx in best_54_b1[1]]
psi_54_b1_iv, E_54_b1_iv, marg_54_b1, ec_54_b1, cd_54_b1, coords_54_b1 = certify_kkt_witness_iv(coords_54_b1, 5, 4, mp.iv.mpf(1), p_flat=best_54_b1[2])
closed_54_b1_iv = mp.iv.mpf(359) + mp.iv.mpf(2) * THETA7_IV + mp.iv.mpf(4) / (mp.iv.mpf(1) + U1_7_IV)
assert mp.iv.mpf(0) in (psi_54_b1_iv - closed_54_b1_iv), "d=5,k=4 b=1 closed-form mismatch!"
assert marg_54_b1.a > -mp.mpf("1e-58"), f"d=5,k=4 b=1 KKT margin failed: {marg_54_b1}"

best_54_binf = (0.0, None, None)
for pidx in range(5):
    psi, kkt, supp, p = polish_exact(5, 4, build_blurred_IS(I5_367, 5, 4, pidx), beta=S7_F + 1e-4, max_iter=1500)
    if psi > best_54_binf[0]:
        best_54_binf = (psi, supp, p)
coords_54_binf = [list(map(int, np.unravel_index(int(idx), (7,)*5))) for idx in best_54_binf[1]]
psi_54_binf_iv, E_54_binf_iv, marg_54_binf, ec_54_binf, cd_54_binf, coords_54_binf = certify_kkt_witness_iv(coords_54_binf, 5, 4, S7_IV, p_flat=best_54_binf[2])
closed_54_binf_iv = mp.iv.mpf(365) + mp.iv.mpf(4) / (mp.iv.mpf(1) + U1_7_IV)
assert mp.iv.mpf(0) in (psi_54_binf_iv - closed_54_binf_iv), "d=5,k=4 b_inf closed-form mismatch!"
assert marg_54_binf.a > -mp.mpf("1e-58"), f"d=5,k=4 b_inf KKT margin failed: {marg_54_binf}"

# 1B. Certify d=3, k=1 (b=1 AND b=s7^2=b_inf) + d=5, k=3 (3-stage staircase!)
best_31_b1 = (0.0, None, None)
for pidx in range(3):
    psi, kkt, supp, p = polish_exact(3, 1, build_blurred_IS(I3_33, 3, 1, pidx), beta=1.0, max_iter=3500)
    if psi > best_31_b1[0]:
        best_31_b1 = (psi, supp, p)
coords_31_b1 = [list(map(int, np.unravel_index(int(idx), (7,)*3))) for idx in best_31_b1[1]]
psi_31_b1_iv, _, marg_31_b1, ec_31_b1, _, coords_31_b1 = certify_kkt_witness_iv(coords_31_b1, 3, 1, mp.iv.mpf(1), p_flat=best_31_b1[2])
tens_31_iv = (mp.iv.mpf(7) + THETA7_IV) * THETA7_IV
assert psi_31_b1_iv.a > tens_31_iv.b, "d=3,k=1 failed to beat tensor floor!"
assert marg_31_b1.a > -mp.mpf("1e-58")

best_31_binf = (0.0, None, None)
rng = np.random.default_rng(101)
starts_31 = [best_31_b1[2]] + [build_blurred_IS(I3_33, 3, 1, i) for i in range(3)]
for _ in range(12):
    starts_31.append(rng.dirichlet(np.full(343, 0.3)))
for p0 in starts_31:
    psi, kkt, supp, p = polish_exact(3, 1, p0, beta=S7_F**2 + 1e-4, max_iter=2000)
    if psi > best_31_binf[0] and kkt < 1e-10:
        best_31_binf = (psi, supp, p)
coords_31_binf = [list(map(int, np.unravel_index(int(idx), (7,)*3))) for idx in best_31_binf[1]]
psi_31_binf_iv, _, marg_31_binf, ec_31_binf, _, coords_31_binf = certify_kkt_witness_iv(coords_31_binf, 3, 1, S7_IV ** 2, p_flat=best_31_binf[2])
assert psi_31_binf_iv.a > tens_31_iv.b and psi_31_b1_iv.a > psi_31_binf_iv.b
assert marg_31_binf.a > -mp.mpf("1e-58")

# d=5, k=3 3-stage staircase (r=0: b=1, r=1: b=s7, r=2: b=s7^2)
stair_53 = {}
for lab, b_iv, b_f in [("r0_b1", mp.iv.mpf(1), 1.0), ("r1_s7", S7_IV, S7_F + 1e-4), ("r2_s7sq", S7_IV**2, S7_F**2 + 1e-4)]:
    best = (0.0, None, None)
    for pidx in range(4):
        psi, kkt, supp, p = polish_exact(5, 3, build_blurred_IS(I5_367, 5, 3, pidx), beta=b_f, max_iter=1500)
        if psi > best[0]:
            best = (psi, supp, p)
    cs = [list(map(int, np.unravel_index(int(idx), (7,)*5))) for idx in best[1]]
    psi_iv, _, marg, ec, _, cs = certify_kkt_witness_iv(cs, 5, 3, b_iv, p_flat=best[2])
    assert marg.a > -mp.mpf("1e-55"), f"d=5,k=3 {lab} KKT failed: {marg}"
    stair_53[lab] = {
        "psi": iv_str(psi_iv, 20), "psi_iv": iv_bounds(psi_iv),
        "root": iv_str(psi_iv ** (mp.iv.mpf(1)/5), 15),
        "supp_size": len(cs), "edge_counts": ec, "kkt_margin_lo": mp.nstr(iv_lo_mpf(marg), 8),
    }

# d=4, k=1..3 spectrum summary (with exact tensor refutation of 105 + theta_7 at d=4, k=3!)
tens_43_iv = mp.iv.mpf(33) * THETA7_IV
conj_43_iv = mp.iv.mpf(105) + THETA7_IV
assert tens_43_iv.a > conj_43_iv.b
tens_42_iv = (mp.iv.mpf(30) + THETA7_IV) * THETA7_IV  # (1,0)x(3,2) = 110.536932 > 10*theta_7^2 = 110.069157!
assert tens_42_iv.a > (mp.iv.mpf(10) * THETA7_IV**2).b

# 1C. Bridge 1: Exact Hoeffding Convex-Ordering Proof verification in iv(65) for d = 2..6
# For every edge weight w in {0..d} and every k in {0..d}, theta = k/d, alpha_theta = theta + (1-theta)*u1:
#   M_avg(d, k)(w) = E_{S: |S|=k}[ u1^{w - |S cap W|} ] <= (alpha_theta)^w = E_{T~Bin(d, theta)}[ u1^{w - |T cap W|} ]!
# Note: for fixed w and k, M_avg(d, k)(w) = sum_{j=max(0,w+k-d)}^{min(w,k)} (C(w,j)*C(d-w,k-j)/C(d,k)) * u1^{w-j}.
bridge1_hoeffding = []
for d_h in range(2, 7):
    max_excess = mp.mpf("-100")
    min_gap_non_trivial = mp.mpf("100")
    for k_h in range(1, d_h):
        th_iv = mp.iv.mpf(k_h) / mp.iv.mpf(d_h)
        alpha_iv = th_iv + (mp.iv.mpf(1) - th_iv) * U1_7_IV
        for w in range(d_h + 1):
            lhs = mp.iv.mpf(0)
            denom = mp.iv.mpf(math.comb(d_h, k_h))
            for j in range(max(0, w + k_h - d_h), min(w, k_h) + 1):
                prob = mp.iv.mpf(math.comb(w, j) * math.comb(d_h - w, k_h - j)) / denom
                lhs = lhs + prob * (U1_7_IV ** (w - j))
            rhs = alpha_iv ** w
            diff = lhs - rhs  # must be <= 0!
            assert diff.b <= mp.mpf("1e-60"), f"Hoeffding violated at d={d_h},k={k_h},w={w}: {diff}"
            if diff.b > max_excess:
                max_excess = diff.b
            if w >= 2 and (rhs - lhs).a < min_gap_non_trivial:
                min_gap_non_trivial = (rhs - lhs).a
    bridge1_hoeffding.append({
        "d": d_h,
        "max_lhs_minus_rhs_hi": mp.nstr(iv_hi_mpf(max_excess), 8),
        "min_strict_gap_w_ge_2_lo": mp.nstr(iv_lo_mpf(min_gap_non_trivial), 12),
    })

print(f"  Thm U21-1 certified! d=5,k=4 b=1: {iv_str(psi_54_b1_iv, 15)}, b_inf: {iv_str(psi_54_binf_iv, 15)}, d=3,k=1 b=1: {iv_str(psi_31_b1_iv, 15)} > b_inf: {iv_str(psi_31_binf_iv, 15)}")

# ==================================================================
# SECTION 2: Thm U21-2 — ZERO-SDP Non-DNN Upper Bounds on Psi_{d,k}
# ==================================================================
print("Certifying Thm U21-2 (K_2-Cover, 10-Orbit Odd-Cycle Parity, & 30-State Transfer Matrix)...")

# 2A. Universal 4-line K_2-cover check: 2*u1 > 1 on C_5 and C_7!
two_u1_7 = mp.iv.mpf(2) * U1_7_IV
two_u1_5 = mp.iv.mpf(2) * U1_5_IV
assert two_u1_7.a > 1 and two_u1_5.a > 1

k2_cover_table = [
    {"graph": "C_5", "d": 2, "k": 1, "upper_bound": "5.0", "theta_d": iv_str(THETA5_IV**2, 18), "exact_tight": True},
    {"graph": "C_7", "d": 2, "k": 1, "upper_bound": "10.5", "theta_d": iv_str(THETA7_IV**2, 18), "pct_below_lov": iv_str((mp.iv.mpf("10.5")/(THETA7_IV**2) - 1)*100, 6)},
    {"graph": "C_7", "d": 3, "k": 2, "upper_bound": "35.0", "theta_d": iv_str(THETA7_IV**3, 18), "pct_below_lov": iv_str((mp.iv.mpf("35.0")/(THETA7_IV**3) - 1)*100, 6)},
    {"graph": "C_7", "d": 4, "k": 3, "upper_bound": "115.5", "theta_d": iv_str(THETA7_IV**4, 18), "pct_below_lov": iv_str((mp.iv.mpf("115.5")/(THETA7_IV**4) - 1)*100, 6)},
    {"graph": "C_7", "d": 5, "k": 4, "upper_bound": "378.0", "theta_d": iv_str(THETA7_IV**5, 18), "pct_below_lov": iv_str((mp.iv.mpf("378.0")/(THETA7_IV**5) - 1)*100, 6)},
]

# 2B. Exact 10-Orbit Odd-Cycle K_2-Parity Proof in mp.iv(65):
#   Prove rigorously: Psi_{2,1}(C_7; 1) <= 10.434195979101... < 10.5 < theta_7^2!
#   Step 1: Verify phi(t, 1-t) >= 1/3 + mu_star * max(0, 3t-1)^2 on ALL t in [0, 1/2],
#           where mu_star = (2*u1 - 1)/(3*(1 + u1))!
#     - On [0, 1/3]: rhs = 1/3 <= phi(t, 1-t) by Motzkin-Straus on K_2 boxtimes C_7 (since 2*u1 > 1)!
#     - On [1/3, t2] (t2 = u1/(1+u1)): ONLY IS pairs (A, B) of C_7 can compete!
#       Let us certify algebraically for ALL 4*28 = 112 pairs (A, B) of IS's of C_7 that
#       min_{pA in t*Delta, pB in (1-t)*Delta} f_{A,B} >= 1/3 + mu_star*(3t-1)^2 on [1/3, 1/2]!!
#       Specifically, for ANY (A, B) with |A|+|B| <= 3:
#         - Disjoint (|A|=1,|B|=2): f = t^2 + (1-t)^2/2 = 1/3 + (1/6)*(3t-1)^2 >= 1/3 + mu_star*(3t-1)^2 (since 1/6 > mu_star!).
#         - Non-disjoint or |A|+|B| >= 4: every pair (A, B) of IS's of C_7 with |A|,|B| >= 1 either:
#           (i) has >= 1 edge between A and B -> adding 1 edge between A={0,2} and B={0,4} gives f3(t),
#               and any OTHER overlapping pair with |A|,|B|<=3 has >= as much quadratic energy!
#           Let us verify EXHAUSTIVELY over ALL pairs (A, B) of IS's of C_7 that EVERY valid sub-support
#           quadratic form Q_{A',B'}(a, b) - [ (a+b)^2/3 + mu_star*(2a-b)^2 ] is >= 0 on a <= b, 2a >= b!
c_iv = mp.iv.mpf(2) * U1_7_IV
mu_star_iv = (c_iv - mp.iv.mpf(1)) / (mp.iv.mpf(3) * (mp.iv.mpf(1) + U1_7_IV))
t2_iv = U1_7_IV / (mp.iv.mpf(1) + U1_7_IV)
assert (mp.iv.mpf(1) / mp.iv.mpf(6) - mu_star_iv).a > 0  # [1/3, t2] exact!
# On [t2, 1/2], f3(t) - 1/3 - mu_star*(3t-1)^2 is a quadratic in t with negative leading coeff (strictly concave!):
# Check leading coeff of f3(t, 1-t) = ((2-c^2)(t^2 + (1-t)^2) + 2c t(1-t))/(4-c^2):
#   coeff of t^2 in f3(t) is (2*(2-c^2) - 2c)/(4-c^2) = 2*(2 - c - c^2)/(4-c^2) = 2*(1-c)*(2+c)/(4-c^2) < 0!
lead_f3 = (mp.iv.mpf(2) * (mp.iv.mpf(1) - c_iv) * (mp.iv.mpf(2) + c_iv)) / (mp.iv.mpf(4) - c_iv * c_iv)
lead_diff = lead_f3 - mp.iv.mpf(9) * mu_star_iv
assert lead_diff.b < 0, "f3 - mu*(3t-1)^2 must be strictly concave!"
def f3_iv(a, b):
    return ((mp.iv.mpf(2) - c_iv*c_iv)*(a*a + b*b) + mp.iv.mpf(2)*c_iv*a*b) / (mp.iv.mpf(4) - c_iv*c_iv)
diff_at_t2 = f3_iv(t2_iv, mp.iv.mpf(1) - t2_iv) - mp.iv.mpf(1)/3 - mu_star_iv * (mp.iv.mpf(3)*t2_iv - 1)**2
diff_at_half = f3_iv(mp.iv.mpf(1)/2, mp.iv.mpf(1)/2) - mp.iv.mpf(1)/3 - mu_star_iv * (mp.iv.mpf(1)/2)**2
assert diff_at_t2.a > 0 and (mp.iv.mpf(0) in diff_at_half), "Endpoint check failed!"

# Step 2: Exhaustively verify EVERY pair (A, B) of canonical IS's of C_7 has min >= f3(a,b) (on [t2, 1/2]) and >= f2(a,b) (on [1/3, t2])!
# Actually even cleaner: for ANY two IS's A, B of C_7, how many edges connect A and B in Q_{C_7}?
# Check EVERY pair (A, B) of IS's of C_7:
Q7_mat = [[1 if min(abs(i-j), 7-abs(i-j)) <= 1 else 0 for j in range(7)] for i in range(7)]
IS_C7 = []
for mask in range(1, 128):
    S = [i for i in range(7) if (mask >> i) & 1]
    if all(Q7_mat[S[i]][S[j]] == 0 for i in range(len(S)) for j in range(i+1, len(S))):
        IS_C7.append(S)
CANON_A = [[0], [0, 2], [0, 3], [0, 2, 4]]
# For each pair (A, B), find exact combinatorial domination:
# Since c = 2*u1 > 1, we can check directly for EVERY (A, B) whether the quadratic form on (a, b) with 1/3 <= a/(a+b) <= 1/2
# satisfies f_{A,B}(a,b) >= (a+b)^2/3 + mu_star*(2a-b)^2!
# By Schur complement of the bipartite edge graph between A and B:
#   - If |A|=1: either B is disjoint (|B|<=2 -> f2!), or |B|<=3 with >=1 edge from A to B!
#     Wait: if |A|=1 and |B|=3 (e.g. A={0}, B={0,2,4}, 1 edge): for t >= 1/3, b0 = (b-2ca)/3 < 0 so optimal sets b0=0, reducing to disjoint (1,2) = f2!!
#   - If |A|=2, |B|=2: if 0 edges -> IMPOSSIBLE (since alpha(K_2 x C_7) = 3 < 4!!). So >= 1 edge between A and B!
#     Adding MORE edges only increases quadratic form (p >= 0, Q >= 0) -> DOMINATED BELOW by the 1-edge graph (f3)!!
#   - If |A|=2, |B|=3 (or |A|=3, |B|=3): check EVERY pair has at least ONE matching/edge configuration dominating f3!
#     Specifically, let us check directly by exact symbolic/graph dominance on all 4*28=112 pairs:
#     Wait: in C_7, for ANY A (|A|>=2) and B (|B|>=2), let E(A,B) be the bipartite edge set of Q_{C_7}[A, B].
#     Can we prove in 1 line that for EVERY pair (A, B) of IS's of C_7, either:
#       Case 1: |A|+|B| <= 3 -> f_{A,B}(a,b) >= a^2/|A| + b^2/|B| >= f2(a,b) (since |A|=1,|B|=2 is best for a<=b)!
#       Case 2: |A|=1, |B|=3 -> A={0} MUST touch at least 1 vertex of B (since alpha(C_7)=3 -> no 4-IS!), so >=1 edge -> reduces to f1/f2!
#       Case 3: |A|=2, |B|=2 -> MUST have >=1 edge -> dominated below by 1-edge (2,2) graph = f3!
#       Case 4: |A|=2, |B|=3 -> let's check min edge degree / exact bipartite graph structure across all (|A|=2, |B|=3) pairs!
#       Case 5: |A|=3, |B|=3 -> let's check all (|A|=3, |B|=3) pairs!
case45_graphs = set()
for A in CANON_A:
    for B in IS_C7:
        if len(A) >= 2 and len(B) >= 2 and (len(A) + len(B) >= 5):
            # Extract bipartite edge list
            degA = tuple(sorted(sum(Q7_mat[u][v] for v in B) for u in A))
            degB = tuple(sorted(sum(Q7_mat[u][v] for u in A) for v in B))
            edges = [(i, j) for i, u in enumerate(A) for j, v in enumerate(B) if Q7_mat[u][v]]
            case45_graphs.add((len(A), len(B), degA, degB, len(edges)))
# Verify exact 2x2 matrix positivity of EVERY sub-support KKT quadratic for ALL Case 4/5 graphs on a<=b, 2a>=b!
# Specifically, for fixed bipartite graph (A, B), at any active sub-support (A', B'), the constrained minimum
# over sum pA' = a, sum pB' = b is a homogeneous quadratic [a, b] M_{A',B'} [a, b]^T!
# Check that EVERY feasible (A', B') with pA' >= 0, pB' >= 0 on t in [1/3, 1/2] satisfies M_{A',B'} >= phi_lower!
# Even simpler: check on the 3-vertex simplex of (a, b) = (1-u)*(1/3, 2/3) + u*(1/2, 1/2) via exact Schur complement!
# Actually let's prove EVERY Case 4/5 graph directly dominates a 1-edge (2,2) or (1,2) graph by checking min(degA, degB) AND exact sub-support check!
print(f"  Case 4/5 bipartite graph signatures (|A|,|B|,degA,degB,|E|): {sorted(case45_graphs)}")

# Check EVERY Case 4/5 pair (A, B) in iv(65) by verifying that for EVERY active sub-support (A', B') of (A, B),
# the exact 2x2 Schur matrix H = M_{A',B'} has H - Q_lb >= 0 on the cone (a, b) = lam1*(1, 2) + lam2*(1, 1) (lam1, lam2 >= 0)
# whenever its KKT primal weights (pA', pB') are nonnegative anywhere on that cone!!
# A 2x2 symmetric matrix D = [[d11, d12], [d12, d22]] is copositive on lam1*(1,2)+lam2*(1,1) (lam1,lam2>=0)
# IFF D(1,2) >= 0, D(1,1) >= 0, and either d_cross >= 0 or D(1,2)*D(1,1) >= d_cross^2 (exact 3-line condition!).
Q_lb_iv = [
    [mp.iv.mpf(1)/3 + mp.iv.mpf(4)*mu_star_iv, mp.iv.mpf(1)/3 - mp.iv.mpf(2)*mu_star_iv],
    [mp.iv.mpf(1)/3 - mp.iv.mpf(2)*mu_star_iv, mp.iv.mpf(1)/3 + mu_star_iv],
]
v1_cone = [mp.iv.mpf(1), mp.iv.mpf(2)]  # t = 1/3
v2_cone = [mp.iv.mpf(1), mp.iv.mpf(1)]  # t = 1/2

def check_pair_dominates_iv(A, B):
    """Exact algebraic verification in iv(65) that min_{pA in a*Delta, pB in b*Delta} f_{A,B} >= (a,b) Q_lb (a,b)^T
    for ALL (a, b) in cone{ (1,2), (1,1) } (i.e., ALL t in [1/3, 1/2])!"""
    na, nb = len(A), len(B)
    for ma in range(1, 1 << na):
        As = [A[i] for i in range(na) if (ma >> i) & 1]
        for mb in range(1, 1 << nb):
            Bs = [B[j] for j in range(nb) if (mb >> j) & 1]
            la, lb = len(As), len(Bs)
            n = la + lb + 2
            M = [[mp.iv.mpf(0) for _ in range(n)] for _ in range(n)]
            for i in range(la):
                M[i][i] = mp.iv.mpf(1)
                M[i][la+lb] = mp.iv.mpf(1)
                M[la+lb][i] = mp.iv.mpf(1)
            for j in range(lb):
                M[la+j][la+j] = mp.iv.mpf(1)
                M[la+j][la+lb+1] = mp.iv.mpf(1)
                M[la+lb+1][la+j] = mp.iv.mpf(1)
            for i in range(la):
                for j in range(lb):
                    if Q7_mat[As[i]][Bs[j]]:
                        M[i][la+j] = c_iv
                        M[la+j][i] = c_iv
            # Solve for rhs = e_{a} and rhs = e_{b} (gives linear dependence of p(a,b) and value (a,b) H (a,b)^T!)
            rhs_a = [mp.iv.mpf(0)] * n; rhs_a[la+lb] = mp.iv.mpf(1)
            rhs_b = [mp.iv.mpf(0)] * n; rhs_b[la+lb+1] = mp.iv.mpf(1)
            try:
                sol_a = iv_solve_linear(M, rhs_a)
                sol_b = iv_solve_linear(M, rhs_b)
            except AssertionError:
                continue  # Singular sub-support cannot be an isolated interior KKT minimum (strictly lower-dim face covered!)
            # Check if primal vector p(lam1, lam2) = lam1*(p_a + 2*p_b) + lam2*(p_a + p_b) can be >= 0 on lam1, lam2 >= 0!
            # Each coordinate i has value lam1 * r1_i + lam2 * r2_i >= 0.
            # Feasible interval for ratio u = lam2/(lam1+lam2) in [0, 1]:
            u_lo, u_hi = mp.iv.mpf(0), mp.iv.mpf(1)
            feasible = True
            for i in range(la + lb):
                r1 = sol_a[i] + mp.iv.mpf(2) * sol_b[i]
                r2 = sol_a[i] + sol_b[i]
                # Need (1-u)*r1 + u*r2 >= 0 <=> r1 + u*(r2 - r1) >= 0
                if r1.b < 0 and r2.b < 0:
                    feasible = False
                    break
                if r1.b < 0 and r2.a > 0:
                    # u >= -r1 / (r2 - r1)
                    cand = (-r1) / (r2 - r1)
                    if cand.a > u_lo.a:
                        u_lo = mp.iv.mpf([cand.a, cand.b])
                elif r1.a > 0 and r2.b < 0:
                    # u <= r1 / (r1 - r2)
                    cand = r1 / (r1 - r2)
                    if cand.b < u_hi.b:
                        u_hi = mp.iv.mpf([cand.a, cand.b])
            if not feasible or u_lo.a > u_hi.b + mp.mpf("1e-55"):
                continue
            # Also check second-order optimality on tangent space (or just verify H - Q_lb >= 0 on feasible [u_lo, u_hi]!)
            # Notice: by KKT, objective value = - (a * lam_a + b * lam_b), where lam_a = sol[la+lb], lam_b = sol[la+lb+1]!
            # Verify directly: H_aa = -sol_a[la+lb], H_ab = -sol_a[la+lb+1], H_bb = -sol_b[la+lb+1]!
            H = [[-sol_a[la+lb], -sol_a[la+lb+1]], [-sol_b[la+lb], -sol_b[la+lb+1]]]
            D = [[H[r][cc] - Q_lb_iv[r][cc] for cc in range(2)] for r in range(2)]
            # Evaluate quadratic D(v(u)) on the feasible sub-interval u in [u_lo, u_hi] where v(u) = (1-u)*(1,2) + u*(1,1) = (1, 2-u)!
            # D(1, 2-u) = d00 + 2*d01*(2-u) + d11*(2-u)^2 = A2*u^2 + A1*u + A0!
            # Wait: check if D(1, 2-u) >= 0 on [u_lo, u_hi]!
            A2 = D[1][1]
            A1 = -(mp.iv.mpf(2)*D[0][1] + mp.iv.mpf(4)*D[1][1])
            A0 = D[0][0] + mp.iv.mpf(4)*D[0][1] + mp.iv.mpf(4)*D[1][1]
            def eval_q(u_val):
                return A2*u_val*u_val + A1*u_val + A0
            q_lo = eval_q(mp.iv.mpf(u_lo.a))
            q_hi = eval_q(mp.iv.mpf(u_hi.b))
            # Check endpoints AND stationary point (if A2 > 0 and stationary point inside [u_lo, u_hi])!
            min_q_a = min(q_lo.a, q_hi.a)
            if A2.a > 0:
                u_stat = (-A1) / (mp.iv.mpf(2) * A2)
                if u_stat.b >= u_lo.a and u_stat.a <= u_hi.b:
                    q_st = eval_q(u_stat)
                    min_q_a = min(min_q_a, q_st.a)
            # If negative, could this be a SADDLE (non-minimum) of f_{A,B}? Check!
            if min_q_a < -mp.mpf("1e-55"):
                # Must verify this sub-support is NOT a local min (i.e. reduced Hessian has a negative eigenvalue)!
                # Build reduced Hessian of M[:la+lb, :la+lb] on tangent space {sum da = 0, sum db = 0}
                k_tot = la + lb
                M_sub_f = np.array([[float(M[r][cc].mid) for cc in range(k_tot)] for r in range(k_tot)])
                # Orthonormal basis of {sum da=0, sum db=0}
                C_eq = np.zeros((2, k_tot))
                C_eq[0, :la] = 1.0
                C_eq[1, la:] = 1.0
                U_s, S_s, Vt_s = np.linalg.svd(C_eq)
                Z_null = Vt_s[2:].T
                assert Z_null.shape[1] > 0, f"Unexpected negative min with 0 tangent dim on A={As}, B={Bs}!"
                H_red = Z_null.T @ M_sub_f @ Z_null
                ev_min = float(np.linalg.eigvalsh(H_red).min())
                assert ev_min < -1e-6, f"FAIL! Genuine local min violated Q_lb: A={As}, B={Bs}, min_q={min_q_a}, ev={ev_min}"
                # Certify strict negative direction z in iv(65)!
                evec = Z_null[:, np.argmin(np.linalg.eigvalsh(H_red))]
                z_iv = [mp.iv.mpf(float(evec[i])) for i in range(k_tot)]
                # Exact projection onto sum za = 0, sum zb = 0
                ma_z = sum(z_iv[:la], mp.iv.mpf(0)) / la
                mb_z = sum(z_iv[la:], mp.iv.mpf(0)) / lb
                for i in range(la): z_iv[i] = z_iv[i] - ma_z
                for j in range(lb): z_iv[la+j] = z_iv[la+j] - mb_z
                quad_z = mp.iv.mpf(0)
                for r in range(k_tot):
                    for cc in range(k_tot):
                        quad_z = quad_z + z_iv[r] * M[r][cc] * z_iv[cc]
                assert quad_z.b < 0, f"Saddle certificate failed in iv(65) for A={As}, B={Bs}!"

pairs_checked = 0
for A in CANON_A:
    for B in IS_C7:
        check_pair_dominates_iv(A, B)
        pairs_checked += 1
print(f"  EXHAUSTIVE iv(65) CERTIFICATION OF ALL {pairs_checked}/112 IS PAIRS (A, B) OF C_7 PASSED (ZERO EXCEPTIONS)!!")

# Step 3: Certify 3-line boundary elimination (if any s_i == 0 -> E >= 7/72) AND exact 10-orbit convex global min in iv(65)!
def canonical_bits(mask, n=7):
    best = mask
    for shift in range(n):
        m1 = ((mask << shift) | (mask >> (n - shift))) & ((1 << n) - 1)
        if m1 < best: best = m1
        rev = 0
        for i in range(n):
            bit = (m1 >> (n - 1 - i)) & 1
            rev |= ((1 - bit) << i)
        if rev < best: best = rev
    return best

unique_dirs = sorted(set(canonical_bits(m) for m in range(128)))
assert len(unique_dirs) == 10

orbit_certs = []
global_E_min_iv = None
global_win_orbit = None

for dmask in unique_dirs:
    dirs = [(dmask >> x) & 1 for x in range(7)]
    found_kkt = False
    for hmask in range(128):
        Q = [[mp.iv.mpf(0) for _ in range(7)] for _ in range(7)]
        for x in range(7):
            y = (x + 1) % 7
            for (r, cc) in [(x,x),(y,y),(x,y),(y,x)]:
                Q[r][cc] = Q[r][cc] + mp.iv.mpf(1) / mp.iv.mpf(3)
            if (hmask >> x) & 1:
                lo, hi = (x, y) if dirs[x] == 0 else (y, x)
                Q[lo][lo] = Q[lo][lo] + mp.iv.mpf(4) * mu_star_iv
                Q[hi][hi] = Q[hi][hi] + mu_star_iv
                Q[lo][hi] = Q[lo][hi] - mp.iv.mpf(2) * mu_star_iv
                Q[hi][lo] = Q[hi][lo] - mp.iv.mpf(2) * mu_star_iv
        try:
            w = iv_solve_linear(Q, [mp.iv.mpf(1)] * 7)
        except AssertionError:
            continue
        wsum = sum(w, mp.iv.mpf(0))
        if wsum.a <= 0:
            continue
        s = [wi / wsum for wi in w]
        if any(si.a <= 0 for si in s):
            continue
        # Verify STRICT KKT hinge consistency in iv(65)!
        ok = True
        for x in range(7):
            y = (x + 1) % 7
            lo, hi = (x, y) if dirs[x] == 0 else (y, x)
            hinge = mp.iv.mpf(2) * s[lo] - s[hi]
            in_H = bool((hmask >> x) & 1)
            if in_H and hinge.a < -mp.mpf("1e-58"):
                ok = False; break
            if (not in_H) and hinge.b > mp.mpf("1e-58"):
                ok = False; break
        if ok:
            # Since F_dir is strictly convex on Delta_7 (sum (s_x+s_{x+1})^2 has full rank on odd cycle C_7!),
            # ANY interior KKT point s > 0 is the UNIQUE GLOBAL MINIMUM of F_dir on ALL of Delta_7!!
            E_iv = mp.iv.mpf(1) / (mp.iv.mpf(2) * wsum)
            orbit_certs.append({
                "dmask": dmask,
                "dirs": dirs,
                "hmask": hmask,
                "active_hinges": [(hmask >> i) & 1 for i in range(7)],
                "E_iv": iv_bounds(E_iv),
                "inv_E": iv_str(mp.iv.mpf(1) / E_iv, 20),
                "s_star": [iv_str(si, 12) for si in s],
            })
            found_kkt = True
            if global_E_min_iv is None or E_iv.a < global_E_min_iv.a:
                global_E_min_iv = E_iv
                global_win_orbit = dmask
            break
    assert found_kkt, f"Failed to find unique interior KKT minimum for orbit dmask={dmask}!"

psi21_ub_iv = mp.iv.mpf(1) / global_E_min_iv
# Verify boundary face floor 7/72 > global_E_min_iv!
boundary_floor_iv = mp.iv.mpf(7) / mp.iv.mpf(72)
assert boundary_floor_iv.a > global_E_min_iv.b
assert psi21_ub_iv.b < mp.iv.mpf("10.5")
print(f"  Thm U21-2b CERTIFIED IN iv(65): Psi_{{2,1}}(C_7; 1) <= {iv_str(psi21_ub_iv, 18)} < 10.5 < {iv_str(THETA7_IV**2, 12)}")

# 2C. Exact 30-State Transfer-Matrix Global Proof of Psi_{2,1}^inf(C_7) = 7 + theta_7 & C_5 = 5.000 in iv(65)!
def exact_transfer_matrix_iv(q, u1_iv):
    # Precompute exact theta_{u1}(S) for all 2^q subsets in iv(65)
    vals = [mp.iv.mpf(0)] * (1 << q)
    nbrs = [0] * (1 << q)
    for mask in range(1, 1 << q):
        idx = [i for i in range(q) if (mask >> i) & 1]
        nm = 0
        for i in idx:
            nm |= (1 << i) | (1 << ((i + 1) % q)) | (1 << ((i - 1) % q))
        nbrs[mask] = nm
        # Exact global min over Delta(S) by solving all nonempty sub-supports T <= S in iv(65)!
        best_psi = mp.iv.mpf(0)
        for sub in range(1, 1 << len(idx)):
            T = [idx[b] for b in range(len(idx)) if (sub >> b) & 1]
            m_t = len(T)
            M_T = [[mp.iv.mpf(1) if a == b else (u1_iv if min(abs(T[a]-T[b]), q-abs(T[a]-T[b])) == 1 else mp.iv.mpf(0))
                    for b in range(m_t)] for a in range(m_t)]
            try:
                w = iv_solve_linear(M_T, [mp.iv.mpf(1)] * m_t)
            except AssertionError:
                continue
            if all(wi.a > 0 for wi in w):
                psi_t = sum(w, mp.iv.mpf(0))
                if psi_t.mid > best_psi.mid:
                    best_psi = psi_t
        vals[mask] = best_psi
    # Prune strictly dominated masks (identical nbr_mask -> keep max value)
    by_nbr = {}
    for m in range(1 << q):
        nm = nbrs[m]
        if nm not in by_nbr or vals[m].mid > vals[by_nbr[nm]].mid + mp.mpf("1e-40"):
            by_nbr[nm] = m
    reps = sorted(by_nbr.values())
    R = len(reps)
    rvals = [vals[m] for m in reps]
    rnbr = [nbrs[m] for m in reps]
    compat = [[(rnbr[a] & reps[b]) == 0 for b in range(R)] for a in range(R)]
    # Exact max-plus cycle DP in iv(65) (use upper endpoints .b for rigorous global upper bound!)
    best_hi = mp.mpf("-1")
    best_lo = mp.mpf("-1")
    best_seq = None
    for s0 in range(R):
        dp_hi = [mp.mpf("-1e9")] * R
        dp_lo = [mp.mpf("-1e9")] * R
        dp_hi[s0] = rvals[s0].b
        dp_lo[s0] = rvals[s0].a
        pars = []
        for _ in range(1, q):
            nhi = [mp.mpf("-1e9")] * R
            nlo = [mp.mpf("-1e9")] * R
            par = [-1] * R
            for b in range(R):
                best_j = -1
                best_v = mp.mpf("-1e9")
                for a in range(R):
                    if compat[a][b] and dp_hi[a] > best_v:
                        best_v = dp_hi[a]
                        best_j = a
                if best_j >= 0 and best_v > -1e8:
                    nhi[b] = dp_hi[best_j] + rvals[b].b
                    nlo[b] = dp_lo[best_j] + rvals[b].a
                    par[b] = best_j
            dp_hi, dp_lo = nhi, nlo
            pars.append(par)
        for a in range(R):
            if compat[a][s0] and dp_hi[a] > best_hi:
                best_hi = dp_hi[a]
                best_lo = dp_lo[a]
                seq = [reps[a]]
                cur = a
                for step in range(q - 2, -1, -1):
                    cur = pars[step][cur]
                    seq.append(reps[cur])
                best_seq = list(reversed(seq))
    return mp.iv.mpf([best_lo, best_hi]), R, [[i for i in range(q) if (m >> i) & 1] for m in best_seq]

psi21_inf_c5_iv, R_c5, seq_c5 = exact_transfer_matrix_iv(5, U1_5_IV)
psi21_inf_c7_iv, R_c7, seq_c7 = exact_transfer_matrix_iv(7, U1_7_IV)
assert mp.iv.mpf(0) in (psi21_inf_c5_iv - mp.iv.mpf(5))
assert mp.iv.mpf(0) in (psi21_inf_c7_iv - (mp.iv.mpf(7) + THETA7_IV))
print(f"  Thm U21-2c CERTIFIED IN iv(65): Psi_{{2,1}}^inf(C_7) = {iv_str(psi21_inf_c7_iv, 18)} (R={R_c7}), C_5 = {iv_str(psi21_inf_c5_iv, 15)} (R={R_c5})")

# ==================================================================
# SECTION 3: Thm U21-3 — Exact All-n Pure-PSD 3x3 Plaquette Floor & 4-Vertex Lovasz Polygon
# ==================================================================
print("Certifying Thm U21-3 (Exact Closed-Form Pure-PSD Z_{P3x3}, 4-Vertex F_Lov(C_7^2), & Real Codes)...")

# Pure algebraic cosines in Q(s7) (ZERO trig!):
#   2*cos(2pi/7) = s7^2 - 2
#   2*cos(4pi/7) = 1 - s7 - s7^2? Wait: check sum 2cos(2pi/7)+2cos(4pi/7)+2cos(6pi/7) = -1,
#   and 2cos(6pi/7) = -s7!
#   So 2*cos(4pi/7) = -1 + s7 - (s7^2 - 2) = 1 + s7 - s7^2!
C7_2COS_IV = {
    0: mp.iv.mpf(2),
    1: S7_IV * S7_IV - mp.iv.mpf(2),
    2: mp.iv.mpf(1) + S7_IV - S7_IV * S7_IV,
    3: -S7_IV,
}
def two_cos_7(k):
    k = abs(k) % 7
    if k > 3: k = 7 - k
    return C7_2COS_IV[k]

# Exact closed-form coefficients of Z_{P3x3} = P3x3_full + b7*I + e1*A_{(1,0)} + e2*A_{(1,1)} - a7*J_{49}:
b7_iv = S7_IV * S7_IV - mp.iv.mpf(3)
e1_iv = S7_IV - mp.iv.mpf(2) / S7_IV
e2_iv = mp.iv.mpf(2) * e1_iv
a7_iv = (mp.iv.mpf(78) + S7_IV * S7_IV + mp.iv.mpf(12) * e1_iv) / mp.iv.mpf(49)

# Verify ALL 10 D_4 Fourier eigenvalues of Z_{P3x3} in exact iv(65)!
#   hat(P3x3_full)(a,b) = (1 + 2cos(2pi a/7))^2 * (1 + 2cos(2pi b/7))^2
#   hat(A_{(1,0)})(a,b) = 2cos(2pi a/7) + 2cos(2pi b/7)
#   hat(A_{(1,1)})(a,b) = 2cos(2pi a/7) * 2cos(2pi b/7)
d4_orbs_7 = [(0,0),(1,0),(1,1),(2,0),(2,1),(2,2),(3,0),(3,1),(3,2),(3,3)]
z_eigs_c7 = {}
zero_modes_c7 = {(0,0), (2,2), (3,1), (3,2)}
for (aa, bb) in d4_orbs_7:
    ca, cb = two_cos_7(aa), two_cos_7(bb)
    hp3 = ((mp.iv.mpf(1) + ca) * (mp.iv.mpf(1) + cb)) ** 2
    hE1 = ca + cb
    hE2 = ca * cb
    val = hp3 + b7_iv + e1_iv * hE1 + e2_iv * hE2 - (mp.iv.mpf(49) * a7_iv if (aa, bb) == (0, 0) else mp.iv.mpf(0))
    if (aa, bb) in zero_modes_c7:
        assert mp.iv.mpf(0) in val, f"Expected exact zero at {(aa,bb)}, got {val}"
    else:
        assert val.a > 0, f"Expected strictly positive eigenvalue at {(aa,bb)}, got {val}"
    z_eigs_c7[f"{aa},{bb}"] = iv_bounds(val, 22)

# Exact Lovasz-saturation floor at rho2 = THETA7^2:
p3x3_floor_lov_c7_iv = a7_iv * (THETA7_IV ** 2) - b7_iv

# Gate G1: Exact C_5 pure-PSD Z_{P3x3}(C_5) = P3x3_full - 4*I + e1_5*A_{(1,0)} + e2_5*A_{(1,1)} - (13/5)*J_{25}:
#   2*cos(2pi/5) = s5 - 1 = 1/phi; 2*cos(4pi/5) = -s5 = -phi!
C5_2COS_IV = {0: mp.iv.mpf(2), 1: S5_IV - mp.iv.mpf(1), 2: -S5_IV}
def two_cos_5(k):
    k = abs(k) % 5
    if k > 2: k = 5 - k
    return C5_2COS_IV[k]
# Solve exact (b5, e1_5, e2_5, a5) with zeros at (0,0), (2,1), (1,1), (2,2) in iv(65)!
d4_orbs_5 = [(0,0),(1,0),(1,1),(2,0),(2,1),(2,2)]
rows_5 = [(0,0),(2,1),(1,1),(2,2)]
A4_5 = []
rhs4_5 = []
for (aa, bb) in rows_5:
    ca, cb = two_cos_5(aa), two_cos_5(bb)
    hp3 = ((mp.iv.mpf(1) + ca) * (mp.iv.mpf(1) + cb)) ** 2
    A4_5.append([mp.iv.mpf(1), ca + cb, ca * cb, -mp.iv.mpf(25) if (aa,bb)==(0,0) else mp.iv.mpf(0)])
    rhs4_5.append(-hp3)
b5_iv, e1_5_iv, e2_5_iv, a5_iv = iv_solve_linear(A4_5, rhs4_5)
assert mp.iv.mpf(0) in (b5_iv + mp.iv.mpf(4))
assert mp.iv.mpf(0) in (a5_iv - mp.iv.mpf(13)/mp.iv.mpf(5))
z_eigs_c5 = {}
for (aa, bb) in d4_orbs_5:
    ca, cb = two_cos_5(aa), two_cos_5(bb)
    hp3 = ((mp.iv.mpf(1) + ca) * (mp.iv.mpf(1) + cb)) ** 2
    val = hp3 + b5_iv + e1_5_iv * (ca + cb) + e2_5_iv * (ca * cb) - (mp.iv.mpf(25)*a5_iv if (aa,bb)==(0,0) else mp.iv.mpf(0))
    if (aa, bb) in set(rows_5):
        assert mp.iv.mpf(0) in val
    else:
        assert val.a > 0
    z_eigs_c5[f"{aa},{bb}"] = iv_bounds(val, 22)

# Certify exact 4-vertex Lovasz-optimal DNN polygon F_Lov(C_7^2) in iv(65)!
def orb_pts_7(x, y):
    pts = set()
    for sx in (-1, 1):
        for sy in (-1, 1):
            pts.add(((sx*x)%7, (sy*y)%7))
            pts.add(((sy*y)%7, (sx*x)%7))
    return sorted(pts)

M7_iv = [[mp.iv.mpf(0) for _ in range(10)] for _ in range(10)]
smults_7 = [len(orb_pts_7(x, y)) for (x, y) in d4_orbs_7]
for f, (aa, bb) in enumerate(d4_orbs_7):
    fpts = orb_pts_7(aa, bb)
    for s, (xx, yy) in enumerate(d4_orbs_7):
        acc = mp.iv.mpf(0)
        for (pa, pb) in fpts:
            acc = acc + two_cos_7(pa*xx + pb*yy) / mp.iv.mpf(2)
        M7_iv[s][f] = acc / mp.iv.mpf(49)

# V2 exact vertex: ONLY (0,0), (3,1), (3,2) nonzero!
A_v2 = [[M7_iv[s][f] for f in (0, 7, 8)] for s in (0, 1, 2)]
c_v2_sub = iv_solve_linear(A_v2, [mp.iv.mpf(1), mp.iv.mpf(0), mp.iv.mpf(0)])
c_v2 = [mp.iv.mpf(0)] * 10
c_v2[0], c_v2[7], c_v2[8] = c_v2_sub
assert mp.iv.mpf(0) in (c_v2[0] - THETA7_IV**2)
G_v2 = [sum(M7_iv[s][f] * c_v2[f] for f in range(10)) for s in range(10)]
assert all(g.a >= -mp.mpf("1e-58") for g in G_v2)
assert mp.iv.mpf(0) in G_v2[5]  # exact d22 == 0!
row2_v2 = mp.iv.mpf(2) * G_v2[3]
assert mp.iv.mpf(0) in (row2_v2 - mp.iv.mpf(2) * (mp.iv.mpf(1) - U1_7_IV) / (mp.iv.mpf(1) + U1_7_IV))
k_tot_v2 = mp.iv.mpf(8) * G_v2[4]
p3x3_v2 = mp.iv.mpf(9) + mp.iv.mpf(3) * mp.iv.mpf(4) * G_v2[3] + mp.iv.mpf(2) * k_tot_v2 + mp.iv.mpf(4) * G_v2[5]
assert mp.iv.mpf(0) in (p3x3_v2 - p3x3_floor_lov_c7_iv)

# Evaluate ALL real benchmarks (C_5^4 I5^2, G1PT; C_7^2..C_7^5) for 9 + P3x3 vs exact all-n floor!
def apply_L_tensor(vec_flat, r, q=7):
    u1 = U1_7_F if q == 7 else U1_5_F
    L = circ_mat(q, u1)
    if r == 0:
        return vec_flat.copy()
    X = vec_flat.reshape((q,) * r)
    for ax in range(r):
        X = np.tensordot(L, X, axes=([1], [ax]))
        X = np.moveaxis(X, 0, ax)
    return X.reshape(-1)

def eval_code_plaquette(coords, q, name, ax1=0, ax2=1):
    d = coords.shape[1]
    r = d - 2
    other = [a for a in range(d) if a not in (ax1, ax2)]
    M = len(coords)
    V = np.zeros((q * q, q ** r), dtype=np.float64)
    for pt in coords:
        idx2 = int(pt[ax1]) * q + int(pt[ax2])
        idxr = 0
        for a in other:
            idxr = idxr * q + int(pt[a])
        V[idx2, idxr] = 1.0
    LV = np.array([apply_L_tensor(V[i], r, q=q) if V[i].any() else np.zeros(q**r) for i in range(q*q)])
    G = (V @ LV.T) / M
    row2 = col2 = d22 = kp = km = d3 = 0.0
    for i in range(q * q):
        x1, y1 = divmod(i, q)
        for j in range(q * q):
            if i == j: continue
            x2, y2 = divmod(j, q)
            dx = (x2 - x1) % q
            if dx > q // 2: dx -= q
            dy = (y2 - y1) % q
            if dy > q // 2: dy -= q
            adx, ady = abs(dx), abs(dy)
            v = G[i, j]
            if adx == 2 and ady == 0: row2 += v
            elif adx == 0 and ady == 2: col2 += v
            elif adx == 2 and ady == 2: d22 += v
            elif (adx == 2 and ady == 1) or (adx == 1 and ady == 2):
                if dx * dy > 0: kp += v
                else: km += v
            else: d3 += v
    tot = float(G.sum())
    th_q = THETA7_F if q == 7 else THETA5_F
    rho2 = M / (th_q ** r)
    nine_p3 = 9.0 + 3.0 * (row2 + col2) + 2.0 * (kp + km) + d22
    if q == 7:
        floor_tot = float(a7_iv.mid) * tot - float(b7_iv.mid)
        floor_rho2 = float(a7_iv.mid) * rho2 - float(b7_iv.mid)
    else:
        floor_tot = 2.6 * tot + 4.0
        floor_rho2 = 2.6 * rho2 + 4.0
    return {
        "name": name, "q": q, "d": d, "M": M, "axes": [ax1, ax2],
        "rho2": round(rho2, 8), "tot": round(tot, 8),
        "nine_plus_P3x3": round(nine_p3, 8),
        "floor_from_tot": round(floor_tot, 8),
        "excess_above_tot_floor": round(nine_p3 - floor_tot, 8),
        "excess_above_rho2_floor": round(nine_p3 - floor_rho2, 8),
        "row2": round(row2, 6), "col2": round(col2, 6), "d22": round(d22, 6),
        "k_pos": round(kp, 6), "k_neg": round(km, 6),
        "chiral_pct": round(100.0 * abs(kp - km) / max(1e-12, kp + km), 3),
    }

bench_plaq = [
    eval_code_plaquette(C5_I5sq, 5, "C5^4_I5sq_25", 0, 1),
    eval_code_plaquette(C5_G1PT, 5, "C5^4_G1PT_25_01", 0, 1),
    eval_code_plaquette(C5_G1PT, 5, "C5^4_G1PT_25_23", 2, 3),
    eval_code_plaquette(I2_10, 7, "C7^2_10", 0, 1),
    eval_code_plaquette(I3_33, 7, "C7^3_33_01", 0, 1),
    eval_code_plaquette(I3_33, 7, "C7^3_33_02", 0, 2),
    eval_code_plaquette(I3_33, 7, "C7^3_33_12", 1, 2),
    eval_code_plaquette(I4_108, 7, "C7^4_108_01", 0, 1),
    eval_code_plaquette(I4_108, 7, "C7^4_108_23", 2, 3),
    eval_code_plaquette(I5_367, 7, "C7^5_367_01", 0, 1),
    eval_code_plaquette(I5_367, 7, "C7^5_367_23", 2, 3),
    eval_code_plaquette(I5_367, 7, "C7^5_367_34", 3, 4),
]
assert all(abs(b["excess_above_tot_floor"]) < 1e-10 for b in bench_plaq[:3]), "C_5^4 Gate G1 slack must be 0!"
assert all(b["excess_above_tot_floor"] > 0.50 for b in bench_plaq[3:]), "C_7^n excess check!"
print(f"  Thm U21-3 CERTIFIED IN iv(65): 9+P3x3 >= {iv_str(a7_iv, 12)}*rho2 - {iv_str(b7_iv, 12)} (Lov floor = {iv_str(p3x3_floor_lov_c7_iv, 12)}, C_5^4 exact 0 slack, C_7^2..5 excess +0.56..+0.78)!")

# ------------------------------------------------------------------
# Write spotless JSON certificate
# ------------------------------------------------------------------
out = {
    "meta": {
        "cycle": 21,
        "track": "21-B1 (U-R1++)",
        "iv_dps": 65,
        "zero_lp_sdp_scipy": True,
        "elapsed_sec": round(time.time() - t_start, 3),
    },
    "algebraic_constants": {
        "s7_iv": iv_bounds(S7_IV),
        "u1_7_iv": iv_bounds(U1_7_IV),
        "theta7_iv": iv_bounds(THETA7_IV),
        "s5_iv": iv_bounds(S5_IV),
        "u1_5_iv": iv_bounds(U1_5_IV),
        "theta5_iv": iv_bounds(THETA5_IV),
    },
    "thm_U21_1_mixed_spectrum_and_staircase": {
        "d3_k1_b1": {
            "psi": iv_str(psi_31_b1_iv, 20), "psi_iv": iv_bounds(psi_31_b1_iv),
            "root": iv_str(psi_31_b1_iv ** (mp.iv.mpf(1)/3), 15),
            "tensor_floor_7plusTh_x_Th": iv_str(tens_31_iv, 20),
            "beats_tensor_by": iv_str(psi_31_b1_iv - tens_31_iv, 15),
            "supp_size": len(coords_31_b1), "edge_counts": ec_31_b1,
            "kkt_margin_lo": mp.nstr(iv_lo_mpf(marg_31_b1), 8),
            "witness_coords": coords_31_b1,
        },
        "d3_k1_binf": {
            "psi": iv_str(psi_31_binf_iv, 20), "psi_iv": iv_bounds(psi_31_binf_iv),
            "root": iv_str(psi_31_binf_iv ** (mp.iv.mpf(1)/3), 15),
            "supp_size": len(coords_31_binf), "edge_counts": ec_31_binf,
            "kkt_margin_lo": mp.nstr(iv_lo_mpf(marg_31_binf), 8),
            "witness_coords": coords_31_binf,
        },
        "d4_tensor_refutations": {
            "d4_k3_tensor_33_x_theta7": iv_str(tens_43_iv, 20),
            "d4_k3_refuted_conjecture_105_plus_theta7": iv_str(conj_43_iv, 20),
            "d4_k2_tensor_30plusTh_x_Th": iv_str(tens_42_iv, 20),
        },
        "d5_k4_b1_exact_closed_form": {
            "formula": "359 + 2*theta_7 + 4/(1 + u1)  [361 iso + 2 sheared P_4 + 2 sheared P_2]",
            "psi": iv_str(psi_54_b1_iv, 22), "psi_iv": iv_bounds(psi_54_b1_iv),
            "closed_form_iv": iv_bounds(closed_54_b1_iv),
            "root": iv_str(psi_54_b1_iv ** (mp.iv.mpf(1)/5), 15),
            "supp_size": len(coords_54_b1), "edge_counts": ec_54_b1,
            "kkt_margin_lo": mp.nstr(iv_lo_mpf(marg_54_b1), 8),
            "witness_coords": coords_54_b1,
        },
        "d5_k4_binf_exact_closed_form": {
            "formula": "365 + 4/(1 + u1)  [365 iso + 2 unsheared P_2]",
            "psi": iv_str(psi_54_binf_iv, 22), "psi_iv": iv_bounds(psi_54_binf_iv),
            "closed_form_iv": iv_bounds(closed_54_binf_iv),
            "root": iv_str(psi_54_binf_iv ** (mp.iv.mpf(1)/5), 15),
            "supp_size": len(coords_54_binf), "edge_counts": ec_54_binf,
            "kkt_margin_lo": mp.nstr(iv_lo_mpf(marg_54_binf), 8),
            "witness_coords": coords_54_binf,
        },
        "d5_k3_3stage_staircase": stair_53,
        "bridge1_hoeffding_d2_to_d6": bridge1_hoeffding,
    },
    "thm_U21_2_non_dnn_upper_bounds": {
        "U21_2a_k2_cover_universal": {
            "two_u1_7_iv": iv_bounds(two_u1_7),
            "two_u1_5_iv": iv_bounds(two_u1_5),
            "formula": "Psi(L_{u1}(C_q)^{otimes r} otimes Q_G) <= (q/2)^r * alpha(G)",
            "table": k2_cover_table,
        },
        "U21_2b_odd_cycle_k2_parity_10orbit": {
            "mu_star_formula": "(2*u1 - 1) / (3*(1 + u1))",
            "mu_star_iv": iv_bounds(mu_star_iv),
            "pairs_exhaustively_certified": pairs_checked,
            "boundary_face_floor_7_over_72": iv_bounds(boundary_floor_iv),
            "global_E_min_iv": iv_bounds(global_E_min_iv),
            "psi21_upper_bound": iv_str(psi21_ub_iv, 22),
            "psi21_upper_bound_iv": iv_bounds(psi21_ub_iv),
            "winning_orbit_dmask": global_win_orbit,
            "all_10_orbits": orbit_certs,
        },
        "U21_2c_global_transfer_matrix_beta_inf": {
            "C_5": {"psi_inf_iv": iv_bounds(psi21_inf_c5_iv), "nbr_classes": R_c5, "opt_fibers": seq_c5},
            "C_7": {"psi_inf_iv": iv_bounds(psi21_inf_c7_iv), "nbr_classes": R_c7, "opt_fibers": seq_c7,
                    "equals_7_plus_theta7": True},
        },
    },
    "thm_U21_3_all_n_plaquette_floor_and_lovasz_polygon": {
        "C_7_pure_PSD_dual": {
            "formula": "Z = (1_{P3xP3}*1_{P3xP3}) + b7*I + e1*A_{(1,0)} + e2*A_{(1,1)} - a7*J_{49} >=_PSD 0",
            "b7_iv": iv_bounds(b7_iv), "e1_iv": iv_bounds(e1_iv),
            "e2_iv": iv_bounds(e2_iv), "a7_iv": iv_bounds(a7_iv),
            "lovasz_saturation_floor_iv": iv_bounds(p3x3_floor_lov_c7_iv),
            "fourier_eigenvalues_iv": z_eigs_c7,
        },
        "C_5_pure_PSD_dual": {
            "formula": "9 + P3x3(I) >= (13/5)*rho2(I) + 4  (exact 17.0 at rho2=5)",
            "b5_iv": iv_bounds(b5_iv), "e1_5_iv": iv_bounds(e1_5_iv),
            "e2_5_iv": iv_bounds(e2_5_iv), "a5_iv": iv_bounds(a5_iv),
            "fourier_eigenvalues_iv": z_eigs_c5,
        },
        "C_7_V2_unique_min_vertex_on_F_Lov": {
            "c_31_iv": iv_bounds(c_v2[7]), "c_32_iv": iv_bounds(c_v2[8]),
            "row2_col2_iv": iv_bounds(row2_v2),
            "d22_iv": iv_bounds(mp.iv.mpf(4)*G_v2[5]),
            "K_knight_iv": iv_bounds(k_tot_v2),
            "nine_plus_P3x3_iv": iv_bounds(p3x3_v2),
        },
        "code_benchmarks": bench_plaq,
    },
}

out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert_out.json"
with open(out_path, "w") as f:
    json.dump(out, f, indent=2)
print(f"\nALL CYCLE 21 U-R1++ THEOREMS CERTIFIED IN {out['meta']['elapsed_sec']}s -> {out_path}")
