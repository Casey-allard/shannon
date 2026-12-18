import os
import sys
import json
import time
import itertools
import numpy as np
import cvxpy as cp

LETTERS = ["B", "N", "A", "D", "H", "V"]
SEP_PAIRS = {
    (0, 4), (0, 5),
    (1, 2), (1, 3), (1, 4), (1, 5),
    (2, 3), (2, 4),
    (3, 5),
}
SEP = [[False] * 6 for _ in range(6)]
for u, v in SEP_PAIRS:
    SEP[u][v] = True
    SEP[v][u] = True
H6_EDGES = [(u, v) for u in range(6) for v in range(u + 1, 6) if not SEP[u][v]]

def solve_vartheta_h6(weights):
    w = np.array(weights, dtype=float)
    M = cp.Variable((7, 7), symmetric=True)
    x = M[0, 1:]
    Y = M[1:, 1:]
    constraints = [M >> 0, M[0, 0] == 1, cp.diag(Y) == x]
    for u, v in H6_EDGES:
        constraints.append(Y[u, v] == 0)
    prob = cp.Problem(cp.Maximize(w @ x), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), np.array(x.value, dtype=float)

def closed_nbr_set(d, S):
    out = set()
    deltas = list(itertools.product((-1, 0, 1), repeat=d))
    for v in S:
        for dd in deltas:
            out.add(tuple((v[j] + dd[j]) % 7 for j in range(d)))
    return out

def verify_h6(d, ports):
    def conf(a, b):
        for j in range(d):
            dd = abs(a[j] - b[j])
            if dd > 3: dd = 7 - dd
            if dd >= 2: return False
        return True
    for L in range(6):
        P = list(ports[L])
        if len(P) != len(set(P)): return False
        for i in range(len(P)):
            for k in range(i + 1, len(P)):
                if conf(P[i], P[k]): return False
    for L1, L2 in SEP_PAIRS:
        for x in ports[L1]:
            for y in ports[L2]:
                if conf(x, y): return False
    return True

def plateau_neighbors(d, I1, n_neighbors=800, seed=42):
    rng = np.random.default_rng(seed)
    N = 7 ** d
    p7 = [7 ** j for j in range(d)]
    deltas = list(itertools.product((-1, 0, 1), repeat=d))

    def to_id(v):
        return sum(int(v[j]) * p7[j] for j in range(d))
    def from_id(u):
        res = []
        for _ in range(d):
            res.append(int(u % 7)); u //= 7
        return tuple(res)

    nbrs = []
    for u in range(N):
        v = from_id(u)
        nbrs.append([to_id(tuple((v[j] + dd[j]) % 7 for j in range(d))) for dd in deltas])

    I1_ids = [to_id(v) for v in I1]
    out_sets = []
    seen = {frozenset(I1_ids)}

    # Diverse plateau walks of short, medium, and long lengths!
    step_choices = [1, 2, 3, 4, 6, 8, 12, 16, 24, 36, 50, 80]
    for w_idx in range(n_neighbors):
        cur = set(I1_ids)
        conf_cnt = [0] * N
        for u in cur:
            for nb in nbrs[u]:
                conf_cnt[nb] += 1
        steps = int(step_choices[w_idx % len(step_choices)])
        for _ in range(steps):
            t1 = [u for u in range(N) if conf_cnt[u] == 1 and u not in cur]
            if not t1:
                break
            y = int(t1[rng.integers(len(t1))])
            x = next(nb for nb in nbrs[y] if nb in cur)
            cur.remove(x)
            for nb in nbrs[x]: conf_cnt[nb] -= 1
            cur.add(y)
            for nb in nbrs[y]: conf_cnt[nb] += 1
        fs = frozenset(cur)
        if fs not in seen:
            seen.add(fs)
            out_sets.append([from_id(u) for u in cur])

    # Also add signed-permutation + translation copies of I1 with substantial overlap
    I1_set = set(I1)
    for _ in range(500):
        perm = rng.permutation(d)
        sgn = rng.choice([-1, 1], size=d)
        sh = rng.integers(0, 7, size=d)
        I2 = [tuple((int(sgn[j]) * v[perm[j]] + int(sh[j])) % 7 for j in range(d)) for v in I1]
        ov = len(I1_set.intersection(I2))
        if len(I1) * 0.35 <= ov < len(I1):
            fs = frozenset(to_id(v) for v in I2)
            if fs not in seen:
                seen.add(fs)
                out_sets.append(I2)

    return out_sets

def fft_h6_extract(d, I1, label, n_I2=600, n_I3_autos=64, n_I3_plat=32, seed=42):
    t0 = time.time()
    I1 = [tuple(int(c) for c in v) for v in I1]
    I1_set = set(I1)
    M = len(I1)
    shape = (7,) * d
    rng = np.random.default_rng(seed)

    I2_list = plateau_neighbors(d, I1, n_neighbors=n_I2, seed=seed)

    # Build rich I3 templates: I1, -I1, signed perms of I1, AND diverse plateau-walked I2s!
    I3_templates = []
    seen_t = set()
    def add_template(T):
        fs = frozenset(T)
        if fs in seen_t: return
        seen_t.add(fs)
        arr = np.zeros(shape, dtype=np.float64)
        for v in T: arr[v] = 1.0
        I3_templates.append((T, np.conj(np.fft.fftn(arr))))

    add_template(I1)
    add_template([tuple((-c) % 7 for c in v) for v in I1])
    for _ in range(n_I3_autos):
        perm = rng.permutation(d)
        sgn = rng.choice([-1, 1], size=d)
        T = [tuple((int(sgn[j]) * v[perm[j]]) % 7 for j in range(d)) for v in I1]
        add_template(T)
    for k in range(min(n_I3_plat, len(I2_list))):
        add_template(I2_list[k * max(1, len(I2_list) // max(1, n_I3_plat))])

    print(f"\n=== SCALED FFT 3-SET H_6 EXTRACTOR [{label}] (d={d}, M={M}, {len(I2_list)} I2s x {len(I3_templates)} I3-tmpls x {7**d} shifts) ===", flush=True)

    best_th = float(M)
    best_a2 = M * M
    best_th_rec = None
    best_a2_rec = None
    best_h_clean = 0

    for I2 in I2_list:
        I2_set = set(I2)
        B = I1_set & I2_set
        H = I1_set - I2_set
        V = I2_set - I1_set
        h = len(H)
        if h == 0:
            continue
        NH = closed_nbr_set(d, H)
        NV = closed_nbr_set(d, V)
        F = NH & NV

        arr_F = np.zeros(shape, dtype=np.float64)
        for v in F: arr_F[v] = 1.0
        fft_F = np.fft.fftn(arr_F)

        min_hits = M + 1
        best_s = None
        best_T = None
        for T, cfft_T in I3_templates:
            corr = np.fft.ifftn(fft_F * cfft_T).real
            flat_idx = int(np.argmin(corr))
            hits = int(round(corr.flat[flat_idx]))
            if hits < min_hits:
                min_hits = hits
                best_s = tuple(int(x) for x in np.unravel_index(flat_idx, shape))
                best_T = T
                if hits == 0:
                    break

        nad = M - min_hits
        # Exact H_6^2 7-term weight: B^2 + 2*h*NAD = (M-h)^2 + 2*h*(M - min_hits) = M^2 + h^2 - 2*h*min_hits!
        a2_val = max(M * M, (M - h) * (M - h) + 2 * h * nad)

        # Only build full port lists & solve SDP when promising!
        if a2_val > best_a2 or (min_hits == 0 and h >= best_h_clean) or (h - min_hits >= 1 and min_hits <= 3):
            I3_shifted = [tuple((v[j] + best_s[j]) % 7 for j in range(d)) for v in best_T]
            N_set = [v for v in I3_shifted if v not in NH and v not in NV]
            A_set = [v for v in I3_shifted if v not in NH and v in NV]
            D_set = [v for v in I3_shifted if v in NH and v not in NV]
            cnt = [len(B), len(N_set), len(A_set), len(D_set), len(H), len(V)]
            th, _ = solve_vartheta_h6(cnt)
            if th > best_th + 1e-6 or a2_val > best_a2:
                ports = [list(B), N_set, A_set, D_set, list(H), list(V)]
                if verify_h6(d, ports):
                    if min_hits == 0 and h > best_h_clean:
                        best_h_clean = h
                    if th > best_th + 1e-6:
                        best_th = th
                        best_th_rec = (th, cnt, a2_val, ports)
                        print(f"  [NEW th] h={h:2d} hits={min_hits:2d} cnt={cnt} (NAD={nad}) -> "
                              f"th={th:.6f} (r={th**(1/d):.6f}) H6^2={a2_val} (r2={a2_val**(1/(2*d)):.6f})", flush=True)
                    if a2_val > best_a2:
                        best_a2 = a2_val
                        best_a2_rec = (th, cnt, a2_val, ports)
                        print(f"  [NEW a2] h={h:2d} hits={min_hits:2d} cnt={cnt} (NAD={nad}) -> "
                              f"th={th:.6f} (r={th**(1/d):.6f}) H6^2={a2_val} (r2={a2_val**(1/(2*d)):.6f})", flush=True)

    print(f"  Done in {time.time() - t0:.2f}s. Best th={best_th:.6f} (r={best_th**(1/d):.6f}), best H6^2={best_a2} (vs M^2={M*M})", flush=True)
    return best_th_rec, best_a2_rec

def check_chirality_full(d, verts):
    """
    Compute BOTH raw chirality |S cap (-S)| AND translation-invariant inversion symmetry
    max_{c in Z_7^d} |S cap (c - S)| via exact FFT autocorrelation S * S!
    Notice: |S cap (c - S)| = #{(u, v) in S x S : u + v == c mod 7} = (1_S * 1_S)(c)!!
    Exact for ALL 7^d centers c in milliseconds via FFT!
    """
    shape = (7,) * d
    arr = np.zeros(shape, dtype=np.float64)
    for v in verts:
        arr[tuple(v)] = 1.0
    f = np.fft.fftn(arr)
    conv = np.fft.ifftn(f * f).real
    raw_ch = int(round(conv[(0,) * d]))
    max_inv = int(round(np.max(conv)))
    min_inv = int(round(np.min(conv)))
    min_idx = tuple(int(x) for x in np.unravel_index(int(np.argmin(conv)), shape))
    return raw_ch, min_inv, max_inv, min_idx

def shift_to_min_chirality(d, verts):
    """
    Find optimal shift t in Z_7^d minimizing |(S+t) cap (-(S+t))| = |S cap (-2t - S)|!
    Since -2t covers ALL c in Z_7^d bijectively (2 is invertible mod 7, inv(2)=4, so t = -4*c = 3*c mod 7!),
    setting t = (3 * c_min) mod 7 achieves EXACTLY min_c |S cap (c - S)|!
    """
    raw_ch, min_inv, max_inv, c_min = check_chirality_full(d, verts)
    t = tuple((3 * c) % 7 for c in c_min)
    shifted = [tuple((v[j] + t[j]) % 7 for j in range(d)) for v in verts]
    raw2, min2, max2, _ = check_chirality_full(d, shifted)
    assert raw2 == min_inv
    return shifted, raw2, max2

def build_best_h6_product(d1, ports1, d2, ports2):
    """Try both standard and sigma-swapped 7-term H_6 x H_6 supports and return the larger!"""
    # Standard: (B,B), (N,V), (D,V), (A,H), (H,N), (H,D), (V,A)
    pairs_a = [(0,0), (1,5), (3,5), (2,4), (4,1), (4,3), (5,2)]
    # Swapped (sigma on factor 2: A<->D, H<->V): (B,B), (N,H), (D,H), (A,V), (H,N), (H,A), (V,D)
    pairs_b = [(0,0), (1,4), (3,4), (2,5), (4,1), (4,2), (5,3)]
    # Also check (B+H)x(B+H) fallback
    def build(ps):
        out = []
        for L1, L2 in ps:
            for u in ports1[L1]:
                for v in ports2[L2]:
                    out.append(tuple(int(x) for x in u) + tuple(int(x) for x in v))
        return out
    wa = build(pairs_a)
    wb = build(pairs_b)
    return wa if len(wa) >= len(wb) else wb

def verify_indep_fast(d, verts):
    if len(verts) != len(set(verts)):
        return False
    vset = set(verts)
    deltas = list(itertools.product((-1, 0, 1), repeat=d))
    for v in verts:
        for dd in deltas:
            u = tuple((v[j] + dd[j]) % 7 for j in range(d))
            if u != v and u in vset:
                return False
    return True

def main():
    primal_dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/"

    with open(primal_dir + "c7_d3_chiral_best.json") as f:
        I1_d3 = [tuple(v) for v in json.load(f)["vertices"]]
    with open(primal_dir + "euler_d4_108.json") as f:
        I1_d4 = [tuple(v) for v in json.load(f)["vertices"]]

    # 1. Audit translation-invariant chirality of all our existing witnesses first!
    print("=== 0. TRANSLATION-INVARIANT CHIRALITY AUDIT (max_c |S cap (c-S)|) ===", flush=True)
    for fn, dim in [
        ("c7_d3_chiral_best.json", 3),
        ("euler_d4_108.json", 4),
        ("d6_ladder_best.json", 6),
        ("d6_chiral_twisted_best.json", 6),
        ("d7_ladder_chiral_best.json", 7),
        ("d7_chiral_twisted_best.json", 7),
    ]:
        p = primal_dir + fn
        if not os.path.exists(p): continue
        with open(p) as f:
            vs = [tuple(v) for v in json.load(f)["vertices"]]
        raw_ch, min_inv, max_inv, _ = check_chirality_full(dim, vs)
        print(f"  {fn:30s} (d={dim}, |S|={len(vs):4d}): raw|S∩-S|={raw_ch:4d}, min_c={min_inv:4d}, max_c|S∩(c-S)|={max_inv:4d} ({100.0*max_inv/len(vs):.1f}% inv-sym)", flush=True)

    # 2. Scaled FFT H_6 extraction on C_7^3 and C_7^4!
    rec3_th, rec3_a2 = fft_h6_extract(3, I1_d3, "C7_3_scaled", n_I2=1000, n_I3_autos=64, n_I3_plat=48, seed=3030)
    rec4_th, rec4_a2 = fft_h6_extract(4, I1_d4, "C7_4_scaled", n_I2=800,  n_I3_autos=64, n_I3_plat=48, seed=4040)

    # Save exact H_6(3) and H_6(4) port witnesses
    best3 = rec3_a2 if (rec3_a2 and (not rec3_th or rec3_a2[2] >= rec3_th[2])) else rec3_th
    best4 = rec4_a2 if (rec4_a2 and (not rec4_th or rec4_a2[2] >= rec4_th[2])) else rec4_th

    if rec3_th:
        with open(primal_dir + "h6_d3_best_theta.json", "w") as f:
            json.dump({
                "d": 3, "counts": [int(x) for x in rec3_th[1]],
                "vartheta_h6": float(rec3_th[0]), "rate": float(rec3_th[0] ** (1/3)),
                "h6_pow2": int(rec3_th[2]),
                "ports": {LETTERS[L]: [[int(c) for c in v] for v in rec3_th[3][L]] for L in range(6)}
            }, f, indent=2)
    if best4:
        with open(primal_dir + "h6_d4_best_theta.json", "w") as f:
            json.dump({
                "d": 4, "counts": [int(x) for x in best4[1]],
                "vartheta_h6": float(best4[0]), "rate": float(best4[0] ** (1/4)),
                "h6_pow2": int(best4[2]),
                "ports": {LETTERS[L]: [[int(c) for c in v] for v in best4[3][L]] for L in range(6)}
            }, f, indent=2)

    # 3. Assemble & certify H_6(3) x H_6(3) (d=6), H_6(3) x H_6(4) (d=7), H_6(4) x H_6(4) (d=8)!
    print("\n=== ASSEMBLING & CERTIFYING NON-PRODUCT CHIRAL PORT-COUPLED WITNESSES ===", flush=True)
    if best3:
        w6_raw = build_best_h6_product(3, best3[3], 3, best3[3])
        w6, raw6, max6 = shift_to_min_chirality(6, w6_raw)
        ok6 = verify_indep_fast(6, w6)
        p6a = len(set(v[:3] for v in w6))
        p6b = len(set(v[3:] for v in w6))
        print(f"  [d=6 H_6(3)xH_6(3)] size={len(w6)} (r={len(w6)**(1/6):.6f}) valid={ok6} raw|S∩-S|={raw6} max_c={max6} ({100*max6/len(w6):.1f}%) proj={p6a}x{p6b}", flush=True)
        if ok6 and len(w6) > 1089:
            with open(primal_dir + "d6_h6_3x3_chiral_witness.json", "w") as f:
                json.dump({
                    "d": 6, "size": len(w6), "rate": float(len(w6)**(1/6)),
                    "chiral_overlap": raw6, "max_inversion_overlap": max6,
                    "proj_first3": p6a, "proj_last3": p6b,
                    "meta": f"H6(3)xH6(3) counts3={best3[1]}",
                    "vertices": [[int(c) for c in v] for v in w6]
                }, f)

    # Try ALL pairs (rec3_th/a2) x (rec4_th/a2) for max d=7 size!
    cands3 = [c for c in [rec3_th, rec3_a2] if c is not None]
    cands4 = [c for c in [rec4_th, rec4_a2] if c is not None]
    best_w7 = None
    best_w7_info = None
    for c3 in cands3:
        for c4 in cands4:
            w7_raw = build_best_h6_product(3, c3[3], 4, c4[3])
            if best_w7 is None or len(w7_raw) > len(best_w7):
                best_w7 = w7_raw
                best_w7_info = (c3[1], c4[1])
    if best_w7 is not None:
        w7, raw7, max7 = shift_to_min_chirality(7, best_w7)
        ok7 = verify_indep_fast(7, w7)
        p7a = len(set(v[:3] for v in w7))
        p7b = len(set(v[3:] for v in w7))
        print(f"  [d=7 H_6(3)xH_6(4)] size={len(w7)} (r={len(w7)**(1/7):.6f}) valid={ok7} raw|S∩-S|={raw7} max_c={max7} ({100*max7/len(w7):.1f}%) proj={p7a}x{p7b} [+{len(w7)-3430} over chiral 3,430, +{len(w7)-3564} over 33x108!!]", flush=True)
        if ok7 and len(w7) > 3564:
            with open(primal_dir + "d7_h6_3x4_chiral_witness.json", "w") as f:
                json.dump({
                    "d": 7, "size": len(w7), "rate": float(len(w7)**(1/7)),
                    "chiral_overlap": raw7, "max_inversion_overlap": max7,
                    "proj_first3": p7a, "proj_last4": p7b,
                    "meta": f"H6(3)xH6(4) non-product chiral port-coupled counts3={best_w7_info[0]} counts4={best_w7_info[1]}",
                    "vertices": [[int(c) for c in v] for v in w7]
                }, f)

if __name__ == "__main__":
    main()
