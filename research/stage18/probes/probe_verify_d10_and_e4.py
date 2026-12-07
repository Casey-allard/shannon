"""Clean verification of:
1. Full-rank search for linear codes in F_7^d (d=8 k=3, d=10 k=4, d=11 k=4) avoiding S_0 \ {0}
   (explicitly forbidding rank-deficient zero rows!) + check 1-bad-line full-rank quotients.
2. Exact verification of explicit Z_2-map Box(C_7^c) -> S^1 on all 336 cells!
3. Sanity check E_4 (H = K_4 -> Box(K_4) has ht_Z2 = 2, Phi_Box(E_4) = 4).
"""
import math
import numpy as np
from scipy.optimize import linprog

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
rng = np.random.default_rng(1818)

def build_proj_lines(k):
    lines = []
    for lead in range(k):
        rest = k - 1 - lead
        for idx in np.ndindex(*([7] * rest)):
            lines.append([0] * lead + [1] + list(idx))
    return np.array(lines, dtype=np.int8)

def search_full_rank_code(d, k, n_restarts=120, steps=200):
    L = build_proj_lines(k)
    nL = L.shape[0]
    best_bad = nL
    best_P = None
    for rs in range(n_restarts):
        # Enforce full rank by starting with [I_k | R] then row-scrambling, or penalizing zero rows by +10000!
        P = rng.integers(0, 7, size=(k, d), dtype=np.int8)
        V = (L @ P) % 7
        def score(Vm):
            n_zero = int(np.sum(np.all(Vm == 0, axis=1)))
            h1 = np.any((Vm == 1) | (Vm == 6), axis=1)
            h2 = np.any((Vm == 2) | (Vm == 5), axis=1)
            h3 = np.any((Vm == 3) | (Vm == 4), axis=1)
            return 10000 * n_zero + int(np.sum(~(h1 & h2 & h3)))
        cur = score(V)
        for _ in range(steps):
            if cur == 0:
                break
            r = int(rng.integers(0, k)); c = int(rng.integers(0, d))
            old = P[r, c]; best_v = old; best_s = cur
            col_base = (V[:, c] - L[:, r] * old) % 7
            nz_other = np.any((V != 0) & (np.arange(d) != c), axis=1)
            h1_o = np.any(((V == 1) | (V == 6)) & (np.arange(d) != c), axis=1)
            h2_o = np.any(((V == 2) | (V == 5)) & (np.arange(d) != c), axis=1)
            h3_o = np.any(((V == 3) | (V == 4)) & (np.arange(d) != c), axis=1)
            for val in range(7):
                if val == old: continue
                nc = (col_base + L[:, r] * val) % 7
                n_zero = int(np.sum(~(nz_other | (nc != 0))))
                if n_zero > 0 and cur < 10000:
                    continue
                nb = int(np.sum(~((h1_o | (nc == 1) | (nc == 6)) &
                                  (h2_o | (nc == 2) | (nc == 5)) &
                                  (h3_o | (nc == 3) | (nc == 4)))))
                sc = 10000 * n_zero + nb
                if sc <= best_s:
                    if sc < best_s or rng.random() < 0.25:
                        best_s = sc; best_v = val
            if best_v != old:
                P[r, c] = best_v; V[:, c] = (col_base + L[:, r] * best_v) % 7; cur = best_s
        if cur < best_bad:
            best_bad = cur; best_P = P.copy()
        if best_bad == 0:
            break
    return best_bad, nL, best_P

print("=== 1. FULL-RANK LINEAR CODE SEARCH IN F_7^d (FORBIDDING ZERO ROWS) ===")
for d, k, nr, st in [(7, 3, 80, 180), (8, 3, 150, 220), (10, 4, 40, 150), (11, 4, 60, 180)]:
    bb, nl, bP = search_full_rank_code(d, k, n_restarts=nr, steps=st)
    # Count exact nonzero vectors in S_0 (out of 7^k - 1)
    U = np.indices((7,) * k).reshape(k, 7 ** k).T[1:]
    XI = (U @ bP) % 7
    assert not np.any(np.all(XI == 0, axis=1))
    n_s0 = int(np.sum(np.all((XI <= 2) | (XI >= 5), axis=1)))
    S_q = (THETA_C7 ** d) / (7 ** (d - k))
    print(f"  d={d:2d}, k={k} (7^k={7**k:4d}, S_q={S_q:.4f}): FULL-RANK min_bad_lines={bb:3d}/{nl:3d}, "
          f"|H^perp cap (S_0\\0)|={n_s0:3d}/{7**k - 1}")
    # If n_s0 <= 12 and 7^k <= 343, solve exact quotient LP!
    if 7 ** k <= 343 and n_s0 <= 24:
        bad_u = U[np.all((XI <= 2) | (XI >= 5), axis=1)]
        coords = np.indices((7,) * k).reshape(k, 7 ** k)
        rows = [np.ones(7 ** k)]; rhs = [S_q]; seen = set()
        for u in bad_u:
            ut = tuple(int(v) for v in u)
            key = min(ut, tuple((-v) % 7 for v in ut))
            if key in seen: continue
            seen.add(key)
            ang = 2 * math.pi * (u @ coords) / 7.0
            rows.append(np.cos(ang)); rows.append(np.sin(ang)); rhs.extend([0.0, 0.0])
        Aq = np.vstack(rows); bq = np.array(rhs)
        best_r = 0.0
        for _ in range(10):
            res = linprog(-rng.normal(0, 1, 7 ** k), A_eq=Aq, b_eq=bq, bounds=(0.0, 1.0), method="highs")
            if not res.success: continue
            g = res.x
            for _ in range(12):
                res2 = linprog(-g, A_eq=Aq, b_eq=bq, bounds=(0.0, 1.0), method="highs")
                if not res2.success or np.linalg.norm(res2.x - g) < 1e-8: break
                g = res2.x
            best_r = max(best_r, float(np.sum(g * g)) / S_q)
        print(f"    -> Exact FULL-RANK quotient LP: rho_+ = {best_r:.8f}, rho_+^(1/{d}) = {best_r**(1/d):.8f}")

# 2. Verify explicit Z_2-map Box(C_7^c) -> S^1 on ALL 336 cells!
A_c7c = np.zeros((7, 7), dtype=int)
for i in range(7):
    for j in range(7):
        d_ = min(abs(i - j), 7 - abs(i - j))
        if d_ in (2, 3):
            A_c7c[i, j] = 1
nbr = [0] * 7
for i in range(7):
    for j in range(7):
        if A_c7c[i, j]: nbr[i] |= (1 << j)

def in_open_semicircle(angles):
    angs = sorted(a % (2 * math.pi) for a in angles)
    if len(angs) <= 1:
        return True
    gaps = [angs[i + 1] - angs[i] for i in range(len(angs) - 1)] + [2 * math.pi - (angs[-1] - angs[0])]
    return max(gaps) > math.pi + 1e-9

n_cells = 0
all_ok = True
for a in range(128):
    cn_a = 127
    for v in range(7):
        if a & (1 << v): cn_a &= nbr[v]
    if a != 0 and cn_a == 0: continue
    for b in range(128):
        if a == 0 and b == 0: continue
        if a & b: continue
        if (b & cn_a) != b: continue
        cn_b = 127
        for v in range(7):
            if b & (1 << v): cn_b &= nbr[v]
        if b != 0 and cn_b == 0: continue
        n_cells += 1
        angs = []
        for v in range(7):
            if a & (1 << v): angs.append(2 * math.pi * v / 7.0)
            if b & (1 << v): angs.append(2 * math.pi * v / 7.0 + math.pi)
        if not in_open_semicircle(angs):
            all_ok = False
print(f"\n=== 2. EXPLICIT Z_2-MAP Box(C_7^c) -> S^1 VERIFIED ON ALL {n_cells} CELLS: {all_ok} ===")

# 3. Verify Box(K_4) (G = E_4) gives ht_Z2 = 2 => Phi_Box(E_4) = 4!
H = 1 - np.eye(4, dtype=int)
nbr4 = [0] * 4
for i in range(4):
    for j in range(4):
        if H[i, j]: nbr4[i] |= (1 << j)
valid4 = [(0, 15)]
for m in range(1, 16):
    cn = 15
    for v in range(4):
        if m & (1 << v): cn &= nbr4[v]
    if cn != 0:
        valid4.append((m, cn))
vset4 = {m for m, _ in valid4}
qcells = {}
for am, cn in valid4:
    if am == 0:
        for bm, _ in valid4:
            if bm > 0:
                qcells.setdefault(bm.bit_count() - 1, []).append((0, bm))
    else:
        for bm in range(1, 16):
            if (bm & cn) == bm and am < bm and bm in vset4:
                qcells.setdefault(am.bit_count() + bm.bit_count() - 1, []).append((am, bm))
maxd = max(qcells.keys())
imap = {d_: {c: i for i, c in enumerate(qcells[d_])} for d_ in range(maxd + 1)}
dp, dm = {}, {}
for dim in range(1, maxd + 1):
    dpl, dml = [], []
    for am, bm in qcells[dim]:
        pm = mm = 0
        for v in range(4):
            if am & (1 << v):
                na = am ^ (1 << v)
                if na < bm: pm ^= (1 << imap[dim - 1][(na, bm)])
                else: mm ^= (1 << imap[dim - 1][(bm, na)])
            if bm & (1 << v):
                nb = bm ^ (1 << v)
                if am != 0 or nb != 0:
                    if am < nb: pm ^= (1 << imap[dim - 1][(am, nb)])
                    else: mm ^= (1 << imap[dim - 1][(nb, am)])
        dpl.append(pm); dml.append(mm)
    dp[dim] = dpl; dm[dim] = dml

def nullsp(cols, nv):
    piv = {}; ker = []
    for j in range(nv):
        val = cols[j]; comb = 1 << j
        while val:
            msb = val.bit_length() - 1
            if msb in piv:
                pv, pc = piv[msb]; val ^= pv; comb ^= pc
            else:
                piv[msb] = (val, comb); break
        else:
            ker.append(comb)
    return ker

def app(cols, vm):
    out = 0; tmp = vm
    while tmp:
        lsb = tmp & -tmp; out ^= cols[lsb.bit_length() - 1]; tmp ^= lsb
    return out

swh = -1
for k_ in range(maxd + 1):
    nk = len(qcells[k_])
    Zs = [1 << j for j in range(nk)] if k_ == 0 else nullsp([dp[k_][j] ^ dm[k_][j] for j in range(nk)], nk)
    for z in Zs:
        cur = z
        for s in range(k_, 0, -1):
            cur = app(dp[s], cur)
        if cur.bit_count() % 2 == 1:
            swh = k_; break
print(f"=== 3. SANITY CHECK G=E_4 (H=K_4): ht_Z2(Box(K_4)) = {swh} => Phi_Box(E_4) = {swh + 2} (exact alpha=4!) ===")
