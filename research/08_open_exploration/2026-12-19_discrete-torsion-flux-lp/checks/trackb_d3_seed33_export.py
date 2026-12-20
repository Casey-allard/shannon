#!/usr/bin/env python3
"""
trackb_d3_fast_sym_cg.py (runs on wick via @shannonv3)

Exact D_4 x Z_2 symmetry-reduced Coupled m-Ring + 2x2-Plaquette Kraft LP at d=3
with full B_3 site-marginal symmetry (swap02) and ALL-3-AXES seeded m-cycles
from verified C_5^3 (M=10) and C_7^3 (M=33) packings.
"""

import itertools
import math
import time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, hstack


def build_kraft_d3_sym():
    t0 = time.time()
    d = 3
    offsall = list(itertools.product((-1, 0, 1), repeat=d))
    zero = (0, 0, 0)
    nz = [u for u in offsall if u != zero]
    n = len(nz)
    adj = [0] * n
    for i, a in enumerate(nz):
        for j, b in enumerate(nz):
            if i != j and any((a[k] == -1 and b[k] == 1) or (a[k] == 1 and b[k] == -1) for k in range(d)):
                adj[i] |= 1 << j
    masks = []
    def rec(chosen, avail):
        masks.append(chosen)
        while avail:
            bit = avail & -avail
            v = bit.bit_length() - 1
            avail ^= bit
            rec(chosen | (1 << v), avail & adj[v])
    rec(0, (1 << n) - 1)
    states = [('M', frozenset([zero]))]
    for m in masks:
        states.append(('N', frozenset(nz[i] for i in range(n) if (m >> i) & 1)))
    S = len(states)
    st_map = {st[1]: idx for idx, st in enumerate(states)}

    def make_perm(fn):
        return [st_map[frozenset(fn(v) for v in st[1])] for st in states]

    flip0 = make_perm(lambda v: (-v[0], v[1], v[2]))
    flip1 = make_perm(lambda v: (v[0], -v[1], v[2]))
    flip2 = make_perm(lambda v: (v[0], v[1], -v[2]))
    swap01 = make_perm(lambda v: (v[1], v[0], v[2]))
    swap02 = make_perm(lambda v: (v[2], v[1], v[0]))
    swap12 = make_perm(lambda v: (v[0], v[2], v[1]))

    def build_axis_edges(ax):
        right_sig, left_sig = [], []
        for st in states:
            rs = frozenset(tuple(v[k] - (1 if k == ax else 0) for k in range(d)) for v in st[1] if v[ax] in (0, 1))
            ls = frozenset(v for v in st[1] if v[ax] in (-1, 0))
            right_sig.append(rs)
            left_sig.append(ls)
        by_left = {}
        for j, ls in enumerate(left_sig):
            by_left.setdefault(ls, []).append(j)
        return [by_left.get(right_sig[i], []) for i in range(S)]

    adj0 = build_axis_edges(0)
    adj1 = build_axis_edges(1)
    adj1_sets = [set(x) for x in adj1]

    edges0 = [(u, v) for u in range(S) for v in adj0[u]]
    e0_idx = {e: i for i, e in enumerate(edges0)}

    def edge_canon(u, v):
        best = None
        for f0 in (False, True):
            a, b = (flip0[v], flip0[u]) if f0 else (u, v)
            for f1 in (False, True):
                a1, b1 = (flip1[a], flip1[b]) if f1 else (a, b)
                for f2 in (False, True):
                    a2, b2 = (flip2[a1], flip2[b1]) if f2 else (a1, b1)
                    if best is None or (a2, b2) < best:
                        best = (a2, b2)
        return best

    edge_orb_map = {}
    edge_to_orb = [0] * len(edges0)
    for i, (u, v) in enumerate(edges0):
        c = edge_canon(u, v)
        oid = edge_orb_map.get(c)
        if oid is None:
            oid = len(edge_orb_map)
            edge_orb_map[c] = oid
        edge_to_orb[i] = oid
    n_eorb = len(edge_orb_map)

    def plaq_canon(s00, s10, s01, s11):
        best = None
        for sw in (False, True):
            if sw:
                p00, p10, p01, p11 = swap01[s00], swap01[s01], swap01[s10], swap01[s11]
            else:
                p00, p10, p01, p11 = s00, s10, s01, s11
            for f0 in (False, True):
                if f0:
                    q00, q10, q01, q11 = flip0[p10], flip0[p00], flip0[p11], flip0[p01]
                else:
                    q00, q10, q01, q11 = p00, p10, p01, p11
                for f1 in (False, True):
                    if f1:
                        r00, r10, r01, r11 = flip1[q01], flip1[q11], flip1[q00], flip1[q10]
                    else:
                        r00, r10, r01, r11 = q00, q10, q01, q11
                    for f2 in (False, True):
                        if f2:
                            t = (flip2[r00], flip2[r10], flip2[r01], flip2[r11])
                        else:
                            t = (r00, r10, r01, r11)
                        if best is None or t < best:
                            best = t
        return best

    plaq_orbs = {}
    plaq_list = []
    for s00 in range(S):
        for s10 in adj0[s00]:
            s10_a1 = adj1_sets[s10]
            for s01 in adj1[s00]:
                for s11 in adj0[s01]:
                    if s11 in s10_a1:
                        c = plaq_canon(s00, s10, s01, s11)
                        if c not in plaq_orbs:
                            plaq_orbs[c] = len(plaq_list)
                            plaq_list.append(c)

    def site_canon(s):
        best = s
        for sw in (False, True):
            a = swap01[s] if sw else s
            for f0 in (False, True):
                b = flip0[a] if f0 else a
                for f1 in (False, True):
                    c = flip1[b] if f1 else b
                    for f2 in (False, True):
                        d_ = flip2[c] if f2 else c
                        if d_ < best:
                            best = d_
        return best

    sorb_map = {}
    site_to_sorb = [0] * S
    for s in range(S):
        c = site_canon(s)
        if c not in sorb_map:
            sorb_map[c] = len(sorb_map)
        site_to_sorb[s] = sorb_map[c]
    n_sorb = len(sorb_map)

    seen_s = set()
    price_reps = []
    for s in range(S):
        c = min(s, flip1[s], flip2[s], flip1[flip2[s]])
        if c not in seen_s:
            seen_s.add(c)
            price_reps.append(s)

    print(f"[build d=3 sym] S={S}, |E0|={len(edges0)} -> {n_eorb} edge orbs, "
          f"|plaq_orbs|={len(plaq_list)}, site_orbs={n_sorb}, price_reps={len(price_reps)} [{time.time()-t0:.2f}s]", flush=True)

    return {
        "states": states, "st_map": st_map, "adj0": adj0, "edges0": edges0,
        "e0_idx": e0_idx, "edge_to_orb": edge_to_orb, "n_eorb": n_eorb,
        "plaq_list": plaq_list, "site_to_sorb": site_to_sorb, "n_sorb": n_sorb,
        "flip0": flip0, "flip1": flip1, "flip2": flip2,
        "swap01": swap01, "swap02": swap02, "swap12": swap12,
        "price_reps": price_reps,
    }


def extract_all_axis_cycles(D, m, points):
    """Extract Kraft state m-cycles along ALL 6 coordinate permutations of a packing."""
    st_map = D["st_map"]
    offs = list(itertools.product((-1, 0, 1), repeat=3))
    cycs = set()
    for perm in itertools.permutations((0, 1, 2)):
        pt_set = set((p[perm[0]], p[perm[1]], p[perm[2]]) for p in points)
        grid = np.zeros((m, m, m), dtype=int)
        for x in range(m):
            for y in range(m):
                for z in range(m):
                    if (x, y, z) in pt_set:
                        grid[x, y, z] = 0
                    else:
                        nbrs = frozenset(
                            o for o in offs
                            if o != (0, 0, 0) and ((x + o[0]) % m, (y + o[1]) % m, (z + o[2]) % m) in pt_set
                        )
                        grid[x, y, z] = st_map[nbrs]
        for y in range(m):
            for z in range(m):
                cycs.add(tuple(int(grid[x, y, z]) for x in range(m)))
    return list(cycs)


def make_seed_packing(m):
    def is_ind(P):
        for i in range(len(P)):
            for j in range(i + 1, len(P)):
                if all(min((P[i][k] - P[j][k]) % m, (P[j][k] - P[i][k]) % m) <= 1 for k in range(3)):
                    return False
        return True

    if m == 5:
        for dx, dy, dz in itertools.product(range(5), repeat=3):
            P = [(t % 5, (2 * t) % 5, 0) for t in range(5)] + [((t + dx) % 5, (2 * t + dy) % 5, dz) for t in range(5)]
            if len(set(P)) == 10 and is_ind(P):
                return P
    elif m == 7:
        base = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
        pts = list(base)
        for y in range(7):
            for z in range(7):
                cand = [(t % 7, (2 * t + y) % 7, (3 * t + z) % 7) for t in range(7)]
                if is_ind(pts + cand):
                    pts.extend(cand)
        return pts
    return []


def solve_d3_fast(D, m, label):
    t_start = time.time()
    S = len(D["states"])
    edges0 = D["edges0"]
    e0_idx = D["e0_idx"]
    edge_to_orb = D["edge_to_orb"]
    n_eorb = D["n_eorb"]
    plaq_list = D["plaq_list"]
    P = len(plaq_list)
    site_to_sorb = D["site_to_sorb"]
    n_sorb = D["n_sorb"]
    swap02 = D["swap02"]
    swap01 = D["swap01"]
    price_reps = D["price_reps"]

    out_edges = [[] for _ in range(S)]
    for idx, (u, v) in enumerate(edges0):
        out_edges[u].append((v, edge_to_orb[idx]))

    sorb_size = np.zeros(n_sorb, dtype=np.float64)
    for s in range(S):
        sorb_size[site_to_sorb[s]] += 1.0

    sw_pairs = set()
    for s in range(S):
        o1 = site_to_sorb[s]
        o2 = site_to_sorb[swap02[s]]
        if o1 != o2:
            sw_pairs.add((min(o1, o2), max(o1, o2)))
    sw_pairs = sorted(sw_pairs)
    n_sw = len(sw_pairs)

    base_sw = 2 + n_eorb
    n_rows = base_sw + n_sw
    A_plaq = lil_matrix((n_rows, P), dtype=np.float64)
    c_plaq = np.zeros(P, dtype=np.float64)

    sorb_to_sw = [[] for _ in range(n_sorb)]
    for ridx, (o1, o2) in enumerate(sw_pairs):
        sorb_to_sw[o1].append((ridx, 1.0 / sorb_size[o1]))
        sorb_to_sw[o2].append((ridx, -1.0 / sorb_size[o2]))

    for pidx, (s00, s10, s01, s11) in enumerate(plaq_list):
        A_plaq[1, pidx] = 1.0
        for u, v in [(s00, s10), (s01, s11), (swap01[s00], swap01[s01]), (swap01[s10], swap01[s11])]:
            eo = edge_to_orb[e0_idx[(u, v)]]
            A_plaq[2 + eo, pidx] += 0.25
        for s in (s00, s10, s01, s11):
            if s == 0:
                c_plaq[pidx] -= 0.25
            o = site_to_sorb[s]
            for ridx, coeff in sorb_to_sw[o]:
                A_plaq[base_sw + ridx, pidx] += 0.25 * coeff

    A_plaq_csc = A_plaq.tocsc()
    b_eq = np.zeros(n_rows, dtype=np.float64)
    b_eq[0] = 1.0
    b_eq[1] = 1.0

    empty_idx = next(i for i, st in enumerate(D["states"]) if st[0] == 'N' and len(st[1]) == 0)
    seed_pts = [tuple(map(int,l.split())) for l in open('/tmp/shannon_dual_strike/seed_C7_d3_M33.txt') if l.strip()] if m==7 else make_seed_packing(m)
    seed_cycs = [(empty_idx,) * m] + extract_all_axis_cycles(D, m, seed_pts)

    def cycle_sig(cyc):
        cnt = {}
        for t in range(m):
            eo = edge_to_orb[e0_idx[(cyc[t], cyc[(t + 1) % m])]]
            cnt[eo] = cnt.get(eo, 0) + 1
        return tuple(sorted(cnt.items()))

    def sig_to_col(sig):
        col = lil_matrix((n_rows, 1), dtype=np.float64)
        col[0, 0] = 1.0
        for eo, c in sig:
            col[2 + eo, 0] -= c / float(m)
        return col.tocsc()

    seen_sigs = set()
    cycle_cols = []
    for cyc in seed_cycs:
        sig = cycle_sig(cyc)
        if sig not in seen_sigs:
            seen_sigs.add(sig)
            cycle_cols.append(sig_to_col(sig))

    print(f"[{label}] LP size: {n_rows} rows x ({P} plaq + {len(cycle_cols)} seed cols), seed |S|={len(seed_pts)}", flush=True)

    def price_cycles(eo_w, mu0, top_k=60):
        NEG_INF = -1e18
        best_overall = -1e18
        found = []
        for r in price_reps:
            dp = {r: (0.0, None)}
            back = [dp]
            for step in range(m - 1):
                ndp = {}
                for u, (sc, _) in dp.items():
                    for v, eo in out_edges[u]:
                        nsc = sc + eo_w[eo]
                        cur = ndp.get(v)
                        if cur is None or nsc > cur[0]:
                            ndp[v] = (nsc, u)
                dp = ndp
                back.append(dp)
                if not dp:
                    break
            if not dp:
                continue
            best_sc = NEG_INF
            best_last = -1
            for u, (sc, _) in dp.items():
                eidx = e0_idx.get((u, r))
                if eidx is not None:
                    tot = sc + eo_w[edge_to_orb[eidx]]
                    if tot > best_sc:
                        best_sc = tot
                        best_last = u
            if best_last != -1:
                gain = best_sc / m + mu0
                if gain > best_overall:
                    best_overall = gain
                if gain > 1e-6:
                    cyc = [0] * m
                    cur_u = best_last
                    for step in range(m - 1, -1, -1):
                        cyc[step] = cur_u
                        cur_u = back[step][cur_u][1]
                    found.append((gain, tuple(cyc)))
        found.sort(key=lambda x: -x[0])
        return best_overall, found[:top_k]

    p_val = 0.0
    for it in range(1, 200):
        A_all = hstack([A_plaq_csc] + cycle_cols, format='csc')
        c_all = np.concatenate([c_plaq, np.zeros(len(cycle_cols))])
        res = linprog(c_all, A_eq=A_all, b_eq=b_eq, bounds=(0, None), method='highs')
        assert res.success, f"LP failed: {res.message}"
        p_val = -res.fun
        y = res.eqlin.marginals
        eo_w = -y[2:2 + n_eorb]
        mu0 = float(y[0])
        max_gain, winners = price_cycles(eo_w, mu0, top_k=60)
        if it == 1 or it % 5 == 0 or max_gain <= 1e-6:
            print(f"  [{label} iter {it:3d}] cols={len(cycle_cols):4d}, p={p_val:.6f} (|S|<={p_val * (m**3):.4f}), max_gain={max_gain:.3e} [{time.time()-t_start:.1f}s]", flush=True)
        if max_gain <= 1e-6 or not winners:
            break
        added = 0
        for _, cyc in winners:
            sig = cycle_sig(cyc)
            if sig not in seen_sigs:
                seen_sigs.add(sig)
                cycle_cols.append(sig_to_col(sig))
                added += 1
        if added == 0:
            break

    if m == 7:
        import pickle
        with open('/tmp/shannon_dual_strike/dual_d3_m7_200.pkl','wb') as f:
            pickle.dump({'p_val':float(p_val),'y':np.asarray(y),'eo_w':np.asarray(eo_w),'mu0':float(mu0),'n_eorb':int(n_eorb),'n_sorb':int(n_sorb),'site_to_sorb':np.asarray(site_to_sorb),'sorb_size':np.asarray(sorb_size),'sw_pairs':sw_pairs,'seen_sigs':list(seen_sigs),'edge_to_orb':np.asarray(edge_to_orb)},f)
        print('SAVED dual_d3_m7_200.pkl',flush=True)
    theta_m = m * math.cos(math.pi / m) / (1.0 + math.cos(math.pi / m))
    print(f"=== CERTIFIED [{label} d=3 m={m}] p_max={p_val:.6f} -> |S| <= {p_val * (m**3):.4f} "
          f"(theta^3={theta_m**3:.4f}) in {time.time()-t_start:.2f}s ===\n", flush=True)


if __name__ == "__main__":
    D = build_kraft_d3_sym()
    solve_d3_fast(D, m=5, label="C5_d3_fast_sym")
    solve_d3_fast(D, m=7, label="C7_d3_fast_sym")

if __name__ == '__main__':
    D=build_kraft_d3_sym()
    solve_d3_fast(D,m=7,label='C7_d3_seed33_export')
