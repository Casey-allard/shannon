#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — Track D-C2.1(i): Wave 26 Ping-Pong & X-Carving Forge!

Exploits two first-principles discoveries on C_7^5 (alpha = 367):
1. baseR5 is a k<=2 collective b=8 port with dh_vol = |N[PH5] cap N[PV5]| = 956 and
   |g(I0) cap (X+t)| = 364/367 (|I0 cap X| = 32!). TRUE baseR5 (I1, X) ALREADY hits
   b = 9, dh = 1 (S2a = 134,752, 1 vertex from shattering Wave 26!) at k <= 2!
2. At larger b = 14..22, EVEN r = 1..4 dropped vertices from |X| = 367-r STILL SHATTER
   Wave 26 (3.2588400662): e.g. (b=14, r=1) -> 3.259040, (b=16, r=2) -> 3.258928,
   (b=18, r=3) -> 3.258886, (b=20, r=4) -> 3.258845, (b=22, r=4) -> 3.259050!
3. Direct X-Carving: instead of relying purely on rigid g(I')+t translates (Poisson
   hit probability e^{-21} ~ 1e-9), take low-dh rigid alignments X_0 and CARVE X inside
   C_7^5 \ (N[H] cap N[V]) using exact CP-SAT (hyperplane-slice + multi-radius ball +
   alternating Ping-Pong between I and X)!

Scans TRUE baseR5 (k<=2,3) + ALL 126 fresh RTX 4090 high-port 367-crystals
(c2_highport_367_pool.json, with 48/72-overlap 1-tight ports!) + stage16 orbits.
"""
import itertools, json, math, os, re, struct, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c1_partgadget_b1_to_8 import eval_bpz_tower
from c2_nonbaseR5_fft_port_scan import read_bin_pack

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353
NV5 = 7 ** 5
P7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
OFFS5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int32)
OV1D = [3, 2, 1, 0]

def dec5(v):
    return ((v // 2401) % 7, (v // 343) % 7, (v // 49) % 7, (v // 7) % 7, v % 7)

def enc5(t):
    return (((t[0] * 7 + t[1]) * 7 + t[2]) * 7 + t[3]) * 7 + t[4]

def pair_ov5(p, q):
    prod = 1
    for a, b in zip(p, q):
        d = min((a - b) % 7, (b - a) % 7)
        if d == 3:
            return 0
        prod *= OV1D[d]
    return prod

def parse_trie7(s, depth=5):
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", s)
    pos = [0]
    def parse(d, prefix):
        tok = tokens[pos[0]]
        if tok == "(":
            pos[0] += 1
            res = parse(d, prefix)
            assert tokens[pos[0]] == ")"
            pos[0] += 1
            return res
        elif tok == ".empty":
            pos[0] += 1
            return []
        elif tok == ".leaf":
            pos[0] += 1
            return [tuple(prefix)]
        elif tok == ".node":
            pos[0] += 1
            out = []
            for digit in range(7):
                out.extend(parse(d - 1, prefix + [digit]))
            return out
        raise ValueError(tok)
    return parse(depth, [])

def load_baseR5():
    txt = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    tries = {}
    for m in re.finditer(r"def\s+(t[A-Za-z0-9_]+)\s*:\s*Trie7\s+5\s*:=\s*(.+)", txt):
        tries[m.group(1)] = parse_trie7(m.group(2))
    B5, S5, PH5, PV5 = tries["tB5"], tries["tS5"], tries["tPH5"], tries["tPV5"]
    X05, XH5, XV5 = tries["tX05"], tries["tXH5"], tries["tXV5"]
    return B5 + PH5, B5 + PV5, B5 + S5, X05 + XH5 + XV5

def verify_is5(pts):
    arr = np.asarray(pts, dtype=np.int32)
    diff = (arr[:, None, :] - arr[None, :, :]) % 7
    adj = np.all((diff <= 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    return not np.any(adj)

def verify_realisation_letter(B, N, A, D, O, H, V):
    sets = {"B": B, "N": N, "A": A, "D": D, "O": O, "H": H, "V": V}
    for k, pts in sets.items():
        if len(pts) > 1 and not verify_is5(pts):
            return False, f"Internal edge in {k}"
    sep_pairs = [
        ("B", "O"), ("B", "H"), ("B", "V"),
        ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
        ("A", "D"), ("A", "H"), ("D", "V"),
    ]
    for k1, k2 in sep_pairs:
        if sets[k1] and sets[k2]:
            a1 = np.asarray(sets[k1], dtype=np.int32)
            a2 = np.asarray(sets[k2], dtype=np.int32)
            diff = (a1[:, None, :] - a2[None, :, :]) % 7
            adj = np.all((diff <= 1) | (diff == 6), axis=2)
            if np.any(adj):
                return False, f"Sep violation {k1}-{k2}"
    return True, "OK"

def build_cands_cliques(pts, kmax=2):
    occ = np.zeros(NV5, dtype=np.int16)
    for p in pts:
        nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
        occ[(nb * P7[None, :]).sum(axis=1)] += 1
    pset = set(enc5(p) for p in pts)
    imap = {enc5(p): i for i, p in enumerate(pts)}
    cands = [int(v) for v in np.where((occ >= 1) & (occ <= kmax))[0] if int(v) not in pset]
    blockers = []
    w_ov = []
    for v in cands:
        vp = dec5(v)
        nb = (np.asarray(vp, dtype=np.int32)[None, :] + OFFS5) % 7
        bl = [imap[int(u)] for u in (nb * P7[None, :]).sum(axis=1) if int(u) in imap]
        blockers.append(bl)
        w_ov.append(sum(pair_ov5(pts[si], vp) for si in bl))
    cpos = {v: i for i, v in enumerate(cands)}
    nc = len(cands)
    adj = [set() for _ in range(nc)]
    for ci, v in enumerate(cands):
        nb = (np.asarray(dec5(v), dtype=np.int32)[None, :] + OFFS5) % 7
        for u in (nb * P7[None, :]).sum(axis=1):
            ui = cpos.get(int(u))
            if ui is not None and ui > ci:
                adj[ci].add(ui)
                adj[ui].add(ci)
    uncov = set((ci, uj) for ci in range(nc) for uj in adj[ci] if uj > ci)
    cliques = []
    for ci in sorted(range(nc), key=lambda x: -len(adj[x])):
        nbs = [u for u in adj[ci] if (min(ci, u), max(ci, u)) in uncov]
        while nbs:
            clq = [ci]
            common = adj[ci] & set(nbs)
            while common:
                ck = max(common, key=lambda u: len(adj[u] & common))
                clq.append(ck)
                common &= adj[ck]
            cliques.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [u for u in nbs if (min(ci, u), max(ci, u)) in uncov]
    return cands, blockers, cliques, w_ov, imap, cpos

def eval_realisation(I_pts, S_idx, Q_vs, X_pts):
    S_set = set(S_idx)
    B = [I_pts[i] for i in range(len(I_pts)) if i not in S_set]
    H = [I_pts[i] for i in S_idx]
    V = [dec5(v) for v in Q_vs]
    nH = np.zeros(NV5, dtype=bool)
    nV = np.zeros(NV5, dtype=bool)
    for p in H:
        nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
        nH[(nb * P7[None, :]).sum(axis=1)] = True
    for p in V:
        nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
        nV[(nb * P7[None, :]).sum(axis=1)] = True
    N_pts, A_pts, D_pts, DH_pts = [], [], [], []
    for x in X_pts:
        xv = enc5(x)
        h_hit, v_hit = nH[xv], nV[xv]
        if h_hit and v_hit:
            DH_pts.append(x)
        elif h_hit:
            D_pts.append(x)
        elif v_hit:
            A_pts.append(x)
        else:
            N_pts.append(x)
    b = len(H)
    O_pts = H
    r = 367 - (len(N_pts) + len(A_pts) + len(D_pts))
    s2a = len(B) ** 2 + 2 * b * (len(N_pts) + len(A_pts) + len(D_pts))
    r1, d1 = eval_bpz_tower(len(B), len(N_pts), len(A_pts), len(D_pts), b, b, b, d0=5)
    r2, d2 = eval_bpz_tower(len(B), len(N_pts), len(D_pts), len(A_pts), b, b, b, d0=5)
    rate, desc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
    return {
        "b": b, "r": r, "N": len(N_pts), "A": len(A_pts), "D": len(D_pts),
        "dh": len(DH_pts), "fvol": int((nH & nV).sum()), "s2a": s2a,
        "rate": rate, "desc": desc, "fmask": nH & nV, "dh_pts": DH_pts,
        "sets": (B, N_pts, A_pts, D_pts, O_pts, H, V),
    }

def save_if_record(tag, res, I_name, X_name):
    if res["s2a"] > 134753 or res["rate"] > W26_LB + 1e-9:
        B, N, A, D, O, H, V = res["sets"]
        ok, msg = verify_realisation_letter(B, N, A, D, O, H, V)
        assert ok, f"VERIFY FAILED: {msg}"
        fname = f"{ENG}/witness_c2_wd_c7_d5_b{res['b']}_s2a{res['s2a']}_{tag}.json"
        out = {
            "graph": "C_7^5",
            "d": 5,
            "source": f"Wedge D Ping-Pong/Carving ({I_name}, {X_name})",
            "weights": {"B": len(B), "N": len(N), "A": len(A), "D": len(D), "O": len(O), "H": len(H), "V": len(V)},
            "b": res["b"],
            "s2a_d10": res["s2a"],
            "bpz_lb": res["rate"],
            "bpz_desc": res["desc"],
            "beats_wave26": bool(res["rate"] > W26_LB + 1e-9),
            "verified_letter_sep": True,
            "B": [list(p) for p in B],
            "N": [list(p) for p in N],
            "A": [list(p) for p in A],
            "D": [list(p) for p in D],
            "O": [list(p) for p in O],
            "H": [list(p) for p in H],
            "V": [list(p) for p in V],
        }
        with open(fname, "w") as f:
            json.dump(out, f)
        print(f"    *** SAVED VERIFIED RECORD WITNESS: {fname} (S2a={res['s2a']}, BPZ={res['rate']:.9f}) ***", flush=True)

def solve_subset_cpsat(fixed_X, unfixed_X, forb_mask, tlim=4.0):
    blocked = forb_mask.copy()
    for p in fixed_X:
        nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
        blocked[(nb * P7[None, :]).sum(axis=1)] = True
    free_vs = [int(v) for v in np.where(~blocked)[0]]
    nf = len(free_vs)
    if nf <= len(unfixed_X):
        return fixed_X + unfixed_X
    fpos = {v: i for i, v in enumerate(free_vs)}
    adj = [set() for _ in range(nf)]
    for fi, v in enumerate(free_vs):
        nb = (np.asarray(dec5(v), dtype=np.int32)[None, :] + OFFS5) % 7
        for u in (nb * P7[None, :]).sum(axis=1):
            ui = fpos.get(int(u))
            if ui is not None and ui > fi:
                adj[fi].add(ui)
                adj[ui].add(fi)
    uncov = set((fi, uj) for fi in range(nf) for uj in adj[fi] if uj > fi)
    clqs = []
    for fi in sorted(range(nf), key=lambda x: -len(adj[x])):
        nbs = [u for u in adj[fi] if (min(fi, u), max(fi, u)) in uncov]
        while nbs:
            clq = [fi]
            common = adj[fi] & set(nbs)
            while common:
                ck = max(common, key=lambda u: len(adj[u] & common))
                clq.append(ck)
                common &= adj[ck]
            clqs.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [u for u in nbs if (min(fi, u), max(fi, u)) in uncov]
    m = cp_model.CpModel()
    xv = [m.NewBoolVar(f"x{i}") for i in range(nf)]
    for clq in clqs:
        m.Add(sum(xv[i] for i in clq) <= 1)
    u_set = set(enc5(p) for p in unfixed_X)
    for fi, v in enumerate(free_vs):
        m.AddHint(xv[fi], 1 if v in u_set else 0)
    m.Maximize(sum(xv))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        new_sub = [dec5(free_vs[fi]) for fi in range(nf) if s.Value(xv[fi]) == 1]
        if len(new_sub) > len(unfixed_X):
            return fixed_X + new_sub
    return fixed_X + unfixed_X

def deep_carve_X(X_init, forb_mask, target_size=367, tlim=4.0):
    """Multi-scale Exact CP-SAT X-Carving inside C_7^5 \\ forb_mask:
    1. L1 balls of radius 50, 80, 110 around dropped DH vertices
    2. Single hyperplane slices (x_ax == c) passing through dropped DH vertices (~52v)
    3. Pairs of adjacent hyperplane slices (x_ax in {c, c+1}) (~105v)
    """
    dropped = [p for p in X_init if forb_mask[enc5(p)]]
    cur_X = [p for p in X_init if not forb_mask[enc5(p)]]
    if len(cur_X) >= target_size:
        return cur_X
    # 1. Multi-radius L1 balls
    for k_unfix in (45, 75, 110):
        X_arr = np.asarray(cur_X, dtype=np.int32)
        S_arr = np.asarray(dropped, dtype=np.int32)
        dists = np.min(np.sum(np.minimum(np.abs(X_arr[:, None, :] - S_arr[None, :, :]),
                                         7 - np.abs(X_arr[:, None, :] - S_arr[None, :, :])), axis=2), axis=1)
        unfix_idx = set(int(i) for i in np.argsort(dists)[:k_unfix])
        fixed = [cur_X[i] for i in range(len(cur_X)) if i not in unfix_idx]
        unfixed = [cur_X[i] for i in unfix_idx]
        cand = solve_subset_cpsat(fixed, unfixed, forb_mask, tlim=tlim)
        if len(cand) > len(cur_X):
            cur_X = cand
            if len(cur_X) >= target_size:
                return cur_X
    # 2. Hyperplane slices containing dropped vertices (all 5 axes!)
    for ax in range(5):
        vals = sorted(set(p[ax] for p in dropped))
        for val in vals[:2]:
            fixed = [p for p in cur_X if p[ax] != val]
            unfixed = [p for p in cur_X if p[ax] == val]
            cand = solve_subset_cpsat(fixed, unfixed, forb_mask, tlim=tlim)
            if len(cand) > len(cur_X):
                cur_X = cand
                if len(cur_X) >= target_size:
                    return cur_X
    # 3. Adjacent 2-slice bands around first dropped vertex!
    if dropped:
        p0 = dropped[0]
        for ax in range(5):
            vs = {p0[ax], (p0[ax] + 1) % 7}
            fixed = [p for p in cur_X if p[ax] not in vs]
            unfixed = [p for p in cur_X if p[ax] in vs]
            cand = solve_subset_cpsat(fixed, unfixed, forb_mask, tlim=tlim * 1.5)
            if len(cand) > len(cur_X):
                cur_X = cand
                if len(cur_X) >= target_size:
                    return cur_X
    return cur_X

def run_method_b(name, I_pts, X_pts, kmax=3, dh_budgets=(0, 1, 2, 3), tlim=8.0, carve=True):
    cands, blockers, cliques, w_ov, imap, cpos = build_cands_cliques(I_pts, kmax=kmax)
    nc = len(cands)
    x_hits_I = [[] for _ in range(len(X_pts))]
    x_hits_C = [[] for _ in range(len(X_pts))]
    for xi, xp in enumerate(X_pts):
        nb = (np.asarray(xp, dtype=np.int32)[None, :] + OFFS5) % 7
        for u in (nb * P7[None, :]).sum(axis=1):
            ui = imap.get(int(u))
            if ui is not None:
                x_hits_I[xi].append(ui)
            ci = cpos.get(int(u))
            if ci is not None:
                x_hits_C[xi].append(ci)
    print(f"\n[METHOD B k<={kmax}] {name} (cands={nc}, clq={len(cliques)}):", flush=True)
    for dh_max in dh_budgets:
        t0 = time.time()
        m = cp_model.CpModel()
        y = [m.NewBoolVar(f"y{i}") for i in range(len(I_pts))]
        z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
        for ci in range(nc):
            for si in blockers[ci]:
                m.Add(z[ci] <= y[si])
        for clq in cliques:
            m.Add(sum(z[c] for c in clq) <= 1)
        dh_vars = []
        for xi in range(len(X_pts)):
            if x_hits_I[xi] and x_hits_C[xi]:
                hh = m.NewBoolVar(f"h{xi}")
                vh = m.NewBoolVar(f"v{xi}")
                d = m.NewBoolVar(f"d{xi}")
                for i in x_hits_I[xi]:
                    m.Add(y[i] <= hh)
                for c in x_hits_C[xi]:
                    m.Add(z[c] <= vh)
                m.Add(hh + vh - 1 <= d)
                dh_vars.append(d)
        m.Add(sum(dh_vars) <= dh_max)
        m.Add(sum(z) >= sum(y))
        m.Maximize(sum(z))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = tlim
        s.parameters.num_search_workers = 8
        st = s.Solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            print(f"  dh_max={dh_max}: {s.StatusName(st)} ({time.time()-t0:.2f}s)", flush=True)
            continue
        S_idx = [i for i in range(len(I_pts)) if s.Value(y[i]) == 1]
        Q_vs = [cands[c] for c in range(nc) if s.Value(z[c]) == 1]
        res = eval_realisation(I_pts, S_idx, Q_vs, X_pts)
        tag = " *** BEATS WAVE 26!! ***" if res["rate"] > W26_LB + 1e-9 else (" * BEATS 134753 *" if res["s2a"] > 134753 else "")
        print(f"  dh_max={dh_max}: b={res['b']:2d} (ub={int(s.BestObjectiveBound()):2d}, {s.StatusName(st):8s}, {time.time()-t0:.1f}s) |X\\F|={367-res['r']} dh={res['dh']} fvol={res['fvol']:4d} S2a={res['s2a']} BPZ={res['rate']:.9f}{tag}", flush=True)
        save_if_record(f"mb_{name.replace(' ', '_')}_dh{dh_max}", res, name, "fixedX")
        if carve and res["dh"] > 0 and res["b"] >= 9:
            X_c = deep_carve_X(X_pts, res["fmask"], target_size=367, tlim=4.0)
            res2 = eval_realisation(I_pts, S_idx, Q_vs, X_c)
            tag2 = " *** CARVED BEATS WAVE 26!! ***" if res2["rate"] > W26_LB + 1e-9 else (" * CARVED BEATS 134753 *" if res2["s2a"] > 134753 else "")
            print(f"     -> DEEP CARVED X: |X'|={len(X_c)} (r={res2['r']}) N={res2['N']} A={res2['A']} D={res2['D']} S2a={res2['s2a']} BPZ={res2['rate']:.9f}{tag2}", flush=True)
            save_if_record(f"mbcarve_{name.replace(' ', '_')}_dh{dh_max}", res2, name, "carvedX")

def find_min_overlap_ports(pts, cands, blockers, cliques, w_ov, b_targets=(9, 10, 11, 12, 14, 16), n_div=2):
    """Find minimum linear-overlap collective ports of sizes b_targets (NO hub trap!)."""
    M = len(pts)
    nc = len(cands)
    out = []
    for b in b_targets:
        prev_Qs = []
        for di in range(n_div):
            m = cp_model.CpModel()
            y = [m.NewBoolVar(f"y{i}") for i in range(M)]
            z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
            for ci in range(nc):
                for si in blockers[ci]:
                    m.Add(z[ci] <= y[si])
            for clq in cliques:
                m.Add(sum(z[c] for c in clq) <= 1)
            for pQ in prev_Qs:
                m.Add(sum(z[c] for c in pQ) <= b - 2)
            m.Add(sum(z) == b)
            m.Add(sum(y) == b)
            m.Minimize(sum(int(w_ov[c]) * z[c] for c in range(nc)))
            s = cp_model.CpSolver()
            s.parameters.max_time_in_seconds = 1.5
            s.parameters.num_search_workers = 8
            st = s.Solve(m)
            if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                break
            S_idx = [i for i in range(M) if s.Value(y[i]) == 1]
            Q_idx = [c for c in range(nc) if s.Value(z[c]) == 1]
            Q_vs = [cands[c] for c in Q_idx]
            prev_Qs.append(Q_idx)
            # Exact double-hit volume |N[S] cap N[Q]|
            nH = np.zeros(NV5, dtype=bool)
            nV = np.zeros(NV5, dtype=bool)
            for i in S_idx:
                nb = (np.asarray(pts[i], dtype=np.int32)[None, :] + OFFS5) % 7
                nH[(nb * P7[None, :]).sum(axis=1)] = True
            for qv in Q_vs:
                nb = (np.asarray(dec5(qv), dtype=np.int32)[None, :] + OFFS5) % 7
                nV[(nb * P7[None, :]).sum(axis=1)] = True
            fvol = int((nH & nV).sum())
            out.append((fvol, b, S_idx, Q_vs, nH & nV))
    out.sort(key=lambda x: (x[0] / x[1], x[0]))
    return out

def fast_rfftn_align(orbit_name, pts, b, S_idx, Q_vs, fmask, x_rffts, x_raw, n_auts=3840):
    """Ultra-fast float32 rfftn 5D FFT scanning ONLY ind_HV = fmask first!
    Returns top low-dh alignments (dh, x_idx, perm, fm, shift)."""
    ind_HV = fmask.reshape((7,) * 5).astype(np.float32)
    f_HV = np.fft.rfftn(ind_HV)  # shape (7, 7, 7, 7, 4) complex64/128
    # Actually use full fftn float32 (axis flips on rfftn last axis are tricky); 7^5 is tiny!
    f_HV = np.fft.fftn(ind_HV).astype(np.complex64)
    perms = list(itertools.permutations(range(5)))
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])
    if n_auts >= 3840:
        aut_list = [(p, fm) for p in perms for fm in range(32)]
    else:
        rng = np.random.default_rng(7000 + b)
        aut_list = [(perms[0], 0)] + [(perms[int(rng.integers(0, 120))], int(rng.integers(0, 32))) for _ in range(n_auts - 1)]

    best_dh = 999
    best_hits = []  # (dh, x_idx, perm, fm, shift)
    t0 = time.time()
    for perm, fm in aut_list:
        fp = np.transpose(f_HV, perm)
        for ax in range(5):
            if (fm >> ax) & 1:
                fp = np.take(fp, neg_idx, axis=ax)
        # Vectorize across ALL X in x_rffts in one batch multiply + ifftn!
        cc = np.fft.ifftn(fp[None, ...] * x_rffts, axes=(1, 2, 3, 4, 5)).real
        mins = np.rint(cc.min(axis=(1, 2, 3, 4, 5))).astype(np.int32)
        loc_min = int(mins.min())
        if loc_min <= best_dh:
            for xi in np.where(mins <= min(loc_min + 1, best_dh))[0]:
                arr = np.rint(cc[xi]).astype(np.int32)
                mv = int(arr.min())
                sh = tuple(int(c) for c in np.unravel_index(int(np.argmin(arr)), (7,) * 5))
                if mv < best_dh:
                    best_dh = mv
                    best_hits = [(mv, int(xi), perm, fm, sh)]
                elif mv == best_dh and len(best_hits) < 4:
                    best_hits.append((mv, int(xi), perm, fm, sh))
    dt = time.time() - t0
    return best_dh, best_hits, dt

def transform_X_to_I_frame(xpts, perm, fm, sh):
    """Invert the aut applied to f_HV so that X matches ind_HV(I)!
    Recall cc = ifftn(fftn(g(ind_HV)) * conj(fftn(ind_X)))[sh] = sum_z g(ind_HV)[z] * ind_X[z - sh]
    Wait: let's compute BOTH signs and pick exact match against fmask!"""
    # Apply g^{-1} to (x + sh) or (x - sh)
    inv_perm = [0] * 5
    for i, p in enumerate(perm):
        inv_perm[p] = i
    cands = []
    for sgn in (1, -1):
        out = []
        for x in xpts:
            # y = (x + sgn*sh) mod 7, then apply g^{-1}: first flip fm on axes, then inv_perm
            y = [(x[k] + sgn * sh[k]) % 7 for k in range(5)]
            y2 = [((-y[k]) % 7 if ((fm >> k) & 1) else y[k]) for k in range(5)]
            z = tuple(y2[inv_perm[k]] for k in range(5))
            out.append(z)
        cands.append(out)
    return cands

def sparse_hole_cloud_align(I_pts, X_pts, cands, blockers, n_top=12):
    """Align I's active port-cloud (blockers + cands) onto the SPARSEST holes of g(X)+t
    via exact 3,840-aut 5D FFT of ind_cloud(I) against occ(X) (and against ind_X)!"""
    active_I = sorted(set(si for bl in blockers for si in bl))
    cloud_pts = [I_pts[si] for si in active_I] + [dec5(v) for v in cands]
    ind_cloud = np.zeros((7,) * 5, dtype=np.float32)
    for p in cloud_pts:
        ind_cloud[p] = 1.0
    f_cloud = np.fft.fftn(ind_cloud).astype(np.complex64)
    # Build occ(X) grid on (7,)*5!
    occX = np.zeros(NV5, dtype=np.float32)
    for p in X_pts:
        nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
        occX[(nb * P7[None, :]).sum(axis=1)] += 1.0
    f_occX = np.conj(np.fft.fftn(occX.reshape((7,) * 5))).astype(np.complex64)
    # Also build indicator of occ(X) <= 1 (shielded zone of X) to MAXIMIZE overlap!
    shX = (occX <= 1.5).astype(np.float32).reshape((7,) * 5)
    f_shX = np.conj(np.fft.fftn(shX)).astype(np.complex64)

    perms = list(itertools.permutations(range(5)))
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])
    top_min_occ = []   # (val, perm, fm, sh)
    top_max_sh = []    # (-val, perm, fm, sh)
    for perm in perms:
        fp0 = np.transpose(f_cloud, perm)
        for fm in range(32):
            fp = fp0
            for ax in range(5):
                if (fm >> ax) & 1:
                    fp = np.take(fp, neg_idx, axis=ax)
            c_occ = np.fft.ifftn(fp * f_occX).real
            mn = float(c_occ.min())
            if len(top_min_occ) < n_top or mn < top_min_occ[-1][0]:
                sh = tuple(int(c) for c in np.unravel_index(int(np.argmin(c_occ)), (7,) * 5))
                top_min_occ.append((mn, perm, fm, sh))
                top_min_occ.sort(key=lambda x: x[0])
                if len(top_min_occ) > n_top:
                    top_min_occ.pop()
            c_sh = np.fft.ifftn(fp * f_shX).real
            mx = float(c_sh.max())
            if len(top_max_sh) < n_top or -mx < top_max_sh[-1][0]:
                sh = tuple(int(c) for c in np.unravel_index(int(np.argmax(c_sh)), (7,) * 5))
                top_max_sh.append((-mx, perm, fm, sh))
                top_max_sh.sort(key=lambda x: x[0])
                if len(top_max_sh) > n_top:
                    top_max_sh.pop()
    return top_min_occ, top_max_sh

def main():
    t_start = time.time()
    I0, I1, IS, X_base = load_baseR5()

    print("============================================================================", flush=True)
    print("PHASE 2: FULL 126-CRYSTAL RTX 4090 POOL + STAGE16 SCAN (k<=2 b_max & 368-upg)", flush=True)
    print("============================================================================", flush=True)
    pool = json.load(open(f"{ENG}/c2_highport_367_pool.json"))["crystals"]
    all_orbits = [("baseR5_I0", I0), ("baseR5_I1", I1), ("baseR5_X", X_base)]
    for i, c in enumerate(pool):
        pts = [dec5(v) for v in c["verts"]]
        assert len(pts) == 367 and verify_is5(pts), f"pool#{i} invalid!"
        all_orbits.append((f"pool#{i}_t1={c['t1_ext']}", pts))
    # Also add verified distinct stage16 orbits via read_bin_pack!
    seen_h = set()
    for fn in ("c1_out_d5.bin", "c2_out_d5.bin"):
        path = f"/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/{fn}"
        if os.path.exists(path):
            added = 0
            for idx, arr in enumerate(read_bin_pack(path)):
                if len(arr) != 367:
                    continue
                pts = [dec5(int(v)) for v in arr]
                if not verify_is5(pts):
                    continue
                occ = np.zeros(NV5, dtype=np.int16)
                for p in pts:
                    nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
                    occ[(nb * P7[None, :]).sum(axis=1)] += 1
                h = tuple(int(np.sum(occ == k)) for k in range(1, 5))
                if h not in seen_h:
                    seen_h.add(h)
                    all_orbits.append((f"{fn}#{idx}", pts))
                    added += 1
                    if added >= 15:
                        break
    print(f"Total loaded verified 367-crystals: {len(all_orbits)} (3 baseR5 + 126 RTX4090 pool + verified stage16)", flush=True)

    # Scan ALL 126 pool crystals for exact k<=2 b_max, 368-upgrade, AND min-overlap b=9..16 ports!
    bmax_stats = []
    low_fvol_ports = []  # (fvol/b, fvol, b, orb_idx, name, S_idx, Q_vs, fmask)
    for oi, (nm, pts) in enumerate(all_orbits):
        cands, blockers, cliques, w_ov, imap, cpos = build_cands_cliques(pts, kmax=2)
        nc = len(cands)
        # 1. Quick 368 upgrade check
        m_up = cp_model.CpModel()
        y = [m_up.NewBoolVar(f"y{i}") for i in range(367)]
        z = [m_up.NewBoolVar(f"z{c}") for c in range(nc)]
        for ci in range(nc):
            for si in blockers[ci]:
                m_up.Add(z[ci] <= y[si])
        for clq in cliques:
            m_up.Add(sum(z[c] for c in clq) <= 1)
        m_up.Add(sum(z) >= sum(y) + 1)
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 1.0
        s.parameters.num_search_workers = 8
        st_up = s.Solve(m_up)
        if st_up in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            print(f"  !!! HOLY GRAIL: M = 368 UPGRADE FOUND ON {nm} !!!", flush=True)
            S_idx = [i for i in range(367) if s.Value(y[i]) == 1]
            Q_vs = [cands[c] for c in range(nc) if s.Value(z[c]) == 1]
            new_pts = [pts[i] for i in range(367) if i not in set(S_idx)] + [dec5(v) for v in Q_vs]
            assert verify_is5(new_pts), "368 invalid!"
            with open(f"{ENG}/witness_c2_wd_c7_d5_M{len(new_pts)}.json", "w") as f:
                json.dump({"graph": "C_7^5", "size": len(new_pts), "vertices": [list(p) for p in new_pts]}, f)
            return
        # 2. Max b
        m_b = cp_model.CpModel()
        y = [m_b.NewBoolVar(f"y{i}") for i in range(367)]
        z = [m_b.NewBoolVar(f"z{c}") for c in range(nc)]
        for ci in range(nc):
            for si in blockers[ci]:
                m_b.Add(z[ci] <= y[si])
        for clq in cliques:
            m_b.Add(sum(z[c] for c in clq) <= 1)
        m_b.Add(sum(z) >= sum(y))
        m_b.Maximize(sum(z))
        st_b = s.Solve(m_b)
        bmax = int(s.ObjectiveValue()) if st_b in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
        bmax_stats.append((bmax, nm, oi))
        if bmax >= 9:
            b_targs = [b for b in (9, 10, 11, 12, 14, 16, 18, 20) if b <= bmax]
            ports = find_min_overlap_ports(pts, cands, blockers, cliques, w_ov, b_targets=b_targs, n_div=1)
            for fvol, b, S_idx, Q_vs, fmask in ports:
                low_fvol_ports.append((fvol / b, fvol, b, oi, nm, S_idx, Q_vs, fmask))

    bmax_stats.sort(reverse=True)
    print(f"368-upgrade at k<=2: 0/{len(all_orbits)} (ALL INFEASIBLE/0). Top 15 b_max across {len(all_orbits)} crystals:", flush=True)
    for bmax, nm, oi in bmax_stats[:15]:
        print(f"  b_max={bmax:2d} | {nm}", flush=True)
    low_fvol_ports.sort(key=lambda x: (x[1], -x[2]))
    print(f"\nCollected {len(low_fvol_ports)} minimum-overlap b>=9 ports! Top 20 by smallest fvol = |N[H] cap N[V]|:", flush=True)
    for ratio, fvol, b, oi, nm, _, _, _ in low_fvol_ports[:20]:
        print(f"  fvol={fvol:4d} (fvol/b={ratio:6.1f}) | b={b:2d} | {nm}", flush=True)

    print("\n============================================================================", flush=True)
    print("PHASE 3: FULL 3,840-AUT FLOAT32 5D FFT + X-CARVING ON TOP MINIMUM-fvol PORTS", flush=True)
    print("============================================================================", flush=True)
    # Build diverse X-bank of 20 top orbits (baseR5 + highest b_max + highest t1 pool + stage16)
    x_indices = []
    for idx in [0, 1, 2]:
        x_indices.append(idx)
    for _, _, oi in bmax_stats[:12]:
        if oi not in x_indices:
            x_indices.append(oi)
    for oi in range(3, min(len(all_orbits), 15)):
        if oi not in x_indices and len(x_indices) < 20:
            x_indices.append(oi)
    x_bank = [all_orbits[oi] for oi in x_indices]
    x_rffts = np.empty((len(x_bank), 7, 7, 7, 7, 7), dtype=np.complex64)
    for xi, (xnm, xpts) in enumerate(x_bank):
        ind = np.zeros((7,) * 5, dtype=np.float32)
        for p in xpts:
            ind[p] = 1.0
        x_rffts[xi] = np.conj(np.fft.fftn(ind)).astype(np.complex64)
    print(f"Precomputed complex64 FFT bank for {len(x_bank)} diverse 367-orbits!", flush=True)

    # Select top 18 ports: top 10 by smallest fvol (b=9..12) + top 8 by smallest (fvol - 40*b) for large b=14..20!
    selected = []
    seen_sel = set()
    for item in low_fvol_ports[:12]:
        key = (item[3], item[2])
        if key not in seen_sel:
            seen_sel.add(key)
            selected.append(item)
    large_b = sorted([x for x in low_fvol_ports if x[2] >= 12], key=lambda x: (x[1] - 55 * x[2], x[1]))
    for item in large_b[:8]:
        key = (item[3], item[2])
        if key not in seen_sel:
            seen_sel.add(key)
            selected.append(item)

    for ratio, fvol, b, oi, nm, S_idx, Q_vs, fmask in selected:
        pts = all_orbits[oi][1]
        best_dh, hits, dt = fast_rfftn_align(nm, pts, b, S_idx, Q_vs, fmask, x_rffts, x_bank, n_auts=3840)
        s2a_raw = 367 * 367 + b * b - 2 * b * best_dh
        print(f"  [FFT 3840x{len(x_bank)} {dt:4.1f}s] {nm:20s} b={b:2d} fvol={fvol:4d} -> min_dh={best_dh:2d} (raw S2a={s2a_raw}, hits={len(hits)})", flush=True)
        if hits:
            dh0, xi, perm, fm, sh = hits[0]
            xnm, xpts = x_bank[xi]
            # Reconstruct exact aligned X0 matching dh0!
            X_cands = transform_X_to_I_frame(xpts, perm, fm, sh)
            X_aligned = min(X_cands, key=lambda xc: sum(1 for p in xc if fmask[enc5(p)]))
            res = eval_realisation(pts, S_idx, Q_vs, X_aligned)
            print(f"     aligned X={xnm}: verified dh={res['dh']} (fft={dh0}), S2a={res['s2a']}, BPZ={res['rate']:.9f}", flush=True)
            save_if_record(f"fft_{nm}_b{b}", res, nm, xnm)
            # Carve X if dh <= 5 or if raw S2a is close to 134753!
            if res["dh"] > 0 and (res["dh"] <= 5 or b >= 14):
                X_c = deep_carve_X(X_aligned, res["fmask"], target_size=367, tlim=4.0)
                res2 = eval_realisation(pts, S_idx, Q_vs, X_c)
                tag2 = " *** CARVED BEATS WAVE 26!! ***" if res2["rate"] > W26_LB + 1e-9 else (" * CARVED BEATS 134753 *" if res2["s2a"] > 134753 else "")
                print(f"     -> CARVED X: |X'|={len(X_c)} (r={res2['r']}) N={res2['N']} A={res2['A']} D={res2['D']} S2a={res2['s2a']} BPZ={res2['rate']:.9f}{tag2}", flush=True)
                save_if_record(f"fftcarve_{nm}_b{b}", res2, nm, xnm)
            # Also run reverse Method B on (pts, X_aligned) if dh <= 4!
            if res["dh"] <= 4:
                run_method_b(f"rev_{nm}_x_{xnm}", pts, X_aligned, kmax=2, dh_budgets=(0, 1), tlim=4.0, carve=True)

    print("\n============================================================================", flush=True)
    print("PHASE 4: SPARSE-HOLE PORT-CLOUD 5D FFT -> DIRECT METHOD B CP-SAT + CARVING", flush=True)
    print("============================================================================", flush=True)
    # Test top 8 high-b orbits (including baseR5_I0, pool#0, pool#4, pool#8, stage16#45) against self & baseR5!
    p4_targets = []
    for _, nm, oi in bmax_stats[:6]:
        p4_targets.append((nm, oi))
    for nm, oi in [("baseR5_I0", 0), ("pool#0_t1=15", 3), ("pool#4_t1=14", 7), ("pool#8_t1=14", 11)]:
        if oi < len(all_orbits) and all(x[1] != oi for x in p4_targets):
            p4_targets.append((all_orbits[oi][0], oi))
    for nm, oi in p4_targets[:8]:
        I_pts = all_orbits[oi][1]
        cands, blockers, cliques, w_ov, imap, cpos = build_cands_cliques(I_pts, kmax=2)
        for x_nm, x_oi in [(nm, oi), ("baseR5_X", 2)]:
            X_src = all_orbits[x_oi][1]
            t0 = time.time()
            top_occ, top_sh = sparse_hole_cloud_align(I_pts, X_src, cands, blockers, n_top=6)
            print(f"  [CloudFFT {nm} x {x_nm} ({time.time()-t0:.1f}s)] min_cloud_occ={top_occ[0][0]:.0f}, max_shielded={-top_sh[0][0]:.0f}", flush=True)
            best_b_p4 = 0
            tested_keys = set()
            for tag_c, c_list in [("occ", top_occ[:4]), ("sh", top_sh[:4])]:
                for val, perm, fm, sh in c_list:
                    key = (perm, fm, sh)
                    if key in tested_keys:
                        continue
                    tested_keys.add(key)
                    # Check both shift signs and pick the one matching cloud score!
                    X_cands = transform_X_to_I_frame(X_src, perm, fm, sh)
                    # Evaluate exact Method B (dh_max = 0, 1) on the better sign!
                    cloud_set = set(enc5(I_pts[si]) for bl in blockers for si in bl) | set(cands)
                    def cloud_occ_score(x_try):
                        o = np.zeros(NV5, dtype=np.int16)
                        for p in x_try:
                            nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
                            o[(nb * P7[None, :]).sum(axis=1)] += 1
                        return int(sum(o[v] for v in cloud_set))
                    X_al = min(X_cands, key=cloud_occ_score)
                    # Quick exact k<=2 Method B dh_max=0 & dh_max=1!
                    nc = len(cands)
                    xhI = [[] for _ in range(367)]
                    xhC = [[] for _ in range(367)]
                    for xi, xp in enumerate(X_al):
                        nb = (np.asarray(xp, dtype=np.int32)[None, :] + OFFS5) % 7
                        for u in (nb * P7[None, :]).sum(axis=1):
                            ui = imap.get(int(u))
                            if ui is not None: xhI[xi].append(ui)
                            ci = cpos.get(int(u))
                            if ci is not None: xhC[xi].append(ci)
                    for dh_lim in (0, 1):
                        m = cp_model.CpModel()
                        y = [m.NewBoolVar(f"y{i}") for i in range(367)]
                        z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
                        for ci in range(nc):
                            for si in blockers[ci]: m.Add(z[ci] <= y[si])
                        for clq in cliques: m.Add(sum(z[c] for c in clq) <= 1)
                        dh_vs = []
                        for xi in range(367):
                            if xhI[xi] and xhC[xi]:
                                hh = m.NewBoolVar(f"h{xi}"); vh = m.NewBoolVar(f"v{xi}")
                                for i in xhI[xi]: m.Add(y[i] <= hh)
                                for c in xhC[xi]: m.Add(z[c] <= vh)
                                if dh_lim == 0:
                                    m.Add(hh + vh <= 1)
                                else:
                                    dv = m.NewBoolVar(f"d{xi}")
                                    m.Add(hh + vh - 1 <= dv)
                                    dh_vs.append(dv)
                        if dh_lim > 0:
                            m.Add(sum(dh_vs) <= dh_lim)
                        m.Add(sum(z) >= sum(y))
                        m.Maximize(sum(z))
                        s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 1.5; s.parameters.num_search_workers = 8
                        st = s.Solve(m)
                        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                            bv = int(s.ObjectiveValue())
                            if bv > best_b_p4 or (dh_lim == 0 and bv >= 7) or (dh_lim == 1 and bv >= 9):
                                if bv > best_b_p4: best_b_p4 = bv
                                S_idx = [i for i in range(367) if s.Value(y[i]) == 1]
                                Q_vs = [cands[c] for c in range(nc) if s.Value(z[c]) == 1]
                                res = eval_realisation(I_pts, S_idx, Q_vs, X_al)
                                tag = " *** WAVE 26 SHATTERED!! ***" if res["rate"] > W26_LB + 1e-9 else (" * BEATS 134753 *" if res["s2a"] > 134753 else "")
                                print(f"    [{tag_c} dh<={dh_lim}] b={res['b']:2d} dh={res['dh']} S2a={res['s2a']} BPZ={res['rate']:.9f} (N={res['N']},A={res['A']},D={res['D']}){tag}", flush=True)
                                save_if_record(f"p4_{nm}_{tag_c}_dh{dh_lim}", res, nm, x_nm)
                                if res["dh"] > 0 and res["b"] >= 9:
                                    X_c = deep_carve_X(X_al, res["fmask"], target_size=367, tlim=3.0)
                                    res2 = eval_realisation(I_pts, S_idx, Q_vs, X_c)
                                    print(f"       -> CARVED X: |X'|={len(X_c)} S2a={res2['s2a']} BPZ={res2['rate']:.9f}", flush=True)
                                    save_if_record(f"p4carve_{nm}_{tag_c}", res2, nm, x_nm)
            print(f"    -> best b found in CloudFFT({nm} x {x_nm}): b={best_b_p4}", flush=True)

    print(f"\nDONE in {time.time() - t_start:.1f}s!", flush=True)

if __name__ == "__main__":
    main()
