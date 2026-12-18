"""
Stage 20 Cycle 2 - Wedge D (Track D-C2.1(i) — WAVE 26 KILLER ENGINE):
Method A: Footprint-Minimizing / Spatially-Compact Collective b-Port CP-SAT (b = 9..16)
          + Generalized (O = dh >= 0, b^2 - 2*b*O > 64) 5D FFT Cross-Orbit Alignment!
Method B: EXACT JOINT (I, X) CP-SAT maximizing b = |S| = |Q| subject to O = |X cap N[S] cap N[Q]| <= O_max
          (tested on baseR5's own (I_0, X) pair, NEW_orb0_b5's pair, and top FFT-aligned pairs!).

Exact Theorem C2.1 / BPZ threshold to beat Wave 26 (3.2588400662):
  S2a(R) gives B' + H' = 367^2 + b^2 - 2*b*O.
  baseR5 has b=8, O=0 => 134,689 + 64 = 134,753.
  ANY zero/low-dh Realisation with b^2 - 2*b*O > 64 IMMEDIATELY beats 134,753 in 10D
  and feeds directly into LayeredSubstLower.lean BPZTables to attack Wave 26!
"""
import itertools
import json
import math
import os
import re
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c2_nonbaseR5_fft_port_scan import read_bin_pack, dec5, enc5, is_indep_c7, close_c7
from c1_partgadget_b1_to_8 import eval_bpz_tower
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353
OFFS5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T
P7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
NV5 = 16807

def parse_trie7_expr(text):
    tokens = re.findall(r'\.node|\.empty|\.leaf|\(|\)', text)
    pos = [0]
    def parse():
        tok = tokens[pos[0]]
        if tok == '(':
            pos[0] += 1; res = parse(); pos[0] += 1; return res
        elif tok == '.empty':
            pos[0] += 1; return None
        elif tok == '.leaf':
            pos[0] += 1; return 'LEAF'
        elif tok == '.node':
            pos[0] += 1; return [parse() for _ in range(7)]
        raise ValueError(tok)
    return parse()

def trie_to_pts(node, prefix=()):
    if node is None: return []
    if node == 'LEAF': return [prefix]
    pts = []
    for i, ch in enumerate(node):
        if ch is not None: pts.extend(trie_to_pts(ch, prefix + (i,)))
    return pts

def load_baseR5_exact():
    """Parse exact baseR5 (B, N, A, D, O, H, V) directly from ShannonC7/TandonDataLower.lean!"""
    src = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    # Look for B, N, A, D, O, H, V or baseR5 slices in TandonDataLower.lean
    # Check SmallPowers ps367Slice0..6 for I0_baseR5 and search TandonDataLower for X!
    src_sp = open("/home/callard/shannon/ShannonC7/SmallPowers.lean").read()
    I0 = []
    for s in range(7):
        ms = re.search(rf'def\s+ps367Slice{s}\s*:\s*Trie7\s+4\s*:=\s*(.*?)(?=\n\n|\ntheorem|\nprivate|\ndef)', src_sp, re.S)
        if ms:
            I0.extend([(s,) + p for p in trie_to_pts(parse_trie7_expr(ms.group(1)))])
    # Also parse TandonDataLower.lean for baseR5's exact B, H, V, N, A, D!
    parts = {}
    for pname in ["baseB", "baseN", "baseA", "baseD", "baseH", "baseV", "baseO"]:
        m = re.search(rf'def\s+{pname}\w*\s*:\s*Trie7\s+5\s*:=\s*(.*?)(?=\n\n|\ntheorem|\nprivate|\ndef)', src, re.S)
        if m:
            parts[pname] = trie_to_pts(parse_trie7_expr(m.group(1)))
    # Also load from witness_c2_nonbaseR5_orb0_b5_r0.json (has baseR5_X and its partner!)
    w0 = json.load(open(f"{OUT}/witness_c2_nonbaseR5_orb0_b5_r0.json"))
    X_orb0 = [tuple(p) for p in w0["B"] + w0["H"]]
    P_orb0 = [tuple(p) for p in w0["N"] + w0["A"] + w0["D"]]
    return I0, X_orb0, P_orb0, parts

def load_all_orbits():
    I0, X_orb0, P_orb0, _ = load_baseR5_exact()
    def sig_of(pts):
        cnt = np.zeros(NV5, dtype=np.int16)
        for p in pts:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
            cnt[(nb * P7[None, :]).sum(axis=1)] += 1
        return tuple(int(np.sum(cnt == k)) for k in range(1, 5))
    orbits = []
    seen = set()
    for nm, pts in [("baseR5_I0", I0), ("baseR5_X", X_orb0), ("orb0_Xpartner", P_orb0)]:
        s = sig_of(pts)
        if s not in seen:
            seen.add(s); orbits.append((nm, s, pts))
    for fn in ["/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin",
               "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin"]:
        if not os.path.exists(fn): continue
        for idx, arr in enumerate(read_bin_pack(fn)):
            if len(arr) != 367: continue
            pts = [dec5(v) for v in arr]
            if not is_indep_c7(pts, 5): continue
            s = sig_of(pts)
            if s not in seen:
                seen.add(s); orbits.append((f"{os.path.basename(fn)}#{idx}", s, pts))
    return orbits

def build_port_candidates(pts, k_max=2):
    M = len(pts)
    in_set = set(enc5(p) for p in pts)
    cnt = np.zeros(NV5, dtype=np.int16)
    for p in pts:
        nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
        cnt[(nb * P7[None, :]).sum(axis=1)] += 1
    cands_v = [int(v) for v in np.where((cnt >= 1) & (cnt <= k_max))[0] if int(v) not in in_set]
    nc = len(cands_v)
    cpos = {v: i for i, v in enumerate(cands_v)}
    blockers = [[] for _ in range(nc)]
    for si, p in enumerate(pts):
        nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
        for idx in (nb * P7[None, :]).sum(axis=1):
            ci = cpos.get(int(idx), -1)
            if ci >= 0: blockers[ci].append(si)
    adj_c = [set() for _ in range(nc)]
    for ci, v in enumerate(cands_v):
        p = np.asarray(dec5(v), dtype=np.int32)
        nb = (p[None, :] + OFFS5) % 7
        for idx in (nb * P7[None, :]).sum(axis=1):
            cj = cpos.get(int(idx), -1)
            if cj > ci: adj_c[ci].add(cj); adj_c[cj].add(ci)
    # Greedy clique cover
    uncov = {(ci, cj) for ci in range(nc) for cj in adj_c[ci] if cj > ci}
    cliques = []
    for ci in sorted(range(nc), key=lambda c: len(adj_c[c]), reverse=True):
        nbs = [cj for cj in adj_c[ci] if (min(ci, cj), max(ci, cj)) in uncov]
        while nbs:
            cj = nbs[0]; clq = [ci, cj]; common = adj_c[ci] & adj_c[cj]
            while common:
                ck = max(common, key=lambda u: len(adj_c[u] & common))
                clq.append(ck); common &= adj_c[ck]
            cliques.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [u for u in nbs if (min(ci, u), max(ci, u)) in uncov]
    return cands_v, blockers, cliques

# ============================================================================
# METHOD A: Compact-Footprint Collective b-Port CP-SAT (b = 9..16) + Generalized O>=0 5D FFT!
# ============================================================================
def find_compact_b_ports(pts, cands_v, blockers, cliques, b_targets=(9, 10, 11, 12, 14)):
    """
    For each target b in b_targets, find SPATIALLY COMPACT collective ports (S, Q) of size b
    by minimizing L_1 distance to a hub vertex c in I (or minimizing exact double-hit proxy!),
    trying multiple distinct hubs to produce diverse ultra-compact clusters!
    """
    M = len(pts)
    nc = len(cands_v)
    pts_arr = np.asarray(pts, dtype=np.int32)
    cands_arr = np.asarray([dec5(v) for v in cands_v], dtype=np.int32)

    # Pick top hubs in I that block the most k<=2 candidates!
    deg_i = np.zeros(M, dtype=int)
    for bl in blockers:
        for si in bl: deg_i[si] += 1
    hubs = np.argsort(-deg_i)[:8]  # top 8 busiest vertices in I!

    # Compute exact torus L1 distance from hub to every i in I and c in cands
    def l1_dist_vec(arr, center):
        d = np.abs(arr - center[None, :])
        td = np.minimum(d, 7 - d)
        return np.sum(td, axis=1)

    compact_ports = []
    seen_Q = set()
    for b in b_targets:
        best_for_b = None
        for hi in hubs[:5]:
            center = pts_arr[hi]
            w_y = l1_dist_vec(pts_arr, center)
            w_z = l1_dist_vec(cands_arr, center)
            model = cp_model.CpModel()
            y = [model.NewBoolVar(f"y_{i}") for i in range(M)]
            z = [model.NewBoolVar(f"z_{c}") for c in range(nc)]
            for ci in range(nc):
                for si in blockers[ci]: model.Add(z[ci] <= y[si])
            for clq in cliques: model.Add(sum(z[c] for c in clq) <= 1)
            model.Add(sum(z) == b)
            model.Add(sum(y) == b)
            # Force hub hi to be inside S to localize the cluster!
            model.Add(y[int(hi)] == 1)
            model.Minimize(sum(int(w_y[i]) * y[i] for i in range(M)) + sum(int(w_z[c]) * z[c] for c in range(nc)))
            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 2.0
            solver.parameters.num_search_workers = 4
            if solver.Solve(model) in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                S_idx = [i for i in range(M) if solver.Value(y[i]) == 1]
                Q_vs = [cands_v[c] for c in range(nc) if solver.Value(z[c]) == 1]
                key = frozenset(Q_vs)
                if key in seen_Q: continue
                seen_Q.add(key)
                # Compute EXACT double-hit footprint |N[S] cap N[Q]|!
                nH = np.zeros(NV5, dtype=bool); nV = np.zeros(NV5, dtype=bool)
                for i in S_idx:
                    nb = (pts_arr[i][None, :] + OFFS5) % 7
                    nH[(nb * P7[None, :]).sum(axis=1)] = True
                for qv in Q_vs:
                    nb = (np.asarray(dec5(qv), dtype=np.int32)[None, :] + OFFS5) % 7
                    nV[(nb * P7[None, :]).sum(axis=1)] = True
                dh_vol = int(np.sum(nH & nV))
                union_vol = int(np.sum(nH | nV))
                if best_for_b is None or dh_vol < best_for_b[0]:
                    best_for_b = (dh_vol, union_vol, b, S_idx, Q_vs)
        if best_for_b is not None:
            compact_ports.append(best_for_b)
    return compact_ports

def fft_align_general_O(orbit_name, pts, b, S_idx, Q_vs, x_ffts, orbits_raw, n_auts=3840):
    """
    Generalized 5D FFT cross-orbit alignment supporting BOTH O = 0 AND O >= 1 (b^2 - 2*b*O > 64)!
    Tests exact BPZ tower on ALL hits with b^2 - 2*b*O >= 60!
    """
    H_pts = [pts[i] for i in S_idx]
    V_pts = [dec5(v) for v in Q_vs]
    def closed_nb_ind(pset):
        ind = np.zeros((7,) * 5, dtype=np.float64)
        for p in pset:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
            ind[nb[:, 0], nb[:, 1], nb[:, 2], nb[:, 3], nb[:, 4]] = 1.0
        return ind
    ind_H = closed_nb_ind(H_pts)
    ind_V = closed_nb_ind(V_pts)
    ind_HV = ind_H * ind_V
    dh_vol = int(np.sum(ind_HV))
    f_pack = np.fft.fftn((ind_HV * 1000.0 + ind_H) + 1j * ind_V)

    perms = list(itertools.permutations(range(5)))
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])
    # Max O that STILL beats baseR5's 134,753 (b^2 - 2*b*O > 64):
    max_O_beat = (b * b - 65) // (2 * b) if b >= 9 else 0
    # Also allow slightly higher O (max_O_beat + 2) just to measure exact gap to Wave 26!
    max_O_scan = max(max_O_beat + 2, 2)

    best_s2a = (-999999, None)
    min_O_seen = 999
    t0 = time.time()
    # Sweep auts x orbits (use subset of auts if n_auts < 3840)
    rng = np.random.default_rng(1000 + b)
    if n_auts >= 3840:
        aut_list = [(p, fm) for p in perms for fm in range(32)]
    else:
        aut_list = [(perms[0], 0)]
        for _ in range(n_auts - 1):
            aut_list.append((perms[int(rng.integers(0, 120))], int(rng.integers(0, 32))))

    for perm, fm in aut_list:
        fp = np.transpose(f_pack, perm)
        for ax in range(5):
            if (fm >> ax) & 1:
                fp = np.take(fp, neg_idx, axis=ax)
        for x_idx, (xnm, fx) in enumerate(x_ffts):
            cc = np.fft.ifftn(fp * fx)
            re = np.rint(cc.real).astype(np.int32)
            im = np.rint(cc.imag).astype(np.int32)
            dh = re // 1000
            mO = int(np.min(dh))
            if mO < min_O_seen: min_O_seen = mO
            if mO > max_O_scan: continue
            hh = re - dh * 1000
            vh = im
            A_arr = vh - dh
            D_arr = hh - dh
            # Exact S2a gain over 367^2: b^2 - 2*b*dh!
            good = (dh <= max_O_scan) & (A_arr >= 1) & (D_arr >= 1)
            if not np.any(good): continue
            gain = np.where(good, (b * b - 2 * b * dh) * 1000 + (A_arr + D_arr), -999999)
            flat = int(np.argmax(gain))
            gval = int(gain.ravel()[flat])
            if gval > best_s2a[0]:
                sh = np.unravel_index(flat, (7,) * 5)
                O_c = int(dh[sh]); A_c = int(A_arr[sh]); D_c = int(D_arr[sh]); N_c = 367 - O_c - A_c - D_c
                best_s2a = (gval, (367 - b, N_c, A_c, D_c, O_c, b, b), xnm, x_idx, perm, fm, tuple(int(c) for c in sh))

    dt = time.time() - t0
    if best_s2a[1] is not None:
        gval, w, xnm, x_idx, perm, fm, sh = best_s2a
        B, N, A, D, O, H, V = w
        s2a_val = 367 * 367 + b * b - 2 * b * O
        r1, d1 = eval_bpz_tower(B, N, A, D, O, H, V, d0=5)
        r2, d2 = eval_bpz_tower(B, N, D, A, O, V, H, d0=5)
        r, desc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
        tag = " *** WAVE 26 SHATTERED!! ***" if r > W26_LB + 1e-9 else (" * BEATS 134,753! *" if s2a_val > 134753 else "")
        print(f"    [FFT {orbit_name} b={b:2d} dh_vol={dh_vol:4d} ({len(aut_list)} auts, {dt:.1f}s)] min_O={min_O_seen} | best w=[B={B},N={N},A={A},D={D},O={O},H={H},V={V}] (X={xnm}) -> S2a={s2a_val} (vs 134753), BPZ={r:.9f} ({desc}){tag}", flush=True)
        if s2a_val > 134753 or r > W26_LB + 1e-9:
            # Reconstruct & save exact verified witness!
            B_pts = [pts[i] for i in range(367) if i not in set(S_idx)]
            xpts = orbits_raw[x_idx][2]
            X_pts = []
            for x in xpts:
                z = [(x[k] + sh[k]) % 7 for k in range(5)]
                z = [(-z[k]) % 7 if ((fm >> k) & 1) else z[k] for k in range(5)]
                y = [0] * 5
                for k in range(5): y[perm[k]] = z[k]
                X_pts.append(tuple(y))
            N_p, A_p, D_p, O_p = [], [], [], []
            for y in X_pts:
                hh = any(close_c7(y, p) for p in H_pts)
                vh = any(close_c7(y, p) for p in V_pts)
                if not hh and not vh: N_p.append(y)
                elif not hh and vh: A_p.append(y)
                elif hh and not vh: D_p.append(y)
                else: O_p.append(y)
            assert len(N_p) == N and len(A_p) == A and len(D_p) == D and len(O_p) == O, "Recon mismatch!"
            wpath = f"{OUT}/witness_wd_c2_WAVE26_ATTACK_{orbit_name.replace('#','_').replace('.bin','')}_b{b}_O{O}.json"
            json.dump({
                "orbit": orbit_name, "x_orbit": xnm, "b": b, "O": O, "s2a_10d": s2a_val,
                "w": {"B": B, "N": N, "A": A, "D": D, "O": O, "H": H, "V": V},
                "bpz_lb": r, "bpz_desc": desc,
                "B": [list(p) for p in B_pts], "N": [list(p) for p in N_p],
                "A": [list(p) for p in A_p], "D": [list(p) for p in D_p],
                "O": [list(p) for p in O_p], "H": [list(p) for p in H_pts], "V": [list(p) for p in V_pts],
            }, open(wpath, "w"))
            print(f"    [SAVED BREAKTHROUGH WITNESS] {wpath}", flush=True)
    else:
        print(f"    [FFT {orbit_name} b={b:2d} dh_vol={dh_vol:4d} ({len(aut_list)} auts, {dt:.1f}s)] min_O={min_O_seen} (need O <= {max_O_beat} to beat 134,753)", flush=True)

# ============================================================================
# METHOD B: EXACT JOINT (I, X) CP-SAT FOR FIXED ALIGNED PAIR (I, X)!
#   Given fixed (I, X), find MAX b = |S| = |Q| subject to O = |X cap N[S] cap N[Q]| <= O_max!
# ============================================================================
def solve_joint_fixed_X(pair_name, I_pts, X_pts, k_max=3, O_max_list=(0, 1, 2), time_limit=15.0):
    cands_v, blockers, cliques = build_port_candidates(I_pts, k_max=k_max)
    M = len(I_pts); nc = len(cands_v)
    I_arr = np.asarray(I_pts, dtype=np.int32)
    X_arr = np.asarray(X_pts, dtype=np.int32)
    C_arr = np.asarray([dec5(v) for v in cands_v], dtype=np.int32)

    # For each x in X, precompute I_near[x] = {i in I : close_c7(x, I[i])} and C_near[x] = {c : close_c7(x, C[c])}
    I_near = []
    C_near = []
    for xi in range(len(X_pts)):
        x = X_arr[xi]
        di = (I_arr - x[None, :]) % 7
        I_near.append(np.where(np.all((di == 0) | (di == 1) | (di == 6), axis=1))[0].tolist())
        dc = (C_arr - x[None, :]) % 7
        C_near.append(np.where(np.all((dc == 0) | (dc == 1) | (dc == 6), axis=1))[0].tolist())

    print(f"\n  [METHOD B Joint Fixed-X] {pair_name} (k<={k_max}, cands={nc}, clq={len(cliques)}):", flush=True)
    for O_max in O_max_list:
        t0 = time.time()
        model = cp_model.CpModel()
        y = [model.NewBoolVar(f"y_{i}") for i in range(M)]
        z = [model.NewBoolVar(f"z_{c}") for c in range(nc)]
        for ci in range(nc):
            for si in blockers[ci]: model.Add(z[ci] <= y[si])
        for clq in cliques: model.Add(sum(z[c] for c in clq) <= 1)
        model.Add(sum(z) >= sum(y))
        if O_max == 0:
            # EXACT ZERO DOUBLE-HIT: for every x in X, cannot have BOTH (some i in I_near[x]) AND (some c in C_near[x])!
            for xi in range(len(X_pts)):
                if not I_near[xi] or not C_near[xi]: continue
                hx = model.NewBoolVar(f"h_{xi}")
                vx = model.NewBoolVar(f"v_{xi}")
                for i in I_near[xi]: model.Add(hx >= y[i])
                for c in C_near[xi]: model.Add(vx >= z[c])
                model.Add(hx + vx <= 1)
        else:
            ox_list = []
            for xi in range(len(X_pts)):
                if not I_near[xi] or not C_near[xi]: continue
                hx = model.NewBoolVar(f"h_{xi}")
                vx = model.NewBoolVar(f"v_{xi}")
                ox = model.NewBoolVar(f"o_{xi}")
                for i in I_near[xi]: model.Add(hx >= y[i])
                for c in C_near[xi]: model.Add(vx >= z[c])
                model.Add(ox >= hx + vx - 1)
                ox_list.append(ox)
            model.Add(sum(ox_list) <= O_max)
        model.Maximize(sum(z))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = time_limit
        solver.parameters.num_search_workers = 8
        st = solver.Solve(model)
        b = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
        ub = int(round(solver.BestObjectiveBound()))
        s2a = 367*367 + b*b - 2*b*O_max
        tag = " *** BEATS 134,753!! ***" if s2a > 134753 else ""
        print(f"    O_max={O_max}: MAX b={b:2d} (ub={ub:2d}, {solver.StatusName(st)}) -> S2a={s2a} (vs 134753) [{time.time()-t0:.2f}s]{tag}", flush=True)
        if s2a > 134753 and st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            S_idx = [i for i in range(M) if solver.Value(y[i]) == 1]
            Q_vs = [cands_v[c] for c in range(nc) if solver.Value(z[c]) == 1]
            H_pts = [I_pts[i] for i in S_idx]; V_pts = [dec5(v) for v in Q_vs]
            B_pts = [I_pts[i] for i in range(M) if i not in set(S_idx)]
            N_p, A_p, D_p, O_p = [], [], [], []
            for p in X_pts:
                hh = any(close_c7(p, q) for q in H_pts); vh = any(close_c7(p, q) for q in V_pts)
                if not hh and not vh: N_p.append(p)
                elif not hh and vh: A_p.append(p)
                elif hh and not vh: D_p.append(p)
                else: O_p.append(p)
            r1, d1 = eval_bpz_tower(len(B_pts), len(N_p), len(A_p), len(D_p), len(O_p), len(H_pts), len(V_pts), d0=5)
            r2, d2 = eval_bpz_tower(len(B_pts), len(N_p), len(D_p), len(A_p), len(O_p), len(V_pts), len(H_pts), d0=5)
            r, desc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
            print(f"      >>> EXACT BPZ: w=[B={len(B_pts)},N={len(N_p)},A={len(A_p)},D={len(D_p)},O={len(O_p)},H={len(H_pts)},V={len(V_pts)}] -> {r:.9f} ({desc})!", flush=True)

def main():
    print("=== TRACK D-C2.1(i) WAVE 26 KILLER: Compact b-Ports + Exact Joint Fixed-X CP-SAT ===", flush=True)
    orbits = load_all_orbits()
    print(f"Loaded {len(orbits)} distinct 367-orbits.", flush=True)

    # First run Method B on Wedge C's known high-alignment pairs (NEW_orb0_b5, G11) + baseR5_I0 x baseR5_X!
    w0 = json.load(open(f"{OUT}/witness_c2_nonbaseR5_orb0_b5_r0.json"))
    I_orb0 = [tuple(p) for p in w0["B"] + w0["H"]]
    X_orb0 = [tuple(p) for p in w0["N"] + w0["A"] + w0["D"]]
    solve_joint_fixed_X("NEW_orb0_b5 (I, X)", I_orb0, X_orb0, k_max=3, O_max_list=(0, 1, 2), time_limit=15.0)
    solve_joint_fixed_X("NEW_orb0_b5 (X, I) flipped", X_orb0, I_orb0, k_max=3, O_max_list=(0, 1, 2), time_limit=15.0)

    # Also test baseR5 exact pair from TandonDataLower.lean!
    # Wait: let's extract baseR5_I0 and baseR5's ACTUAL X from TandonLower or stage19 witness!
    # Check if stage19 or ShannonC7/TandonDataLower has baseR5's exact B,N,A,D,H,V!
    src_td = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    m_names = re.findall(r'def\s+(\w+)\s*:\s*Trie7\s+5', src_td)
    print(f"  TandonDataLower Trie7 5 defs: {m_names[:12]}", flush=True)
    # Build baseR5_X if defs exist
    td_parts = {}
    for nm in m_names:
        ms = re.search(rf'def\s+{nm}\s*:\s*Trie7\s+5\s*:=\s*(.*?)(?=\n\n|\ntheorem|\nprivate|\ndef)', src_td, re.S)
        if ms:
            td_parts[nm] = trie_to_pts(parse_trie7_expr(ms.group(1)))
    if td_parts:
        print(f"  TandonDataLower sizes: { {k: len(v) for k, v in td_parts.items()} }", flush=True)
        # Reconstruct exact baseR5 (I0 = B + H, X = N + A + D)!
        keys = list(td_parts.keys())
        B_k = [k for k in keys if len(td_parts[k]) == 359]
        H_k = [k for k in keys if len(td_parts[k]) == 8]
        N_k = [k for k in keys if len(td_parts[k]) == 322]
        A_k = [k for k in keys if len(td_parts[k]) == 19]
        D_k = [k for k in keys if len(td_parts[k]) == 26]
        if B_k and H_k and N_k and A_k and D_k:
            # Find which H_k is non-adjacent to B_k
            B_p = td_parts[B_k[0]]
            H_p = None
            for hk in H_k:
                if is_indep_c7(B_p + td_parts[hk], 5):
                    H_p = td_parts[hk]; break
            if H_p:
                I0_b5 = B_p + H_p
                X_b5 = td_parts[N_k[0]] + td_parts[A_k[0]] + td_parts[D_k[0]]
                if is_indep_c7(X_b5, 5):
                    solve_joint_fixed_X("EXACT baseR5 (I0, X)", I0_b5, X_b5, k_max=3, O_max_list=(0, 1, 2), time_limit=20.0)
                    solve_joint_fixed_X("EXACT baseR5 (X, I0)", X_b5, I0_b5, k_max=3, O_max_list=(0, 1, 2), time_limit=20.0)

    # Method A: Compact-footprint b=9,10,11,12,14 ports on top diverse orbits + Generalized O>=0 5D FFT!
    print("\n=== METHOD A: Compact-Footprint b = 9..14 Collective Ports + Generalized O>=0 5D FFT ===", flush=True)
    # Precompute partner FFTs for top 10 diverse orbits (fast: 10 orbits x 400 auts = 4,000 IFFTs ~ 2.5s per port!)
    partner_orbits = orbits[:12]
    x_ffts = []
    for xnm, _, xpts in partner_orbits:
        ind_x = np.zeros((7,) * 5, dtype=np.float64)
        for p in xpts: ind_x[tuple((-c) % 7 for c in p)] = 1.0
        x_ffts.append((xnm, np.fft.fftn(ind_x)))

    # Select 8 diverse high-b orbits: baseR5_I0, baseR5_X, Orb #17 (b=17), Orb #8 (b=14), Orb #10 (b=14), Orb #14 (b=14), Orb #40 (b=12), Orb #42 (14 1t_v)
    target_indices = [0, 1, 17, 8, 10, 14, 16, 42]
    target_indices = [i for i in target_indices if i < len(orbits)]
    for oi in target_indices:
        nm, sig, pts = orbits[oi]
        cands_v, blockers, cliques = build_port_candidates(pts, k_max=2)
        cports = find_compact_b_ports(pts, cands_v, blockers, cliques, b_targets=(9, 10, 11, 12, 14))
        print(f"\n  Orbit #{oi:2d} {nm}: found {len(cports)} compact ports (dh_vols = {[(b, dv) for dv, _, b, _, _ in cports]})", flush=True)
        for dh_vol, uvol, b, S_idx, Q_vs in cports:
            # First run fast 400-aut sweep; if min_O <= max_O_beat + 1, escalate to FULL 3,840 auts!
            fft_align_general_O(nm, pts, b, S_idx, Q_vs, x_ffts, partner_orbits, n_auts=400)

if __name__ == "__main__":
    main()
