#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A — Breakthrough Invention Probe!):
Test the exact 2-step VL-CAT-JOIN (proved 0-sorry in Stage18LB.lean!) on (H_A, H_B) = (C_7, C_7^c):
  Step 1 (C_7 -> C_7^c): E_1 in I(C_7^c x C_7^{k1} x C_7^c), matrix M_1 (7 x 7)
  Step 2 (C_7^c -> C_7): E_2 in I(C_7   x C_7^{k2} x C_7  ) = I(C_7^{k2+2}), matrix M_2 (7 x 7)
  Round-trip rate = rho(M_1 M_2)^{1/(k1 + k2)}!

CRITICAL TEST AT (k1, k2) = (2, 3) (total k = 5, Wave 26 target = 367.5490!):
  - At uniform M_1 = J_7 (exact 49-IS of (C_7^c x C_7)^2!), M_2 from ANY 367-IS of C_7^5 ALREADY gives
    exact rho(J_7 M_2) = sum(M_2) = 367.000000 (99.85% of Wave 26!!).
  - CAN A NON-UNIFORM M_1 in I((C_7^c)^2 x C_7^2) (2,401v — EXACT CP-SAT!) CO-ALIGNED WITH M_2
    FROM polakSchrijver367Trie / WIT_CAL5 / 45 stage16 367-crystals PUSH rho(M_1 M_2) > 367.5490?!
  - ALSO: check exact algebraic/LP ceiling on rho(M_1 M_2) for (k1, k2) = (2, 3) AND test
    whether (M_1, M_2) alternating CP-SAT beats 367.0000 or 367.5490!
"""
import itertools
import json
import math
import re
import struct
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
W26 = 3.258840066218353

def parse_lean_trie(def_name):
    txt = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    m = re.search(rf"def\s+{def_name}\s*:\s*Trie7\s+\d+\s*:=", txt)
    rest = txt[m.end():]
    end_m = re.search(r"\n(?:def |theorem |private |/--)", rest)
    body = rest[:end_m.start()] if end_m else rest
    for i in range(7):
        sn = f"ps367Slice{i}"
        if sn in body and def_name != sn:
            ms = re.search(rf"def\s+{sn}\s*:\s*Trie7\s+4\s*:=", txt)
            rs = txt[ms.end():]
            es = re.search(r"\n(?:def |theorem |private |/--)", rs)
            body = body.replace(sn, "(" + (rs[:es.start()] if es else rs) + ")")
    tokens = re.findall(r"\.node|\.leaf|\.empty|\(|\)", body)
    pos = [0]
    def p():
        while pos[0] < len(tokens) and tokens[pos[0]] == "(":
            pos[0] += 1; res = p(); assert tokens[pos[0]] == ")"; pos[0] += 1; return res
        tok = tokens[pos[0]]; pos[0] += 1
        if tok == ".empty": return []
        if tok == ".leaf": return [()]
        if tok == ".node":
            pts = []
            for d in range(7):
                for t in p(): pts.append((d,) + t)
            return pts
    return p()

def spec_rad(M):
    return float(np.max(np.abs(np.linalg.eigvals(M.astype(np.float64)))))

def exact_perron_lr(M):
    vr, xr = np.linalg.eig(M.astype(np.float64))
    r = np.abs(np.real(xr[:, int(np.argmax(np.abs(vr)))]))
    r /= max(np.sum(r), 1e-12)
    vl, xl = np.linalg.eig(M.T.astype(np.float64))
    l = np.abs(np.real(xl[:, int(np.argmax(np.abs(vl)))]))
    l /= max(np.sum(l), 1e-12)
    return l, r

# Load all available 367-IS of C_7^5!
ps367 = parse_lean_trie("polakSchrijver367Trie")
assert len(ps367) == 367
crystals_367 = [("polakSchrijver367", ps367)]

# Load WIT_CAL5 if present
wc5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
if wc5.exists():
    pts = []
    for line in wc5.read_text().splitlines():
        nums = [int(x) for x in re.findall(r"\d+", line)]
        if len(nums) == 5:
            pts.append(tuple(nums))
    if len(pts) == 367:
        crystals_367.append(("WIT_CAL5", pts))

# Load stage16 forge5 367-crystals if present
for bpath in [Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin"),
              Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin")]:
    if bpath.exists():
        data = bpath.read_bytes()
        n = struct.unpack_from("<i", data, 0)[0]
        off = 4
        for idx in range(min(n, 20)):
            l = struct.unpack_from("<i", data, off)[0]; off += 4
            arr = struct.unpack_from(f"<{l}i", data, off); off += 4 * l
            if l == 367:
                pts = []
                for v in arr:
                    c = []; t = v
                    for _ in range(5): c.append(t % 7); t //= 7
                    pts.append(tuple(reversed(c)))
                crystals_367.append((f"{bpath.stem}_{idx}", pts))

print(f"Loaded {len(crystals_367)} certified 367-crystals of C_7^5!", flush=True)

# Inspect the 7x7 coordinate-pair marginal matrices M_2(u, v) of ALL loaded 367-crystals!
# Maximize variance / spread of M_2(u, v) to see how much non-uniformity exists for M_1 to exploit!
best_spreads = []
for cname, pts in crystals_367:
    for i, j in itertools.combinations(range(5), 2):
        M2 = np.zeros((7, 7), dtype=int)
        for p in pts:
            M2[p[i], p[j]] += 1
        row_s = M2.sum(axis=1); col_s = M2.sum(axis=0)
        # Note: in M_1 M_2, if M_1 is rank-1-like or concentrates on (v, u) with large M_2(u, v),
        # check max weighted sum of M_2 over a 7-IS of C_7^c x C_7^c? Wait:
        best_spreads.append((int(M2.max() - M2.min()), float(np.std(M2)), cname, (i, j), M2))
best_spreads.sort(key=lambda t: (-t[0], -t[1]))
print(f"Top 5 most non-uniform 7x7 marginals M_2 among 367-crystals:", flush=True)
for sp, sd, cname, ij, M2 in best_spreads[:5]:
    print(f"  {cname:22s} coords={ij}: min={M2.min()}, max={M2.max()}, std={sd:.3f}, rows={M2.sum(axis=1).tolist()}, cols={M2.sum(axis=0).tolist()}", flush=True)
print(f"Top M_2:\n{best_spreads[0][4]}", flush=True)

# NOW: Build EXACT CP-SAT model of E_1 in I(C_7^c x C_7^2 x C_7^c) (2,401 vertices!)
# Maximal cliques of C_7^c are the 7 maximal 3-independent-sets of C_7: {i, i+2, i+4} (mod 7)!
# Wait: does every edge of C_7^c lie in one of those 7 triangles?
# Check C_7^c edges: diff in {2, 3, 4, 5} mod 7:
#   diff 2: {i, i+2} in {i, i+2, i+4} -> YES!
#   diff 3: {i, i+3} = {i+3, i+7} -> diff 4 from i+3! Wait: in {i, i+2, i+4}, diffs are {2, 2, 3}!
#   YES! Every pair with diff 2 or 3 mod 7 (i.e., ALL edges of C_7^c!) lies in {a, a+2, a+4} for some a!
# Check: (0,2,4) has pairs (0,2)[d=2], (2,4)[d=2], (4,0)[d=3]!
# So ALL 7 triangles T_a = {a, (a+2)%7, (a+4)%7} cover 100% of edges of C_7^c!
# Therefore T_a x T_b x Q_c (size 3*3*4 = 36 cliques, total 7*7*49 = 2,401 cliques!) cover 100% of edges of (C_7^c)^2 x C_7^2!

print("\n=== EXACT CP-SAT OPTIMIZATION OF M_1 IN I((C_7^c)^2 x C_7^2) FOR CO-ALIGNMENT WITH M_2 ===", flush=True)
clq_c7c = [((a) % 7, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
clq_c7sq = [[((r + dr) % 7) * 7 + ((c + dc) % 7) for dr in (0, 1) for dc in (0, 1)]
            for r in range(7) for c in range(7)]

# Verify clique cover covers ALL edges of C_7^c!
for u in range(7):
    for v in range(7):
        d = (u - v) % 7
        if d in (0, 2, 3, 4, 5):
            assert any(u in T and v in T for T in clq_c7c), f"Missed C7c pair {(u,v)}"

def solve_max_weighted_M1(W_7x7, time_limit=10.0):
    """Exact CP-SAT maximizing sum_{u,v} W[u,v] * M_1[u,v] over ALL independent sets E_1 of (C_7^c)^2 x C_7^2!"""
    model = cp_model.CpModel()
    # x[u, v, m] for u in 0..6, v in 0..6, m in 0..48 (2,401 vars)
    x = [model.NewBoolVar(f"x{i}") for i in range(49 * 49)]
    # Add all 2,401 36-cliques!
    for T1 in clq_c7c:
        for T2 in clq_c7c:
            uv_list = [u * 7 + v for u in T1 for v in T2]
            for Q in clq_c7sq:
                model.Add(sum(x[uv * 49 + m] for uv in uv_list for m in Q) <= 1)
    # Integer-scaled objective
    scale = 10000
    W_int = np.round(W_7x7 * scale).astype(int)
    obj = []
    for uv in range(49):
        w = int(W_int[uv // 7, uv % 7])
        if w != 0:
            for m in range(49):
                obj.append(w * x[uv * 49 + m])
    model.Maximize(sum(obj))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    M1 = np.zeros((7, 7), dtype=int)
    edges = []
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for uv in range(49):
            for m in range(49):
                if solver.Value(x[uv * 49 + m]):
                    M1[uv // 7, uv % 7] += 1
                    edges.append((uv // 7, m, uv % 7))
    return M1, edges, solver.StatusName(st), solver.ObjectiveValue() / scale, solver.BestObjectiveBound() / scale

# Test 1: Maximize tr(M_1 M_2) and alternating Perron alignment rho(M_1 M_2) on Top 3 most non-uniform M_2!
for rank_i in range(min(3, len(best_spreads))):
    sp, sd, cname, ij, M2 = best_spreads[rank_i]
    print(f"\n--- Testing VL-CAT-JOIN (C_7 -> C_7^c -> C_7) with M_2 = {cname} coords={ij} (spread={sp}) ---", flush=True)
    # Start with M1 = J_7 (exact rho = 367.000!)
    M1 = np.ones((7, 7), dtype=int)
    cur_rho = spec_rad(M1 @ M2)
    print(f"  Init M1=J_7: rho(M1 M2) = {cur_rho:.6f} (rate={cur_rho**(1/5):.6f})", flush=True)
    for it in range(3):
        # Exact Perron gradient of rho(M_1 M_2) w.r.t. M_1!
        # Let l^T (M_1 M_2) = rho l^T and (M_1 M_2) r = rho r.
        # Then d(rho)/d(M_1[u, v]) = l_u * (M_2 r)_v / (l^T r)!!
        l, r = exact_perron_lr(M1 @ M2)
        M2r = M2 @ r
        W = np.outer(l, M2r)
        W /= W.max()
        M1_new, ed1, st1, val1, ub1 = solve_max_weighted_M1(W, time_limit=8.0)
        rho_new = spec_rad(M1_new @ M2)
        # Check theoretical upper bound from linear objective: l^T M_1 M_2 r / (l^T r) <= ub1 * max_W / (l^T r)!
        lr = float(np.dot(l, r))
        ub_lin = (ub1 * float(np.outer(l, M2r).max())) / lr
        print(f"  [iter {it+1}] CP-SAT={st1:8s} |E1|={len(ed1):2d} rho(M1 M2)={rho_new:9.5f} (rate={rho_new**(1/5):.6f}) | lin_UB_at_(l,r)={ub_lin:9.5f}", flush=True)
        M1 = M1_new
        if rho_new > 367.0001:
            print(f"  >>> BREAKTHROUGH > 367 ON VL-CAT-JOIN (2,3)!! M1:\n{M1}", flush=True)
            if rho_new > W26 ** 5:
                print(f"  >>> WORLD RECORD > WAVE 26 ({W26**5:.5f})!! EXPORTING IMMEDIATELY!!", flush=True)
                (OUT / f"BREAKTHROUGH_vlcat_c7_c7c_k5_{cname}.json").write_text(json.dumps({
                    "M1": M1.tolist(), "M2": M2.tolist(), "rho": rho_new, "rate": rho_new**(1/5),
                    "E1": [list(e) for e in ed1], "crystal": cname, "coords": list(ij),
                }))

# Test 2: What if we test the EXACT same thing at (k1, k2) = (2, 1) (C_7^3 = 33!) and (k1, k2) = (2, 2) (C_7^4 = 108!)?
print("\n=== SANITY & LIFT CHECK: VL-CAT-JOIN (C_7 -> C_7^c -> C_7) AT (k1, k2) = (2, 1) [k=3, alpha=33] & (2, 2) [k=4, alpha=108] ===", flush=True)
for d_m2, trie_nm, alpha_d in [(3, "c7Pow3Trie", 33), (4, "c7Pow4Trie", 108)]:
    pts = parse_lean_trie(trie_nm)
    # Pick coordinate pair with largest spread!
    best_M2 = None; best_sp = -1
    for i, j in itertools.combinations(range(d_m2), 2):
        M2 = np.zeros((7, 7), dtype=int)
        for p in pts: M2[p[i], p[j]] += 1
        sp = int(M2.max() - M2.min())
        if sp > best_sp: best_sp, best_M2 = sp, M2
    M1 = np.ones((7, 7), dtype=int)
    for it in range(2):
        l, r = exact_perron_lr(M1 @ best_M2)
        W = np.outer(l, best_M2 @ r); W /= W.max()
        M1_new, ed1, st1, _, _ = solve_max_weighted_M1(W, time_limit=6.0)
        rn = spec_rad(M1_new @ best_M2)
        print(f"  [k={d_m2} ({trie_nm}, spread={best_sp}), it={it+1}] CP-SAT={st1:8s} |E1|={len(ed1):2d} rho={rn:9.5f} vs alpha={alpha_d} (rate={rn**(1/d_m2):.6f})", flush=True)
        M1 = M1_new
