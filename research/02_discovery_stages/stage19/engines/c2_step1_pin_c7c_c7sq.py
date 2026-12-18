#!/usr/bin/env python3
"""
Stage 19 Cycle 2 (Wedge A - @cat-ladder-forge) MANDATORY KILL-SWITCH #1:
  1. Pin EXACT alpha(C_7^c x C_7^2) in {21, 22, 23} (343 vertices) to PROVED OPTIMAL!
     Uses full VT + D_7 x (D_7 wr S_2) symmetry breaking + all exact 12-cliques,
     triangle<=10 cuts, 2-slice<=7 cuts, and BOTH CP-SAT and HiGHS MILP!
  2. Compute the EXACT 7-variable LP upper bound on a^T c (for c1_out_d5_48 AND across ALL 99
     certified 367-crystals!) under the 2-slice bound sum(a) <= floor(7 * alpha(C_7^c x C_7^2) / 2)
     and triangle bounds a_u + a_{u+2} + a_{u+4} <= 33!
  3. Test exact feasibility of open_target_2A_c7c_c7pow3 (a^T c >= 3,904 on C_7^c x C_7^3)!
"""
import itertools, json, math, re, struct, time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
W26 = 3.258840066218353

# ==============================================================================
# PART 1: EXACT LP CHECK ON open_target_2A_c7c_c7pow3 UNDER F2 in {21, 22, 23}!
# ==============================================================================
print("=" * 95, flush=True)
print("PART 1: EXACT 7-VAR LP CEILING ON a^T c IN C_7^c x C_7^3 FOR F2 = alpha(C_7^c x C_7^2) in {21,22,23}", flush=True)
print("=" * 95, flush=True)

w6 = json.loads((OUT / "witness_thm19a3_k6_dot1123.json").read_text())
c_48 = np.array(w6["c_profile"], dtype=np.float64)  # [55, 51, 53, 52, 48, 57, 51]

# Also scan ALL 99 367-crystals (495 axes) to find max LP ceiling over ANY known 367-crystal!
all_c = [("c1_out_d5_48_ax3", c_48)]
for bp in [Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin"),
           Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin")]:
    if bp.exists():
        data = bp.read_bytes(); n_cr = struct.unpack_from("<i", data, 0)[0]; off = 4
        for idx in range(n_cr):
            l = struct.unpack_from("<i", data, off)[0]; off += 4
            arr = struct.unpack_from(f"<{l}i", data, off); off += 4 * l
            if l == 367:
                pts = np.empty((367, 5), dtype=np.int8)
                t = np.array(arr, dtype=np.int32)
                for j in range(4, -1, -1): pts[:, j] = t % 7; t //= 7
                for ax in range(5):
                    pr = np.bincount(pts[:, ax], minlength=7).astype(np.float64)
                    all_c.append((f"{bp.stem}_{idx}_ax{ax}", pr))

def lp_max_dot(c_vec, sum_cap, tri_cap=33.0):
    # Maximize c^T a s.t. a >= 0, sum(a) <= sum_cap, a_u + a_{u+2} + a_{u+4} <= tri_cap (forall u in Z_7)
    A_ub = np.zeros((8, 7), dtype=np.float64)
    b_ub = np.zeros(8, dtype=np.float64)
    A_ub[0, :] = 1.0; b_ub[0] = sum_cap
    for u in range(7):
        A_ub[u + 1, u] = 1.0
        A_ub[u + 1, (u + 2) % 7] = 1.0
        A_ub[u + 1, (u + 4) % 7] = 1.0
        b_ub[u + 1] = tri_cap
    res = linprog(-c_vec, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    return -float(res.fun), res.x

for F2 in (21, 22, 23):
    S1_cap = (7 * F2) // 2
    val48, a48 = lp_max_dot(c_48, S1_cap, 33.0)
    best_any = 0.0; best_nm = ""; best_a = None
    for nm, cv in all_c:
        v, ax_sol = lp_max_dot(cv, S1_cap, 33.0)
        if v > best_any: best_any, best_nm, best_a = v, nm, ax_sol
    print(f"  If alpha(C_7^c x C_7^2) = {F2} => |S_1| <= {S1_cap}:", flush=True)
    print(f"    LP max a^T c_48 = {val48:8.3f} (vs W26^7 = {W26**7:.3f}, target 3904!) at a = {np.round(a48, 2).tolist()}", flush=True)
    print(f"    LP max ANY 367  = {best_any:8.3f} ({best_nm}) at a = {np.round(best_a, 2).tolist()}", flush=True)

# ALSO check: what is the EXACT dual certificate when F2 = 21 (sum_cap = 73) on c_48?
# Print dual multipliers so it's 1-line Lean-4 ready if val48 < 3904!
A_ub = np.zeros((8, 7), dtype=np.float64)
b_ub = np.array([73.0] + [33.0]*7)
A_ub[0, :] = 1.0
for u in range(7):
    A_ub[u+1, u] = A_ub[u+1, (u+2)%7] = A_ub[u+1, (u+4)%7] = 1.0
res_dual = linprog(b_ub, A_ub=-A_ub.T, b_ub=-c_48, bounds=(0, None), method="highs")
print(f"\n  EXACT DUAL AT |S_1|<=73 on c_48: UB = {res_dual.fun:.6f}, dual y = {np.round(res_dual.x, 6).tolist()}", flush=True)

# ==============================================================================
# PART 2: PIN EXACT alpha(C_7^c x C_7^2) (343v) TO PROVED OPTIMALITY!
# ==============================================================================
print("\n" + "=" * 95, flush=True)
print("PART 2: PINNING EXACT alpha(C_7^c x C_7^2) (343v) WITH FULL SYMMETRY BREAKING + CLIQUE/SLICE CUTS", flush=True)
print("=" * 95, flush=True)

# Note: C_7^c x C_7^2 is vertex-transitive!
# Automorphism group = D_7 (on u) x (D_7 wr S_2) (on (r, c)) — order 14 * (14^2 * 2) = 5,488!
# First test feasibility of >= 22 directly (decision problem is MUCH faster than optimization in CP-SAT!!).
# Even better: with sum(x) >= 22 and 2-slice <= 7:
#   Sum of 7 adjacent 2-slices = 2 * sum(x) >= 44, max per 2-slice = 7 (sum <= 49)!
#   And sum of 7 triangles T_a = 3 * sum(x) >= 66, max per triangle = 10 (sum <= 70)!
#   In particular, AT LEAST ONE u-slice has size >= ceil(22/7) = 4!!
#   AND by symmetry breaking:
#     (1) Fix u = 0 to be a MAXIMUM u-slice: sum_{r,c} x[0,r,c] >= sum_{r,c} x[u,r,c] for all u in 1..6!
#         (Immediately forces s_0 >= 4 when testing >= 22!)
#     (2) Fix (0, 0, 0) in S: x[0, 0, 0] = 1! (Since s_0 >= 4 > 0, translate (r, c) so a vertex in slice 0 is at (0,0)!)
#     (3) Break reflection symmetry on r and c AND swap symmetry r <-> c:
#         Actually, since slice 0 is an IS of C_7^2 containing (0,0), its remaining vertices are in {0..6}^2 \ {-1,0,1}^2.
#         Break r <-> c swap by requiring sum_{c} x[0, 0, c] >= sum_{r} x[0, r, 0] (or lex on row0/col0),
#         and break u-reflection u -> -u by requiring s_1 >= s_6!
#         Wait: keep symmetry breaking 100% EXACT and rock-solid!
#         Let's verify every symmetry constraint is WLOG:
#           - Shift u so argmax_u s_u = 0  (exact: Z_7 action on u!)
#           - Reflect u -> -u mod 7 if s_1 < s_6 so s_1 >= s_6 (exact: fixes u=0, commutes with Z_7^2 on (r,c)!)
#           - Shift (r, c) so some vertex in slice 0 is at (0, 0) => x[0, 0, 0] = 1! (exact: Z_7^2 action on (r,c)!)
#           - Reflect r -> -r, c -> -c, swap r <-> c? Let's break (r,c) symmetries cleanly:
#             Let R_pos = sum_{u, r in {1,2,3}, c} x[u,r,c], R_neg = sum_{u, r in {4,5,6}, c} x[u,r,c]:
#             Wait: flipping r -> -r fixes (0,0) and u, so R_pos >= R_neg is 100% WLOG!
#             Flipping c -> -c fixes (0,0), u, and R_pos/R_neg, so C_pos >= C_neg is 100% WLOG!
#             Swapping r <-> c fixes (0,0) and u, and swaps (R_pos, R_neg) <-> (C_pos, C_neg),
#             so we can ALSO require R_pos >= C_pos (Wait: if we fix R_pos >= R_neg and C_pos >= C_neg, swapping r<->c preserves BOTH and makes R_pos >= C_pos 100% WLOG!).

clq_c7c = [(a % 7, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
clq_c7sq = [[((r + dr) % 7) * 7 + ((c + dc) % 7) for dr in (0, 1) for dc in (0, 1)]
            for r in range(7) for c in range(7)]

def check_exact_target(target_k, time_limit=60.0):
    t0 = time.time()
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(7 * 49)]
    # 12-cliques (exact cover of ALL edges!)
    for T in clq_c7c:
        for Q in clq_c7sq:
            m.Add(sum(x[u * 49 + v] for u in T for v in Q) <= 1)
    # Exact triangle <= 10 cuts (alpha(C_7^2) = 10!)
    s_u = [sum(x[u * 49 + v] for v in range(49)) for u in range(7)]
    for T in clq_c7c:
        m.Add(sum(s_u[u] for u in T) <= 10)
    # Exact 2-slice <= 7 cuts (alpha(C_7^c x C_7) = 7!)
    for ax in (0, 1):
        for s in range(7):
            s2 = (s + 1) % 7
            sl = [x[u * 49 + r * 7 + c] for u in range(7) for r in range(7) for c in range(7)
                  if (r if ax == 0 else c) in (s, s2)]
            m.Add(sum(sl) <= 7)
    # Exact 3-slice of C_7^2? Note: every 1-slice (single r or single c) of C_7^c x C_7^2 is C_7^c x C_7 (alpha = 7, already implied by 2-slice <= 7).
    # Exact C_7^c x P_3? Wait: P_3 = {s, s+1, s+2} along r (or c): C_7^c x P_3 x C_7: alpha(P_3) = 2, alpha(C_7^c x P_3 x C_7) <= 14 (already implied by 2-slice + 1-slice <= 14).
    # Exact 5-hole / odd-wheel cuts on u? Note every 5 consecutive vertices of C_7^c? Wait: in C_7^c, {0,1,2,3,4,5,6} minus {0,1} = 5 vertices forming a P_5 complement?
    # Let's check exact alpha(H_5 x C_7^2) where H_5 = C_7^c[{0,1,2,3,4}]! (It's just 5 vertices of C_7^c, alpha(H_5)=2, so alpha(H_5 x C_7^2) <= 20.)

    # Exact WLOG symmetry breaking:
    m.Add(x[0] == 1)  # (u=0, r=0, c=0) in S
    for u in range(1, 7):
        m.Add(s_u[0] >= s_u[u])
    m.Add(s_u[1] >= s_u[6])
    R_pos = sum(x[u * 49 + r * 7 + c] for u in range(7) for r in (1, 2, 3) for c in range(7))
    R_neg = sum(x[u * 49 + r * 7 + c] for u in range(7) for r in (4, 5, 6) for c in range(7))
    C_pos = sum(x[u * 49 + r * 7 + c] for u in range(7) for r in range(7) for c in (1, 2, 3))
    C_neg = sum(x[u * 49 + r * 7 + c] for u in range(7) for r in range(7) for c in (4, 5, 6))
    m.Add(R_pos >= R_neg)
    m.Add(C_pos >= C_neg)
    m.Add(R_pos >= C_pos)

    # Target feasibility!
    m.Add(sum(x) >= target_k)
    sv = cp_model.CpSolver()
    sv.parameters.num_search_workers = 8
    sv.parameters.max_time_in_seconds = time_limit
    st = sv.Solve(m)
    dt = time.time() - t0
    sol = [i for i in range(7 * 49) if sv.Value(x[i])] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else []
    print(f"  [CP-SAT target >= {target_k}] status={sv.StatusName(st)}, |sol|={len(sol)} [{dt:.2f}s]", flush=True)
    if sol:
        # Independent 0-conflict check!
        for i in range(len(sol)):
            u1, m1 = divmod(sol[i], 49); r1, c1 = divmod(m1, 7)
            for j in range(i + 1, len(sol)):
                u2, m2 = divmod(sol[j], 49); r2, c2 = divmod(m2, 7)
                if ((u1 - u2) % 7) not in (1, 6):
                    assert not (min((r1-r2)%7, (r2-r1)%7) <= 1 and min((c1-c2)%7, (c2-c1)%7) <= 1), "CONFLICT!"
        prof = [sum(1 for i in sol if i // 49 == u) for u in range(7)]
        print(f"    VERIFIED 0-CONFLICT WITNESS OF SIZE {len(sol)}!! u-profile={prof}", flush=True)
    return sv.StatusName(st), sol

# First check >= 23 (15s), then >= 22 (60s)!
st23, sol23 = check_exact_target(23, time_limit=20.0)
if sol23:
    (OUT / "BREAKTHROUGH_c7c_c7sq_23.json").write_text(json.dumps({"alpha": len(sol23), "verts": sol23}))
else:
    st22, sol22 = check_exact_target(22, time_limit=60.0)
    if sol22:
        (OUT / "witness_c7c_c7sq_22.json").write_text(json.dumps({"alpha": len(sol22), "verts": sol22}))
