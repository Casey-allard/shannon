#!/usr/bin/env python3
"""Stage 5 Track 1A — Exact JOINT (I0, I1, X) Linear CP-SAT Repair!
Unlike earlier single-side CP-SAT (which froze X or froze (I0,I1)), this allows ALL THREE sets
(I0, I1, X) to deform SIMULTANEOUSLY inside a local window around baseR5's b=9 (sh=1 at 16380)
and b=10 (sh=2 at 16380, 13024) shadow defects — targeting EXACT b>=9, c=367 (sh=0) -> > 3.258839!
"""
import time, math
import numpy as np
from ortools.sat.python import cp_model

WAVE25 = 3.258839180620259
N5 = 16807
coords = np.array([[(v//2401)%7, (v//343)%7, (v//49)%7, (v//7)%7, v%7] for v in range(N5)], dtype=np.int32)
offs_open = np.array([(a,b,c,d,e) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1)
                      for d in (-1,0,1) for e in (-1,0,1) if (a,b,c,d,e)!=(0,0,0,0,0)], dtype=np.int32)
offs_closed = np.array([(a,b,c,d,e) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1)
                        for d in (-1,0,1) for e in (-1,0,1)], dtype=np.int32)

def nbr_closed(v):
    nb = (coords[v] + offs_closed) % 7
    return (nb[:,0]*2401 + nb[:,1]*343 + nb[:,2]*49 + nb[:,3]*7 + nb[:,4]).tolist()

def nbr_open(v):
    nb = (coords[v] + offs_open) % 7
    return (nb[:,0]*2401 + nb[:,1]*343 + nb[:,2]*49 + nb[:,3]*7 + nb[:,4]).tolist()

def torus_l2(u, v):
    d = np.abs(coords[u] - coords[v])
    d = np.minimum(d, 7 - d)
    return int(np.sum(d * d))

def is_close(u, v):
    d = (coords[u] - coords[v]) % 7
    return bool(np.all((d == 0) | (d == 1) | (d == 6)))

def load(name):
    return set(int(x) for x in open(f"/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/base_{name}.txt").read().split())

B0, H0, V0, X0 = load("B"), load("H"), load("V"), load("X")
I0_base = B0 | H0
I1_base = B0 | V0

# Build exact b=9 seed by adding port #9 (o=12277 in S1(X), w=14328 in B0):
# Try putting 12277 in H (replacing 14328 in I0) OR in V (replacing 14328 in I1)!
def check_seed(I0, I1, X, label):
    B = I0 & I1; H = I0 - I1; V = I1 - I0
    NH = set(); NV = set()
    for h in H: NH.update(nbr_closed(h))
    for v in V: NV.update(nbr_closed(v))
    sh = sorted(X & NH & NV)
    N = len(X - (NH | NV))
    print(f"[SEED {label}] |I0|={len(I0)} |I1|={len(I1)} |X|={len(X)} | B={len(B)} b={len(H)}/{len(V)} | sh={len(sh)} {sh} | N={N}", flush=True)
    return sh

# Check both orientations of port #9 (12277, 14328) and port #10 (13358, 13016)
I0_b9a = (I0_base - {14328}) | {12277}; I1_b9a = set(I1_base)
I0_b9b = set(I0_base); I1_b9b = (I1_base - {14328}) | {12277}
sh9a = check_seed(I0_b9a, I1_b9a, X0, "b9_H12277")
sh9b = check_seed(I0_b9b, I1_b9b, X0, "b9_V12277")

# Pick the sh=1 orientation!
if len(sh9a) <= len(sh9b):
    I0_seed, I1_seed, sh_pts = I0_b9a, I1_b9a, sh9a
else:
    I0_seed, I1_seed, sh_pts = I0_b9b, I1_b9b, sh9b

# Also check b=10 (adding 13358/13016 too)
best10 = None
for o1 in (0, 1):
    for o2 in (0, 1):
        a = set(I0_base); b = set(I1_base)
        if o1 == 0: a = (a - {14328}) | {12277}
        else: b = (b - {14328}) | {12277}
        if o2 == 0: a = (a - {13016}) | {13358}
        else: b = (b - {13016}) | {13358}
        # verify IS
        NH = set(); NV = set()
        H = a - b; V = b - a
        for h in H: NH.update(nbr_closed(h))
        for v in V: NV.update(nbr_closed(v))
        sh = sorted(X0 & NH & NV)
        if best10 is None or len(sh) < len(best10[2]):
            best10 = (a, b, sh)
check_seed(best10[0], best10[1], X0, "b10_best")

def solve_joint_window(I0_s, I1_s, X_s, centers, k_free, target_b, target_sz=(367,367,367), time_limit=25.0, label=""):
    t0 = time.time()
    def dist_to_centers(v):
        return min(torus_l2(v, c) for c in centers)

    # Freeze IDENTICAL subset of B_s in both I0_fix and I1_fix so no spurious H_fix/V_fix is created!
    B_s = I0_s & I1_s; H_s = I0_s - I1_s; V_s = I1_s - I0_s
    B_sorted = sorted(B_s, key=dist_to_centers)
    X_sorted = sorted(X_s, key=dist_to_centers)
    # Keep ALL original ports H_s, V_s FREE (or only freeze farthest if k_free is tiny);
    # actually unfreezing ALL of H_s U V_s + k_free closest of B_s & X_s guarantees ZERO PRE-UNSAT!
    k_B = max(0, k_free - len(H_s))
    B_fix = set(B_sorted[k_B:])
    I0_fix = set(B_fix)
    I1_fix = set(B_fix)
    X_fix  = set(X_sorted[k_free:])

    # Candidate free domains: vertices not adjacent to fixed set!
    def free_dom(S_fix):
        blk = set()
        for v in S_fix: blk.update(nbr_closed(v))
        return sorted(v for v in range(N5) if v not in blk)

    U0 = free_dom(I0_fix)
    U1 = free_dom(I1_fix)
    UX = free_dom(X_fix)
    U01 = sorted(set(U0) | set(U1))
    print(f"\n[JOINT-CPSAT {label}] k={k_free} target_b>={target_b} sz={target_sz} | |U0|={len(U0)} |U1|={len(U1)} |UX|={len(UX)}", flush=True)

    model = cp_model.CpModel()
    a_var = {u: model.NewBoolVar(f"a_{u}") for u in U0}
    b_var = {u: model.NewBoolVar(f"b_{u}") for u in U1}
    x_var = {u: model.NewBoolVar(f"x_{u}") for u in UX}

    # Exact cardinality constraints
    model.Add(sum(a_var.values()) >= target_sz[0] - len(I0_fix))
    model.Add(sum(b_var.values()) >= target_sz[1] - len(I1_fix))
    model.Add(sum(x_var.values()) >= target_sz[2] - len(X_fix))

    # Independent set constraints via maximal cliques / edges (fast: pairwise edges on each free domain!)
    def add_is_constraints(U, var_map):
        Uset = set(U)
        for u in U:
            for nb in nbr_open(u):
                if nb > u and nb in Uset:
                    model.Add(var_map[u] + var_map[nb] <= 1)

    add_is_constraints(U0, a_var)
    add_is_constraints(U1, b_var)
    add_is_constraints(UX, x_var)

    # Port variables h_u (u in I0 \ I1) and v_u (u in I1 \ I0)
    # Fixed ports:
    H_fix = I0_fix - I1_fix
    V_fix = I1_fix - I0_fix
    B_fix = I0_fix & I1_fix

    h_var = {}
    v_var = {}
    # Note: a vertex u in U0 & I1_fix cannot be in H (since u in I1_fix -> u in B if a_u=1!)
    # A vertex u in U0 \ I1_fix \ U1 has b_u = 0 fixed, so h_u = a_u!
    # A vertex u in I0_fix & U1 has a_u = 1 fixed, so h_u = 1 - b_u!
    all_port_H = {} # u -> literal/expr (1 if u in H)
    all_port_V = {} # u -> literal/expr (1 if u in V)
    for u in H_fix: all_port_H[u] = 1
    for u in V_fix: all_port_V[u] = 1
    for u in U01:
        in_I0f = (u in I0_fix)
        in_I1f = (u in I1_fix)
        in_U0 = (u in a_var)
        in_U1 = (u in b_var)
        if in_U0 and in_U1:
            hv = model.NewBoolVar(f"h_{u}")
            vv = model.NewBoolVar(f"v_{u}")
            model.Add(hv >= a_var[u] - b_var[u])
            model.Add(hv <= a_var[u])
            model.Add(hv <= 1 - b_var[u])
            model.Add(vv >= b_var[u] - a_var[u])
            model.Add(vv <= b_var[u])
            model.Add(vv <= 1 - a_var[u])
            all_port_H[u] = hv
            all_port_V[u] = vv
        elif in_U0 and not in_I1f:
            all_port_H[u] = a_var[u]
        elif in_U1 and not in_I0f:
            all_port_V[u] = b_var[u]
        elif in_U0 and in_I1f:
            # b_u = 1 fixed, a_u variable -> v_u = 1 - a_u!
            vv = model.NewBoolVar(f"v_{u}")
            model.Add(vv + a_var[u] == 1)
            all_port_V[u] = vv
        elif in_U1 and in_I0f:
            # a_u = 1 fixed, b_u variable -> h_u = 1 - b_u!
            hv = model.NewBoolVar(f"h_{u}")
            model.Add(hv + b_var[u] == 1)
            all_port_H[u] = hv

    # Port size lower bound: |H| >= target_b and |V| >= target_b
    model.Add(sum(all_port_H.values()) >= target_b)
    model.Add(sum(all_port_V.values()) >= target_b)

    # Zero-shadow constraint for ALL z in X_fix U UX:
    # z in X => NOT (exists h in N[z] AND exists v in N[z])!
    # For z in X_fix: x_z = 1 fixed -> inNH_z + inNV_z <= 1!
    # For z in UX:    x_z variable -> x_z + inNH_z + inNV_z <= 2!
    NH_fix_mask = set()
    for h in H_fix: NH_fix_mask.update(nbr_closed(h))
    NV_fix_mask = set()
    for v in V_fix: NV_fix_mask.update(nbr_closed(v))

    for z in sorted(X_fix | set(UX)):
        nbs = nbr_closed(z)
        h_nbs = [all_port_H[u] for u in nbs if u in all_port_H]
        v_nbs = [all_port_V[u] for u in nbs if u in all_port_V]
        if not h_nbs or not v_nbs:
            continue # can NEVER be in both N[H] and N[V]!
        h_fixed1 = (z in NH_fix_mask)
        v_fixed1 = (z in NV_fix_mask)
        if z in X_fix:
            if h_fixed1 and v_fixed1:
                print(f"  [PRE-UNSAT] fixed X vertex {z} hit by fixed H and fixed V!", flush=True)
                return None
            elif h_fixed1:
                for ve in v_nbs:
                    if not isinstance(ve, int): model.Add(ve == 0)
            elif v_fixed1:
                for he in h_nbs:
                    if not isinstance(he, int): model.Add(he == 0)
            else:
                ih = model.NewBoolVar(f"ih_{z}")
                iv = model.NewBoolVar(f"iv_{z}")
                for he in h_nbs: model.Add(ih >= he)
                for ve in v_nbs: model.Add(iv >= ve)
                model.Add(ih + iv <= 1)
        else:
            xz = x_var[z]
            if h_fixed1 and v_fixed1:
                model.Add(xz == 0)
            elif h_fixed1:
                iv = model.NewBoolVar(f"iv_{z}")
                for ve in v_nbs: model.Add(iv >= ve)
                model.Add(xz + iv <= 1)
            elif v_fixed1:
                ih = model.NewBoolVar(f"ih_{z}")
                for he in h_nbs: model.Add(ih >= he)
                model.Add(xz + ih <= 1)
            else:
                ih = model.NewBoolVar(f"ih_{z}")
                iv = model.NewBoolVar(f"iv_{z}")
                for he in h_nbs: model.Add(ih >= he)
                for ve in v_nbs: model.Add(iv >= ve)
                model.Add(xz + ih + iv <= 2)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    el = time.time() - t0
    sname = solver.StatusName(status)
    print(f"  -> STATUS={sname} in {el:.2f}s (branches={solver.NumBranches()})", flush=True)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        I0_sol = set(I0_fix) | {u for u, var in a_var.items() if solver.Value(var)}
        I1_sol = set(I1_fix) | {u for u, var in b_var.items() if solver.Value(var)}
        X_sol  = set(X_fix)  | {u for u, var in x_var.items() if solver.Value(var)}
        check_seed(I0_sol, I1_sol, X_sol, f"SOL_{label}")
        # Save witness!
        B_sol = sorted(I0_sol & I1_sol); H_sol = sorted(I0_sol - I1_sol); V_sol = sorted(I1_sol - I0_sol)
        NH = set(); NV = set()
        for h in H_sol: NH.update(nbr_closed(h))
        for v in V_sol: NV.update(nbr_closed(v))
        N_sol = sorted(X_sol - (NH | NV))
        A_sol = sorted((X_sol & NV) - NH)
        D_sol = sorted((X_sol & NH) - NV)
        fn = f"/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/JOINT_SOL_{label}.txt"
        with open(fn, "w") as f:
            f.write(f"# B={len(B_sol)} N={len(N_sol)} A={len(A_sol)} D={len(D_sol)} H={len(H_sol)} V={len(V_sol)}\n")
            for nm, arr in [("B",B_sol),("N",N_sol),("A",A_sol),("D",D_sol),("O",H_sol),("H",H_sol),("V",V_sol)]:
                f.write(nm + " " + " ".join(map(str, arr)) + "\n")
        print(f"  >>> SAVED JOINT SOLUTION TO {fn}!! <<<", flush=True)
        return (I0_sol, I1_sol, X_sol)
    return None

# Sweep increasing joint windows around sh=1 defect 16380 for b=9 (c=367)!
for k in (25, 40, 60, 80, 100):
    res = solve_joint_window(I0_seed, I1_seed, X0, sh_pts, k, target_b=9, target_sz=(367,367,367), time_limit=25.0, label=f"b9_k{k}")
    if res is not None:
        break

# Sweep joint windows around baseR5 for unjammed (366, 366, 367) with b>=14!
for k in (35, 55, 80, 105):
    res = solve_joint_window(I0_base, I1_base, X0, [16380, 13024], k, target_b=14, target_sz=(366,366,367), time_limit=25.0, label=f"unjam366_b14_k{k}")
    if res is not None:
        break

# Also try unjammed (365, 365, 367) with b>=18!
for k in (45, 70, 95):
    res = solve_joint_window(I0_base, I1_base, X0, [16380, 13024], k, target_b=18, target_sz=(365,365,367), time_limit=25.0, label=f"unjam365_b18_k{k}")
    if res is not None:
        break
