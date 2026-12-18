#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-2b:
Exact C_5-Catalytic Tower Substitutions & Wave26 Relaxation:
  1. Exact 19-bucket Sep19 -> C_5 CP-SAT on s15_p0 (Pow15to19Lower.lean)
     paired against C_5 x C_7^{1..4} (checking d=16..19 records).
  2. Exact 343-block Sep7^3 -> C_5 CP-SAT on (R40_w26, R75_w26, R55_w26)
     directly relaxing Wave26Lower's S3b (Sep7^3 -> Sep7) to a 5-letter C_5
     realisation (iterated Frank-Wolfe / tangent CP-SAT + asymmetric (U,V)).
  3. Exact 49-block Sep7^2 -> C_5 CP-SAT on (R10A,R10A), (R15_Ahet,R15_Ahet),
     (R20_p,R20_p), (R30_p,R30_p), (R40_w26,R55_w26), (R40_w26,R75_w26), (R55_w26,R75_w26).
  4. Exact alpha_w((C_5^c)^q) for q = 2, 3, 4 on baseR5, R40_w26, R55_w26, R75_w26, R170_w26.
"""
import json, math, os, time
from itertools import product
from ortools.sat.python import cp_model

# Letter = [B, N, A, D, O, H, V] = 0..6
LETTERS = ['B', 'N', 'A', 'D', 'O', 'H', 'V']
SEP7_PAIRS = {
    (0,4),(0,5),(0,6),
    (1,2),(1,3),(1,4),(1,5),(1,6),
    (2,3),(2,5),
    (3,6),
}
SEP7 = [[False]*7 for _ in range(7)]
for a, b in SEP7_PAIRS:
    SEP7[a][b] = SEP7[b][a] = True

# Exact weights from ShannonC7/{TandonLower,Wave26Lower}.lean
W_BASE5  = [359, 322, 19, 26, 8, 8, 8]
W_R10A   = [129601, 105709, 16744, 12236, 5152, 5152, 5152]
W_R15    = [46990439, 35303606, 8180458, 5948463, 2504616, 2504616, 2504616]
W_R20    = [17094983041, 12014233081, 3539982992, 2586910648, 1089225536, 1089225536, 1089225536]
W_R30    = [2278627390226881, 1447569942446629, 575374380809592, 420465893668548, 177038271018336, 177038271018336, 177038271018336]
W_R40    = [305564702669106036481, 173163274405857354631, 90485703077848268788, 66124167633812196422, 26172418934562312832, 26172418934562312832, 26172418934562312832]
W_R45    = [112053245962319675251559, 65190453891361524531442, 32118332592231607634874, 23471089202015405579331, 9882563874532802349192, 9882563874532802349192, 9882563874532802349192]
W_R55    = [15095006132130513456436466279, 7756416602590035449322890546, 3621363284625776170915774755, 4960316593082396501799764986, 1380537163061282577916726312, 1380537163061282577916726312, 1380537163061282577916726312]
W_R75    = [275393380062379167515397396275745368759, 134268205017348437979723829051990313366, 68260236504875820949185434962533571071, 94373154584569393168771671947248531226, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344]
W_R170   = [1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473,
            318731932543456034936053075258510337065917412290364705017392671847041774715142750281308,
            657418583407783571910633204287150048714526123696596664302592029838505369616188140575545,
            650524887809819680029679216443283897764977084799933891001791289486854373167784364657996,
            0,
            94538693264576410133347222530304199118697746780232463834336925967329445337509533560544,
            94538693264576410133347222530304199118697746780232463834336925967329445337509533560544]
M340_W26 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441
W26_RATE = M340_W26 ** (1.0 / 340.0)

# Exact 19-bucket s15_p0 from Pow15to19Lower.lean
S15_CARDS = [
    46990439, 939231, 939231, 939231, 939231, 626154, 626154,
    35275258, 2517064, 629266, 943899, 4404862, 4090229, 629266, 943899, 0,
    939231, 939231, 626154
]
S15_SEP_RAW = {
    0: [1,2,3,4,5,6,16,17,18],
    1: [0,3,4,5,6,7,8,9,10,11,14,15,17,18],
    2: [0,4,5,6,7,8,9,10,11,12,13,17,18],
    3: [0,1,5,6,7,8,9,11,12,13,14,15,16,18],
    4: [0,1,2,5,6,7,8,9,10,12,13,14,15,16,18],
    5: [0,1,2,3,4,7,9,10,11,12,14,15,16,17],
    6: [0,1,2,3,4,7,8,10,11,12,13,14,16,17],
    7: [1,2,3,4,5,6,8,9,10,11,12,13,14,15,16,17,18],
    8: [1,2,3,4,6,7,9,10,11,12,13,14,15,16,17,18],
    9: [1,2,3,4,5,7,8,10,11,12,13,14,15,16,17],
    10:[1,2,4,5,6,7,8,9,11,12,13,14,15,16,17,18],
    11:[1,2,3,5,6,7,8,9,10,12,13,14,15,16,18],
    12:[2,3,4,5,6,7,8,9,10,11,13,14,15,17,18],
    13:[2,3,4,6,7,8,9,10,11,12,14,15,17,18],
    14:[1,3,4,5,6,7,8,9,10,11,12,13,15,16,17,18],
    15:[1,3,4,5,7,8,9,10,11,12,13,14,16,17],
    16:[0,3,4,5,6,7,8,9,10,11,14,15,17,18],
    17:[0,1,2,5,6,7,8,9,10,12,13,14,15,16,18],
    18:[0,1,2,3,4,7,8,10,11,12,13,14,16,17],
}
S15_SEP = [[False]*19 for _ in range(19)]
for i, js in S15_SEP_RAW.items():
    for j in js:
        S15_SEP[i][j] = True
for i in range(19):
    assert not S15_SEP[i][i]
    for j in range(19):
        assert S15_SEP[i][j] == S15_SEP[j][i], f"asym {i},{j}"

def rate_of(val, d):
    return math.exp(math.log(val) / d)

def solve_sep19_to_c5(target_v_counts, name):
    """Exact CP-SAT maximizing sum_h |U_h| * v_{2h mod 5} over all C_5 embeddings of 19-bucket s15_p0."""
    # U_h is a subset of Fin 19; two elements i,j in U_h must have S15_SEP[i][j] (pairwise separated => union is indep)
    # and for h' = (h+1)%5, every i in U_h and j in U_{h'} must have S15_SEP[i][j] (incl. i != j since S15_SEP[i][i]=False).
    # Note: for i in U_h, j in U_{h+1}, since S15_SEP[i][i]=False, U_h and U_{h+1} are automatically disjoint.
    m = cp_model.CpModel()
    x = [[m.NewBoolVar(f"x_{h}_{i}") for i in range(19)] for h in range(5)]
    for h in range(5):
        for i in range(19):
            for j in range(i+1, 19):
                if not S15_SEP[i][j]:
                    m.Add(x[h][i] + x[h][j] <= 1)
        h2 = (h + 1) % 5
        for i in range(19):
            for j in range(19):
                if not S15_SEP[i][j]:
                    m.Add(x[h][i] + x[h2][j] <= 1)
    # Objective: sum_h v_{2h mod 5} * sum_i S15_CARDS[i] * x[h][i]
    obj = []
    for h in range(5):
        mult = target_v_counts[(2 * h) % 5]
        for i in range(19):
            if S15_CARDS[i] > 0 and mult > 0:
                obj.append(mult * S15_CARDS[i] * x[h][i])
    m.Maximize(sum(obj))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    solver.parameters.max_time_in_seconds = 30.0
    st = solver.Solve(m)
    fibers = [[i for i in range(19) if solver.Value(x[h][i])] for h in range(5)]
    u_counts = [sum(S15_CARDS[i] for i in fibers[h]) for h in range(5)]
    val = sum(u_counts[h] * target_v_counts[(2*h)%5] for h in range(5))
    return {
        "name": name,
        "status": solver.StatusName(st),
        "val": val,
        "u_counts": u_counts,
        "fibers": fibers,
        "target_v_counts": target_v_counts,
    }

def solve_c5_code_power(w5, q, d_base, name, time_lim=30.0):
    """Exact CP-SAT for alpha_w((C_5^c)^q). In C_5^c, u~v (adj = conflict) iff |u-v| in {0,2,3} mod 5.
    So two q-tuples x,y are SEPARATED (non-conflicting) iff exists idx with (x[idx]-y[idx])%5 in {1,4}."""
    tuples = list(product(range(5), repeat=q))
    N = len(tuples)
    # Scale weights to 64-bit ints (preserving ~14 significant digits)
    max_w = max(w5)
    scale_f = [w / max_w for w in w5]
    SCALE = 10**12
    w_scaled = []
    w_exact = []
    for t in tuples:
        p_ex = 1
        p_fl = 1.0
        for c in t:
            p_ex *= w5[c]
            p_fl *= scale_f[c]
        w_exact.append(p_ex)
        w_scaled.append(int(round(p_fl * SCALE)))

    # Conflict graph: adj iff NOT exists i with (t1[i]-t2[i])%5 in (1,4)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"t_{i}") for i in range(N)]
    edges = 0
    for i in range(N):
        ti = tuples[i]
        for j in range(i+1, N):
            tj = tuples[j]
            sep = False
            for k in range(q):
                diff = (ti[k] - tj[k]) % 5
                if diff == 1 or diff == 4:
                    sep = True
                    break
            if not sep:
                m.Add(x[i] + x[j] <= 1)
                edges += 1
    m.Maximize(sum(w_scaled[i] * x[i] for i in range(N)))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_lim
    st = solver.Solve(m)
    chosen = [tuples[i] for i in range(N) if solver.Value(x[i])]
    val_exact = sum(w_exact[i] for i in range(N) if solver.Value(x[i]))
    # Exact verification
    for a in range(len(chosen)):
        for b in range(a+1, len(chosen)):
            assert any(((chosen[a][k] - chosen[b][k]) % 5) in (1, 4) for k in range(q))
    r = rate_of(val_exact, q * d_base)
    return {
        "name": name, "q": q, "d_total": q * d_base,
        "status": solver.StatusName(st), "n_words": len(chosen),
        "rate": round(r, 12), "vs_w26": round(r - W26_RATE, 12),
        "val_digits": len(str(val_exact)),
        "val_head": str(val_exact)[:24],
    }

def solve_sep7_prod_to_c5(weights_list, d_list, name, init_s3b=False, time_lim=45.0):
    """Exact CP-SAT / iterated Frank-Wolfe for Sep7^q -> C_5 on product blocks (q=2: 49 blocks, q=3: 343 blocks).
    A block is a q-tuple t in {0..6}^q. Two blocks t1, t2 are SEPARATED iff exists idx with SEP7[t1[idx]][t2[idx]].
    A C_5 realisation assigns U_0..U_4 subset of blocks such that:
      - each U_h is pairwise separated (incl. no duplicates)
      - for h'=(h+1)%5, every block in U_h is separated from every block in U_{h'}.
    We maximize Q_0(U) = |U_0|^2 + (|U_1|+|U_4|)(|U_2|+|U_3|) via exact Frank-Wolfe tangent CP-SAT
    + also asymmetric bilinear 2-factor alternating maximization (U, V) maximizing sum_h |U_h|*|V_{2h}|!"""
    q = len(weights_list)
    d_sum = sum(d_list)
    blocks = list(product(range(7), repeat=q))
    # Prune zero-weight blocks
    active = []
    w_exact = []
    for t in blocks:
        p = 1
        for k in range(q):
            p *= weights_list[k][t[k]]
        if p > 0:
            active.append(t)
            w_exact.append(p)
    N = len(active)
    max_w = max(w_exact)
    SCALE = 10**11
    w_sc = [int(round((w / max_w) * SCALE)) for w in w_exact]

    # Precompute non-separated pairs (conflict edges among blocks)
    conf_pairs = []
    for i in range(N):
        ti = active[i]
        for j in range(i+1, N):
            tj = active[j]
            if not any(SEP7[ti[k]][tj[k]] for k in range(q)):
                conf_pairs.append((i, j))

    def solve_linear_c5(fiber_mults, time_s=20.0, hint=None):
        """Maximize sum_h fiber_mults[h] * sum_{i in U_h} w_exact[i]"""
        m = cp_model.CpModel()
        x = [[m.NewBoolVar(f"x_{h}_{i}") for i in range(N)] for h in range(5)]
        # Same-fiber conflicts
        for h in range(5):
            for i, j in conf_pairs:
                m.Add(x[h][i] + x[h][j] <= 1)
        # Adjacent-fiber conflicts (i == j always conflicts since SEP7[t][t] = False)
        for h in range(5):
            h2 = (h + 1) % 5
            for i in range(N):
                m.Add(x[h][i] + x[h2][i] <= 1)
            for i, j in conf_pairs:
                m.Add(x[h][i] + x[h2][j] <= 1)
                m.Add(x[h][j] + x[h2][i] <= 1)
        # Scale objective safely to int64
        max_fm = max(fiber_mults)
        f_sc = [int(round((fm / max_fm) * 10**6)) for fm in fiber_mults]
        obj = []
        for h in range(5):
            if f_sc[h] > 0:
                for i in range(N):
                    c = (f_sc[h] * w_sc[i]) // 10**5
                    if c > 0:
                        obj.append(c * x[h][i])
        m.Maximize(sum(obj))
        if hint is not None:
            for h in range(5):
                hset = set(hint[h])
                for i in range(N):
                    m.AddHint(x[h][i], 1 if i in hset else 0)
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 16
        solver.parameters.max_time_in_seconds = time_s
        st = solver.Solve(m)
        sol = [[i for i in range(N) if solver.Value(x[h][i])] for h in range(5)]
        # Verify exact independence & separation!
        for h in range(5):
            for a_idx in range(len(sol[h])):
                for b_idx in range(a_idx+1, len(sol[h])):
                    ta, tb = active[sol[h][a_idx]], active[sol[h][b_idx]]
                    assert any(SEP7[ta[k]][tb[k]] for k in range(q))
            h2 = (h + 1) % 5
            for a in sol[h]:
                for b in sol[h2]:
                    ta, tb = active[a], active[b]
                    assert any(SEP7[ta[k]][tb[k]] for k in range(q))
        u_ex = [sum(w_exact[i] for i in sol[h]) for h in range(5)]
        return solver.StatusName(st), sol, u_ex

    # Tangent weights around standard S3b/S2a operating point:
    # Q_0(u) = u_0^2 + (u_1+u_4)(u_2+u_3)
    # Gradient at (B, H, N+D, A, V) is proportional to (2B, N+A+D, H+V, H+V, N+A+D).
    # For R170_w26: B=15.67, N+A+D=16.27, H=V=0.945 => (31.34, 16.27, 1.89, 1.89, 16.27)
    # Test multiple tangent rays + alternating bilinear (U, V) co-optimization!
    rays = [
        (2.0, 1.038, 0.121, 0.121, 1.038),   # exact R170_w26 Q_0 gradient
        (2.0, 1.000, 0.100, 0.100, 1.000),
        (2.0, 1.000, 0.150, 0.150, 1.000),
        (2.0, 1.000, 0.200, 0.200, 1.000),
        (2.0, 1.000, 0.080, 0.080, 1.000),
        (2.0, 1.000, 0.045, 0.045, 1.000),
        (1.0, 0.900, 0.120, 0.120, 0.100),   # asymmetric fiber test
        (1.0, 1.000, 1.000, 1.000, 1.000),   # max total size
    ]
    best_Q = 0
    best_rate = 0.0
    best_u = None
    best_sol = None
    best_info = ""
    candidates = []

    for r_idx, ray in enumerate(rays):
        st, sol, u_ex = solve_linear_c5(ray, time_s=time_lim)
        # Compute best Q_k(u) over k in 0..4
        Qs = [u_ex[k]**2 + (u_ex[(k-1)%5]+u_ex[(k+1)%5])*(u_ex[(k-2)%5]+u_ex[(k+2)%5]) for k in range(5)]
        qmax = max(Qs)
        rmax = rate_of(qmax, 2 * d_sum)
        candidates.append((qmax, rmax, st, ray, u_ex, sol))
        print(f"  [{name}] ray {r_idx} {ray}: st={st} rate={rmax:.12f} (vs W26: {rmax-W26_RATE:+.12f})", flush=True)
        if qmax > best_Q:
            best_Q, best_rate, best_u, best_sol = qmax, rmax, u_ex, sol
            best_info = f"self_ray_{r_idx}"

    # Now run alternating bilinear optimization (U, V) starting from the best U!
    # V maximizes sum_h u_{2h} * v_h = (u_0, u_2, u_4, u_1, u_3) . (v_0, v_1, v_2, v_3, v_4)
    # Wait: sum_h u_h * v_{2h mod 5} = u_0 v_0 + u_1 v_2 + u_2 v_4 + u_3 v_1 + u_4 v_3
    # So v weights are [u_0, u_3, u_1, u_4, u_2] (and u weights given v are [v_0, v_2, v_4, v_1, v_3])!
    # Also test all 5 shifts + reflections of U as target!
    U_cur = best_u
    U_sol = best_sol
    for it in range(4):
        # Given U_cur, solve best V for sum_h U_cur[h] * V[2h mod 5]
        # Note: in C_5, standard lift pairs U_h with V_{2h mod 5}, OR U_h with V_{(-2h) mod 5}, etc.
        v_mults = [U_cur[0], U_cur[3], U_cur[1], U_cur[4], U_cur[2]]
        st_v, V_sol, V_cur = solve_linear_c5(v_mults, time_s=time_lim)
        val_uv = sum(U_cur[h] * V_cur[(2*h)%5] for h in range(5))
        r_uv = rate_of(val_uv, 2 * d_sum)
        print(f"  [{name}] alt-UV iter {it} (V step): st={st_v} rate={r_uv:.12f} (vs W26: {r_uv-W26_RATE:+.12f})", flush=True)
        if val_uv > best_Q:
            best_Q, best_rate, best_info = val_uv, r_uv, f"altUV_V_{it}"
        # Also self-Q of V
        Qv = max(V_cur[k]**2 + (V_cur[(k-1)%5]+V_cur[(k+1)%5])*(V_cur[(k-2)%5]+V_cur[(k+2)%5]) for k in range(5))
        rv = rate_of(Qv, 2 * d_sum)
        if Qv > best_Q:
            best_Q, best_rate, best_u, best_sol, best_info = Qv, rv, V_cur, V_sol, f"altUV_Vself_{it}"
        # Now solve best U given V_cur
        u_mults = [V_cur[0], V_cur[2], V_cur[4], V_cur[1], V_cur[3]]
        st_u, U_sol2, U_cur2 = solve_linear_c5(u_mults, time_s=time_lim)
        val_uv2 = sum(U_cur2[h] * V_cur[(2*h)%5] for h in range(5))
        r_uv2 = rate_of(val_uv2, 2 * d_sum)
        print(f"  [{name}] alt-UV iter {it} (U step): st={st_u} rate={r_uv2:.12f} (vs W26: {r_uv2-W26_RATE:+.12f})", flush=True)
        if val_uv2 > best_Q:
            best_Q, best_rate, best_info = val_uv2, r_uv2, f"altUV_U_{it}"
        if U_cur2 == U_cur:
            break
        U_cur, U_sol = U_cur2, U_sol2

    # Check exact gradient iteration on Q_0 directly: grad Q_0(U) = [2*U_0, U_2+U_3, U_1+U_4, U_1+U_4, U_2+U_3]
    U_cur = best_u
    for it in range(3):
        g_mults = [2*U_cur[0], U_cur[2]+U_cur[3], U_cur[1]+U_cur[4], U_cur[1]+U_cur[4], U_cur[2]+U_cur[3]]
        st_g, sol_g, u_g = solve_linear_c5(g_mults, time_s=time_lim)
        Qg = max(u_g[k]**2 + (u_g[(k-1)%5]+u_g[(k+1)%5])*(u_g[(k-2)%5]+u_g[(k+2)%5]) for k in range(5))
        rg = rate_of(Qg, 2 * d_sum)
        print(f"  [{name}] FW-Q0 iter {it}: st={st_g} rate={rg:.12f} (vs W26: {rg-W26_RATE:+.12f})", flush=True)
        if Qg > best_Q:
            best_Q, best_rate, best_u, best_sol, best_info = Qg, rg, u_g, sol_g, f"FW_{it}"
        if u_g == U_cur:
            break
        U_cur = u_g

    return {
        "name": name, "d_pair": 2 * d_sum, "n_active_blocks": N, "n_conf_pairs": len(conf_pairs),
        "best_rate": round(best_rate, 12), "vs_w26": round(best_rate - W26_RATE, 12),
        "best_info": best_info, "best_Q_head": str(best_Q)[:28], "best_Q_digits": len(str(best_Q)),
        "best_u_str": [str(v) for v in best_u],
        "best_sol_lens": [len(s) for s in best_sol],
        "best_sol_blocks": [[list(active[i]) for i in s] for s in best_sol] if best_rate > W26_RATE else None,
    }

def main():
    t0 = time.time()
    out = {"w26_rate": round(W26_RATE, 12), "sep19_c5": [], "c5_codes": [], "sep7_to_c5": []}

    print("=== PART 1: Exact 19-bucket s15_p0 -> C_5 CP-SAT (d=16..19) ===", flush=True)
    # Test against optimal C_5 x C_7^{1..4} profiles:
    # d=1: C_5 x C_7 = 7: [2,1,2,1,1] (3+0? wait: [3,0,2,1,1] or [2,1,2,1,1])
    # d=2: C_5 x C_7^2: [8,2,5,5,2] (b=2, d23=0)
    # d=3: C_5 x C_7^3: [28,5,10,22,5] (Wedge A 12143) and [27,6,15,16,6]
    # d=4: C_5 x C_7^4: [101,7,60,46,7] (Wedge A 39676)
    # d=5: baseR5: [359,8,341,26,8]
    for nm, vc, prev in [
        ("s15_x_d1_[2,1,2,1,1]", [2,1,2,1,1], 150928469),
        ("s15_x_d2_[8,2,5,5,2]", [8,2,5,5,2], 499837158),
        ("s15_x_d3_[28,5,10,22,5]", [28,5,10,22,5], 1638223423),
        ("s15_x_d3_[27,6,15,16,6]", [27,6,15,16,6], 1638223423),
        ("s15_x_d4_[101,7,60,46,7]", [101,7,60,46,7], 5352795852),
        ("s15_x_baseR5_[359,8,341,26,8]", [359,8,341,26,8], 18184849857),
    ]:
        res = solve_sep19_to_c5(vc, nm)
        res["prev_main_lean"] = prev
        res["gain"] = res["val"] - prev
        out["sep19_c5"].append(res)
        print(f"  {nm}: val={res['val']:,} (prev={prev:,}, gain={res['gain']:+,}) fibers={res['fibers']}", flush=True)

    print("\n=== PART 2: Exact alpha_w((C_5^c)^q) for q=2,3,4 on R170_w26, R75, R55, R40, baseR5 ===", flush=True)
    for nm, w7, d_b in [
        ("baseR5", W_BASE5, 5),
        ("R40_w26", W_R40, 40),
        ("R55_w26", W_R55, 55),
        ("R75_w26", W_R75, 75),
        ("R170_w26", W_R170, 170),
    ]:
        # Standard C_5 projection of Sep7: (B, H, N+D, A, V)
        w5 = [w7[0], w7[5], w7[1]+w7[3], w7[2], w7[6]]
        for q in [2, 3, 4]:
            r = solve_c5_code_power(w5, q, d_b, f"{nm}_C5_q{q}", time_lim=20.0)
            out["c5_codes"].append(r)
            print(f"  {r['name']} (d={r['d_total']}): st={r['status']} words={r['n_words']} rate={r['rate']:.12f} (vs W26: {r['vs_w26']:+.12f})", flush=True)

    print("\n=== PART 3: Exact Sep7^2 -> C_5 (49 blocks) & Sep7^3 -> C_5 (343 blocks, Wave26 S3b relaxation!) ===", flush=True)
    for nm, wl, dl, tl in [
        ("R10A_x_R10A_to_C5", [W_R10A, W_R10A], [10, 10], 15.0),
        ("R15_x_R15_to_C5", [W_R15, W_R15], [15, 15], 15.0),
        ("R20_x_R20_to_C5", [W_R20, W_R20], [20, 20], 15.0),
        ("R40_x_R75_to_C5", [W_R40, W_R75], [40, 75], 15.0),
        ("R40_x_R55_to_C5", [W_R40, W_R55], [40, 55], 15.0),
        ("R55_x_R75_to_C5", [W_R55, W_R75], [55, 75], 15.0),
        ("R40_R75_R55_to_C5_RELAX_S3B", [W_R40, W_R75, W_R55], [40, 75, 55], 30.0),
    ]:
        res = solve_sep7_prod_to_c5(wl, dl, nm, time_lim=tl)
        out["sep7_to_c5"].append(res)
        print(f"==> {nm} BEST: rate={res['best_rate']:.12f} (vs W26: {res['vs_w26']:+.12f}) via {res['best_info']}", flush=True)

    out["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b22_tower_subst.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['elapsed_sec']}s -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
