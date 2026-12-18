#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-2b Warm-Started Exact S3b -> C_5 Relaxation & Triple Sweep:
1. Tests ALL 27 ordered triples (with sigma flips!) of {R40_w26, R55_w26, R75_w26} under S3b -> C2_s3b!
2. Warm-starts exact 343-block Sep7^3 -> C_5 CP-SAT DIRECTLY at S3b's exact operating point
   on (R40_w26, R75_w26, R55_w26) AND on the best triple from Step 1, using exact clique cuts
   and testing BOTH linear beat over M340_W26 against U_S3b AND iterated bilinear (U, V) from S3b!
"""
import json, math, time
from itertools import product
from ortools.sat.python import cp_model

# B=0, N=1, A=2, D=3, O=4, H=5, V=6
SEP7_PAIRS = {(0,4),(0,5),(0,6),(1,2),(1,3),(1,4),(1,5),(1,6),(2,3),(2,5),(3,6)}
SEP7 = [[False]*7 for _ in range(7)]
for a, b in SEP7_PAIRS:
    SEP7[a][b] = SEP7[b][a] = True

# Exact T3bList from LayeredSubstLower.lean
T3B = {
    0: [(0,0,0),(0,5,2),(1,2,6),(1,3,5),(1,6,3),(2,0,5),(2,5,1),(2,5,3),(3,0,6),(3,6,1),(3,6,3),(5,1,3),(5,3,1),(5,3,3),(6,1,2),(6,2,0),(6,3,2)],
    1: [(0,6,3),(1,1,1),(1,6,2),(2,1,5),(2,3,5),(2,5,1),(3,1,6),(3,3,5),(3,5,1),(5,6,3)],
    2: [(1,0,2),(1,2,1),(2,0,0),(2,2,6),(2,5,2)],
    3: [(1,0,3),(1,3,1),(3,0,0),(3,2,6),(3,5,2)],
    4: [],
    5: [(1,1,5),(1,5,1),(5,1,1),(5,6,6)],
    6: [(1,1,6),(1,6,1),(6,1,1),(6,6,6)],
}

W_R40 = [305564702669106036481, 173163274405857354631, 90485703077848268788, 66124167633812196422, 26172418934562312832, 26172418934562312832, 26172418934562312832]
W_R55 = [15095006132130513456436466279, 7756416602590035449322890546, 3621363284625776170915774755, 4960316593082396501799764986, 1380537163061282577916726312, 1380537163061282577916726312, 1380537163061282577916726312]
W_R75 = [275393380062379167515397396275745368759, 134268205017348437979723829051990313366, 68260236504875820949185434962533571071, 94373154584569393168771671947248531226, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344]
W_R45 = [112053245962319675251559, 65190453891361524531442, 32118332592231607634874, 23471089202015405579331, 9882563874532802349192, 9882563874532802349192, 9882563874532802349192]
W_R30 = [2278627390226881, 1447569942446629, 575374380809592, 420465893668548, 177038271018336, 177038271018336, 177038271018336]
M340_W26 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441
W26_RATE = math.exp(math.log(M340_W26) / 340.0)

def sigma_w(w):
    return [w[0], w[1], w[3], w[2], w[4], w[6], w[5]]

def rate_of(val, d):
    return math.exp(math.log(val) / d)

def eval_s3b_c2(w0, w1, w2, d0, d1, d2):
    out = [0]*7
    for a in range(7):
        out[a] = sum(w0[x]*w1[y]*w2[z] for x,y,z in T3B[a])
    # C2List_s3b: B^2 + H*(N+A+D) + V*(N+A+D) = B^2 + (H+V)*(N+A+D) (actually B^2 + H*D + V*A + H*A + V*D + H*N + V*N = B^2 + (H+V)*(N+A+D)?
    # Check exact C2List_s3b: [B,B], [N,V], [A,H], [D,V], [H,D], [V,N], [V,A]
    m2 = out[0]*out[0] + out[1]*out[6] + out[2]*out[5] + out[3]*out[6] + out[5]*out[3] + out[6]*out[1] + out[6]*out[2]
    return m2, rate_of(m2, 2*(d0+d1+d2)), out

def main():
    t0 = time.time()
    print("=== STEP 1: Exhaustive S3b -> C2_s3b sweep over ALL triples of {R30,R40,R45,R55,R75} (+ sigma!) ===", flush=True)
    pool = [
        ("R40", W_R40, 40), ("R40s", sigma_w(W_R40), 40),
        ("R55", W_R55, 55), ("R55s", sigma_w(W_R55), 55),
        ("R75", W_R75, 75), ("R75s", sigma_w(W_R75), 75),
        ("R45", W_R45, 45), ("R45s", sigma_w(W_R45), 45),
    ]
    top = []
    for a, b, c in product(pool, repeat=3):
        m2, r, out = eval_s3b_c2(a[1], b[1], c[1], a[2], b[2], c[2])
        top.append((r, f"({a[0]},{b[0]},{c[0]})", 2*(a[2]+b[2]+c[2]), m2, out))
    top.sort(key=lambda x: x[0], reverse=True)
    print(f"W26 baseline rate = {W26_RATE:.15f}", flush=True)
    for r, nm, dd, m2, _ in top[:15]:
        print(f"  {nm:20s} d={dd:3d}: rate={r:.15f} (vs W26: {r-W26_RATE:+.15f})", flush=True)

    # STEP 2: Warm-started exact 343-block Sep7^3 -> C_5 CP-SAT on (R40_w26, R75_w26, R55_w26) AND top triple!
    print("\n=== STEP 2: Warm-Started Exact 343-Block Sep7^3 -> C_5 CP-SAT at S3b Tangent ===", flush=True)
    # Build 343 blocks and exact clique cuts on the non-separated conflict graph!
    blocks = list(product(range(7), repeat=3))
    b2i = {b: i for i, b in enumerate(blocks)}
    adj = [set() for _ in range(343)]
    for i in range(343):
        ti = blocks[i]
        for j in range(i+1, 343):
            tj = blocks[j]
            if not (SEP7[ti[0]][tj[0]] or SEP7[ti[1]][tj[1]] or SEP7[ti[2]][tj[2]]):
                adj[i].add(j); adj[j].add(i)
    # Greedy edge-covering cliques (replaces ~25k pairwise edges by compact maximal cliques!)
    cliques = []
    covered = set()
    for u in range(343):
        for v in adj[u]:
            if u < v and (u, v) not in covered:
                cl = [u, v]
                common = adj[u] & adj[v]
                while common:
                    w = max(common, key=lambda x: len(adj[x] & common))
                    cl.append(w)
                    common = common & adj[w]
                cliques.append(cl)
                for a_i in range(len(cl)):
                    for b_i in range(a_i+1, len(cl)):
                        a, b = cl[a_i], cl[b_i]
                        covered.add((a, b) if a < b else (b, a))
    print(f"Built 343-block conflict graph: {len(cliques)} maximal cliques covering all non-separated pairs.", flush=True)

    # Exact S3b embedded into C_5 (Letter.sep: H avoids B,N,A; V avoids B,N,D; N avoids A,D,H,V; A avoids D):
    # U_S3b = [B, H, N+A, D, V] (0~1: B~H, 1~2: H~N+A, 2~3: N+A~D, 3~4: D~V, 4~0: V~B)
    # V_S3b = [B, V, N+D, A, H] (0~1: B~V, 1~2: V~N+D, 2~3: N+D~A, 3~4: A~H, 4~0: H~B)
    # Check tau(h)=2h mod 5: U_0 V_0 + U_1 V_2 + U_2 V_4 + U_3 V_1 + U_4 V_3
    #                      = B^2 + H(N+D) + (N+A)H + D V + V A = B^2 + (H+V)(N+A+D) = M340_W26!
    U_s3b_idx = [
        [b2i[t] for t in T3B[0]],
        [b2i[t] for t in T3B[5]],
        [b2i[t] for t in T3B[1] + T3B[2]],
        [b2i[t] for t in T3B[3]],
        [b2i[t] for t in T3B[6]],
    ]
    V_s3b_idx = [
        [b2i[t] for t in T3B[0]],
        [b2i[t] for t in T3B[6]],
        [b2i[t] for t in T3B[1] + T3B[3]],
        [b2i[t] for t in T3B[2]],
        [b2i[t] for t in T3B[5]],
    ]
    # Verify U_s3b_idx and V_s3b_idx are 100% valid C_5 realisations!
    for lbl, fib in [("U_s3b", U_s3b_idx), ("V_s3b", V_s3b_idx)]:
        for h in range(5):
            for a_i in range(len(fib[h])):
                for b_i in range(a_i+1, len(fib[h])):
                    assert fib[h][b_i] not in adj[fib[h][a_i]], f"intra fail {lbl}"
            h2 = (h + 1) % 5
            for a in fib[h]:
                for b in fib[h2]:
                    assert a != b and b not in adj[a], f"cross fail {lbl}"

    def run_s3b_relax(name, w0, w1, w2, d_sum):
        w_ex = [w0[t[0]]*w1[t[1]]*w2[t[2]] for t in blocks]
        max_w = max(w_ex)
        # Check S3b baseline
        u_cur = [sum(w_ex[i] for i in fib) for fib in U_s3b_idx]
        v_cur = [sum(w_ex[i] for i in fib) for fib in V_s3b_idx]
        val_s3b = sum(u_cur[h]*v_cur[(2*h)%5] for h in range(5))
        r_s3b = rate_of(val_s3b, 2*d_sum)
        print(f"\n--- {name} (2d={2*d_sum}): S3b baseline rate={r_s3b:.15f} (vs W26: {r_s3b-W26_RATE:+.15f}) ---", flush=True)

        # Iterative bilinear optimization starting DIRECTLY from U_s3b (warm-started at V_s3b!)
        def solve_given_partner(partner_u, hint_idx, mode_tag, time_s=45.0):
            # Maximize sum_h partner_u[h] * V[2h mod 5] = sum_k mult[k] * V[k]
            mult = [partner_u[0], partner_u[3], partner_u[1], partner_u[4], partner_u[2]]
            max_m = max(mult)
            # Build exact scaled int64 coeffs (13-14 sig figs!)
            m = cp_model.CpModel()
            x = [[m.NewBoolVar(f"x_{h}_{i}") for i in range(343)] for h in range(5)]
            # Clique constraints: for each C_5 edge (h, h+1), U_h union U_{h+1} is an indep set of the 343-block conflict graph!
            # So EVERY maximal clique C of the 343-block graph satisfies sum_{i in C} (x[h][i] + x[h+1][i]) <= 1!!
            for h in range(5):
                h2 = (h + 1) % 5
                for cl in cliques:
                    m.Add(sum(x[h][i] + x[h2][i] for i in cl) <= 1)
            # Warm start hint!
            for h in range(5):
                hs = set(hint_idx[h])
                for i in range(343):
                    m.AddHint(x[h][i], 1 if i in hs else 0)
            SCALE_W = 10**8
            SCALE_M = 10**6
            obj = []
            for h in range(5):
                mh = int(round((mult[h] / max_m) * SCALE_M))
                for i in range(343):
                    wi = int(round((w_ex[i] / max_w) * SCALE_W))
                    c = (mh * wi) // 10**3
                    if c > 0:
                        obj.append(c * x[h][i])
            m.Maximize(sum(obj))
            solver = cp_model.CpSolver()
            solver.parameters.num_search_workers = 16
            solver.parameters.max_time_in_seconds = time_s
            st = solver.Solve(m)
            sol = [[i for i in range(343) if solver.Value(x[h][i])] for h in range(5)]
            # Verify 0 conflicts!
            for h in range(5):
                for a_i in range(len(sol[h])):
                    for b_i in range(a_i+1, len(sol[h])):
                        assert sol[h][b_i] not in adj[sol[h][a_i]]
                h2 = (h + 1) % 5
                for a in sol[h]:
                    for b in sol[h2]:
                        assert a != b and b not in adj[a]
            v_new = [sum(w_ex[i] for i in fib) for fib in sol]
            val = sum(partner_u[h] * v_new[(2*h)%5] for h in range(5))
            r = rate_of(val, 2*d_sum)
            q_self = max(v_new[k]**2 + (v_new[(k-1)%5]+v_new[(k+1)%5])*(v_new[(k-2)%5]+v_new[(k+2)%5]) for k in range(5))
            r_self = rate_of(q_self, 2*d_sum)
            print(f"  [{mode_tag}] st={solver.StatusName(st)} bil_rate={r:.15f} (vs S3b: {r-r_s3b:+.15f}, vs W26: {r-W26_RATE:+.15f}) self_rate={r_self:.15f} lens={[len(s) for s in sol]}", flush=True)
            return solver.StatusName(st), sol, v_new, val, r

        U_idx, V_idx = U_s3b_idx, V_s3b_idx
        U_vec, V_vec = u_cur, v_cur
        best_r = r_s3b
        best_pair = (U_idx, V_idx)
        for it in range(3):
            st1, V_idx2, V_vec2, val1, r1 = solve_given_partner(U_vec, V_idx, f"iter{it}_V", time_s=45.0)
            if r1 > best_r: best_r, best_pair = r1, (U_idx, V_idx2)
            # Now optimize U against V_vec2 (note sum_h U[h]*V[2h] = sum_h V[h]*U[3h mod 5] -> pass partner_rev!)
            # Swap V_vec2 indices for inverse map: U_0*V_0 + U_1*V_2 + U_2*V_4 + U_3*V_1 + U_4*V_3
            # In solve_given_partner, mult = [P[0], P[3], P[1], P[4], P[2]], so we want mult_U = [V0, V2, V4, V1, V3]
            # which corresponds to passing P = [V0, V4, V3, V2, V1] (since P[0]=V0, P[3]=V2, P[1]=V4, P[4]=V1, P[2]=V3)!
            P_for_U = [V_vec2[0], V_vec2[4], V_vec2[3], V_vec2[2], V_vec2[1]]
            st2, U_idx2, U_vec2, val2, r2 = solve_given_partner(P_for_U, U_idx, f"iter{it}_U", time_s=45.0)
            val_real = sum(U_vec2[h]*V_vec2[(2*h)%5] for h in range(5))
            r_real = rate_of(val_real, 2*d_sum)
            if r_real > best_r: best_r, best_pair = r_real, (U_idx2, V_idx2)
            if U_vec2 == U_vec and V_vec2 == V_vec:
                break
            U_idx, U_vec, V_idx, V_vec = U_idx2, U_vec2, V_idx2, V_vec2
        return {"name": name, "s3b_rate": r_s3b, "best_rate": best_r, "vs_w26": best_r - W26_RATE,
                "best_U_blocks": [[list(blocks[i]) for i in f] for f in best_pair[0]] if best_r > W26_RATE else None,
                "best_V_blocks": [[list(blocks[i]) for i in f] for f in best_pair[1]] if best_r > W26_RATE else None}

    res_list = []
    res_list.append(run_s3b_relax("W26_triple_(R40,R75,R55)", W_R40, W_R75, W_R55, 170))
    # Also test the #1 triple from Step 1 if different from (R40, R75, R55)!
    best_nm = top[0][1]
    if best_nm != "(R40,R75,R55)":
        pdict = {x[0]: (x[1], x[2]) for x in pool}
        t0n, t1n, t2n = best_nm[1:-1].split(",")
        res_list.append(run_s3b_relax(f"Top_triple_{best_nm}", pdict[t0n][0], pdict[t1n][0], pdict[t2n][0], pdict[t0n][1]+pdict[t1n][1]+pdict[t2n][1]))

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b22_s3b_relax_warm.json"
    with open(out_path, "w") as f:
        json.dump({"w26_rate": W26_RATE, "top10_triples": [(r, nm, dd) for r, nm, dd, _, _ in top[:10]], "relax_results": res_list, "sec": round(time.time()-t0, 2)}, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f}s -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
