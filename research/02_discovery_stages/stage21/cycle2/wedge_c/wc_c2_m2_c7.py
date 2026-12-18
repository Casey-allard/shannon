#!/usr/bin/env python3
"""Stage 21 Cycle 2 Wedge C (C2-2 primal kill-switch):
Compute exact M_2(G) = max { |S| : S subset V(G), alpha(G[S]) <= 2 }
for G = C_7, C_5^2, C_7^2, and C_7^3 via exact CP-SAT (with lazy/iterative independent-3-set cuts).

By Theorem C2-B3, min SR_F(C_7^d) <= 3 * chi_triangle(bar{C_7^d}) <= 3(1+d ln 7) * 7^d / M_2(C_7^d).
Trivial lower bound: M_2(C_7^d) >= 2 * omega(C_7^d) = 2 * 2^d (8 for d=2, 16 for d=3).
Vertex-transitive double-counting ceiling: M_2(C_7^d) <= floor(2 * 7^d / alpha(C_7^d)) (9 for d=2, 20 for d=3).
"""
import itertools, json, os, time
from ortools.sat.python import cp_model

HERE = os.path.dirname(os.path.abspath(__file__))


def build_cycle_pow(n, d):
    V = list(itertools.product(range(n), repeat=d))
    N = len(V)
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        vi = V[i]
        for j in range(i + 1, N):
            vj = V[j]
            if all((vi[k] - vj[k]) % n in (0, 1, n - 1) for k in range(d)):
                adj[i][j] = adj[j][i] = True
    return V, adj


def find_indep3_in_S(S, adj):
    """Return list of independent 3-sets inside S (up to a cap)."""
    out = []
    m = len(S)
    for a in range(m):
        u = S[a]
        for b in range(a + 1, m):
            v = S[b]
            if adj[u][v]:
                continue
            for c in range(b + 1, m):
                w = S[c]
                if not adj[u][w] and not adj[v][w]:
                    out.append((u, v, w))
                    if len(out) >= 2000:
                        return out
    return out


def exact_M2_direct(name, n, d, target_lb=None, max_time=120):
    t0 = time.time()
    V, adj = build_cycle_pow(n, d)
    N = len(V)
    # For N <= 49, enumerate ALL independent 3-sets containing 0 (WLOG 0 in S by vertex-transitivity!)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(N)]
    m.Add(x[0] == 1)  # vertex-transitivity
    if N <= 60:
        # Add ALL independent 3-sets!
        cnt = 0
        for i in range(N):
            for j in range(i + 1, N):
                if adj[i][j]:
                    continue
                for k in range(j + 1, N):
                    if not adj[i][k] and not adj[j][k]:
                        m.Add(x[i] + x[j] + x[k] <= 2)
                        cnt += 1
        print(f"{name}: N={N}, added all {cnt} indep-3 cuts", flush=True)
        # Also add clique bound on non-neighbors of 0:
        # Since 0 in S and alpha(S) <= 2, non-neighbors of 0 in S MUST form a clique!
        # Wait: that's ALREADY implied by x[0]=1 and x[0]+x[j]+x[k]<=2 -> x[j]+x[k]<=1 for non-adj j,k in non-nbrs(0)!
        if target_lb is not None:
            m.Add(sum(x) >= target_lb)
        else:
            m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_workers = 8
        s.parameters.max_time_in_seconds = max_time
        status = s.Solve(m)
        S = [i for i in range(N) if s.Value(x[i])] if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
        if S is not None:
            assert len(find_indep3_in_S(S, adj)) == 0
        dt = time.time() - t0
        print(f"{name}: status={s.StatusName(status)} val={len(S) if S else None} best_ub={s.BestObjectiveBound()} time={dt:.2f}s", flush=True)
        return s.StatusName(status), ([list(V[i]) for i in S] if S else None), dt
    else:
        # For N = 343 (C_7^3): exploit exact structural constraints!
        # 1. x[0] = 1 (VT).
        # 2. For any two non-adjacent j, k in non-neighbors of 0: x[j] + x[k] <= 1 (exact clique constraint on S \ N[0]!).
        #    Even better: non-neighbors of 0 in S form a clique of size <= 2^d = 8!
        #    And if some non-neighbor j is in S, every non-neighbor k of j in S must be adjacent to all other non-neighbors of j!
        # 3. Also by 2-slab / independent set cuts: any maximum IS I of C_7^3 has sum_{v in I} x[v] <= 2!
        # Let's use iterative lazy indep-3 cutting planes + initial exact clique constraint on non-nbrs(0)!
        non0 = [i for i in range(1, N) if not adj[0][i]]
        # In non0, S cap non0 is a clique in C_7^3! Add all non-edge pairs in non0? Wait: |non0|=316, ~45k non-edges!
        # Even better: cover C_7^3 by cliques? No, 45k pairwise constraints x[j]+x[k]<=1 is TINY for CP-SAT!
        # Wait: even better, for each u in non0, x[u] = 1 implies x[v] = 0 for all v in non0 not adjacent to u.
        # Add clique-cover cuts: every 2-independent set of non0 has sum <= 1; actually let's add ALL non-edge pairs in non0!
        # Also, for EVERY vertex u in N[0] (26 vertices!), add all non-adjacent pairs in N(0) that are BOTH non-adj to u?
        # Wait: {u, v, w} with u, v, w in N[0] is only C(26,3)=2600 triples — add ALL indep-3 triples inside N[0] too!
        nbr0 = [i for i in range(1, N) if adj[0][i]]
        # 1) All non-edges in non0 (x[0]=1 forces x[j]+x[k]<=1)
        c_non0 = 0
        for a in range(len(non0)):
            u = non0[a]
            for b in range(a + 1, len(non0)):
                v = non0[b]
                if not adj[u][v]:
                    m.Add(x[u] + x[v] <= 1)
                    c_non0 += 1
        # 2) All indep-3 triples inside nbr0 (26 vertices -> tiny!)
        c_nbr0 = 0
        for a in range(len(nbr0)):
            u = nbr0[a]
            for b in range(a + 1, len(nbr0)):
                v = nbr0[b]
                if adj[u][v]:
                    continue
                for c in range(b + 1, len(nbr0)):
                    w = nbr0[c]
                    if not adj[u][w] and not adj[v][w]:
                        m.Add(x[u] + x[v] + x[w] <= 2)
                        c_nbr0 += 1
        # 3) Also add all indep-3 triples with 2 vertices in nbr0 and 1 in non0!
        # Wait: how many non-edges are in nbr0? At most C(26,2)=325! Times 316 = ~100k, maybe 50k indep-3!
        # Adding all of them makes the model 100% EXACT with ZERO lazy loop needed!!
        # Let's check: any indep-3 triple {u,v,w} in C_7^3 has:
        #   - 0 vertices in non0: covered by c_nbr0 (0 is adj to all nbr0, so 0 not in triple)
        #   - 1 vertex in non0, 2 in nbr0: covered by c_21 below!
        #   - >= 2 vertices in non0: ALREADY FORBIDDEN by x[j]+x[k]<=1 on non0 (since any 2 vertices of an indep-3 are non-adj!!)!
        c_21 = 0
        for a in range(len(nbr0)):
            u = nbr0[a]
            for b in range(a + 1, len(nbr0)):
                v = nbr0[b]
                if adj[u][v]:
                    continue
                for w in non0:
                    if not adj[u][w] and not adj[v][w]:
                        m.Add(x[u] + x[v] + x[w] <= 2)
                        c_21 += 1
        print(f"{name}: N={N}, 100% EXACT model! non0_pairs={c_non0}, nbr0_triples={c_nbr0}, mix_21_triples={c_21}", flush=True)
        # Also note: we can add exact cardinality bound on non0: sum(non0) <= 8 (max clique in C_7^3 is 8)!
        m.Add(sum(x[u] for u in non0) <= 8)
        # And sum(nbr0) <= 15 (since P_3^3 has M_2 = 2*8 - 1 = 15 including 0, so nbr0 has <= 14!!)
        # WAIT: we proved M_2(P_3^d) <= 2*2^d - 1! Since N[0] = P_3^3, 1 + sum(nbr0) <= 15 => sum(nbr0) <= 14!
        # Let's NOT even assume that cut (let solver prove it independently!), just solve directly!
        if target_lb is not None:
            m.Add(sum(x) >= target_lb)
        else:
            m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_workers = 16
        s.parameters.max_time_in_seconds = max_time
        status = s.Solve(m)
        S = [i for i in range(N) if s.Value(x[i])] if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
        if S is not None:
            assert len(find_indep3_in_S(S, adj)) == 0
        dt = time.time() - t0
        print(f"{name}: status={s.StatusName(status)} val={len(S) if S else None} best_ub={s.BestObjectiveBound()} time={dt:.2f}s", flush=True)
        return s.StatusName(status), ([list(V[i]) for i in S] if S else None), dt


def main():
    out = {}
    for name, n, d, mt in [
        ("C7", 7, 1, 10),
        ("C5^2", 5, 2, 10),
        ("C7^2", 7, 2, 30),
        ("C7^3", 7, 3, 180),
    ]:
        st, S, dt = exact_M2_direct(name, n, d, max_time=mt)
        out[name] = {"status": st, "M2": len(S) if S else None, "time_s": round(dt, 2), "witness": S}
    json.dump(out, open(os.path.join(HERE, "wc_c2_m2_c7.json"), "w"), indent=1)
    print("\nSummary:", {k: (v["status"], v["M2"]) for k, v in out.items()})


if __name__ == "__main__":
    main()
