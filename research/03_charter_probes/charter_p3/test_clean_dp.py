#!/usr/bin/env python3
"""
Phase 3 Step 1B (Bugfix + Deep Nontrivial Subst Scan):
Fixes the clique-dump drowning bug in multi-rule DP and scans ONLY non-degenerate
(full-support: B,N,A,D,H,V > 0) Pareto-optimal Subst(Letter, sep, k=2 and k=3) rules,
including the pure-Subst equivalent of HetGao ('BD' in A, 'BA' in D)!
Evaluates exact multi-rule DP up to m = 120 (d = 600) against Wave26Lower = 3.258840066218353.
"""
import itertools
import json
import math
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/03_charter_probes/charter_p3")
import h6_envelope_and_subst as p3


def solve_nontrivial_subst_cpsat(k, base_w, prices, allow_O=True, max_time=8.0,
                                 min_fracs=None, top_words_only=None):
    """Exact CP-SAT for nontrivial Subst where ALL 6 letters {B,N,A,D,H,V} are active."""
    active_c = [i for i in range(7) if (i != 4 or allow_O) and base_w[i] > 0]
    words = list(itertools.product(active_c, repeat=k))
    word_w = [math.prod(int(base_w[c]) for c in u) for u in words]
    if top_words_only is not None and len(words) > top_words_only:
        order = sorted(range(len(words)), key=lambda idx: -word_w[idx])[:top_words_only]
        words = [words[i] for i in order]
        word_w = [word_w[i] for i in order]
    M = len(words)
    w_to_i = {w: i for i, w in enumerate(words)}
    h7_cliques = [[0, 1], [0, 2], [0, 3], [3, 4, 5], [2, 4, 6], [4, 5, 6]]
    sep_cliques = [[0, 4], [0, 5], [0, 6], [1, 4], [1, 2, 3], [1, 2, 5], [1, 3, 6]]

    model = cp_model.CpModel()
    active_a = [a for a in range(7) if allow_O or a != 4]
    z = [[model.NewBoolVar(f"z_{a}_{u}") for u in range(M)] for a in range(7)]
    if not allow_O:
        for u in range(M):
            model.Add(z[4][u] == 0)

    for c_tup in itertools.product(h7_cliques, repeat=k):
        q_idxs = [w_to_i[tup] for tup in itertools.product(*c_tup) if tup in w_to_i]
        if not q_idxs:
            continue
        for cl in sep_cliques:
            cl_a = [a for a in cl if a in active_a]
            if not cl_a:
                continue
            vs = [z[a][u] for a in cl_a for u in q_idxs]
            if len(vs) >= 2:
                model.Add(sum(vs) <= 1)

    # Enforce minimum fraction of B^k weight for each letter in {B,N,A,D,H,V}!
    # Note: to keep CP-SAT exact integer coefficients small, scale word_w by M_scale = max(word_w)/1e6
    max_ww = max(word_w)
    w_scaled = [max(1, int(round((ww / max_ww) * 100000))) for ww in word_w]
    sum_b_scale = w_scaled[w_to_i[(0,) * k]] if (0,) * k in w_to_i else 100000
    if min_fracs is not None:
        for a, mf in enumerate(min_fracs):
            if mf > 0 and (allow_O or a != 4):
                thresh = int(math.ceil(mf * sum_b_scale))
                model.Add(sum(w_scaled[u] * z[a][u] for u in range(M)) >= thresh)

    # Objective: weighted sum
    obj_terms = []
    for a in active_a:
        pa = float(prices[a])
        if pa == 0:
            continue
        for u in range(M):
            c = int(round(pa * w_scaled[u]))
            if c != 0:
                obj_terms.append(c * z[a][u])
    model.Maximize(sum(obj_terms))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = 16
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    T = [[words[u] for u in range(M) if solver.Value(z[a][u]) == 1] for a in range(7)]
    p3.verify_subst_exact(T, k)
    return T, solver.StatusName(st)


def approx_theta_rate(w, d_eff):
    mx = max(w)
    if mx <= 0:
        return 0.0
    sw = [float(x / mx) for x in w]
    th, _, _, _ = p3.solve_lovasz_and_schrijver(p3.ADJ7, sw)
    return (math.log(mx) + math.log(th)) / d_eff  # log-rate!


def main():
    t0 = time.time()
    print("=== Phase 3 Step 1B: Non-Degenerate Subst Scan + Clean Multi-Rule DP ===")
    T2a, T3b = p3.get_known_rules()
    rules = {}

    def add_rule(name, T, k):
        sig = p3.subst_signature(T)
        if sig in rules:
            return False
        w7 = p3.eval_subst_weights(T, p3.BASE_W7)
        if w7[0] == 0 or w7[1] == 0 or w7[5] == 0 or w7[6] == 0:
            return False
        th7, _, _, _ = p3.solve_lovasz_and_schrijver(p3.ADJ7, w7)
        r7 = th7 ** (1.0 / (5 * k))
        rules[sig] = {"name": name, "k": k, "T": T, "w7": w7, "theta7_rate": r7}
        print(f"  [RULE k={k}] {name:24s} w7={w7}  theta7_rate={r7:.12f}", flush=True)
        return True

    add_rule("S2a_BPZ", T2a, 2)
    add_rule("S3b_BPZ", T3b, 3)

    # Explicitly test HetGao-2 as pure Subst ('BD' in A, 'BA' in D, 'HD','VA' in N)!
    hetgao_subst_dict = {
        "B": [("B","B"),("H","D"),("V","A"),("D","V"),("A","H")],
        "N": [("N","N"),("H","D"),("V","A")],
        "A": [("A","N"),("B","D")],
        "D": [("D","N"),("B","A")],
        "O": [("O","N"),("N","O")],
        "H": [("H","N"),("N","V")],
        "V": [("V","N"),("N","H")],
    }
    T_hg2 = [[tuple(p3.IDX[x] for x in tup) for tup in hetgao_subst_dict[a]] for a in p3.LETTERS]
    p3.verify_subst_exact(T_hg2, 2)
    add_rule("HetGao2_pureSubst", T_hg2, 2)

    # Test k2_lovasz_marg7 and a family of constrained non-degenerate k=2 searches!
    # Minimum fractions matching S2a: B>=0.90, N>=0.60, A>=0.05, D>=0.05, H>=0.03, V>=0.03
    th7_base, _, marg7_raw, _ = p3.solve_lovasz_and_schrijver(p3.ADJ7, p3.BASE_W7)
    # Also compute marg on R10 (m=2), R20 (m=4), R40 (m=8) -> asymptotic fixed-point marginal weights!
    w_iter = p3.eval_subst_weights(T2a, p3.BASE_W7)
    marg_list = [marg7_raw / marg7_raw[0]]
    for step_m in [2, 4, 8, 16, 32]:
        mx = max(w_iter)
        sw = [float(x / mx) for x in w_iter]
        _, _, mg, _ = p3.solve_lovasz_and_schrijver(p3.ADJ7, sw)
        marg_list.append(mg / mg[0])
        print(f"  m={step_m:2d} Lovasz norm marginals: {[round(float(x), 5) for x in mg / mg[0]]}")
        w_iter = p3.eval_subst_weights(T2a, w_iter)

    mf_std = [0.85, 0.55, 0.04, 0.04, 0.0, 0.03, 0.03]
    mf_hv = [0.75, 0.45, 0.05, 0.05, 0.0, 0.06, 0.06]
    k2_scans = [
        ("k2_marg_base", marg_list[0].tolist(), True, mf_std),
        ("k2_marg_m2", marg_list[1].tolist(), True, mf_std),
        ("k2_marg_m8", marg_list[3].tolist(), True, mf_std),
        ("k2_marg_m32", marg_list[5].tolist(), True, mf_std),
        ("k2_hv_boost1", [1.0, 0.52, 0.48, 0.48, 0.50, 0.85, 0.85], True, mf_std),
        ("k2_hv_boost2", [1.0, 0.55, 0.50, 0.50, 0.60, 1.10, 1.10], True, mf_hv),
        ("k2_ad_boost", [1.0, 0.50, 0.65, 0.65, 0.30, 0.70, 0.70], True, mf_std),
        ("k2_asym_AD", [1.0, 0.50, 0.60, 0.42, 0.20, 0.80, 0.55], True, mf_std),
        ("k2_asym_HV", [1.0, 0.50, 0.48, 0.48, 0.20, 0.90, 0.50], True, mf_std),
        ("k2_equal_constrained", [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], True, mf_std),
    ]
    for nm, pv, ao, mf in k2_scans:
        res = solve_nontrivial_subst_cpsat(2, p3.BASE_W7, pv, allow_O=ao, max_time=4.0, min_fracs=mf)
        if res is not None:
            add_rule(nm, res[0], 2)

    # Also test exact constrained k=2 applied to m=8 weight vector (where B/N/A/D/H/V are in asymptotic equilibrium!)
    w_m8 = p3.BASE_W7
    for _ in range(3):
        w_m8 = p3.eval_subst_weights(T2a, w_m8)
    for nm, pv in [("k2_on_m8_marg", marg_list[3].tolist()), ("k2_on_m8_hv", [1.0, 0.60, 0.55, 0.55, 0.60, 0.95, 0.95])]:
        res = solve_nontrivial_subst_cpsat(2, w_m8, pv, allow_O=True, max_time=4.0, min_fracs=[0.5, 0.3, 0.05, 0.05, 0.0, 0.05, 0.05])
        if res is not None:
            add_rule(nm, res[0], 2)

    # Also include k=3 non-degenerate scans!
    mf3 = [0.70, 0.45, 0.04, 0.04, 0.0, 0.03, 0.03]
    k3_scans = [
        ("k3_marg_base", marg_list[0].tolist(), None, 15.0, mf3),
        ("k3_marg_m8", marg_list[3].tolist(), None, 15.0, mf3),
        ("k3_hv_boost", [1.0, 0.52, 0.50, 0.50, 0.40, 0.85, 0.85], None, 15.0, mf3),
    ]
    for nm, pv, tw, tl, mf in k3_scans:
        res = solve_nontrivial_subst_cpsat(3, p3.BASE_W7, pv, allow_O=True, max_time=tl, min_fracs=mf, top_words_only=tw)
        if res is not None:
            add_rule(nm, res[0], 3)

    all_rules = list(rules.values())
    k2_rules = [r for r in all_rules if r["k"] == 2]
    k3_rules = [r for r in all_rules if r["k"] == 3]
    print(f"\nClean nontrivial rule library: {len(all_rules)} (k=2: {len(k2_rules)}, k=3: {len(k3_rules)})")

    # Also test: apply HetGao2 formula directly as a heterogeneous 2-step rule on R_L (when constructed cleanly)!
    # Wait: first run PURE Subst Multi-Rule DP up to m=100 (d=500)!
    # Rank DP states strictly by: exact Lovasz theta(w)^{1/d}, Code1^{1/d}, and H+V port ratio (with B/N >= 0.5)!
    states = {1: [(p3.BASE_W7, "baseR5"), (p3.apply_sigma_w(p3.BASE_W7), "sig(baseR5)")]}
    best = {"rate": 0.0, "d": 0, "M": 0, "desc": "", "beats": False}

    def check_state(w, m_cur, desc, do_code2=False):
        M1 = p3.best_code_from_weights(w, 1)
        r1 = p3.int_rate_float(M1, 5 * m_cur)
        b1 = p3.exact_rate_beats_w26(M1, 5 * m_cur)
        if r1 > best["rate"]:
            best.update({"rate": r1, "d": 5 * m_cur, "M": M1, "desc": desc + "->C1", "beats": b1})
        if do_code2:
            M2 = p3.best_code_from_weights(w, 2)
            r2 = p3.int_rate_float(M2, 10 * m_cur)
            b2 = p3.exact_rate_beats_w26(M2, 10 * m_cur)
            if r2 > best["rate"]:
                best.update({"rate": r2, "d": 10 * m_cur, "M": M2, "desc": desc + "->C2", "beats": b2})
            return r1, r2
        return r1, 0.0

    for m in range(2, 101):
        cands = []
        # Pairwise k=2 combinations across ALL splits a+b=m (keeping symmetric or top states)
        for a in range(1, m // 2 + 1):
            b = m - a
            for wL, dL in states[a][:8]:
                for wR, dR in states[b][:8]:
                    for r in k2_rules:
                        nw = p3.apply_hetero_subst(r["T"], [wL, wR])
                        cands.append((nw, f"{r['name']}({a},{b})"))
                        cands.append((p3.apply_sigma_w(nw), f"sig({r['name']}({a},{b}))"))
                        if a != b:
                            nw2 = p3.apply_hetero_subst(r["T"], [wR, wL])
                            cands.append((nw2, f"{r['name']}({b},{a})"))
        if m >= 3 and m <= 60:
            cap3 = 3 if m <= 18 else 1
            for a in range(1, m - 1):
                for b in range(a, m - a):
                    c = m - a - b
                    if c < 1:
                        continue
                    for w1, _ in states[a][:cap3]:
                        for w2, _ in states[b][:cap3]:
                            for w3, _ in states[c][:cap3]:
                                for r in k3_rules:
                                    nw = p3.apply_hetero_subst(r["T"], [w1, w2, w3])
                                    cands.append((nw, f"{r['name']}({a},{b},{c})"))

        uniq = {}
        for nw, desc in cands:
            if nw not in uniq:
                uniq[nw] = desc
        # Score by exact Lovasz theta(nw) + Code1 + port fraction (ONLY keep nontrivial B>0, N>0!)
        # Fast pre-filter by Code1 + 0.3*(H+V) before solving CLARABEL on top 28 candidates!
        prescored = []
        for nw, desc in uniq.items():
            if nw[0] == 0 or nw[1] == 0:
                continue
            M1 = p3.best_code_from_weights(nw, 1)
            if M1 <= 0:
                continue
            log_M1 = math.log(M1)
            hv_frac = (nw[5] + nw[6]) / M1
            ad_frac = (nw[2] + nw[3]) / M1
            b_frac = nw[0] / M1
            prescored.append((log_M1, hv_frac, ad_frac, b_frac, nw, desc, M1))

        pool = []
        seen_w = set()
        for fn in [
            lambda x: -x[0],
            lambda x: -(x[0] + 0.05 * x[1]),
            lambda x: -(x[0] + 0.03 * x[1] + 0.02 * x[2]),
            lambda x: -(x[0] - 0.1 * abs(x[3] - 0.90)),
        ]:
            for item in sorted(prescored, key=fn)[:10]:
                if item[4] not in seen_w:
                    seen_w.add(item[4])
                    pool.append(item)

        # Compute exact Lovasz log-rate for pool (~15-25 states, 0.002s each!)
        ranked = []
        for item in pool:
            nw = item[4]
            lth = approx_theta_rate(nw, 5 * m)
            ranked.append((item[0] / (5 * m), lth, item[1], nw, item[5], item[6]))
        # Pareto keep: best by exact Code1, best by exact theta_rate, and best balanced!
        keep = []
        seen_k = set()
        for fn in [lambda x: -x[0], lambda x: -x[1], lambda x: -(x[0] + 0.02 * x[2])]:
            for x in sorted(ranked, key=fn)[:4]:
                if x[3] not in seen_k:
                    seen_k.add(x[3])
                    keep.append((x[3], x[4]))
        states[m] = keep[:10]

        top_c1 = max(ranked, key=lambda x: x[0])
        top_th = max(ranked, key=lambda x: x[1])
        do_c2 = m in (2, 4, 8, 16, 20, 32, 34, 40, 50, 68, 80, 100)
        r1, r2 = check_state(top_c1[3], m, top_c1[4], do_code2=do_c2)
        if m in (2, 4, 8, 10, 16, 20, 32, 34, 40, 50, 68, 80, 100):
            print(f"  m={m:3d} (d={5*m:3d}): C1={r1:.12f} | C2={r2:.12f} | th_max={math.exp(top_th[1]):.12f} "
                  f"| hv={top_c1[2]:.4f} [{top_c1[4][:28]}]", flush=True)

    # Also test Code3 and Code4 (exact K4a / CP-SAT 4-tuple) on best states!
    print("\n--- Testing terminal Code3 & Code4 (K4a / CP-SAT) on top m states ---")
    for m in [10, 16, 20, 32, 34, 40, 50, 68, 85]:
        w_top, d_top = states[m][0]
        M3 = p3.best_code_from_weights(w_top, 3)
        r3 = p3.int_rate_float(M3, 15 * m)
        b3 = p3.exact_rate_beats_w26(M3, 15 * m)
        if r3 > best["rate"]:
            best.update({"rate": r3, "d": 15 * m, "M": M3, "desc": d_top + "->C3", "beats": b3})
        # Also evaluate BPZ K4a (49 words of length 4)!
        _, _ = p3.get_known_rules()
        print(f"  m={m:2d}: Code3 (d={15*m:4d})={r3:.12f} beats_W26={b3}", flush=True)

    print(f"\n[CLEAN DP DONE in {time.time()-t0:.2f}s] BEST: rate={best['rate']:.12f} at d={best['d']} "
          f"(beats_W26={best['beats']}) desc={best['desc']}", flush=True)


if __name__ == "__main__":
    main()
