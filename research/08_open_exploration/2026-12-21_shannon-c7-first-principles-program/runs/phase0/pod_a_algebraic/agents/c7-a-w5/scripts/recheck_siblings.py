#!/usr/bin/env python3
"""Read-only recheck of sibling workers c7-a-w1..w4 deliverables.
Does NOT write anything outside the c7-a-w5 directory. Any script-provided
verifier that rewrites sibling outputs is deliberately not executed; instead
its headline assertions are replicated here on the sibling JSON/arrays.
Writes JSON receipt when --out PATH is given.
"""
import sys, os, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENTS = os.path.dirname(os.path.dirname(HERE))  # .../agents
# HERE = .../agents/c7-a-w5/scripts -> dirname twice = .../agents/c7-a-w5? fix:
AGENTS = os.path.abspath(os.path.join(HERE, "..", ".."))  # .../agents

def build_cycle(q):
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A

def build_g27():
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    def intersect(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a": return False
        if tu == "b" and tv == "b": return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"): return u[1] != v[1]
        if tu in ("a", "b") and tv == "c": return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"): return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    n = len(verts); A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if intersect(verts[i], verts[j]): A[i, j] = 1
    return A

def strong(A, B):
    IA = np.eye(A.shape[0], dtype=np.int8); IB = np.eye(B.shape[0], dtype=np.int8)
    P = (np.kron(A + IA, B + IB) > 0).astype(np.int8)
    return P - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)

def check(cond, msg):
    if not cond:
        raise AssertionError(msg)

def recheck_w1():
    d = os.path.join(AGENTS, "c7-a-w1")
    out = {}
    with open(os.path.join(d, "outputs", "01_box_calibration.json")) as f:
        cal = json.load(f)
    for g, a in [("C5", 2), ("C7", 3), ("C5^2", 5), ("C7^2", 10)]:
        check(cal["alpha"][g]["alpha"] == a, "w1 alpha " + g)
    for g, v in [("C5", math.sqrt(5)), ("C7", 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))), ("G27", 9.0)]:
        check(abs(cal["vartheta_sdp"][g] - v) < 1e-6, "w1 theta " + g)
    with open(os.path.join(d, "outputs", "02_obstructions.json")) as f:
        obs = json.load(f)
    es = obs["exact_submultiplicativity_failure"]
    check(es["Phi_Box_C5"] == 3 and es["Phi_Box_C7"] == 3 and es["alpha_C7sq"] == 10
          and es["Phi_C7_squared"] == 9 and es["violation"], "w1 submultiplicativity failure")
    # re-evaluate saved sign-rank witnesses independently
    A52 = strong(build_cycle(5), build_cycle(5))
    A27 = build_g27()
    wres = {}
    for name, A, r in [("C5sq_r6", A52, 6), ("G27_r8", A27, 8)]:
        V = np.load(os.path.join(d, "outputs", "witness_" + name + ".npy"))
        check(V.ndim == 2 and V.shape[0] == A.shape[0] and V.shape[1] == r, "w1 witness shape " + name)
        X = V @ V.T
        ev = np.linalg.eigvalsh(X)
        rank = int(np.linalg.matrix_rank(X, tol=1e-8 * max(1.0, float(ev.max()))))
        mask = (A == 0) & (~np.eye(A.shape[0], dtype=bool))
        maxdot = float(X[mask].max())
        W = np.rint(V * 1000.0).astype(np.int64)
        G = W @ W.T
        intmax = int(G[mask].max())
        check(rank == r and maxdot < 0 and intmax < 0 and np.diag(X).min() > 0, "w1 witness eval " + name)
        wres[name] = {"shape": list(V.shape), "rank": rank, "max_nonedge_dot": maxdot,
                      "int_rounded_max_nonedge_dot": intmax, "diag_min": float(np.diag(X).min())}
    out["witnesses_recomputed"] = wres
    out["status"] = "PASS"
    return out

def recheck_w2():
    d = os.path.join(AGENTS, "c7-a-w2", "outputs")
    out = {}
    with open(os.path.join(d, "calibration_anchors.json")) as f:
        ca = json.load(f)
    check(abs(ca["theta_C5"] - math.sqrt(5)) < 1e-12, "w2 theta C5")
    check(abs(ca["theta_C7_formula"] - 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) < 1e-12, "w2 theta C7")
    check(ca["rankQ_I_minus_A_G27"] == 7 and ca["G27_fitting_ok"], "w2 G27 rank")
    check(ca["odd_cycle_block_fit_q5"]["H_f_upper_bound_on_C5"] == 2.5
          and ca["odd_cycle_block_fit_q7"]["H_f_upper_bound_on_C7"] == 3.5, "w2 H_f odd cycles")
    with open(os.path.join(d, "module_rank_collapse.json")) as f:
        mr = json.load(f)
    check(mr["H_f_prior_exact"]["C5"] == 2.5 and mr["H_f_prior_exact"]["C7"] == 3.5, "w2 H_f")
    check(mr["semisimple_formula_check"]["formula_ok"], "w2 semisimple formula")
    with open(os.path.join(d, "delsarte_collapse.json")) as f:
        de = json.load(f)
    th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    for n in ["1", "2"]:
        v = de["full_discrete_lp"][n]
        check(abs(v["lp_value"] - th7 ** int(n)) < 1e-7, "w2 delsarte lp " + n)
    with open(os.path.join(d, "arithmetic_fourier_refinement.json")) as f:
        af = json.load(f)
    check(af["lemma_checks"]["n1_violations"] == [], "w2 fourier lemma n1")
    with open(os.path.join(d, "cyclotomic_integrality_probe.json")) as f:
        cy = json.load(f)
    check(cy["M10_div0"]["success"] and cy["validation_actual_size10_code"], "w2 cyclotomic M10")
    out["calibration_anchors"] = {"theta_C5": ca["theta_C5"], "theta_C7": ca["theta_C7_formula"],
                                   "G27_rankQ": ca["rankQ_I_minus_A_G27"]}
    out["status"] = "PASS"
    return out

def recheck_w3():
    d = os.path.join(AGENTS, "c7-a-w3", "outputs")
    out = {}
    with open(os.path.join(d, "q_valuation_translate.json")) as f:
        qv = json.load(f)
    s = qv["summary"]
    check(s["C7_d1_min"] == 5 and s["C5_d1_min"] == 3, "w3 qval d1 min")
    check(s["C7_d2_product_rank"] == 25 and s["C5_d2_product_rank"] == 9 and s["C7_d3_product_rank"] == 125, "w3 product powers")
    check(s["C7_d1_hist"] == {"5": 1, "6": 6, "7": 42} and s["C5_d1_hist"] == {"3": 1, "4": 4, "5": 20}, "w3 hist")
    for key in ["C5_d2", "C7_d2", "C7_d3"]:
        check(all(w["all_ge_floor"] for w in qv[key]["Q_valuation_weight_tests"]), "w3 weight tests " + key)
        check(qv[key]["product_attains_floor"], "w3 product floor " + key)
    with open(os.path.join(d, "hypergraph_conflict_valuations.json")) as f:
        hv = json.load(f)
    check(hv["alpha_exact"]["C5"] == 2 and hv["alpha_exact"]["C7"] == 3 and hv["alpha_exact"]["C5^2"] == 5, "w3 alpha exact")
    check(hv["alpha_exact"]["G27"] == 6 and hv["alpha_exact"]["G27_omega"] == 3, "w3 G27")
    check(hv["C7sq_size10_code"]["size"] == 10 and hv["C7sq_size10_code"]["independent"], "w3 C7sq code")
    fcc = hv["fractional_clique_cover"]
    check(abs(fcc["C5"]["fractional_clique_cover"] - 2.5) < 1e-9
          and abs(fcc["C7"]["fractional_clique_cover"] - 3.5) < 1e-9
          and abs(fcc["C5^2"]["fractional_clique_cover"] - 6.25) < 1e-9
          and abs(fcc["C7^2"]["fractional_clique_cover"] - 12.25) < 1e-9
          and abs(fcc["G27"]["fractional_clique_cover"] - 9.0) < 1e-9, "w3 frac clique cover")
    check(hv["summary"]["non_submultiplicativity_of_kappa_C7"]["violation"], "w3 kappa violation")
    with open(os.path.join(d, "gowers_analytic_screen.json")) as f:
        gw = json.load(f)
    dl = gw["delsarte_U2_LP"]
    v5 = math.sqrt(5.0); v7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    check(abs(dl["C5"]["delsarte_bound_alpha"] - v5) < 1e-12
          and abs(dl["C7"]["delsarte_bound_alpha"] - v7) < 1e-12
          and abs(dl["C5^2"]["delsarte_bound_alpha"] - 5.0) < 1e-9
          and abs(dl["C7^2"]["delsarte_bound_alpha"] - v7 * v7) < 1e-9, "w3 delsarte U2")
    with open(os.path.join(d, "tropical_valuation_rank.json")) as f:
        tv = json.load(f)
    check(tv["closed_0inf"]["C5"]["tropical_rank"] == 3 and tv["closed_0inf"]["C7"]["tropical_rank"] == 5, "w3 tropical")
    with open(os.path.join(d, "verify_summary.log")) as f:
        txt = f.read()
    check("ALL OUTPUT ASSERTIONS PASS" in txt, "w3 summary log")
    out["summary_log"] = txt.splitlines()[0]
    out["status"] = "PASS"
    return out

def recheck_w4():
    d = os.path.join(AGENTS, "c7-a-w4")
    out = {}
    with open(os.path.join(d, "submission.json")) as f:
        sub = json.load(f)
    check(sub["agent"] == "c7-a-w4", "w4 agent")
    for k in ["agent", "role", "objects", "claims", "blockers", "artifacts", "verdict"]:
        check(k in sub, "w4 key " + k)
    for o in sub["objects"]:
        for k in ["name", "definition", "laws", "calibration"]:
            check(k in o, "w4 object key " + k)
        for k in ["normalization", "monotonicity", "submultiplicativity"]:
            check(k in o["laws"], "w4 law " + k)
    for c in sub["claims"]:
        check(c["status"] in ["proved", "computer_assisted", "numerical", "conjecture", "refuted", "proved/numerical"], "w4 claim status")
    missing = []
    for a in sub["artifacts"]:
        rel = a.split("c7-a-w4/")[-1]
        p = os.path.join(d, *rel.split("/"))
        if not os.path.exists(p):
            missing.append(a)
    check(not missing, "w4 missing artifacts " + str(missing))
    check(os.path.exists(os.path.join(d, "README.md")), "w4 README")
    with open(os.path.join(d, "outputs", "stablerank_counterexample.json")) as f:
        st = json.load(f)
    check(st["srank"] < 3 and st["diag_ok"] and st["nonedge_ok"], "w4 stablerank counterexample")
    with open(os.path.join(d, "outputs", "schatten_grad_opt.json")) as f:
        sc = json.load(f)
    check("C5" in sc and "C7" in sc, "w4 schatten output")
    out["artifacts_checked"] = len(sub["artifacts"])
    out["srank_counterexample"] = st["srank"]
    out["status"] = "PASS"
    return out

def main():
    res = {}
    ok = True
    for name, fn in [("c7-a-w1", recheck_w1), ("c7-a-w2", recheck_w2),
                     ("c7-a-w3", recheck_w3), ("c7-a-w4", recheck_w4)]:
        try:
            res[name] = fn()
            print(name, "PASS", flush=True)
        except Exception as e:
            res[name] = {"status": "FAIL", "error": repr(e)}
            print(name, "FAIL", repr(e), flush=True)
            ok = False
    res["all_pass"] = ok
    res["note"] = "Read-only: sibling JSON/arrays loaded and headline values re-derived here; no sibling script that rewrites outputs was executed."
    print(json.dumps(res, indent=2), flush=True)
    if "--out" in sys.argv:
        with open(sys.argv[sys.argv.index("--out") + 1], "w") as f:
            json.dump(res, f, indent=2)
    if not ok:
        sys.exit(1)

if __name__ == "__main__":
    main()
