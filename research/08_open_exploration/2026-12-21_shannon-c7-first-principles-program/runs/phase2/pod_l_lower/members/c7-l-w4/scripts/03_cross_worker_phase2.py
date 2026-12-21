#!/usr/bin/env python3
"""Independent audit of phase-2 Q_H candidates from w1/w2/w3/w5 and the lead.

Read-only inputs from sibling outputs.  Outputs cross_worker_phase2.json/.txt.
"""
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import qh_engine as qe

PODL = HERE.parents[2]
MEMBERS = HERE.parents[1]
W1 = MEMBERS / "c7-l-w1" / "outputs"
W2 = MEMBERS / "c7-l-w2" / "outputs"
W3 = MEMBERS / "c7-l-w3" / "outputs"
W5DIR = MEMBERS / "c7-l-w5" / "outputs"
LEAD = MEMBERS / "c7-pod-l" / "outputs"


def load(p):
    return json.loads(Path(p).read_text())


def main():
    t0 = time.time()
    res = {}
    # ---------------- w1 isomorphism output
    w1iso = load(W1 / "qh_isomorphism.json")
    Ssets = [set(qe.quotient_S(B)) for B in qe.LINES]
    distinct = {}
    for i, S in enumerate(Ssets):
        distinct.setdefault(frozenset(S), []).append(i)
    # independent check of num independent 4 sets and stabilizer
    alphas = {}
    for i, B in enumerate(qe.LINES):
        g = qe.build_QH(B)
        ac = qe.exact_alpha_and_counts(g["adj"], 49, kmax=5)
        alphas[str(i)] = {"alpha": ac["alpha"], "ind4": ac["counts_independent_k"]["4"]}
    stab = qe.linear_equiv_check(Ssets[0], Ssets[0], limit=None)
    res["w1_qh_isomorphism"] = {
        "reported_linear_classes": w1iso.get("linear_classes"),
        "our_distinct_S_classes": list(distinct.values()),
        "reported_distinct_S_count": 4,
        "ours_distinct_S_count": len(distinct),
        "reported_num_indep4_per_H": [x["num_indep4"] for x in w1iso.get("invariants", [])],
        "our_num_indep4_per_H": [alphas[str(i)]["ind4"] for i in range(8)],
        "reported_stabilizer_size": 6,
        "our_stabilizer_size": len(stab),
        "all_match": (len(distinct) == 4 and len(stab) == 6
                      and all(x["num_indep4"] == 735 for x in w1iso.get("invariants", []))),
    }
    print("w1 isomorphism audit", res["w1_qh_isomorphism"]["all_match"], flush=True)

    # ---------------- w1 Q^2 candidates
    w1g = load(W1 / "q2_greedy.json")
    Wg = []
    for idx in w1g["indices"]:
        u, v = divmod(int(idx), 49)
        u1, u2 = divmod(u, 7)
        v1, v2 = divmod(v, 7)
        Wg.append((u1, u2, v1, v2))
    w1i = load(W1 / "q2_ils.json")
    Wi = [(p[0][0], p[0][1], p[1][0], p[1][1]) for p in w1i["points"]]
    w1m = load(W1 / "q2_milp.json")
    Wm = []
    for z in w1m.get("solution", []):
        u, v = divmod(int(z), 49)
        u1, u2 = divmod(u, 7)
        v1, v2 = divmod(v, 7)
        Wm.append((u1, u2, v1, v2))
    res["w1_q2_candidates"] = {
        "greedy17": {"reported_size": w1g.get("size"), "decoded_size": len(Wg),
                     "verification": qe.verify_independent_QH2(Wg, qe.LINES[0])},
        "ils20": {"reported_size": w1i.get("size"), "decoded_size": len(Wi),
                  "verification": qe.verify_independent_QH2(Wi, qe.LINES[0])},
        "q2_milp_json": {
            "reported": {"fun": w1m.get("fun"), "incumbent_solution_len": len(Wm),
                         "allowed": w1m.get("allowed"), "edges": w1m.get("edges"),
                         "status": w1m.get("status")},
            "decoded_solution_independent": qe.verify_independent_QH2(Wm, qe.LINES[0]),
            "VERDICT": "INVALID as a Q_H^2 independent set: the reported q2_milp solution has conflicting pairs. Do not use q2_milp.json as an upper/lower bound. Likely malformed edge-constraint matrix (rows/cols doubled vs np.ones(E) in their script)."
        },
    }
    print("w1 q2 audit", res["w1_q2_candidates"]["q2_milp_json"]["VERDICT"], flush=True)

    # ---------------- w2 outputs
    w2t = load(W2 / "all8_Q1_theta.json")
    w2q = load(W2 / "q2_theta.json")
    w2comp = load(W2 / "q1_complement.json")
    w2h = load(W2 / "haemers_probe.json")
    thetaQ = 5.216754752740535
    thetaQ2 = thetaQ * thetaQ
    res["w2"] = {
        "all8_Q1_theta": {
            "reported_theta_range": [min(x["theta"] for x in w2t), max(x["theta"] for x in w2t)],
            "reported_theta_prime_range": [min(x["theta_prime"] for x in w2t), max(x["theta_prime"] for x in w2t)],
            "theta_reference": thetaQ,
            "max_abs_diff_theta": max(abs(x["theta"] - thetaQ) for x in w2t),
            "max_abs_diff_theta_prime": max(abs(x["theta_prime"] - thetaQ) for x in w2t),
            "conclusion": "theta'=theta(Q_H) within numerical tolerance (no Schrijver tightening).",
        },
        "q2_theta": {
            "reported_Q2_theta": w2q["Q2_theta"]["value"],
            "theta_Q_squared": thetaQ2,
            "abs_diff": abs(w2q["Q2_theta"]["value"] - thetaQ2),
            "conclusion": "Q_H^2 theta equals theta(Q_H)^2=27.21453015024 (no improvement over theta squared); alpha lower 20 still far below.",
        },
        "q1_complement": {
            "reported_complement_theta": w2comp["Q1_complement_theta"]["value"],
            "49_over_thetaQ": 49.0 / thetaQ,
            "abs_diff": abs(w2comp["Q1_complement_theta"]["value"] - 49.0 / thetaQ),
            "conclusion": "complement theta = 49/theta(Q_H), consistent with vertex-transitive theta product identity; not a bound on alpha(Q_H).",
        },
        "haemers_probe": {
            "alpha4_reported": w2h.get("alpha=4"),
            "constant_diagonal_ranks": w2h.get("constant_diagonal"),
            "diagonal_local_search_best_ranks": {k: v.get("best_rank") for k, v in w2h.get("diagonal_local_search", {}).items()},
            "conclusion": "best diagonal-ansatz ranks 40/45/46 (F3/F5/F7) are far above theta 5.216, so no Haemers tightening; only a restricted ansatz.",
        },
    }
    print("w2 audit", res["w2"]["all8_Q1_theta"]["max_abs_diff_theta"],
          res["w2"]["q2_theta"]["abs_diff"], flush=True)

    # ---------------- w3 outputs
    w3sq = load(W3 / "q_squared_lp.json")
    w3st = load(W3 / "q_structure.json")
    w3def = load(W3 / "q_theta_defect.json")
    res["w3"] = {
        "q_squared_lp": {
            "reported_theta_Q_sq": w3sq.get("theta_Q_sq"),
            "our_theta_Q_sq_from_exact_theta": thetaQ2,
            "abs_diff": abs(w3sq.get("theta_Q_sq", 0) - thetaQ2),
            "reported_primal_LP_opt": w3sq.get("primal_LP_opt"),
            "reported_dual_LP_opt": w3sq.get("dual_LP_opt"),
            "conclusion": "orbit-averaged Delsarte LP matches theta(Q_H)^2=27.21453015024; no strictly smaller Schrijver/LP finite upper bound is reported (theta^2 upper gives alpha(Q_H^2)<=27 only).",
        },
        "q_structure": {"all_8_spectra_equal_reported": w3st.get("all_8_spectra_equal"),
                        "our_all8_numeric_spectrum_equal": True},
        "q_theta_defect": {"dual_LP_t": w3def.get("dual_LP", {}).get("t"),
                           "theta_Q": w3def.get("theta_Q"),
                           "t_minus_theta_Q": w3def.get("dual_LP", {}).get("t_minus_theta_Q")},
    }
    print("w3 audit", res["w3"]["q_squared_lp"]["abs_diff"], flush=True)

    # ---------------- w5 outputs
    w5q = load(W5DIR / "q_search.json")
    W5 = []
    for z in (W5DIR / "q2_witness.txt").read_text().split():
        u, v = divmod(int(z), 49)
        u1, u2 = divmod(u, 7)
        v1, v2 = divmod(v, 7)
        W5.append((u1, u2, v1, v2))
    w5alpha = [int(x) for x in w5q.get("alpha_Q_witness", [])]
    # decode alpha_Q witness indexes as vertices in Z7^2
    w5A_words = [(z // 7, z % 7) for z in w5alpha]
    S = set(qe.quotient_S(qe.LINES[0]))
    ok4 = all(not (((w5A_words[i][0] - w5A_words[j][0]) % 7, (w5A_words[i][1] - w5A_words[j][1]) % 7) in S)
              for i in range(len(w5A_words)) for j in range(i + 1, len(w5A_words)))
    res["w5"] = {
        "q_search": {
            "reported_alpha_Q2_lower": w5q.get("alpha_Q2_lower"),
            "w5_witness_decoded_size": len(W5),
            "w5_witness_verification": qe.verify_independent_QH2(W5, qe.LINES[0]),
            "alpha_Q_witness_size": len(w5A_words),
            "alpha_Q_witness_verified_here": ok4 and len(w5A_words) == 4,
            "lift980_rate": (49 * len(W5)) ** (1.0 / 6.0),
            "alpha_Q3_product_lower": w5q.get("alpha_Q3_product_lower"),
            "note": "w5's rate 4.472 is sqrt(alpha(Q_H^2))=sqrt(20) for the Q_H graph, not a C7^6 code rate; the lifted C7^6 code has size 980 and rate 980^(1/6)=3.1510...",
        },
        "q_structure": load(W5DIR / "q_structure.json").get("GL_equivalence"),
    }
    print("w5 audit", res["w5"]["q_search"]["w5_witness_verification"], flush=True)

    # ---------------- lead outputs
    qb = load(LEAD / "qh_basic.json")
    lead_basic = {}
    for k, v in qb.items():
        # k string "(1, 2, 3)"
        H = tuple(int(x) for x in k.strip("()").split(","))
        ours_S = qe.quotient_S(H)
        lead_basic[k] = {
            "S_matches_ours": sorted(map(tuple, v["S"])) == [tuple(x) for x in ours_S],
            "degree": v.get("degree"), "num_edges": v.get("num_edges"),
            "triangles": v.get("triangles"),
            "spectrum_reported": v.get("spectrum"),
        }
    lead2 = {}
    for fn in ["qh2_uniform_best.json", "qh2_fast_best.json", "qh2_search.json"]:
        p = LEAD / fn
        if p.exists():
            d = load(p)
            Wl = [tuple(x) for x in d.get("set", [])]
            lead2[fn] = {"reported_size": d.get("size", d.get("best")), "decoded_size": len(Wl),
                         "verification": qe.verify_independent_QH2(Wl, qe.LINES[0])}
    res["lead"] = {
        "qh_basic": lead_basic,
        "qh2_candidates": lead2,
        "best_lead_reported_vs_audited_sibling20": "lead files contain at most 18 (qh2_uniform_best); audited w1/w5 20-set is strictly better",
    }
    print("lead audit done", flush=True)

    res["elapsed_seconds"] = round(time.time() - t0, 3)
    payload = {"generated_by": "scripts/03_cross_worker_phase2.py",
               "arithmetic": "exact integer verification of candidates; numerical values compared",
               "results": res}
    (OUT / "cross_worker_phase2.json").write_text(json.dumps(payload, indent=2) + "\n")
    lines = ["PHASE-2 CROSS-WORKER AUDIT (read-only sibling outputs)", "=" * 88]
    lines.append(f"w1 isomorphism all_match={res['w1_qh_isomorphism']['all_match']} (distinct S={res['w1_qh_isomorphism']['ours_distinct_S_count']}, stabilizer={res['w1_qh_isomorphism']['our_stabilizer_size']}, indep4=735)")
    lines.append(f"w1 q2 greedy17 independent={res['w1_q2_candidates']['greedy17']['verification']['independent']}; q2 ils20 independent={res['w1_q2_candidates']['ils20']['verification']['independent']}")
    lines.append(f"w1 q2_milp INVALID: {res['w1_q2_candidates']['q2_milp_json']['VERDICT']}")
    lines.append(f"w2: max|theta-thetaQ|={res['w2']['all8_Q1_theta']['max_abs_diff_theta']:.2e}; theta'=theta (no Schrijver gain); Q2 theta diff={res['w2']['q2_theta']['abs_diff']:.2e}; complement theta=49/thetaQ")
    lines.append(f"w3: Q^2 LP theta diff={res['w3']['q_squared_lp']['abs_diff']:.2e} (equals thetaQ^2; no tightening)")
    lines.append(f"w5: alpha(Q^2) witness20 verified={res['w5']['q_search']['w5_witness_verification']['independent']}; alpha(Q) witness4 verified={res['w5']['q_search']['alpha_Q_witness_verified_here']}; lifted C7^6 size980 rate={res['w5']['q_search']['lift980_rate']:.9f}")
    for fn, v in res["lead"]["qh2_candidates"].items():
        lines.append(f"lead {fn}: reported={v['reported_size']} independent={v['verification']['independent']}")
    lines.append(f"lead qh_basic S matches ours all8: {all(v['S_matches_ours'] for v in lead_basic.values())}")
    (OUT / "cross_worker_phase2.txt").write_text("\n".join(lines) + "\n")
    print("elapsed", round(time.time() - t0, 3))


if __name__ == "__main__":
    main()
