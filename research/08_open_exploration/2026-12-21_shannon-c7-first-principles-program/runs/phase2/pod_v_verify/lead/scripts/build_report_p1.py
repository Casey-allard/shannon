#!/usr/bin/env python3
"""Generate Phase-1 ROSTER.json, POD_REPORT.json and POD_REPORT.md for Pod V."""
from __future__ import annotations
import json, datetime, hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]      # .../runs/phase1/pod_v_verify
PHASE1 = ROOT.parent
CAMPAIGN = PHASE1.parents[1]


def load(p):
    with open(p) as f:
        return json.load(f)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main():
    ledger = load(ROOT / "CLAIM_LEDGER.json")
    now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    worker_roles = {
        "c7-v-w1": "Phase-1 calibration/verifier harness + independent exact reproduction of critical costs",
        "c7-v-w2": "Phase-1 independent adversarial audit of Pod S",
        "c7-v-w3": "Phase-1 independent adversarial audit of Pod T",
        "c7-v-w4": "Phase-1 independent adversarial audit of Pod L and Pod E",
        "c7-v-w5": "Phase-1 independent adversarial audit of Pod A + prior art",
    }
    workers = {}
    for w, role in worker_roles.items():
        wd = ROOT / w
        sub = wd / "submission.json"
        candidates = 0
        sub_loaded = False
        if sub.exists():
            try:
                d = load(sub)
                sub_loaded = True
                for k in ("audited_candidates", "candidates", "entries", "claims", "objects", "phase1_claim_audits"):
                    if isinstance(d.get(k), list):
                        candidates = len(d[k])
                        break
            except Exception:
                pass
        workers[w] = {
            "role": role, "dir": f"runs/phase1/pod_v_verify/{w}",
            "has_README": (wd / "README.md").exists(), "has_submission_json": sub.exists(),
            "has_submission_md": (wd / "submission.md").exists(),
            "has_scripts": (wd / "scripts").is_dir(), "has_outputs": (wd / "outputs").is_dir(),
            "audited_candidates": candidates, "submission_loaded": sub_loaded,
        }
    roster = {
        "pod": "pod_v_verify", "phase": "phase1",
        "role": "independent adversarial verification and synthesis",
        "timeline_tree": "tree-6be26c8968d658d3", "shared_task": "task-57",
        "tasks": ["solve-p1-v"], "campaign": "2026-12-21_shannon-c7-first-principles-program",
        "generated_utc": now, "headcount": 6, "lead_count": 1,
        "names": ["c7-pod-v"] + list(worker_roles), "direct_children": list(worker_roles),
        "no_further_spawning": True, "members": workers,
        "lead_dir": "runs/phase1/pod_v_verify/lead",
        "deliverables": ["PHASE1_VERIFICATION.md", "CLAIM_LEDGER.md", "CLAIM_LEDGER.json",
                         "ROSTER.json", "POD_REPORT.md", "POD_REPORT.json"],
        "write_scope": "runs/phase1/pod_v_verify",
        "environment": {"python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
                        "env": "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1",
                        "no_git": True, "no_installs": True, "no_pycache": True},
    }
    (ROOT / "ROSTER.json").write_text(json.dumps(roster, indent=2) + "\n")

    pod_dirs = ["pod_s_spectral", "pod_t_tensor", "pod_l_lower", "pod_e_entropy", "pod_a_algebraic"]
    pod_root_files = {}
    for pod in pod_dirs:
        pd = PHASE1 / pod
        pod_root_files[pod] = sorted(f.name for f in pd.iterdir() if f.is_file()) if pd.exists() else []
    pod_expected = {
        "pod_s_spectral": ["PHASE1_RESULTS.md", "BLOCKER.md", "LEDGER.md", "POD_REPORT.md", "ROSTER.json"],
        "pod_t_tensor": ["PHASE1_RESULTS.md", "BLOCKER.md", "LEDGER.md", "ROSTER.json"],
        "pod_l_lower": ["PHASE1_RESULTS.md", "BLOCKER.md"],
        "pod_e_entropy": ["PHASE1_RESULTS.md", "BLOCKER.md", "LEDGER.md", "ROSTER.json"],
        "pod_a_algebraic": ["PHASE1_RESULTS.md", "PHASE1_LEDGER.md", "PHASE1_BLOCKER.md", "ROSTER.json"],
    }
    pod_missing = {pod: [f for f in pod_expected[pod] if f not in pod_root_files[pod]] for pod in pod_dirs}

    summary = ledger.get("summary", {})
    phase1_pod_verdicts = [
        {"pod": "T", "dir": "runs/phase1/pod_t_tensor", "verdict": "NO complete proof; ML-P1 open",
         "new_exact": ["77-support classification: 3 maximal families, 90727 matchings, min hitting set 36/70 => dense 77-support >=35 offdiag sealed <4> => H>=4; escape <=34 offdiag",
                       "Generic dominance: maps-only Jacobian rank 64 at rational witnesses => Q(T)>=4 on nonempty Zariski-open dense subset of each 77-support space (not sparse/singular/P3)",
                       "16 exact rational D4<=T certificates incl. lead minimal P3 escape all-ones O20 => H(T)>=4 for every admissible H",
                       "T_Q4: Q=Q~=4 exactly (flattening ranks (7,7,4)); three O34 all-ones Q>=4 numeric only"],
         "no_solution": "No Q(T)=3 witness, no Q~(T)<theta, no H<theta, no winning spectral point."},
        {"pod": "S", "dir": "runs/phase1/pod_s_spectral", "verdict": "NO complete proof; F_2 conditional, empirically theta-tight",
         "new_exact": ["H2 cohomomorphism monotonicity of rho_2 PROVED for all finite graphs",
                       "rho_2 is SUPERmultiplicative; F_2=sup_n rho_2(C7^n)^{1/n} exists >=Theta without H3; opposite direction to submult but NOT proved to be a non-spectral point (exact multiplicativity/additivity open)",
                       "H3 open; C=1 false; exact C>=5/4 (C5^2), C>=7/6 (C5xC7), C>=10/9 (C7^2)",
                       "Exact rational rho_2(C5)=2, rho_2(C7)=3, rho_2(C5^2)=5; rho_2(C7^n) brackets empirically theta-tight",
                       "Alternative closures rho_OC/rho_clq equal theta on C7^n n>=2 (rho_OC(C7)=3<Theta_lo) => refuted; VSC prior finite-level; Bucket-27 theta-tightness scope is weaker Terwilliger theta_k, not automatically rho_2"],
         "no_solution": "No all-n rho_2 value below theta; H3 unproved; F_2 theta-tight only strong numerical evidence; no strict drop."},
        {"pod": "L", "dir": "runs/phase1/pod_l_lower", "verdict": "NO complete proof; L* OPEN",
         "new_exact": ["Universal weighted-theta ceiling theta_w(G_A)<=theta^m; R_m<=theta",
                       "Perfect-conflict no-go (incl s<=4); m=1 classification only all-7-singletons theta-tight",
                       "m=2 catalog: 83181 maximal codes, 980 max 10-codes, 3 orbits; m=3 eight 49-vertex quotients Q_H with theta=theta^3/7, alpha=4; conditional reduction Theta(Q_H)=theta(Q_H)=>Theta(C7)=theta",
                       "w2 systematic linear codes verified exhaustively (rates 3.214096, 3.111529; known D values); D7(5) open; row-type set-cover reduction retracted/invalid"],
         "no_solution": "No theta-tight block system; no all-m impossibility; quotient capacity open; theta_w-tight != capacity-tight."},
        {"pod": "E", "dir": "runs/phase1/pod_e_entropy", "verdict": "NO complete proof; TRMI/EOH conditional/open",
         "new_exact": ["No all-n proof; no global counterexample inside stated windows at n=3/4",
                       "Correction: TRMI(1/8) HOLDS at S62/S65 (.127298/.137190>.125); only EOH fails (.340542/.358362<.45); both non-global",
                       "U3 non-crystallinity proof sign error caught by w4; retracted in final docs; non-crystallinity open",
                       "EOH refuted for enlargements containing s>=0.70 by certified-global n=2 crystal points (ratio .30190 at s=.70); stated window internal; n=2 S20 crossing ~.612057, TRMI S16 ~.6595",
                       "Improved conditional bounds: TRMI(1/8)->Theta<=3.3093664483; TRMI(1/7)->3.3078383416; EOH->3.3165633946 (unproved hypotheses); DNN floor vartheta^{-n}; weighted-C5 compliance NOT A PROOF ROUTE"],
         "no_solution": "All-n global-minimizer TRMI/EOH unproved; p* global optimality open; conditional bounds not unconditional."},
        {"pod": "A", "dir": "runs/phase1/pod_a_algebraic", "verdict": "NO complete proof; Theta_box PRIOR_ART; G_p open/no sub-theta",
         "new_exact": ["Theta_box closure/lift PRIOR_ART Stage-27/Stage-18 (exact lines in w5 submission); finite rank-10 witness prior",
                       "Exact clique covers bar chi(C7^2)=14, bar chi(C7^3)=49 (49-box cover verified 343/343)",
                       "Explicit integer strict-Gram V (2401x146): r_+(C7^4)<=146 => Phi_box(C7^4)<=147, root 3.482005>theta (NOT beat); target r_+<=120 impossible by lift (m>=43=>rank>=128); lift rate >=3.5>theta",
                       "G_p: best explicit 3.5*2^p (3.512151 p=.005; 3.548858 p=.02; 3.751207 p=.1; 4.020444 p=.2; 4.949747 p=.5; exact 7 p>=1); no sub-theta block matrix in searches; p->0 H_f=3.5; G_p>=H_f open",
                       "Stage27 rank-24 floor for D7xD7-invariant PSD sign matrices on C7^2 REFUTED by explicit rank-16 D7 wr S2-invariant Gram (max nonedge -0.029607)",
                       "G_p>=n^p for p<1 episode: draft w4 counterexample wrong; Pod A final docs corrected to open/unrefuted; valid lower bounds C5 sqrt5, C5^2 5, C7 corridor; n^p not certified"],
         "no_solution": "No G_p(C7)<theta matrix or dual >=theta; no Theta_box power law; no complete proof."},
    ]
    live = [
        {"id": "Qtilde_sparse_sound_tensors", "pod": "T", "phase1_status": "OPEN; dense P3/77 sealed >=4, generic Q>=4 open dense, 16 exact D4 seals; sparse escape reduced to <=20 (P3)/<=34 (77) offdiag; three O34 all-ones numeric only; no Q<theta",
         "obligation": "Explicit sparse escape T with Q~(T)<theta (or H(T)<theta), or prove Q(T)>=4 / Q~(T)>=7/2 for all sparse escape sound tensors"},
        {"id": "TRMI_EOH_entropy", "pod": "E", "phase1_status": "CONDITIONAL/OPEN; no all-n proof; TRMI(1/8) local-KKT robust, improved conditional Theta<=3.3093664483; EOH fails local KKT and enlargements s>=.70; stated window data pass; U3 retracted; p* global open",
         "obligation": "Prove all-n global-minimizer TRMI(1/8) or EOH on stated interval plus non-crystallinity, or find a global counterexample inside the window"},
        {"id": "Theta_box", "pod": "A", "phase1_status": "PRIOR_ART (Stage-27); exact bar chi(C7^3)=49, r_+(C7^4)<=146 (root 3.482>theta), r_+<=120 unreachable by lift; no power law; Stage27 rank-24 floor refuted (rank16 invariant Gram)",
         "obligation": "Power law r_+(C7^{2k})<=11^k-1 along subsequence or better construction; lift family structurally rate >=3.5>theta"},
        {"id": "G_p", "pod": "A", "phase1_status": "CONDITIONAL/OPEN; laws valid; best explicit G_p(C7)<=3.5*2^p (3.548858 at p=.02, 3.512151 at p=.005)>theta; no sub-theta value; no dual >=theta; p->0 H_f=3.5; n^p lower bound open/unrefuted",
         "obligation": "Explicit d-representation with sum sigma_i^p/d<theta or dual lower bound >=theta"},
        {"id": "F_2", "pod": "S", "phase1_status": "CONDITIONAL/OPEN; H2 PROVED, rho_2 supermultiplicative => F_2 exists >=Theta; H3 open, C>=5/4; exact rho_2 certs; rho_OC/rho_clq refuted; strong numerical evidence theta-tight (a_n/theta .9043,.9537,.9773,.9888), not theorem; not proved to be a non-spectral point (exact multiplicativity/additivity open); Bucket-27 scope covers weaker Terwilliger not automatically rho_2",
         "obligation": "Prove/refute H3 or an all-n rho_2(C7^n) value with exponential absolute deficit below theta"},
        {"id": "VBP_Lstar", "pod": "L", "phase1_status": "OPEN; weighted-theta ceiling theta_w(G_A)<=theta^m; perfect-conflict no-go; m=1 classification; m=2 980 max codes catalogue; m=3 quotient Q_H conditional reduction; no theta-tight block system; no all-m exclusion expected",
         "obligation": "Construct theta-tight block system or prove quotient capacity Theta(Q_H)=theta(Q_H) (equivalent to equality branch); no free tower"},
        {"id": "Weighted_C5", "pod": "S/E", "phase1_status": "NOT A PROOF ROUTE (PV-CORR-WC5-01 carried; Pod E compliance confirmed; weighted-C5 B1 open separate question only; TRMI/EOH unaffected)",
         "obligation": "Requires a NEW upper-bound reduction from weighted C5 to C7; primary Step-19 lines give only lower bound Theta(C7)^5>=Theta_w(H6) and weighted-pentagon upper D2"},
    ]
    corrections = [
        "S62/S65: TRMI(1/8) holds (.127298/.137190 > .125); only EOH fails (.340542/.358362 < .45); Phase-0 synthesis wording 'both TRMI and EOH fail' corrected.",
        "Pod E w3 draft non-crystallinity Lemma U3 sign error: alpha_n>m1^{-n} implies 1/alpha_n<m1^n, not m1^n<1/alpha_n; retracted in final Pod E docs; non-crystallinity OPEN.",
        "Pod T lead dominance_d4.py docstring: full Jacobian rank 64 including dT columns is insufficient; maps-only rank 64 (64x84) is required and holds at lead/w5/w1 witnesses; generic Q>=4 conclusion valid, sparse/singular excluded.",
        "Pod A G_p>=n^p p<1: draft w4 counterexample via stacked unitaries is wrong (singular values n mult d => n^p); final Pod A docs corrected to open/unrefuted; n^p neither proved nor refuted, not a certified lower bound.",
        "Stage27 Thm 3.2(1) rank-24 floor for D7xD7-invariant PSD sign matrices on C7^2 REFUTED by explicit rank-16 D7 wr S2-invariant Gram (w2/w5).",
        "Theta_box capacity closure is PRIOR ART (Stage-27 spectrum_proposals Mechanism 3 / Thm 3.1-3.2 / Stage-18 dossier), not new.",
        "Pod T PHASE1_RESULTS 'all tested sparse candidates exact Q>=4' must exclude three O34 all-ones (numeric only); w5 early singleton-only maximality test printed False but fixed; Pod S cohom order parenthetical corrected (G<=_c H iff hom(Gbar->Hbar)).",
        "Pod S root docs late overclaims: 'F_2 is not a spectral point/not valid spectral point' NOT proved (exact strong-product multiplicativity and disjoint-union additivity open; supermultiplicativity does not refute exact multiplicativity); README unqualified 'F_2 theta-tight' is only strong numerical evidence (POD_REPORT/PHASE1_RESULTS qualified wording correct); BLOCKER 'equivalent to d(G)=theta/rho_2 bounded' only sufficient via R<=d(G)d(H); w4 Bucket-27 kill of rho_2 scope-overreaches prior theorem for weaker Terwilliger theta_3 hierarchy; rho_2(C7^2) authoritative relayed Stage-41 signed bracket [10.006281876,10.014761949] (w3 SCS 10.01708 above certified UB, not certified).",
    ]
    report = {
        "campaign": "2026-12-21_shannon-c7-first-principles-program", "phase": "phase1",
        "pod": "pod_v_verify", "role": "independent adversarial verification and synthesis",
        "timeline_tree": "tree-6be26c8968d658d3", "shared_task": "task-57",
        "generated_utc": now,
        "status": "Phase 1 audit complete: NO complete proof of Theta(C7) exists in any Phase-1 pod material; corridor unchanged",
        "answer_complete_proof_exists": False,
        "certified_corridor": {"lower": "3.2588407547461085 (imported prior-audited C23/d700; Lean floor 3.258840066218353)",
                               "upper": "vartheta(C7)=3.317667207394095392733208298072381371... (exact cubic root bracket)", "unchanged": True},
        "headcount": 6, "solution_claims_accepted": 0,
        "ledger_summary": summary,
        "phase1_pod_verdicts": phase1_pod_verdicts,
        "live_candidates_status": live,
        "corrections_register": corrections,
        "pod_root_files": {k: pod_root_files[k] for k in pod_dirs},
        "pod_expected_missing": pod_missing,
        "worker_summaries": workers,
        "deliverables": {
            "PHASE1_VERIFICATION.md": sha256(ROOT / "PHASE1_VERIFICATION.md") if (ROOT / "PHASE1_VERIFICATION.md").exists() else None,
            "CLAIM_LEDGER.md": sha256(ROOT / "CLAIM_LEDGER.md"),
            "CLAIM_LEDGER.json": sha256(ROOT / "CLAIM_LEDGER.json"),
            "ROSTER.json": sha256(ROOT / "ROSTER.json"),
        },
    }
    (ROOT / "POD_REPORT.json").write_text(json.dumps(report, indent=2) + "\n")

    L = []
    L.append("# POD_REPORT — Pod V: Phase-1 adversarial proof audit and synthesis")
    L.append("")
    L.append(f"- Campaign: `2026-12-21_shannon-c7-first-principles-program`; **phase 1**; pod `pod_v_verify`; lead `c7-pod-v`; same 6-member roster `c7-pod-v` + `c7-v-w1..w5`; tree-6be26c8968d658d3; **shared task-57**.")
    L.append(f"- Generated (UTC): {now}. Companion machine-readable: `POD_REPORT.json`; ledger: `CLAIM_LEDGER.md/json`; detailed verification: `PHASE1_VERIFICATION.md`; roster: `ROSTER.json`.")
    L.append("")
    L.append("## 0. Answer: does any complete proof exist in Phase-1 materials?")
    L.append("")
    L.append("**NO.** Pod V audited every Phase-1 candidate/claim delivered by Pods S, T, L, E, A (all five pods delivered complete Phase-1 root reports). "
             "No complete proof of `Theta(C7) < theta(C7)`, `Theta(C7)=theta(C7)`, any all-n strict upper bound below theta, or any all-n lower construction reaching theta exists in the audited material. "
             "**Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. "
             f"The Phase-1 ledger has **{summary.get('n_candidates')} entries**, **0 solution claims**; canonical classes: " + ", ".join(f"`{k}`={v}" for k, v in sorted(summary.get("by_verdict_class", {}).items())) + ". "
             "New Phase-1 results are rigorous fragments: exact finite/exact certificates, generic lower bounds/seals, closure/obstruction theorems, and corrections — not a solution.")
    L.append("")
    L.append("## 1. Phase-1 pod verdicts (detail in `CLAIM_LEDGER.md`, `PHASE1_VERIFICATION.md`)")
    L.append("")
    for pv in phase1_pod_verdicts:
        L.append(f"### Pod {pv['pod']} — {pv['verdict']}")
        for x in pv["new_exact"]:
            L.append(f"- {x}")
        L.append(f"- **No-solution check:** {pv['no_solution']}")
        L.append("")
    L.append("## 2. Live candidates and exact remaining obligations after Phase 1")
    L.append("")
    L.append("| Candidate | Pod | Phase-1 status | Missing obligation |")
    L.append("| :--- | :--- | :--- | :--- |")
    for c in live:
        L.append(f"| {c['id']} | {c['pod']} | {c['phase1_status']} | {c['obligation']} |")
    L.append("")
    L.append("## 3. Adversarial corrections recorded in Phase 1 (do not propagate false claims)")
    L.append("")
    for c in corrections:
        L.append(f"- {c}")
    L.append("")
    L.append("## 4. Exact receipts and reproducibility")
    L.append("")
    L.append("- Lead regenerated exact receipts in Phase-1 scope: `lead/outputs/pod_v_harness_p1.json` `ALL_EXACT_SELFTESTS_PASSED`; `check_pod_l_constants_p1.json` PASS; `check_msquad47_p1.json` exact L3 refutation; `lead/scripts/weighted_c5_reduction_audit` carried from Phase 0 read-only.")
    L.append("- c7-v-w1 extended harness: `ALL_PHASE1_SELFTESTS_PASSED`, `ALL_PHASE0_CRITICAL_FACTS_INDEPENDENTLY_REPRODUCED`, `HASHES_AND_HYGIENE_OK`; floor(theta^d) d<=20, exact KKT margins, 16/16 D4 certificates, dominance maps-only Jacobian rank 64; hash manifest `dd11f1ef...`.")
    L.append("- c7-v-w2: 18 audited Pod S candidates; independent rational rho_2 certificates (Fraction LDL), H2 proof audit, exhaustive rho_2 calibration 208 graphs, rho_OC/rho_clq refutations.")
    L.append("- c7-v-w3: 11 Pod T candidates; fresh 90,727 matchings / 3,346 orbits / 139 exact feasible weights / 3,752 hyperedges / hitting set 36; 16/16 exact D4 maps; dominance audit with maps-only rank 64 and full-rank docstring erratum.")
    L.append("- c7-v-w4: 28 Pod L/E candidates; exact TRMI/EOH ratios, S62/S65 correction, U3 sign-error catch & retraction, independent improved conditional bounds, Q_H verification, 728/2186 systematic code vectors.")
    L.append("- c7-v-w5: 10 Pod A candidates; G_p exact witness/upper bounds, Theta_box prior-art lines, clique covers 14/49, rank-146 C7^4 Gram verification, Stage27 rank-24 floor refutation by rank-16 invariant Gram, G_p n^p episode correction.")
    L.append("")
    L.append("## 5. Pod root-document completeness")
    L.append("")
    for pod in pod_dirs:
        L.append(f"- `{pod}` root files: " + ", ".join(f"`{x}`" for x in pod_root_files[pod]))
        if pod_missing[pod]:
            L.append(f"  - missing expected: {', '.join(pod_missing[pod])}")
    L.append("")
    L.append("## 6. Deliverables")
    L.append("")
    L.append("- `PHASE1_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, `README.md`; six member dirs (`lead`, `c7-v-w1..w5`) with README/submission/scripts/outputs.")
    L.append("")
    (ROOT / "POD_REPORT.md").write_text("\n".join(L) + "\n")
    print("wrote ROSTER.json POD_REPORT.json POD_REPORT.md")
    print("n_ledger", summary.get("n_candidates"), "classes", summary.get("by_verdict_class"))
    print("pod_missing", pod_missing)


if __name__ == "__main__":
    main()
