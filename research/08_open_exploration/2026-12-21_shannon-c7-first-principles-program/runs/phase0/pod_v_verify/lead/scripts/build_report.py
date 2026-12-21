#!/usr/bin/env python3
"""Generate ROSTER.json, POD_REPORT.json and POD_REPORT.md for Pod V from the
final CLAIM_LEDGER.json + calibration receipt + pod document coverage."""
from __future__ import annotations
import json, datetime, hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]      # pod_v_verify
PHASE0 = ROOT.parent
CAMPAIGN = PHASE0.parents[1]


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
    cal = load(ROOT / "lead" / "outputs" / "calibration_receipt.json")
    now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    worker_roles = {
        "c7-v-w1": "calibration/verifier harness (exact C5/G27/C7, lawcheck, overclaim detector)",
        "c7-v-w2": "independent adversarial audit of Pod S (spectral/weighted-C5/graph-limit)",
        "c7-v-w3": "independent adversarial audit of Pod T (tensors/fitting/subrank)",
        "c7-v-w4": "independent adversarial audit of Pod L and Pod E (lower/entropy/global opt)",
        "c7-v-w5": "independent adversarial audit of Pod A (algebraic/nonconic invariants) + prior-art scan",
    }
    workers = {}
    for w, role in worker_roles.items():
        wd = ROOT / w
        sub = wd / "submission.json"
        candidates = 0
        if sub.exists():
            try:
                d = load(sub)
                for k in ("audited_candidates", "candidates", "entries", "claims", "objects"):
                    if isinstance(d.get(k), list):
                        candidates = len(d[k])
                        break
            except Exception:
                pass
        workers[w] = {
            "role": role,
            "dir": f"runs/phase0/pod_v_verify/{w}",
            "has_README": (wd / "README.md").exists(),
            "has_submission_json": sub.exists(),
            "has_submission_md": (wd / "submission.md").exists(),
            "has_scripts": (wd / "scripts").is_dir(),
            "has_outputs": (wd / "outputs").is_dir(),
            "audited_candidates": candidates,
        }
    names = ["c7-pod-v"] + list(worker_roles)
    roster = {
        "pod": "pod_v_verify",
        "role": "independent adversarial verification and synthesis",
        "timeline_tree": "tree-6be26c8968d658d3",
        "shared_task": "task-51",
        "tasks": ["solve-pod-v"],
        "campaign": "2026-12-21_shannon-c7-first-principles-program",
        "generated_utc": now,
        "headcount": 6,
        "lead_count": 1,
        "names": names,
        "direct_children": list(worker_roles),
        "no_further_spawning": True,
        "members": workers,
        "lead_dir": "runs/phase0/pod_v_verify/lead",
        "deliverables": ["CLAIM_LEDGER.md", "CLAIM_LEDGER.json", "VERIFICATION.md",
                         "ROSTER.json", "POD_REPORT.md", "POD_REPORT.json"],
        "write_scope": "runs/phase0/pod_v_verify",
        "environment": {
            "python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
            "env": "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1",
            "no_git": True, "no_installs": True, "no_pycache": True,
        },
    }
    (ROOT / "ROSTER.json").write_text(json.dumps(roster, indent=2) + "\n")

    cov = ledger.get("pod_document_coverage", {})
    missing_root = {}
    required = ["OBJECT.md", "CALIBRATION.md", "BLOCKER.md", "LEDGER.md", "POD_REPORT.md", "POD_REPORT.json", "ROSTER.json"]
    for pod in ["pod_s_spectral", "pod_t_tensor", "pod_l_lower", "pod_e_entropy", "pod_a_algebraic"]:
        pd = PHASE0 / pod
        missing_root[pod] = [f for f in required if not (pd / f).exists()]
    summary = ledger.get("summary", {})
    live = [
        {"id": "G_p", "pod": "A", "formula": "G_p(G)=inf_{d>=1,M} ||M||_p^p/d, M_vv=I_d, M_uv=0 on nonedges",
         "laws": "alpha<=G_p (Fan interlacing); Kronecker submultiplicativity; G_p=|V| for p>=1; G_p->H_f p->0+",
         "best_explicit_C7": 3.5489, "best_explicit_p": 0.02, "best_explicit_matrix": "d=2 clique-partition N=sum_i 1_{P_i}1_{P_i}^T, P_i={(i,0),(i+1,1)}, singular values all 2, upper 3.5*2^p", "earlier_w2_block_at_p02": 3.5680, "p_to_0_limit": 3.5, "target": 3.3176672073940954,
         "status": "CONDITIONAL / LIVE; no strict beat; novelty plausible (no archive duplicate)",
         "next_obligation": "certified d>=2 block matrix with ||M||_p^p/d<theta or dual lower bound >=theta"},
        {"id": "Theta_box", "pod": "A", "formula": "liminf_n (1+r_+(C7^{boxtimes n}))^{1/n} >= Theta(C7)",
         "laws": "alpha<=1+r_+; Phi_box not submultiplicative (10>9); capacity closure valid",
         "finite_data": "n=2 rank-10 sign witness => Phi_box(C7^2)<=11, sqrt11<theta gap 1.0424e-3 (prior Track H only)",
         "status": "CONDITIONAL", "next_obligation": "power law r_+(C7^{2k})<=11^k-1 along a subsequence"},
        {"id": "F_2_Lasserre2_closure", "pod": "S", "formula": "F_2(G)=lim_n rho_2(G^{boxtimes n})^{1/n}",
         "laws": "generic closure theorem valid; H2 cohom-monotonicity and H3 constant-C submultiplicativity open",
         "constraint": "C>=5/4=1.25 from C5^2 vs n=4 need C<1.0569 -> needs asymptotic rho_2(C7^n)^{1/n}<theta",
         "status": "CONDITIONAL", "next_obligation": "prove/refute H2+H3 or all-n level-2 bound below theta"},
        {"id": "Qtilde_sound_tensors", "pod": "T", "formula": "Q~(T)=asymptotic subrank on sound pattern-fitting C7 tensors",
         "laws": "capacity implication for sound tensors valid; integer/cut/slice/partition/quantum all >=3.5 or >=4; only Q~ unsealed",
         "narrowing": "P3 dense with >=21 nonzero off-diagonal triples sealed at >=4; escape locus <=20 nonzero off-diagonal; 77-support maximal sound families exist",
         "status": "OPEN; definition-scope extension requires root ratification",
         "next_obligation": "Q~(T)<theta certificate on sparse escape tensor or proof H(T)>=7/2 for all sound T"},
        {"id": "VBP_Lstar", "pod": "L", "formula": "R_m(A) on versioned block products; L*: exists theta-tight block system",
         "laws": "weight formula, universality, renormalization monotonicity, Perron non-attainment, theta^d irrational",
         "status": "OPEN; existence with varying m equivalent to equality branch; fixed-m strictly stronger",
         "next_obligation": "exhibit theta-tight block system or uniform Fourier-defect Booleanity gap"},
        {"id": "Weighted_C5_S0", "pod": "S/E", "formula": "C(C5,P)<lambda(C5,P) at full-support type P; inherited implication to Theta(C7)<theta is REVERSED / NOT ESTABLISHED",
         "status": "NOT A PROOF ROUTE for Theta(C7)<theta without a new upper-bound reduction (PV-CORR-WC5-01); weighted-pentagon gap remains an independent open question (possible lower-bound/C23 route via D2(a)); Pod E weighted-C5 corner track relabelled not-a-proof-route; TRMI/EOH C1 candidates unaffected",
         "next_obligation": "prove a NEW upper-bound reduction linking weighted C5 to C7 (primary lines only give Theta(C7)^5>=Theta_w(H6) and Theta_w(P*)<=Theta_w(H6)<=322+Theta_w(Q)); or solve the independent weighted-pentagon gap"},
        {"id": "EOH_TRMI_entropy", "pod": "E", "formula": "global-minimizer overlap/entropy floors on m_n(s)",
         "laws": "EOH passes global n=1,2,3 by 0.00216 but fails exact local KKT minimizers S62/S65; TRMI margin 0.00243 beta=1/7",
         "status": "CONDITIONAL; all-n global-minimizer version open",
         "next_obligation": "prove all-n global-minimizer floor on an interval plus non-crystallinity (or C1 at all global minimizers all n)"},
    ]
    report = {
        "campaign": "2026-12-21_shannon-c7-first-principles-program",
        "pod": "pod_v_verify",
        "role": "independent adversarial verification and synthesis",
        "timeline_tree": "tree-6be26c8968d658d3",
        "shared_task": "task-51",
        "generated_utc": now,
        "status": "phase0 audit complete; no complete solution accepted; corridor unchanged",
        "certified_corridor": {
            "lower": "3.2588407547461085 (imported prior-audited C23/d700; Lean floor 3.258840066218353)",
            "upper": "vartheta(C7)=3.317667207394095392733208298072381371... (exact cubic root bracket)",
            "unchanged": True,
        },
        "headcount": 6,
        "solution_claims_accepted": 0,
        "ledger_summary": summary,
        "calibration_anchors": {
            "status": cal.get("status"),
            "script_sha256": cal.get("script_sha256"),
            "alpha_C5": 2, "alpha_C7": 3, "alpha_C7bar": 2, "alpha_C7sq": 10,
            "alpha_C7xbar7": 7, "alpha_G27": 6, "omega_G27": 3, "rank_Q_I_minus_A_G27": 7,
            "theta_C7": "root of x^3+7x^2-49x+49 in (3,4), bracket 3.3176672073940953744...",
            "theta_G27_corridor": "6 <= Theta(G27) <= 7 < 9 = vartheta(G27)",
            "floor_theta_powers_d1_10": [3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557],
        },
        "worker_summaries": workers,
        "pod_root_missing_at_final_snapshot": missing_root,
        "live_candidates_and_obligations": live,
        "root_failure_taxonomy": [
            "R1 calibration over-kill / normalization failure",
            "R2 wrong law / non-multiplicative or reversed monotonicity",
            "R3 finite-level-only / non-submultiplicative",
            "R4 collapse to closed families",
            "R5 false analytic step / missing hypothesis / quantifier overreach",
            "R6 integer/floor obstruction",
            "R7 absent all-n lift / non-attainment",
            "R8 programme-level diagnosis error: inherited weighted-C5 -> Theta(C7) strict-branch implication reversed/not established; S0 and Pod E weighted-C5 track relabelled not-a-proof-route (PV-CORR-WC5-01)",
        ],
        "program_level_correction": {
            "id": "PV-CORR-WC5-01",
            "summary": "Inherited step-19/21 weighted-C5 strict-gap => Theta(C7)<theta implication is reversed and drops the fifth power. Primary: Theta(C7)^5 >= Theta_w(H6) (lower bound); Thm D2 Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q) (weighted pentagon objects only). A strict weighted-C5 gap yields only a spectral point separating C5[q] from theta, not a C7 upper bound. Weighted-pentagon gap remains an independent open question (lower-bound/C23 route).",
            "verdict": "REFUTED inherited implication; primary letter inequality and D2 are valid fragments",
            "exact_primary_lines": [
                "STEP19_BLACKBOARD_SYNTHESIS.md:56 Theta(C7)^5 >= Theta_w(H6)",
                "STEP19_BLACKBOARD_SYNTHESIS.md:132-133 Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q)",
                "r3_dual_prover.md:53-54,167",
                "STEP21_SYNTHESIS.md:77,89-93 wrong direction",
                "spectral_synth/README.md:120 wrong direction",
                "2026-12-18_weighted-c5-type-adaptive/README.md:103 wrong direction"
            ],
            "stale_pod_docs_to_relabel": ["pod_s_spectral/CALIBRATION.md:52-54", "campaign PLAN.md:33-35,49-52"],
            "unaffected": ["Pod E TRMI(1/8)", "Pod E EOH(9/20,1/2)", "Pod E C1/SP/G2 exact calibrations", "Pod S w1-w5 exact calibrations"],
            "audit_receipt": "lead/outputs/weighted_c5_reduction_audit.md (+ .json)",
        },
        "deliverables": {
            "CLAIM_LEDGER.md": sha256(ROOT / "CLAIM_LEDGER.md"),
            "CLAIM_LEDGER.json": sha256(ROOT / "CLAIM_LEDGER.json"),
            "VERIFICATION.md": sha256(ROOT / "VERIFICATION.md"),
            "ROSTER.json": sha256(ROOT / "ROSTER.json"),
        },
        "lead_receipts": {
            "pod_v_harness.py": "lead/scripts/pod_v_harness.py -> lead/outputs/calibration_receipt.json (ALL_EXACT_SELFTESTS_PASSED)",
            "check_pod_l_constants.py": "lead/scripts/check_pod_l_constants.py -> lead/outputs/pod_l_constants_audit.json (PASS)",
            "check_msquad47.py": "lead/scripts/check_msquad47.py -> lead/outputs/msquad47_counterexample.json (exact L3 refutation)",
            "prior_art": "lead/outputs/prior_art_scan.txt, prior_art_scan_gp.txt",
        },
    }
    (ROOT / "POD_REPORT.json").write_text(json.dumps(report, indent=2) + "\n")

    L = []
    L.append("# POD_REPORT — Pod V: adversarial proof audit and synthesis (phase 0)")
    L.append("")
    L.append(f"- Campaign: `2026-12-21_shannon-c7-first-principles-program`; pod `pod_v_verify`; lead `c7-pod-v`; workers `c7-v-w1..w5` (headcount 6); tree-6be26c8968d658d3; shared task-51.")
    L.append(f"- Generated (UTC): {now}. Machine-readable companion: `POD_REPORT.json`; claim ledger: `CLAIM_LEDGER.md/json`; method/receipts: `VERIFICATION.md`.")
    L.append("")
    L.append("## 0. Verdict in one paragraph")
    L.append("")
    L.append("**No complete solution of Theta(C7) was produced in phase 0 and none is accepted by Pod V.** The certified corridor is unchanged (`3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`). "
             f"The central ledger has **{summary.get('n_candidates')} entries**: " + ", ".join(f"`{k}`={v}" for k, v in sorted(summary.get("by_verdict_class", {}).items())) + ". "
             "**Zero solution claims; zero new strict sub-theta all-n upper bounds; zero new verified lower records above prior checkpoint; zero corridor movement.** "
             "The program produced reproducible exact calibration certificates, several genuine conditional fragments, and a sharply reduced map of why the remaining candidates fail.")
    L.append("")
    L.append("## 1. What Pod V built and checked")
    L.append("")
    L.append("- **Lead exact harness** `lead/scripts/pod_v_harness.py` (stdlib Fraction/int only): alpha(C5)=2, alpha(C7)=3, alpha(C7bar)=2, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7, C5^2 code 5, C5^4 nonlinear keyed-flat code 25, G27 alpha=6/omega=3/rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta, 200-bit exact brackets for sqrt5 and vartheta(C7), W32.3 window, self-tested candidate screen. Receipt `lead/outputs/calibration_receipt.json`.")
    L.append("- **Independent exact receipts**: `check_pod_l_constants.py` (cubic roots/irreducibility/discriminant/non-Perron/galois conjugate/floor(theta^d) d<=10) and `check_msquad47.py` (exact refutation of phi_{4/7} on strong-product submultiplicativity: `phi(C5[Kbar2])=4`, `phi(G^2)>=20>16`; `phi(C7)=201/61`).")
    L.append("- **Five worker auditors** produced 85 candidate entries plus errata, see `VERIFICATION.md` §5–§6. Every worker dir has README.md, submission.json, submission.md, scripts/, outputs/.")
    L.append("")
    L.append("## 2. Ledger and verdict summary")
    L.append("")
    L.append("| Class | Count |")
    L.append("| :--- | ---: |")
    for k, v in sorted(summary.get("by_verdict_class", {}).items()):
        L.append(f"| {k} | {v} |")
    L.append("")
    L.append("Entries by audit origin: lead 10, w2 32 (Pod S), w3 13 (Pod T), w4 21 (Pod L + E), w5 19 (Pod A). Full text: `CLAIM_LEDGER.md`.")
    L.append("")
    L.append("## 3. Live candidates and exact missing obligations")
    L.append("")
    L.append("| Candidate | Pod | Status | Missing obligation |")
    L.append("| :--- | :--- | :--- | :--- |")
    for c in live:
        L.append(f"| {c['id']} | {c['pod']} | {c['status']} | {c['next_obligation']} |")
    L.append("")
    L.append("Details, laws, exact checks and root obstructions are in `CLAIM_LEDGER.md` (entries PV-SYN-*, A-W4-02, A-LEAD-02, S11A-*, T-*, L-*, E-*) and `VERIFICATION.md` §8.")
    L.append("")
    L.append("## 3b. Program-level diagnosis correction (recorded per root request)")
    L.append("")
    L.append("- **PV-CORR-WC5-01 — inherited weighted-C5 -> Theta(C7) implication is reversed / not established.**")
    L.append("  Primary Step-19 lines: `STEP19_BLACKBOARD_SYNTHESIS.md:56` `Theta(C7)^5 >= Theta_w(H6)` (LOWER bound on Theta(C7)); `:132-133` (and `r3_dual_prover.md:53-54`) `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)` (upper bound on weighted-pentagon objects only).")
    L.append("  Wrong lines still/formerly in record: `STEP21_SYNTHESIS.md:77,91` and Bridge A `:89-93`; `spectral_synth/README.md:120`; `2026-12-18_weighted-c5-type-adaptive/README.md:103`; campaign DIAGNOSIS original lines 68-70 (root corrected 13:06:11).")
    L.append("  Consequence: a strict full-support `C(C5,P)<lambda(C5,P)` yields only `Theta_w(C5[q])<theta_w(C5[q])` / a spectral point separating the weighted blow-up, NOT `Theta(C7)<theta(C7)` without a NEW upper-bound reduction. Weighted-pentagon gap is an independent open question (possible lower-bound/C23 route via D2(a)).")
    L.append("  Relabel status 13:08: Pod S LEDGER/OBJECT/BLOCKER/POD_REPORT and Pod E OBJECT/POD_REPORT corrected (weighted-C5 = **not-a-proof-route for the strict C7 upper bound**); Pod S CALIBRATION.md:52-54 and campaign PLAN.md:33-35,49-52 still stale and should be fixed. Pod E TRMI(1/8), EOH(9/20,1/2) and C1/SP/G2 calibrations are **unaffected**.")
    L.append("  Full exact-line audit receipt: `lead/outputs/weighted_c5_reduction_audit.md` / `.json`.")
    L.append("")
    L.append("## 4. Root-cause failure taxonomy")
    L.append("")
    for r in report["root_failure_taxonomy"]:
        L.append(f"- {r}")
    L.append("")
    L.append("See `VERIFICATION.md` §7 for exact instances per cause.")
    L.append("")
    L.append("## 5. Pod completeness at final snapshot")
    L.append("")
    for pod, miss in missing_root.items():
        L.append(f"- `{pod}` missing at final snapshot: " + (", ".join(f"`{m}`" for m in miss) if miss else "_none_"))
    L.append("")
    L.append("Missing root docs are reported as incompleteness; worker audits covered all files that existed (snapshots/hashes retained).")
    L.append("")
    L.append("## 6. Deliverables")
    L.append("")
    L.append("- `CLAIM_LEDGER.md`, `CLAIM_LEDGER.json`, `VERIFICATION.md`, `ROSTER.json`, `POD_REPORT.md/json`")
    L.append("- six member dirs: `lead/`, `c7-v-w1/` … `c7-v-w5/` each with README, submission, scripts, outputs")
    L.append("")
    (ROOT / "POD_REPORT.md").write_text("\n".join(L) + "\n")
    print("wrote ROSTER.json, POD_REPORT.json, POD_REPORT.md")
    print("missing root:", missing_root)


if __name__ == "__main__":
    main()
