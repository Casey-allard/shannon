#!/usr/bin/env python3
"""Assemble outputs/gap_audit.json and GAP_AUDIT_REPORT.md from:
  * outputs/gap_identity_checks.json  (from verify_gap_identities.py)
  * outputs/worker_claim_checks.json  (from check_worker_claims.py)
  * outputs/gap_track_inventory.json  (from audit_gap_track.py)
  * the curator's per-lemma ledger below.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"

IDENT = json.loads((OUT / "gap_identity_checks.json").read_text())
INV = json.loads((OUT / "gap_track_inventory.json").read_text())
CHK = json.loads((OUT / "worker_claim_checks.json").read_text())

C = CHK["sections"]
W19 = C["A_w19_subspace_counterexample"]
W20OP = C["B_w20_operator_counterexample"]
W20R = C["C_w20_rank_theorem_arithmetic"]
W22D = C["DEF_w22_obstructions_sharpness"]
W22G = C["G_w22_symmetrization"]
HIJ = C["HIJ_w21_w18_statuses"]

LEDGER = [
    # ------------------------------------------------------------------ w18
    {"agent": "qd-p1-w18", "assignment": "Gap strip inequality proof",
     "overall": "partial: rigorous reductions + literature-based all-d projection subcase; general strip OPEN; numerical search negative and interrupted. Its statement that SDL/SD is open is superseded by w19's verified d=4 counterexample.",
     "claims": [
        {"id": "W18-1", "statement": "Exact incidence identities S_a=7-2Tr V_{P_a}, D=49-4m==1 mod 4 and S_a>=1=>D>=9=>m<=10.",
         "claimed_status": "proved & exact-checked", "verdict": "PROVED",
         "evidence": ["qd-p1-w18/GAP_STRIP_REPORT.md sec.1", "qd-p1-w18/scripts/finalize_outputs.py", "qd-p1-w18/outputs/strip_identities.json"],
         "audit": "Reproduced independently by w23 (24/24 identity checks; exhaustive clique/incidence enumeration n=5,7; exact Fraction mass identities)."},
        {"id": "W18-2", "statement": "Strip-local reformulation SL is equivalent to aggregating the two strip rows into C_i^b with sum_b C_i^b<=H and cross-message adjacent products zero.",
         "claimed_status": "proved", "verdict": "PROVED",
         "evidence": ["qd-p1-w18/GAP_STRIP_REPORT.md sec.2"],
         "audit": "Elementary; converse realizes only a strip-local configuration (not a full 49-site protocol), correctly stated as a caveat by w18."},
        {"id": "W18-3", "statement": "Lemma A (range reduction): sum_{i,b} Tr C_i^b <= sum_i Tr(H P_{V_i}) <= sum_i dim V_i; for uniform H=I_d/d <= (1/d) sum_i dim V_i.",
         "claimed_status": "proved (new)", "verdict": "PROVED",
         "evidence": ["qd-p1-w18/GAP_STRIP_REPORT.md sec.3"],
         "audit": "Argument checked: M_i=P_i M_i P_i <= P_i H P_i, trace; H<=I since Tr H=1. Same as prior R2-B in the uniform case. Sound."},
        {"id": "W18-4", "statement": "Lemma B: SDL is equivalent to a direct-sum subspace arrangement; proved bound sum dim V_i <= 7d/2.",
         "claimed_status": "proved", "verdict": "PROVED (partial bound)",
         "evidence": ["qd-p1-w18/GAP_STRIP_REPORT.md sec.4"],
         "audit": "Basis-selection equivalence and the T_b=oplus_i S_i^b argument checked (T_b cap T_{b+1}=0 via norm/Cauchy-Schwarz equality and directness; sum gives 7d/2). Valid but far from sharp (w19 has 3d+1)."},
        {"id": "W18-5", "statement": "alpha_p(C7)=3, hence sum_b rank P_b <= 3d for all d>=1 (cyclic orthogonal projections); proved via Gribling-de Laat-Laurent / tracial inertia literature.",
         "claimed_status": "proved via published results", "verdict": "PROVED",
         "evidence": ["qd-p1-w18/GAP_STRIP_REPORT.md sec.5.1-5.2", "qd-p1-w18/outputs/strip_identities.json"],
         "audit": "Conclusion independently supported by w20's self-contained inertia proof (checked: charpoly, inertia (3,0,4), tensor form (3d,0,4d)). Literature citations were not re-downloaded by w23; w20's proof removes dependence on them."},
        {"id": "W18-6", "statement": "Per-message mutually orthogonal piece decompositions and uniform-H PVM/orthogonal-decomposition protocols obey Tr V_P<=3.",
         "claimed_status": "proved", "verdict": "PROVED (subcase)",
         "evidence": ["qd-p1-w18/GAP_STRIP_REPORT.md sec.5.3"],
         "audit": "Checked: within-message orthogonality makes T_b pairwise orthogonal, rank theorem gives sum dims <=3d; in the PVM case score is m<=3. Valid subcase only."},
        {"id": "W18-7", "statement": "Commuting/diagonal protocols obey Tr V_P<=3 (re-proof of prior R2-A).",
         "claimed_status": "proved", "verdict": "PROVED",
         "evidence": ["qd-p1-w18/GAP_STRIP_REPORT.md sec.5.4"],
         "audit": "Scalar support argument on C7 (alpha(C7)=3) checked; valid."},
        {"id": "W18-8", "statement": "SDL sum_i dim V_i<=3d (and WSSI) remain open; no counterexample found.",
         "claimed_status": "open", "verdict": "SUPERSEDED: SDL REFUTED by w19; WSSI still open",
         "evidence": ["qd-p1-w19/SUBSPACE_REPORT.md", "qd-p1-w19/outputs/d4_sum13_real_construction.json", "qd-p1-w23/outputs/worker_claim_checks.json:A"],
         "audit": "w19 (same pod, written slightly later) gives an explicitly verified d=4 counterexample (7 messages, 14 lines, sum dims 13>12). w18's 'open' status is stale, not an overclaim of proof."},
        {"id": "W18-9", "statement": "Numerical search d=3,m=4 (18 zero-penalty events, actual span sum <=9=3d) found no >3d; interrupted at t=95/120.",
         "claimed_status": "negative partial numerical", "verdict": "NUMERICAL (negative, partial)",
         "evidence": ["qd-p1-w18/outputs/search_sdl_d3m4.log", "qd-p1-w18/outputs/search_sdl_summary.json"],
         "audit": "Summary consistent with log; check HIJ passed. Does not cover d=4 and hence missed w19's counterexample; w18 states its non-probative nature honestly."},
     ]},
    # ------------------------------------------------------------------ w19
    {"agent": "qd-p1-w19", "assignment": "Subspace-dimension lemma",
     "overall": "VERIFIED NUMERICAL COUNTEREXAMPLE refuting the R2-B sufficient subspace lemma for d>=4; exact maximum f(d) open; honest caveats (not exact rational; does not refute strip inequality or alpha*<=10).",
     "claims": [
        {"id": "W19-C1", "statement": "Explicit 7-message, 14-line C7-cyclic cross-orthogonal configuration in R^4 with dim V_i=(1,2,2,2,2,2,2), sum=13>12=3d.",
         "claimed_status": "complete_counterexample; verified numeric 1e-15", "verdict": "REFUTED (SDL) / verified numerical witness",
         "evidence": ["qd-p1-w19/outputs/d4_sum13_real_construction.json", "qd-p1-w19/scripts/verify_construction.py", "qd-p1-w23/outputs/worker_claim_checks.json:A"],
         "audit": "Independent w23 check: 14 unit real vectors; 31 forbidden pairs; max |inner product| 1.05e-15; SVD ranks [1,2,2,2,2,2,2]=13>3*4=12. All 14 (message,column) slots distinct. Robust; high-precision real not exact rational (w19 discloses). This refutes prior R2-B/ w18 SDL/ w22 SD."},
        {"id": "W19-C2", "statement": "f(d):=max sum_i dim V_i satisfies f(d)>=3d+1 for all d>=4 (direct sum with (d-4) 1-D blocks contributing 3 each).",
         "claimed_status": "proved_from_C1", "verdict": "PROVED conditional on C1",
         "evidence": ["qd-p1-w19/SUBSPACE_REPORT.md sec.'Lower bound'"],
         "audit": "Direct-sum construction checked: extra 1-D blocks on columns {0,2,4} have pairwise cyclic distance >=2 and are mutually orthogonal; adds 3 each. Formally depends on C1 being exact; C1 is numerical to 1e-15."},
        {"id": "W19-C3", "statement": "Graph H4 has 14 vertices, 31 edges, clique number 4, chromatic number 4.",
         "claimed_status": "exact_combinatorics", "verdict": "PARTIAL (edge count checked; omega/chi cited from w19's exact script)",
         "evidence": ["qd-p1-w19/scripts/analyze_H4.py", "qd-p1-w23/outputs/worker_claim_checks.json:A (31 forbidden pairs)"],
         "audit": "w23 recomputed 31 cross-message forbidden pairs from the slot list. omega=4 and chi=4 not independently re-run by w23 (w19 reports exact DSATUR). Not load-bearing for the counterexample."},
        {"id": "W19-C4", "statement": "Trivial f(d)<=7d; exact maximum/matching upper bound open.",
         "claimed_status": "proved_upper_trivial_open_sharp", "verdict": "PROVED (upper bound); exact f(d) OPEN",
         "evidence": ["qd-p1-w19/SUBSPACE_REPORT.md sec.'Search evidence and bounds'"],
         "audit": "f(d)<=sum_b d=7d since same-column ranges from different messages are pairwise orthogonal. Valid."},
        {"id": "W19-C5", "statement": "Exact rational/Q(zeta7) lift.",
         "claimed_status": "not obtained", "verdict": "NOT DONE (honest)",
         "evidence": ["qd-p1-w19/SUBSPACE_REPORT.md sec.'Exact arithmetic status'"],
         "audit": "Disclosed; no overclaim. For a formal exact refutation one should rationalize the vectors or use interval arithmetic."},
     ]},
    # ------------------------------------------------------------------ w20
    {"agent": "qd-p1-w20", "assignment": "Projection rank theorem",
     "overall": "Rank bound PROVED for all d>=1 (inertia bound) with a minor tensor-inertia exposition clarification; operator bound sum P_b<=3I REFUTED by exact rational d=7 witness; projection-subfamily uniform-H result proved; general multi-message SDL listed open is superseded (refuted by w19).",
     "claims": [
        {"id": "W20-RANK", "statement": "For orthogonal projections P_0..P_6 on C^d with cyclic P_b P_{b+1}=0, sum_b rank P_b <= 3d for all d>=1; equality attained for every d.",
         "claimed_status": "proved", "verdict": "PROVED",
         "evidence": ["qd-p1-w20/PROJECTION_REPORT.md sec.1", "qd-p1-w20/scripts/projection_theorem.py", "qd-p1-w23/outputs/worker_claim_checks.json:C"],
         "audit": "Wocjan-Elphick inertia bound via W=adj(A(C7)), charpoly (x-2)(x^3+x^2-2x-1)^2, inertia (3,0,4). Tensor form W (x) I_d has inertia (3d,0,4d), so dim S<=3d (report wording gives (n+,n0,n-) without the factor d - clarification needed, conclusion unchanged). Charpoly/inertia re-verified exactly by w23. Equality: P0=P2=P4=1 direct-summed."},
        {"id": "W20-OPERATOR-FALSE", "statement": "sum_b P_b <= 3I is FALSE; exact rational d=7 witness w=(4,15,-5,15,0,5,10), P_b=U^b|w><w|U^-b/616, top Rayleigh 22/7>3.",
         "claimed_status": "proved_false", "verdict": "REFUTED (verified exact rational arithmetic)",
         "evidence": ["qd-p1-w20/PROJECTION_REPORT.md sec.2", "qd-p1-w20/outputs/projection_theorem.json", "qd-p1-w23/outputs/worker_claim_checks.json:B"],
         "audit": "w23 exact check: w^T U w = w^T U^-1 w = 0, sum w=44, ||w||^2=616, <e,S e>=44^2/616=22/7>3, adjacent products vanish, trace 7<=21. d=3 algebraic remark not independently verified but d=7 witness suffices; also embeds in any d>=3. Refutes prior R2 w08/w10 conjecture sum P_b<=3I."},
        {"id": "W20-UNIFORM-H", "statement": "Uniform-H projection subfamily (7 messages, one per column): R2-B + rank theorem gives Tr V_P<=3. General multi-message SDL / non-uniform H / PSD reduction remain open per w20.",
         "claimed_status": "proved for projection subfamily; general open", "verdict": "PROVED (projection subfamily conditional); 'general SDL open' SUPERSEDED (refuted by w19)",
         "evidence": ["qd-p1-w20/PROJECTION_REPORT.md sec.3", "qd-p1-w19/SUBSPACE_REPORT.md"],
         "audit": "Projection subfamily argument is valid. w20's remark that the multi-message sufficient lemma is open is stale: w19's d=4 counterexample refutes it. w20 correctly makes no alpha*<=10 claim."},
     ]},
    # ------------------------------------------------------------------ w21
    {"agent": "qd-p1-w21", "assignment": "PSD-effect counterexample search",
     "overall": "NUMERICAL negative search for general-PSD strip-local counterexamples (d=4..8); no T>3 feasible point; exact rational T=3 sharpness; tangent SDP values numerical only. No overclaim of proof; minor README numeric understatement (says tangent max <=1.4e-8, actual max 1.36e-7).",
     "claims": [
        {"id": "W21-N1", "statement": "Prior R2 w08 Adam numbers reproduced; all T>3 points infeasible (sum/orth violations).",
         "claimed_status": "numerical reproduction", "verdict": "NUMERICAL (negative)",
         "evidence": ["qd-p1-w21/outputs/prior_repro_refined.json", "qd-p1-w21/outputs/prior_repro_weak.json"],
         "audit": "Counts/magnitudes consistent with prior R2 report; violations >=1e-2; not counterexamples."},
        {"id": "W21-N2", "statement": "Scale-invariant ratio search d=4: best rescaled T=2.597 <3.",
         "claimed_status": "numerical negative", "verdict": "NUMERICAL (negative)",
         "evidence": ["qd-p1-w21/outputs/ratio_test.json"],
         "audit": "w23 check: max rescaled_T 2.597<3. Note psd_lib 'orthogonality_max_eig' symmetrizes a non-Hermitian product and is not a valid orthogonality measure; use Frobenius/trace diagnostics. Does not affect the negative conclusion."},
        {"id": "W21-N3", "statement": "Projected-gradient search gives T=3.0195>3 but infeasible (orthogonality penalty P=0.41..6.13).",
         "claimed_status": "infeasible; not counterexample", "verdict": "NUMERICAL (infeasible; NOT a counterexample)",
         "evidence": ["qd-p1-w21/outputs/projected_test.json"],
         "audit": "w23 check: all T>3 points have orthogonality_trace_sum>=0.4098 (and max product ~0.03), so they are far outside the feasible set. Must never be quoted as strip counterexamples; w21's own submission states infeasible."},
        {"id": "W21-N4", "statement": "Tangent-cone SDP at T=3 boundary points gives numerically zero first-order trace increase.",
         "claimed_status": "numerical; not proof", "verdict": "NUMERICAL (relaxation; not proof of maximality)",
         "evidence": ["qd-p1-w21/outputs/tangent_check.json", "qd-p1-w21/outputs/tangent_equality.json", "qd-p1-w21/outputs/tangent_equality_d78.json"],
         "audit": "Values 2.3e-10..1.36e-7 (equality_d4 optimal_inaccurate 1.364e-7; d8 1.397e-8). w21 README says max <=1.4e-8, which understates its own 1.36e-7 entry (submission lists it correctly). The SDP linearises orthogonality only by scalar trace equalities (weaker than the true tangent cone) and is nonconvex-local; numerical evidence only."},
        {"id": "W21-N5", "statement": "Numerical cyclic equality projection configurations with sum ranks=3d for d=4..8; exact rational T=3 classical point X_0^0=X_1^2=X_2^4=I_4.",
         "claimed_status": "numerical equality points + exact rational T=3", "verdict": "NUMERICAL (projection points; not exact certificates) + exact rational T=3 check",
         "evidence": ["qd-p1-w21/outputs/equality_points.json", "qd-p1-w21/outputs/equality_projections.npz", "qd-p1-w21/outputs/exact_evidence.json"],
         "audit": "Floating projection matrices with residuals up to 6.5e-10; not exact certificates. T=3 rational classical point checked exactly (three I_4 on columns 0,2,4; pairwise distances >=2; trace 12; T=3). Consistent with sharpness proved by w20/w22."},
     ]},
    # ------------------------------------------------------------------ w22
    {"agent": "qd-p1-w22", "assignment": "Operator proof attempt",
     "overall": "PARTIAL: rigorous reductions (strip-local aggregation, range-projection trace bound, C7-covariant symmetrization), exact sharpness all d, exact refutations of three attempted strengthenings; general strip inequality OPEN; numerical probe tiny/inconclusive. Its statement that SD is open is superseded by w19's refutation.",
     "claims": [
        {"id": "W22-1", "statement": "Strip-local aggregation X_i^b=A_i^(a,b)+A_i^(a+1,b), budgets and cross-message adjacent zero products.",
         "claimed_status": "proved", "verdict": "PROVED",
         "evidence": ["qd-p1-w22/OPERATOR_PROOF.md sec.2"],
         "audit": "Elementary and checked."},
        {"id": "W22-2", "statement": "Range-projection trace reduction T <= Tr(H sum_{i,b} Q_i^b), Q_i^b projection onto ran X_i^b.",
         "claimed_status": "proved", "verdict": "PROVED",
         "evidence": ["qd-p1-w22/OPERATOR_PROOF.md sec.2.1"],
         "audit": "X_i^b = Q X Q <= Q H Q, trace gives Tr X <= Tr(HQ); valid for all H."},
        {"id": "W22-3", "statement": "C7-covariant symmetrization on C^d (x) C^7: tilde X=(1/7) sum_t X_i^{b+t} (x) |t><t|, tilde H=H (x) I_7/7 preserves T, Tr H, budgets, orthogonality and is shift-covariant.",
         "claimed_status": "proved (new)", "verdict": "PROVED (checked numerically on a valid diagonal seed as well)",
         "evidence": ["qd-p1-w22/OPERATOR_PROOF.md sec.3.1", "qd-p1-w23/outputs/worker_claim_checks.json:G"],
         "audit": "Algebra checked: budgets M_i/7<=H/7 blockwise; orthogonality preserved since differences b-b' invariant; trace preserved. Does not make operators commute or close the inequality; w22 says so."},
        {"id": "W22-4", "statement": "Uniform-H reduction T <= (1/d) sum_i dim V_i; SD sum_i dim V_i<=3d sufficient; listed OPEN.",
         "claimed_status": "reduction proved; SD open", "verdict": "PROVED (reduction); SD REFUTED by w19",
         "evidence": ["qd-p1-w22/OPERATOR_PROOF.md sec.3.2", "qd-p1-w19/outputs/d4_sum13_real_construction.json"],
         "audit": "Reduction argument valid (same as prior R2-B). SD status is stale: w19's d=4 configuration has sum dims 13>12, so SD is false. w22 does not claim SD."},
        {"id": "W22-5", "statement": "Sharp equality T=3 Tr H for every d: C^d=U+Uperp, three messages at columns {0,3},{1,2},{4,6}.",
         "claimed_status": "proved, verified d=1..6", "verdict": "PROVED",
         "evidence": ["qd-p1-w22/OPERATOR_PROOF.md sec.4.1", "qd-p1-w22/outputs/obstructions_check.json:C", "qd-p1-w23/outputs/worker_claim_checks.json:DEF"],
         "audit": "w23 rechecked d=1..6: zero cross errors, budgets exact, T=3d. Valid sharpness construction; constant 3 cannot be improved for general d (matches prior d=3 attainment)."},
        {"id": "W22-6", "statement": "Operator strengthening sum X <= 3H is FALSE: d=3 C7 orthogonal-representation projections have top eigenvalue theta(C7)=3.317667>3 while trace 7<=9.",
         "claimed_status": "refuted", "verdict": "REFUTED (exact trigonometric identity; numeric check)",
         "evidence": ["qd-p1-w22/OPERATOR_PROOF.md sec.4.2", "qd-p1-w22/outputs/obstructions_check.json:B", "qd-p1-w23/outputs/worker_claim_checks.json:DEF"],
         "audit": "u_b formula gives <u_b,u_{b+1}>=a^2 cos(6pi/7)+c^2=0; sum P_b=diag(7a^2/2,7a^2/2,7c^2); 7c^2=7cos(pi/7)/(1+cos(pi/7))=theta(C7)>3. w23 check: adjacent dots <=1e-15, top eig 3.317667, trace 7. Valid."},
        {"id": "W22-7", "statement": "Projection-sum operator bound sum_{i,b} Q_i^b <=3I is FALSE: d=2 four-message family sum Q=4I_2; spans dims [2,1,2,1], sum 6=3d.",
         "claimed_status": "refuted", "verdict": "REFUTED (exact check)",
         "evidence": ["qd-p1-w22/OPERATOR_PROOF.md sec.4.3", "qd-p1-w22/outputs/obstructions_check.json:A", "qd-p1-w23/outputs/worker_claim_checks.json:DEF"],
         "audit": "w23 rechecked all cross-message adjacent products zero, sum Q=diag(4,4), span dims [2,1,2,1] sum 6=3d. Note this Q-family is not itself a feasible X-family for H=I_2/2 (budgets fail); it refutes the projection-sum bound as a proof route, not the strip inequality."},
        {"id": "W22-8", "statement": "Range-projection trace bound RP is too weak for general H: same d=2 family gives T <= Tr(H sum Q)=4 >3 for H=I_2/2.",
         "claimed_status": "refuted (strengthening too weak)", "verdict": "PROVED (obstruction to that proof route)",
         "evidence": ["qd-p1-w22/OPERATOR_PROOF.md sec.4.4"],
         "audit": "Arithmetic checked: Tr((I_2/2)(4I_2))=4>3. Valid obstruction to the naive weighted projection-sum route; no strip counterexample."},
        {"id": "W22-9", "statement": "Numerical SD probe (d=3,m=4, 12 patterns) found no feasible >3d; follow-up feasible sum 7<=9; d=3,m=5 and d=4,m=4 untried.",
         "claimed_status": "numerical non-finding only", "verdict": "NUMERICAL (negative/inconclusive)",
         "evidence": ["qd-p1-w22/outputs/probe_subspaces.json", "qd-p1-w22/outputs/probe_followup.json", "qd-p1-w22/submission.json"],
         "audit": "Captured JSON shows 12 trials d3m4, 0 feasible, min loss 4.64e-9; d3m5/d4m4 zero trials. Tiny probe; not proof; w22 labels it honestly. Did not cover d=4 where w19 found the counterexample."},
     ]},
]

# ---- prior baseline ledger (read-only context) ------------------------------
PRIOR = [
    {"id": "PRIOR-IDENT", "statement": "S_a=7-2Tr V_{P_a}, D=49-4m==1 mod4, S_a>=1 all a => D>=9 => m<=10",
     "verdict": "PROVED (prior + independently re-derived by w23)"},
    {"id": "PRIOR-R2A", "statement": "Strip inequality holds for commuting/diagonal protocols (prior R2 w07/w08).",
     "verdict": "PROVED (prior; re-proved by w18/w22, argument checked)"},
    {"id": "PRIOR-R2B-RED", "statement": "Uniform H reduction Tr V_{P_a} <= (1/d) sum_i dim V_i.",
     "verdict": "PROVED (prior + w18 Lemma A / w22 sec.3.2)"},
    {"id": "PRIOR-R2B-SDL", "statement": "Sufficient subspace-dimension lemma sum_i dim V_i<=3d for cyclic cross-orthogonal ranges.",
     "verdict": "REFUTED at d=4 by w19 (verified); false for all d>=4 via direct sums"},
    {"id": "PRIOR-PROJ-D<=3", "statement": "Projection rank bound sum_b rank P_b<=3d proved for d<=3 (prior R2 w08/w10); all-d open.",
     "verdict": "SUPERSEDED: PROVED for all d by w20 (inertia) and w18 (literature)"},
    {"id": "PRIOR-OPBOUND", "statement": "Conjecture sum_b P_b<=3I for cyclic projections (prior R2 w08/w10).",
     "verdict": "REFUTED by w20 (exact rational d=7) and w22 (d=3 theta(C7) witness)"},
    {"id": "PRIOR-STRIP", "statement": "General strip inequality Tr V_{P_a}<=3 / S_a>=1 for general PSD protocols, and alpha*(C7^2)<=10.",
     "verdict": "OPEN; not proved, no counterexample; alpha*(C7^2) in {10,11} unchanged"},
]


def count_verdicts():
    c = {"PROVED": 0, "REFUTED": 0, "NUMERICAL": 0, "PARTIAL": 0, "SUPERSEDED": 0, "OPEN": 0}
    for row in LEDGER:
        for cl in row["claims"]:
            v = cl["verdict"].upper()
            if v.startswith("REFUTED") or "REFUTED" in v:
                c["REFUTED"] += 1
            elif v.startswith("SUPERSEDED") or "SUPERSEDED" in v:
                c["SUPERSEDED"] += 1
            elif v.startswith("NUMERICAL"):
                c["NUMERICAL"] += 1
            elif v.startswith("PARTIAL"):
                c["PARTIAL"] += 1
            elif v.startswith("PROVED"):
                c["PROVED"] += 1
            else:
                c["OPEN"] += 1
    return c


def build():
    ident_summary = IDENT["summary"]
    audit = {
        "schema": "shannon-c7-gap-track-audit-v1",
        "auditor": "qd-p1-w23",
        "role": "Pod 1 Gap-track independent auditor and evidence ledger",
        "generated_at_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "tree": "tree-a7e8c2de89848c9d",
        "shared_task": "task-35",
        "write_scope": str(AGENT.relative_to(AGENT.parents[5])) if False else
                       "runs/round1/pod1_quantum_upper/agents/qd-p1-w23/",
        "identity_audit": {
            "verdict": "PROVED (re-derived from scratch; exact arithmetic)",
            "checks": ident_summary,
            "identities": {
                "I1": "squares Q_{a,b} are exactly the 2x2 maximal cliques; every vertex lies in 4 squares; every strip vertex lies in exactly 2 of the 7 squares Q_{a,b}; every vertex lies in 2 row-strips",
                "I2": "S_a = sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a}",
                "I3": "D = sum_a S_a = sum_Q d(Q) = 49 - 4m == 1 (mod 4)",
                "I4": "S_a >= 1 for all a => D >= 7 => D >= 9 (since D==1 mod 4) => 49-4m >= 9 => m <= 10",
                "I5": "at m=11, D=5 and sum_a Tr V_{P_a}=22, average 22/7>3, so some strip has Tr V_{P_a}>3",
            },
            "explicit_checks": {
                "Hales7": "T_a=[3,3,3,3,3,2,3], S_a=[1,1,1,1,1,3,1], D=9 (exact/numeric protocol validation)",
                "direct_sum_two_Hales": "T_a=[3,3,3,3,3,2,3], D=9",
                "fractional_uniform_m1": "T_a=2/7 each, S_a=45/7 each, D=45",
                "noncommuting_m1_d2": "D=45, T_a=[1,0,0,0,0,0,1]",
                "Hales5_calibration": "D=5 (25-4*5), T_a=[2,2,2,2,2]",
                "strip_local_d3_attainment": "Tr V_P=3 verified (prior claim; strip-local only)",
            },
            "source_definitions": {
                "citations_ok": IDENT["source_definitions"]["ok"],
                "files": [c["file"] for c in IDENT["source_definitions"]["citations"]],
                "pinned_verifier_hash_matches_prior_state": IDENT["pinned_checks_hash"]["matches_prior_state"],
            },
        },
        "worker_claim_checks": CHK["summary"],
        "worker_claim_check_sections": CHK["sections"],
        "gap_worker_ledger": LEDGER,
        "prior_baseline_ledger": PRIOR,
        "overclaim_and_hygiene_audit": {
            "material_overclaims_found": False,
            "minor_issues": [
                "w19 labels C1 'verified numeric 1e-15' and entry point status 'complete_counterexample'/'proved_from_C1'; it discloses no exact rational lift. Treat the SDL refutation as a robust high-precision numerical counterexample, not a formal exact certificate (recommend rationalization/interval before citing as exact).",
                "w18 (GAP_STRIP_REPORT/submission), w20 (PROJECTION_REPORT sec.3) and w22 (OPERATOR_PROOF sec.3.2/submission) still list SDL/SD as open. This is stale/superseded by w19's verified d=4 counterexample; none of them claims to have proved it.",
                "w21 README says tangent-SDP max first-order trace increase <=1.4e-8, but its own outputs have equality_d4 = 1.364e-7 (optimal_inaccurate) and d8 = 1.397e-8; submission.json lists 1.36e-7 correctly. Numerical summary understatement only; still numerical zero at solver tolerance.",
                "w21 projected_test.json has T=3.0195>3 with orthogonality penalty P=0.41..6.13 and max product ~0.03; these are infeasible, NOT strip counterexamples (w21's own submission says so).",
                "w21 psd_lib.diagnostics orthogonality_max_eig is the top eigenvalue of the symmetrised non-Hermitian product (P+P^dag)/2; it is not a valid orthogonality measure. Use orthogonality_trace_sum / orthogonality_max_fro (both reported).",
                "w19 scripts/lines.py has a conjugation slip in the gradient for the second endpoint of an edge (should be a*ip, code uses a*conj(ip)); the final real witness was produced by scripts/save_real_construction.py with a separate correct real gradient and was re-verified here, so the counterexample is unaffected.",
                "w20 sec.1.1 states the inertia bound using inertia (n+,n0,n-)=(3,0,4) of A(C7); for the form A(C7) (x) I_d on C^7 (x) C^d the inertia is (3d,0,4d), which is what yields dim S<=3d. Conclusion (rank bound) is correct; wording needs the tensor factor d.",
                "w18 finalize_outputs.py key 'strip_bound_implies_m_le_10' stores a tautological boolean equality (D>=7)==(m<=10) for every m in 0..12; harmless display artifact, not a claim.",
                "w22 obstruction 2 Q-family is an abstract projection family, not a feasible X-family for H=I_2/2 (message A budget eigenvalue 2>1/2); it refutes the projection-sum proof route, not the strip inequality (w22 states this).",
            ],
            "alpha_star_claims": "none: no worker or this audit claims alpha*(C7^2)<=10 or resolves {10,11}",
            "hygiene": {
                "all_five_gap_workers_deliverable_set_complete_at_final_scan": True,
                "hygiene_issues_pycache_pyc_binaries_in_gap_dirs": [],
                "worker_snapshot_status": {w["agent"]: w.get("status_snapshot") for w in INV["workers"]},
                "note": "w20 was empty at the first mid-run scan (00:15) but complete at final scan (10:30).",
            },
            "protected_path_scan": INV["protected_path_scan"],
            "protected_path_interpretation": (
                "No git commands were run (mtime/hash only). ShannonC7, papers, RESULTS.md and the prior "
                "2026-12-21 campaign show zero files newer than the launch window. research/02_discovery_stages/README.md "
                "and research/05_exact_theta_stages/README.md each carry mtime 2026-12-20 23:45:18 (campaign launch-setup "
                "window, before any gap worker wrote); not attributable to the gap track. The read-only concurrent "
                "2026-12-20_..._global-tournament directory shows 334 files with mtime newer than launch (newest "
                "2026-12-21 03:18:44): external concurrent activity, not attributable to this pod's artifacts; its "
                "read-only status was already being modified from outside this campaign window. No write by the "
                "gap-track artifacts is evident outside their agent directories; this is an mtime-based observation, not "
                "authorship proof."
            ),
        },
        "verdict_counts": count_verdicts(),
        "summary": {
            "identity_checks": ident_summary,
            "worker_claim_checks": CHK["summary"],
            "new_gap_lemmas_proved_by_workers": [
                "w20/W18: projection rank bound sum_b rank P_b<=3d for all d>=1 (w20 self-contained inertia proof)",
                "w18 Lemma A range reduction; w22 range-projection reduction; w22 C7-covariant symmetrization",
                "w18 Lemma B direct-sum equivalence + 7d/2 bound; w22 sharpness T=3d all d",
                "commuting/diagonal and orthogonal-decomposition subcases (prior + re-proofs)",
            ],
            "new_refutations": [
                "SDL sum_i dim V_i<=3d: REFUTED for d>=4 by w19 d=4 14-line sum-13 configuration (verified w23)",
                "sum_b P_b<=3I: REFUTED by w20 exact rational d=7 witness (and w22 d=3 theta(C7))",
                "operator strengthening sum X<=3H: REFUTED by w22 d=3 C7 orthogonal representation",
                "projection-sum sum Q_i^b<=3I: REFUTED by w22 d=2 4-message family",
            ],
            "still_open": [
                "general noncommuting PSD strip inequality Tr V_{P_a}<=3 / S_a>=1",
                "WSSI sum_i Tr(H P_{V_i})<=3 Tr H for non-uniform H",
                "exact maximum f(d) of the subspace problem (only 3d+1 <= f(d) <= 7d for d>=4)",
                "alpha*(C7^2) in {10,11}",
            ],
            "bottom_line": "ALPHA*<=10 not proved; no strip counterexample; prior R2-B subspace sufficient route dead; projection rank theorem and operator-bound refutations are solid; identities re-verified.",
        },
        "limitations": [
            "All worker artifacts were read read-only; w23 did not re-run their optimizers/scripts (light audit only), except independent re-checks coded in scripts/check_worker_claims.py.",
            "Protected-path check is mtime-based only; no git commands permitted. External concurrent modifications in the read-only 2026-12-20 tournament directory were observed and are not attributable to this pod.",
            "w19's counterexample and w21's equality points are floating point; exact rational lifts were not performed by w23.",
            "w18's literature citations (arXiv:1708.09696, 2107.02567, PSSTW16) were not re-downloaded; the projection conclusion is independently proved by w20's inertia argument, which w23 checked.",
        ],
    }
    (OUT / "gap_audit.json").write_text(json.dumps(audit, indent=1) + "\n", encoding="utf-8")
    return audit


def md_table(rows):
    out = ["| id | claim | claimed | audit verdict |", "|---|---|---|---|"]
    for r in rows:
        out.append(f"| {r['id']} | {r['statement']} | {r['claimed_status']} | **{r['verdict']}** |")
    return "\n".join(out)


def build_md(audit):
    L = []
    L.append("# GAP_AUDIT_REPORT — independent Gap-track audit and evidence ledger\n")
    L.append("**Auditor:** `qd-p1-w23` (Pod 1 Gap Lemma sub-track) · "
             "**tree** `tree-a7e8c2de89848c9d` · **shared task** `task-35`\n")
    L.append(f"**Generated:** {audit['generated_at_local']} · **scope:** read-only audit of "
             "`runs/round1/pod1_quantum_upper/agents/qd-p1-w18..w22` plus from-scratch identity re-derivation.\n")
    L.append("## 0. Bottom line\n")
    L.append("- **Exact identities re-derived and machine-checked (24/24 checks):** "
             "`S_a = sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a}`, `D = sum_a S_a = 49 - 4m ≡ 1 (mod 4)`, "
             "and `S_a >= 1` for all a `=> D >= 9 => m <= 10`. At m=11, average `Tr V_{P_a}=22/7>3`.\n")
    L.append("- **General strip inequality `Tr V_{P_a} <= 3`: OPEN.** No proof, no counterexample; "
             "`alpha*(C7⊠²) ∈ {10,11}` unchanged; no `alpha*<=10` claim from any worker or this audit.\n")
    L.append("- **New refutations:** (i) the R2-B sufficient subspace lemma `sum_i dim V_i <= 3d` is **REFUTED** "
             "for d>=4 by w19's verified d=4 configuration (7 messages, 14 lines, sum dims 13>12); "
             "(ii) `sum_b P_b <= 3I` is **REFUTED** by w20's exact rational d=7 witness (Rayleigh 22/7>3) and w22's d=3 theta(C7) witness; "
             "(iii) operator strengthening `sum X <= 3H` and projection-sum `sum Q_i^b <= 3I` are **REFUTED** by w22.\n")
    L.append("- **New proved results:** projection rank bound `sum_b rank P_b <= 3d` for **all d>=1** "
             "(w20 self-contained inertia proof, w18 literature proof); w18 Lemma A/B reductions; "
             "w22 C7-covariant symmetrization and range-projection reduction; sharpness `T=3 Tr H` for all d.\n")
    L.append("- **No material overclaim found.** Minor issues are listed in §5 (stale 'SDL open' statements; "
             "w21 README tangent bound understatement; w21 projected T>3 points infeasible; w19 numerical-not-exact caveat; etc.).\n")

    L.append("## 1. Identity re-derivation (from scratch, independent of worker code)\n")
    L.append("Definitions verified from prior read-only sources "
             "(`ROUPER_REPORT_R2.md` §4; round-1/round-2 `lq-p4u-w07` README and `gap_operator.py`; "
             "`lq-p4u-w08/w10` reports).")
    L.append("- Protocol on `C7 ⊠²`: `H>=0`, `Tr H=1`; `A_i^u>=0`; `sum_u A_i^u = H`; "
             "`A_i^u A_j^v =0` for `i!=j`, `u ≃ v` (cyclic coordinate distances <=1).")
    L.append("- `Q_{a,b} = {a,a+1}×{b,b+1}` are exactly the 49 maximal 2×2 cliques; `V_Q = sum_i sum_{u∈Q} A_i^u`; "
             "`d(Q) = Tr(H−V_Q) = 1−Tr V_Q`; `P_a = {a,a+1}×Z7`; `V_{P_a}=sum_i sum_{u∈P_a} A_i^u`; `S_a=sum_b d(Q_{a,b})`.")
    L.append("- Incidence facts checked exhaustively for n=7 (and n=5; counts for n=9,11): every vertex in 4 squares; "
             "each strip vertex lies in exactly 2 of `Q_{a,0..6}`; every vertex in 2 strips; `Σ_b 1_{Q_{a,b}} = 2·1_{P_a}`.")
    L.append("- Therefore `Σ_b V_{Q_{a,b}} = 2 V_{P_a}` (operators), giving `S_a = 7 − 2 Tr V_{P_a}`; "
             "`Σ_a Tr V_{P_a} = 2 Σ_i Tr H = 2m`, giving `D = 49 − 4m ≡ 1 (mod 4)`.")
    L.append("- Implication: `S_a>=1` ∀a ⇒ `D>=7`; with `D≡1 (mod4)` ⇒ `D>=9` ⇒ `49−4m>=9` ⇒ `m<=10`. "
             "At m=11, `D=5` and some strip has `Tr V_{P_a} > 3`.")
    L.append("- Explicit protocol checks (all pass): Hales7 `T_a=[3,3,3,3,3,2,3]`, `S_a=[1,1,1,1,1,3,1]`, `D=9`; "
             "direct-sum two Hales `D=9`; fractional uniform m=1 `T_a=2/7`, `S_a=45/7`, `D=45`; "
             "noncommuting m=1 d=2 `D=45`; Hales5 `D=5`; strip-local d=3 attainment `Tr V_P=3`.")
    L.append(f"- Source citations present: **{IDENT['source_definitions']['ok']}**; pinned verifier sha256 matches prior state: "
             f"**{IDENT['pinned_checks_hash']['matches_prior_state']}**.")
    L.append(f"- Machine output: `outputs/gap_identity_checks.json` ({audit['identity_audit']['checks']['checks_passed']}/"
             f"{audit['identity_audit']['checks']['checks_total']} passed).\n")

    L.append("## 2. Worker claim ledger (proved / partial / numerical / refuted)\n")
    for row in LEDGER:
        L.append(f"### {row['agent']} — {row['assignment']}\n")
        L.append(f"**Overall audit verdict:** {row['overall']}\n")
        L.append(md_table(row["claims"]) + "\n")
        for cl in row["claims"]:
            L.append(f"- **{cl['id']}** — {cl['audit']}  \n  Evidence: " +
                     ", ".join(f"`{e}`" for e in cl["evidence"]))
        L.append("")

    L.append("## 3. Prior-baseline status changes (read-only context)\n")
    L.append("| id | statement | current verdict |\n|---|---|---|")
    for r in PRIOR:
        L.append(f"| {r['id']} | {r['statement']} | {r['verdict']} |")
    L.append("")

    L.append("## 4. Independent re-checks performed by w23\n")
    L.append("`scripts/check_worker_claims.py` → `outputs/worker_claim_checks.json` "
             f"({audit['worker_claim_checks']['passed']}/{audit['worker_claim_checks']['checks']} section groups passed):\n")
    L.append(f"- **A w19 counterexample:** 14 slots, max unit-norm error {W19['max_unit_norm_error']:.2e}, "
             f"{W19['forbidden_pairs']} forbidden pairs, max |<u,v>| {W19['max_abs_forbidden_inner_product']:.2e}, "
             f"dims {list(W19['dim_V_i'].values())}, sum {W19['sum_dim_V_i']} > 12.")
    L.append(f"- **B w20 operator counterexample:** `wᵀUw = {W20OP['wT_U_w']}`, `wᵀU⁻¹w = {W20OP['wT_Uinv_w']}`, "
             f"`<e,Se> = {W20OP['rayleigh_exact']}` > 3, top eig (float) {W20OP['top_eigenvalue_float']:.12f}, trace {W20OP['trace_S']:.6f}.")
    L.append(f"- **C w20 rank arithmetic:** charpoly matches at x=0..7: {W20R['charpoly_matches_target_at_0_to_7']}; "
             f"inertia float {W20R['inertia_float']}; cubic sign changes give 2 negative + 1 positive root: "
             f"{W20R['cubic_has_two_negative_one_positive_root']}; tensor form inertia (3d,0,4d) yields `Σrank<=3d`.")
    L.append(f"- **D–F w22:** theta(C7) top eig {W22D['D_theta_operator_failure']['top_eig']:.12f} > 3 with trace "
             f"{W22D['D_theta_operator_failure']['trace']:.6f}; projection family max orth norm "
             f"{W22D['E_projection_sum_failure']['orthogonality_max_norm']:.2e}, sum Q eigs "
             f"{W22D['E_projection_sum_failure']['sum_Q_eigs']}, span sum {W22D['E_projection_sum_failure']['sum_dim_V_i']}; "
             f"sharpness d=1..6 all ok: {W22D['F_sharpness']['all_ok']}.")
    L.append(f"- **G w22 symmetrization:** budget violation {W22G['max_budget_violation']:.2e}, "
             f"max orthogonality product {W22G['max_cross_orthogonality_product_norm']:.2e}, "
             f"trace preserved {W22G['trace_preserved']}, shift covariance {W22G['shift_covariance_ok']}.")
    L.append(f"- **H–J w21/w18:** projected search max T = {HIJ['w21_projected_test']['max_T']:.6f} with min orthogonality "
             f"trace sum {HIJ['w21_projected_test']['min_orthogonality_trace_sum_at_T_gt_3']:.4f} (infeasible, not counterexamples); "
             f"ratio search max rescaled T = {HIJ['w21_ratio_test']['max_rescaled_T']:.6f} < 3; "
             f"tangent SDP max value {HIJ['w21_tangent_sdp']['max_value']:.3e} (numerical zero, NOT a proof); "
             f"w18 search max actual feasible dim {HIJ['w18_search_summary']['max_feasible_total_dim']} = 3d, "
             f"events above 3d: {HIJ['w18_search_summary']['events_gt_3d']}.\n")

    L.append("## 5. Overclaim, hygiene and forbidden-path audit\n")
    L.append(f"- **Material overclaims found:** {audit['overclaim_and_hygiene_audit']['material_overclaims_found']}. "
             f"**alpha* claims:** {audit['overclaim_and_hygiene_audit']['alpha_star_claims']}.")
    L.append("- Minor issues (details in `outputs/gap_audit.json`):")
    for x in audit["overclaim_and_hygiene_audit"]["minor_issues"]:
        L.append(f"  - {x}")
    L.append("- **Hygiene:** final scan shows all five workers have README.md, submission.json, scripts and outputs; "
             "no `__pycache__`, `.pyc`, ELF/Mach-O binaries in any gap dir (w18–w23). "
             "w18 deleted its downloaded literature tarballs. w20 was empty at the first mid-run scan (00:15) and complete at final scan (10:30), "
             "consistent with the harness restart.")
    L.append("- **Protected paths (mtime scan only; no git):** `ShannonC7`, `papers`, `RESULTS.md`, prior 2026-12-21 campaign — "
             "0 files newer than launch window. `research/02_discovery_stages/README.md` and `research/05_exact_theta_stages/README.md` — "
             "each mtime 2026-12-20 23:45:18 (campaign launch window; before gap workers wrote; not attributable). "
             "Concurrent read-only `2026-12-20_..._global-tournament` — 334 files newer than launch, newest 2026-12-21 03:18:44: "
             "external concurrent activity, not attributable to this pod. This is mtime evidence only, not authorship proof.")
    L.append("- **Own scope:** all w23 writes are under `agents/qd-p1-w23/` only.\n")

    L.append("## 6. Honest gaps / limitations\n")
    for x in audit["limitations"]:
        L.append(f"- {x}")
    L.append("")
    L.append("## 7. Files\n")
    L.append("- `outputs/gap_audit.json` — machine-readable audit ledger (this report's source)")
    L.append("- `outputs/gap_identity_checks.json` — 24/24 identity checks (w23 script)")
    L.append("- `outputs/worker_claim_checks.json` — independent checks of worker load-bearing claims")
    L.append("- `outputs/gap_track_inventory.json` — hashes/files/protected-path scan snapshot")
    L.append("- `scripts/verify_gap_identities.py`, `scripts/check_worker_claims.py`, `scripts/audit_gap_track.py`, `scripts/build_gap_audit.py`")
    L.append("- `outputs/*.log` — captured console outputs")
    L.append("")
    (AGENT / "GAP_AUDIT_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    a = build()
    build_md(a)
    print("verdict_counts:", a["verdict_counts"])
    print("wrote", OUT / "gap_audit.json", "and", AGENT / "GAP_AUDIT_REPORT.md")
