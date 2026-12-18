# W1-OPALG — Operator Algebras and Free Probability (Wave 1 seat memo)

**Seat code:** W1-OPALG · **Timeline/tree:** tree-bba8c42c2ad1a828 / task w1-opalg · **Shared task:** task-9 (claimed, revision 2).  
**Write scope:** research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_OPALG.md — this is the only file written; **no commit**.  
**Date:** 2026-12-17. **Status:** DRAFT for CRO intake; independent grading and duplicate review pending; no status is upgraded silently.

**Truth anchor (unchanged):** 3.258840066218353 ≤ Θ(C₇) ≤ ϑ(C₇)=3.3176672073940954; audited d=700 lower checkpoint 3.2588407547461085; both Θ<ϑ and Θ=ϑ open.

---

## 0. Reading receipt and search record

### 0.1 Files read (full unless a range is given)

- Campaign: research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md:1-39; AMENDMENT_1.md:1-27; CROSSREF_PROTOCOL.md:1-235; WAVE1_SEAT_BRIEFS.md:1-197; HISTORICAL_BASELINE_V2.md (headings; categories B, D, J, L; rows G03-G04, J04-J10; §4 holes); claim_ledger.seed.jsonl (all 38 rows; especially C7-HIST-005, -016, -032, -038); memory/WORKING_STATE.md:1-120, 160-240, 440-569.
- OPALG primary sources: research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md:1-254; research/05_exact_theta_stages/stage29_grand_discovery/phase3_audit/STAGE29_ADVERSARIAL_REPAIR.md:261-268; research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/README.md:1-166 (Tracial_NC definition :70-87; ablations :100-103); research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md:45-97 (Thm B3); research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:1-80; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:1-181 (W8 :113; H1/H4 etc); research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md:44-105 (tracial capacity definition).
- Independent-polynomial / free-cumulant sources: research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_2_WILSON_LOOP_WHOLECUBE_AND_LEEYANG.md:1-40,162-177; research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact_poly.txt:1; research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/leeyang_atlas_part1.json entries C_5xC_5, C_5xC_7, C_7xC_7; research/06_socratic_steps/socratic_step19_blackboard/review/09_stages17-24.md (Ursell/Mayer context); research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md:462-507,488 (OAI-287 free-probability warning).
- External sanity only (untrusted, NOT counted as archive links): arXiv:2401.16518 abstract (quantum independence ≠ classical for a 120-vertex graph; that quantum independence number is a quantum-coclique/colouring parameter, not the tracial projection packing used here); arXiv:2107.02567 abstract (tracial Haemers bound and tracial packing number). No external claim is used as a theorem.

### 0.2 Archive-search record (diagnostic only; NOT a ban)

Read-only SQLite FTS5 queries against memory/ARCHIVE_INDEX.sqlite (snapshot 92,406 chunks) — exact query strings:
free probability; free cumulant; independence polynomial; tracial; noncommutative graph; noncommutative Lovasz; operator algebra; quantum independence number; operator system theta; free entropy; semicircular; random matrices; Schatten OR Haagerup; Voiculescu; Ursell; hard-core; noncrossing; theta ceiling tracial; theta body tracial; tracial moment relaxation Lovasz; tracial rigidity; alpha_tr alpha; free cumulant independence polynomial; Ursell cumulant; noncrossing partition graph; projective packing number; tracial packing number.

Top hits/diagnostics: S29_A_TRACIAL_SPECTRUM.md (tracial NC, free cumulants, Schatten collapse); stage15/seminar/pos1_ub_class6.md (Thm B3 operator-norm collapse to θ); rep_tracial_quantum/README.md (Tracial_NC reconstruction, ablations); WORKING_STATE.md:176 / HISTORICAL_BASELINE_V2.md:380 (Ursell moments, independence-polynomial roots); P2_2_…md:22,172 and p2_2_c7_cubed_exact_poly.txt (exact degree-33 polynomial); OAI_EVIDENCE_CARDS.md:488 (prior free-convolution point 3.266129 fails G4 on C7²); no hits for “noncrossing”, “Ursell cumulant”, “noncrossing partition graph”; “projective packing number”/“tracial packing number” hit only external-literature summaries in the repo.

**Host caveat:** scripts/archive_search.py hardcodes /home/callard/shannon and fails on this macOS host; after the Lead STOP notice I made no further calls to archive_search.py. Earlier queries were read-only sqlite against the pre-wipe snapshot; the Lead repaired the index (92,406 chunks restored) and final targeted queries were read-only. An independent search should be rerun after the repair; this is recorded as a search-integrity caveat, not a blocker.

---

## 1. Result in one screen

| ID | one-line claim | status | role |
|---|---|---|---|
| **W1-OPALG-01** | θ-body domination: the degree-3 anchored tracial moment SDP satisfies Tracial_NC(G) ≤ ϑ(G) for every vertex-transitive G (all-n ceiling W8 for C₇ⁿ). | **CONJECTURE** (theorem candidate; missing θ-body lemma L1) | no-go / ceiling |
| **W1-OPALG-02** | Tracial rigidity (Universe I): α_tr(G)=α(G) for every finite graph G; noncommuting tracial projections never beat the classical independence number. | **CONJECTURE** | structural no-go |
| **W1-OPALG-03** | Free-cumulant (Voiculescu/noncrossing) transform of the independence polynomial: exact rational table n≤3; the free-cumulant positivity/free-infinite-divisibility valuation is REFUTED (κ₄(ν_C5)=−25/16<0) and natural cumulants are not multiplicative. | **REFUTED** (positivity route); exact finite computation **NUMERICAL** | calibration / killed route |

**Theorem candidate** = W1-OPALG-01 (full quantifiers, proof-obligation DAG and missing lemma in §2 and §3.1).  
**Links:** 9 accepted two-way cross-seat cite_ids across 8 distinct target seats (W1-SPEC, W1-CONIC, W1-TENSOR, W1-IT, W1-REP, W1-STAT, W1-WILD, W1-GAME); per-card accepted links: W1-OPALG-01 = 6 (SPEC/CONIC/TENSOR/IT/WILD/GAME), W1-OPALG-02 = 2 (REP/STAT), W1-OPALG-03 = 2 (STAT/IT-02); ≥4 verified exact historical backlinks per card. (CRO must still record these in crossref_graph; message acceptances are not graph records until then.)  
**First test + number:** W1-OPALG-01 kill threshold: n=4 θ⁴=121.15219320529195 vs recorded feasible point 121.14885761, gap **0.003335595292** (2.753227e−5 relative); W1-OPALG-03 cheap run returns κ₄(ν_C5)=−25/16 and p₃/p₄=97/1133 exactly.  
**Unresolved:** θ-body lemma L1 is unproved; no independent verification yet; no corridor movement.

---

## 2. Mechanism cards (Evidence Cards, CROSSREF_PROTOCOL §5)

### 2.1 W1-OPALG-01 — θ-body domination: the degree-3 tracial NC SDP cannot exceed Lovász θ (W8 ceiling)

**Card id:** EV-W1-OPALG-01 · **claim_id:** W1-OPALG-01 · **seat:** W1-OPALG · **wave:** 1 · **date:** 2026-12-17 · **category:** [J, E, B] · **frontier:** F4 (also F2/E-component; F1-adjacent).

**Statement (quantified).** For every vertex-transitive finite graph G, let Tracial_NC(G) be the degree-3 anchored tracial moment SDP of the reconstructed definition (rep_tracial_quantum/README.md:70-87): maximize Nρ₁ over Hermitian M∈C^{A×A} with M⪰0, cyclic A3 identities M(x,y)=M(y−x,−x), boundary M(0,y)=M(x,x)=ρ₂(x), ρ₂ symmetric ≥0 and zero on E(G), and the bordered block L=[[1−ρ₁,(ρ₁1−ρ₂)^T],[ρ₁1−ρ₂,R₂−M]]⪰0, R₂(x,y)=ρ₂(x−y). Then
> **Tracial_NC(G) ≤ ϑ(G).** In particular, for C₇ⁿ: **Tracial_NC(C₇^{⊠n}) ≤ ϑ₇ⁿ for all n≥1.**

**Status:** CONJECTURE (with the conditional theorem candidate of §3.1). **Type:** structural / no-go ceiling. **Sign:** ceiling inequality, no strict-gap direction; if true it refutes L_NC>ϑ₇ and makes the degree-3 tracial route incapable of beating ϑ₇.

**Assumption broken.** W8 / the live extrapolation (WORKING_STATE.md:453): the all-n ceiling Tracial_NC(C₇ⁿ)≤ϑ₇ⁿ is not a theorem and TN4>ϑ₇⁴ is a priori possible. The proposal breaks the hidden assumption that the θ-body/Lovász domination only applies to two-point Gram SDPs (it is claimed to also bound the degree-3 cyclic-anchored moment SDP). It also breaks one-sided reading of the n=2 ablation (drop both constraints =ϑ₇²) as coincidence rather than a theta-body identity.

**Mechanism.** Delete from the Tracial_NC SDP its two extra constraints — the zero pattern ρ₂(d)=0 on E and the cyclic A3 identities — and call the resulting spectrum-affine relaxation R(G). This is a larger feasible set with the same objective Nρ₁. The n=2 ablation records R(C₇²)=11.00691587 = ϑ₇². **Key lemma L1:** for every vertex-transitive G, R(G) is the standard Lovász theta-body SDP (equivalently, the θ-body Gram completion exists with objective λ_max of the θ SDP), so R(G)=ϑ(G). Then feasible-set inclusion gives Tracial_NC(G)≤R(G)=ϑ(G). For C₇ⁿ use the classical multiplicativity ϑ(C₇^{⊠n})=ϑ₇ⁿ. A direct route to L1: exhibit from any feasible (ρ₁,ρ₂,M) a vector in TH(G) by an explicit PSD completion, and apply the Lovász duality theorem for the theta body; the mixed block L is exactly the candidate completion certificate.

**Formal correspondence (four-part ontology; cross-field import of Lovász theta-body, category B→E/J).**
- **OBJECT:** truncated tracial moment functional (ρ₁,ρ₂,M) ↦ the pair of PSD matrices (M,L) (a θ-body spectrahedron point).
- **POSITIVITY SIGN:** M⪰0 and L⪰0 together are the θ-body membership witness; the conclusion is the non-strict ceiling Nρ₁≤ϑ(G). No strictness sign is asserted.
- **COMPLEXITY:** finite SDP of N=7ⁿ variables plus a (1+N)-sized bordered block; weak duality is polynomial-time and gives an exact certificate if L1 is supplied.
- **ARGUMENT SHAPE:** relaxation/spectrahedron inclusion (Tracial_NC feasible set ⊆ R) followed by an equality to the θ SDP (theta-body identification), i.e. an SDP weak-duality no-go — not an analogy.

**Invariant:** sup over the tracial degree-3 moment polytope of Nρ₁ = Tracial_NC(G); compare with the theta-body optimum ϑ(G). The gap 0 = claimed nonnegative.

**Falsifiable consequence.** No feasible point can exceed ϑ. At n=4 the recorded valid feasible point 121.14885761 must stay ≤ϑ₇⁴=121.15219320529195; only 0.003335595292 (2.753227e−5 relative) of headroom exists before the ceiling dies. Predicts every n has a nonnegative gap and the relaxation R(C₇ⁿ) equals ϑ₇ⁿ for all n.

**Falsifier / kill condition.** (conceptual) A vertex-transitive G with R(G)>ϑ(G), i.e. the θ-body identification L1 fails. (measurable, cheapest first) a feasible Tracial_NC point at any n with Nρ₁>ϑ₇ⁿ; the sharpest current target is pushing the n=4 homotopy feasible point 121.14885761 above ϑ₇⁴=121.15219320529195 (do NOT count the infeasible SCS heuristic 121.234920). If found, W1-OPALG-01 is REFUTED and the tracial route's θ-ceiling is reopened.

**Minimal test.** n=4 SDP reconstruction (rep_tracial_quantum/README.md:70-87 and its SDP scripts). Start from the recorded valid feasible point xf (Nρ₁=121.14885761, 99.9972% of ϑ⁴); take the next equality-nullspace predictor/L-BFGS corrector step toward a dual upper bound, or run CLARABEL on the reconstructed n=4 SDP. Pass (ceiling survives): any certified feasible value ≤121.15219320529195 or any dual upper bound ≤ϑ⁴. Kill: any valid feasible point >ϑ⁴ with a positive certificate. Cost reminder: reconstructed n=4 SDP has blocked svec dimension 103,297 (B4-Wedderburn); earlier tight SCS took 3849.6s and CLARABEL 11380.9s; a homotopy step near xf is much cheaper.

**Compute path.** The archived reconstruction is the path: research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/ (r4_homotopy_x / verify_final.py / verify_small.py; cvxpy+CLARABEL environment). In this seat the only executed arithmetic is the threshold check in §4.3 (python3 stdlib). No new solver run was possible on this host (no cvxpy/CLARABEL in the macOS python); recorded honestly.

**path_to_theta.** This mechanism alone is a ceiling, not a strict bound. If proved, L_NC := lim Tracial_NC(C₇^{⊠n})^{1/n} ≤ ϑ₇; the only way it can force Θ<ϑ is a **strict all-n deficit** Tracial_NC(C₇^{⊠n}) ≤ (ϑ₇−ε)ⁿ for some ε>0, giving Θ(C₇) ≤ L_NC < ϑ₇. The observed roots climb **3.0000, 3.2095747, 3.2786394, 3.3176444** (n=1..4) toward ϑ₇=3.3176672, so the conjecture predicts no corridor move; it retires the θ-ceiling extrapolation. If instead a feasible point >ϑ₇ⁿ is found, the tracial relaxation can exceed θ and the route is not even bounded by θ, which would also be a negative for the ceiling (and still not an upper bound for Θ).

**Assumption ledger (required).**

| id | assumption | status |
|---|---|---|
| A1 | θ-body identification R(G)=ϑ(G) for all vertex-transitive G (lemma L1) | **OPEN — missing lemma** |
| A2 | R is a relaxation of Tracial_NC (same objective; only constraints deleted) | definitional, PROVED |
| A3 | ϑ(C₇^{⊠n})=ϑ₇ⁿ (strong-product multiplicativity of θ) | PROVED (classical; baseline B01) |
| A4 | Tracial_NC SDP definition as reconstructed from rep_tracial_quantum/README.md:70-87 | adopted from recorded reconstruction; n=1,2 reproduced there; script not on this host |
| A5 | n=2 ablation value 11.00691587 equals ϑ₇² exactly | recorded NUMERICAL [optimal_inaccurate]; exact dual not re-solved here |
| A6 | n=4 feasible point 121.14885761 is valid (mineig 7.9e−17, eq 0) | recorded NUMERICAL; not re-run in this seat |
| A7 | Tracial_NC is an upper bound on α(C₇^{⊠n}) | accepted from S29/A1.2 definitional relaxation; not re-proved here |
| A8 | The containment Tracial_NC≤R uses same maximization direction and normalisation | definitional check; assume objective Nρ₁ for both |
| A9 | No hidden constraint in R tightening below θ | consequence if A1 holds; independently untested |

**Prior art / historical backlinks (≥3 exact path:line; quotes are exact substrings ≤240 chars; distinct files marked).**
1. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:113 — “**W8.** The tracial all-n ceiling TNₙ≤θⁿ. n=4: 121.148858 < θ⁴=121.152193 (99.9972%). θ⁴ is not a theorem; no all-n upper bound exists.” (W8 states ceiling unproved; relation: extends/settles-open).
2. research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/README.md:103 — “drop both 11.00691587 [optimal_inaccurate] = vartheta_7^2.” (n=2 ablation; relation: extends via the relaxed value).
3. research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/README.md:77 — “(i)   M >= 0 (anchored 3-point moment matrix M(x,y)=tau(P_0 P_x P_y));” (definition; relation: requires).
4. research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md:117 — “**Supermultiplicative Climb Confirmed:** `Tracial_NC(C_7^{\boxtimes n})^{1/n}` climbs `3.0000 -> 3.2096 -> 3.2786`” (observed climb; relation: extends).
5. research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md:135 — “\mathrm{Tracial\text{-}NPA}_k(G_1 \boxtimes G_2) \;\ge\; \mathrm{Tracial\text{-}NPA}_k(G_1)\cdot \mathrm{Tracial\text{-}NPA}_k(G_2)” (supermultiplicativity; relation: extends).
6. memory/WORKING_STATE.md:453 — “**Tracial_NC(C7^n) ≤ θ^n is NOT a theorem.** It was only observed at n=1,2,3 and asserted in code; the Round-5 sentence claiming it recorded in Stage29 is retracted. So TN4 > θ⁴ is a priori possible.” (ceiling explicitly not theorem; relation: extends).
7. research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md:66 — “\Big\|\sum_{v \in V(G)} P_v\Big\|_{\mathcal{A}} \le \vartheta(G)” (operator-norm θ collapse; relation: extends from norm to moment-SDP ceiling).
8. Ledger: C7-HIST-016 [NUMERICAL] tracial n=4 feasible point; C7-HIST-005 [PROVED] Lovász θ.
Files used: WALL_AUTOPSY, rep_tracial README, S29 report, WORKING_STATE, stage15 pos1 (≥2 distinct files). Nearest prior: W8 itself (open, no proof); the n=2 ablation (numerical). Why not identical: no archived claim proves Tracial_NC≤θⁿ; W8 explicitly says not a theorem.

**Cross-seat links (two-way, reply received; reply state accepted).**
| cite_id | target seat/claim | label | reply | reason / source |
|---|---|---|---|---|
| CITE-OPALG-SPEC-01 | W1-SPEC-03 | calibrates | accepted (w1-spec) | W1-SPEC-03 spectral/Schatten+W32.3 window screen supplies θ-boundary calibration for the θ-body ceiling. |
| CITE-OPALG-CONIC-01 | W1-CONIC-02 | calibrates | accepted (w1-conic) | F3 Γ3 / representation-level SOS hierarchy gives theta-body sum-of-squares ceiling context. |
| CITE-TENSOR-OPALG-01 | W1-TENSOR-01 | calibrates | accepted (w1-tensor) | F1 Escape-B crossing-wire SWAP catalyst residual boundary paired with the OPALG spectral-point boundary. |
| CITE-IT-OPALG-01 | W1-IT-02 | calibrates | accepted (w1-it) | nonlinear SDPI / entropy-power all-n ceiling sits beside the θ-body no-go ceiling. |
| CITE-WILD-OPALG-1 | W1-WILD-03 | calibrates | accepted (w1-wild) | geodesic volume-ceiling no-go paired with the OPALG all-n ceiling. |
| CITE-OPALG-GAME-01 | W1-GAME-03 | calibrates | accepted (w1-game) | replica-symmetric overlap / Gibbs stability F4 reading linked to the OPALG all-n θ-body ceiling/stability boundary. |

**Calibration quartet.** C5: **PASS** — Tracial_NC(C₅)=2≤√5 and Tracial_NC(C₅²)=5=ϑ(C₅)² (recorded; equality, no over-kill of α(C₅²)=5 or keyed-flat C₅⁴ since no strictness is claimed). G27: **PASS as ceiling consistency** — imposes Tracial_NC(G₂₇)≤ϑ(G₂₇)=9; the quoted tracial value (H27/G27) 47/7≈6.714≤7<9 is consistent (unverified here); the card is not a separating engine. vac: **PASS** — not an identity/tautology: the θ-body relaxation is non-vacuous (n=2: drop-both gives 11.00691587 while the actual Tracial_NC value is 10.30136962, so the constraints are active); uniform^{⊗k} is classical and does not witness the ceiling. prior: **PASS (author) with caveat** — exact queries above; nearest prior W8 open; independent CRO/RT-PA verdict pending. W32.3: N/A (ceiling, not a Δ(G) spectral point; no complement-sacrifice claim).

**Dependencies.** C7-HIST-005 (PROVED θ) and the recorded definition/data C7-HIST-016 (NUMERICAL). No unproved premise other than the theorem candidate itself.  
**Grader.** Verification Lead (VER) / independent seat not the author; CRO or RT-PA for dup_check; red-team counterexample team for the n=4 threshold.  
**Evidence.** EV-W1-OPALG-01: arithmetic below (θ, θ⁴, gap); S29 values; repr README ablations; no new solver run.  
**Novelty / dup_check block (author fill; independent verdict PENDING).**
- queries: the §0.2 list (plus theta ceiling tracial; theta body tracial; tracial moment relaxation Lovasz; tracial rigidity; alpha_tr alpha).
- hits: W8 WALL_AUTOPSY:113; WORKING_STATE:453; S29 table; README ablation 103; no prior theta-body inclusion claim.
- object_key: “SDP-SPECTRAHEDRON | POSITIVITY=PSD ceiling ≤theta | COMPLEXITY=polynomial-size SDP | ARGUMENT=theta-body inclusion + weak duality”.
- aliases: theta-body domination, tracial NC theta ceiling, W8 ceiling.
- nearest_prior: W8 (open), S29 Theorem S29-A1.3 values, rep README n=2 ablation.
- reviewer: “CRO / RT-PA (independent, pending)”; verdict: “candidate NOVEL/EXTENDS (author assessment); not confirmed”.
- merge_into: null.
**Decision:** draft (CRO intake pending).

---

### 2.2 W1-OPALG-02 — Tracial rigidity (Universe I): α_tr(G)=α(G)

**Card id:** EV-W1-OPALG-02 · **claim_id:** W1-OPALG-02 · **seat:** W1-OPALG · **wave:** 1 · **date:** 2026-12-17 · **category:** [J, B, L] · **frontier:** F4.

**Statement (quantified).** For every finite graph G,
> **α_tr(G) = α(G),** where α_tr(G)=sup over finite tracial von Neumann algebras (M,τ), τ normalized (τ(1)=1), of Σ_{v∈V(G)} τ(P_v) over orthogonal projections P_v=P_v*=P_v² with P_uP_v=0 whenever u∼_G v.

Equivalently: a tracial projection system can never exceed the classical independence number. (Universe II — a finite-n or asymptotic strict tracial gain — is denied.)

**Status:** CONJECTURE. **Type:** structural no-go/rigidity. **Sign:** equality, no strict separation expected; implies Θ_tr(C₇)=Θ(C₇).

**Assumption broken.** The “Universe II / quantum gain” expectation that noncommuting tracial projections beat classical independent sets (the live alternative in S29 §139: “Universe I vs II”). Also the extrapolation that the 121.148858→θ⁴ sequence is approaching a strict gap. The card asserts Universe I uniformly in G, a stronger statement than the recorded finite-rank elimination data.

**Mechanism.** For a tracial family, each clique C contributes Σ_{v∈C}τ(P_v)≤1 (edge-orthogonal projections are orthogonal). For perfect graphs the fractional clique cover number equals α, giving α_tr≤χ̄_f(G)=α at once. For non-perfect G (C₇, C₇², ...), one must replace fractional cover by an all-n modular-lattice/rounding argument: in the projection lattice of a finite factor, Kaplansky's modular law gives inequalities of the same type as the n=1 proof of Stage27 Thm 1.2 (α_tr(C_{2k+1})=k, α_tr(complement C₇)=2 with commutative rigidity). The open step is to tensor/iterate that modular-lattice induction to C₇ⁿ without losing a factor. An equivalent rounding formulation: from a tracial projection system construct a classical independent set with |I|≥Στ(P_v) (a quantum-to-classical rounding lemma).

**Formal correspondence.**
- **OBJECT:** family of pairwise orthogonal-on-edges projections in a finite tracial von Neumann algebra (a tracial packing).
- **POSITIVITY SIGN:** tracial weights 0≤τ(P_v)≤1 and edge orthogonality; structural equality (not a strict bound).
- **COMPLEXITY:** infinite-dimensional projection packing (non-convex, non-SDP); finite-r versions are projectors in M_r(C).
- **ARGUMENT SHAPE:** modular-lattice induction + fractional clique cover/rounding (operator-algebraic analogue of Hall/rounding); no analogy-only.

**Invariant:** α_tr(G), the tracial packing number; reference α(G). Claimed difference zero.

**Falsifiable consequence.** Predicts α_tr(C₇²)=10 (so the degree-3 value 10.30136962 and the certified Tracial-NPA₂ upper bound 10.0670168 are not achievable), α_tr(H₇)=9, α_tr(C₇³)=33, α_tr(G₂₇)=6, α_tr(C₅^{⊠2m})=5ᵐ; and that **no** O(r) or II₁ projection system exceeds α. If no explicit counterexample is found, Θ_tr(C₇)=Θ(C₇).

**Falsifier / kill condition.** An explicit (M,τ) and projections P_v with Στ(P_v)>α(G). Smallest live targets: (i) C₇² with value>10 — recorded elimination only rules out matrix ranks r≤14 via the certified UB 10.0670168<10+1/r (threshold arithmetic in §4.2), so r≥15 is first admissible (Stage29 O(16) search hit loss=2/3 walls but is not a proof); (ii) H₇>9; (iii) C₇³>33; (iv) any II₁-factor construction. A single finite matrix counterexample immediately kills the all-G statement.

**Minimal test.** Check the rounding thresholds and the archived eliminations: the snippet in §4.3 gives True for r≤14, False for r≥15. Then a numerical/projection search in increasingly large O(r)/U(r) at r≥15 is the cheapest test; the recorded r=16, 20 walls are negative finite evidence only, not proof. Cost: small matrix stationarity searches CPU-minutes to hours (recorded: O(r) warm start; r=16 deep 4000 iterations).

**Compute path.** Reproduce elimination arithmetic (§4.3) with stdlib python; any new search would use the recorded rep_tracial_quantum/ scripts/environment. No new search was run here.

**path_to_theta.** If α_tr=α for all finite G then Θ_tr=Θ (Fekete), so the tracial programme cannot separate Θ from θ; it is a no-go for the whole tracial route, not a bound engine. If a counterexample exists (Universe II) the route remains alive only if a strict all-n deficit Θ_tr<θ is proved; the conjecture predicts neither a strict bound nor a gain. The conditional corridor path is: prove a strict all-n deficit Θ_tr<θ; no such argument exists.

**Assumption ledger.**
| id | assumption | status |
|---|---|---|
| A1 | α_tr defined with normalized tracial state and edge-orthogonal projections (as in S29 §1) | definitional |
| A2 | perfect graphs have α_tr=α by fractional clique cover | PROVED here in 3 lines (elementary) |
| A3 | finite-r elimination r≤14 from certified Tracial-NPA₂ UB 10.0670168 | recorded NUMERICAL; not independently re-solved here |
| A4 | “Universe I at finite n” evidence (n≤4, H7, twisted tori) | recorded numerical/structural evidence, not a theorem |
| A5 | no counterexample in archive or external tracial-Haemers literature found | search/pending |
| A6 | A finite counterexample would be a genuine graph with quantum coclique advantage; quantum independence (Godsil–Sobchuk) is a different parameter | external note only, not a theorem |
| A7 | If true, Θ_tr=Θ and no corridor movement | conditional consequence |

**Prior art / historical backlinks.**
1. research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md:139 — “point strongly to **`Universe I`** ($\alpha_{\mathrm{tr}} = \alpha$ at finite $n$).” (Universe I/II open; relation: extends).
2. research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md:75 — “ALL $r$ (`\alpha_{\mathrm{tr}} = 3` by hand!)” (C₇ α_tr=3; relation: extends).
3. research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:24 — “n=1..4 values 3.000000, 10.30136962, 35.24365523, ≥121.148858.” (n=1..4 values; relation: extends).
4. research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:12 — “This is **99.9972% of θ⁴=121.152193205**” (near-θ⁴ point; relation: extends).
5. research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md:66 — “\Big\|\sum_{v \in V(G)} P_v\Big\|_{\mathcal{A}} \le \vartheta(G)” (θ collapse context; relation: extends).
6. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:390 — “The archive has no positive free-probability or random-matrix bound beyond the ≤θ collapse” (archive has no positive free-probability bound; relation: extends).
7. Ledger: C7-HIST-016 [NUMERICAL], C7-HIST-038 [PROVED] tracial complement separation.
Nearest prior: S29 “Universe I” evidence and Stage27 Thm 1.2; not stated as an all-G conjecture with this scope. Why new: finite-n eliminations are numeric; no all-n equality claim exists.

**Cross-seat links.**
| cite_id | target | label | reply | reason |
|---|---|---|---|---|
| CITE-OPALG-REP-01 | W1-REP-03 | extends | accepted (w1-rep) | Bₙ-Wedderburn/type-limit finite-n tracial calibration extends to the n-uniform rigidity claim. |
| CITE-OPALG-STAT-01 | W1-STAT-03 | calibrates | accepted (w1-stat) | Lee–Yang/real-rootedness no-go card calibrates the same tracial/Lee–Yang boundary (w1-stat also lists W1-OPALG-02). |

**Calibration quartet.** C5: **PASS** — α_tr(C₅)=2=α(C₅); α_tr(C₅²)=5=α(C₅²) (recorded exact); no over-kill. G27: **N/A** — structural conjecture, not an all-n bound engine; G₂₇ is a falsifier target (predicts α_tr(G₂₇)=6; unverified). vac: **PASS** — equality is not tautological; uniform/classical systems attain α only, and the conjecture is a genuine constraint on noncommuting projections. prior: **PASS (author)** with caveat; queries §0.2; independent review pending. W32.3: N/A (no Δ(G) spectral point).

**Dependencies.** C7-HIST-016 (NUMERICAL), C7-HIST-038 (PROVED); definitions from S29.  
**Grader.** VER/independent seat; CRO/RT-PA.  
**Evidence.** EV-W1-OPALG-02: recorded α_tr(C5)=2, α_tr(C7)=3, α_tr(C7²)∈[10,10.0670168], perfect-graph 3-line proof, elimination arithmetic.  
**Novelty / dup_check block.** queries: §0.2 plus tracial rigidity; alpha_tr alpha; projective packing number; tracial packing number. hits: S29:139; Step23:24; WALL:113; OAI-287; no explicit α_tr=α theorem. object_key “PROJECTION-PACKING | POSITIVITY=normalized trace | COMPLEXITY=infinite-dimensional | ARGUMENT=modular-lattice rounding”. reviewer pending; verdict candidate NOVEL/EXTENDS. **Decision:** draft.

---

### 2.3 W1-OPALG-03 — Free-cumulant transform of the independence polynomial: exact invariants and a REFUTED positivity hope

**Card id:** EV-W1-OPALG-03 · **claim_id:** W1-OPALG-03 · **seat:** W1-OPALG · **wave:** 1 · **date:** 2026-12-17 · **category:** [J, C, B] · **frontier:** F4.

**Statement (exact; per instance).** For a graph G whose independence polynomial I_G(z)=Σ_{k=0}^{α} i_k z^k has real negative roots −r_j (recorded for C₅,C₇,C₅²,C₇²,C₇³ in the cited exact data), define the standard Mayer–Ursell moments
> p_n(G) := −n [zⁿ] log I_G(−z) = Σ_{j=1}^{α} r_j^{−n},
and the empirical root probability measure ν_G := α^{−1} Σ_j δ_{1/r_j}. Let κ_n(ν_G) be the free cumulants defined by Möbius inversion on noncrossing partitions, p_n/α = Σ_{π∈NC(n)} ∏_{B∈π} κ_{|B|}. Then the exact rational values in Table A (n≤7) hold.

**Status:** **REFUTED** for the positivity/free-infinite-divisibility candidate; the exact finite computation is **NUMERICAL/exact** pending independent rerun. **Type:** calibration/computation + no-go. **Sign:** no bound; the kill is negative.

**Assumption broken.** The hope that the free-cumulant transform of the natural independence-polynomial root measure gives a nonnegative (free-infinite-divisible) / multiplicative valuation that could be a new spectral point. Refuted already at the first nontrivial value: κ₄(ν_C5)=−25/16<0. Also refuted: multiplicativity of the raw-moment free cumulants at order 2 (κ₂(C₅)=−10, κ₂(C₇)=−28, product 280, but κ₂(C₅⊠C₇)=−910).

**Mechanism.** Compute p_n exactly from the integer coefficients via the log derivative; compute free cumulants by NC-partition recurrence; test sign and multiplicativity. This is the literal “free-cumulant expansion of the independence polynomial” probe requested by the W1-OPALG brief, performed exactly with rational arithmetic from the archived exact C₇³ polynomial and the atlas C₅²/C₅×C₇/C₇² polynomials. Table A (exact Fractions):

| G | p₁,p₂,p₃,p₄ | κ₁,κ₂,κ₃,κ₄ (ν_G) | κ₅,κ₆,κ₇ (ν_G) |
|---|---|---|---|
| C₅ | 5,15,50,175 | 5/2, 5/4, 0, −25/16 | 0, 125/32, 0 |
| C₇ | 7,21,70,245 | 7/3, 14/9, −7/27, −98/81 | 245/243, 196/243, −2401/729 |
| C₅⊠C₅ | 25,225,2425,28325 | 5,20,60,40 | −1365,−11600,−33250 |
| C₅⊠C₇ | 35,315,3395,39655 | 5,20,60,40 | −1100,−8360,−21705 |
| C₇⊠C₇ | 49,441,4753,55517 | 49/10,2009/100,7791/125,104419/2000 | −10597083/12500,−2969927191/500000,−10844985907/625000 |
| C₇³ | 343,9261,316246,11966241 | 343/33,187964/1089,110623331/35937,61070715076/1185921 | 28543743473000/39135393,2794767340289722/430489323,−85296846615463301/1291467969 |

Exact identities from the run: p₃/p₄ = 2425/28325 = 4753/55517 = 97/1133 exactly for both C₅² and C₇²; p₁,p₂ are ⊠-multiplicative (p₁=N; p₂=N(Δ+1)); p₃ is not multiplicative (p₃(C₅)=50 vs p₃(C₅)²=2500 vs p₃(C₅²)=2425). The archived note WORKING_STATE.md:176 (“p₃/p₄ ratios match … first split at p₅”) is exactly reproduced for the ratio; the parenthesised decimal pair (0.97, 0.924898) quoted there is NOT the value of this normalization (ours is 0.0856134…, equal for both); flagged as a normalization discrepancy to be reconciled by CRO/archivist.

**Formal correspondence.**
- **OBJECT:** empirical root measure ν_G = α^{−1}Σδ_{1/r_j} of the independence polynomial (equivalently the formal moment sequence p_n).
- **POSITIVITY SIGN:** free cumulants via NC-partition Möbius inversion; the tested sign claim κ_n≥0 fails; no positivity-preserving valuation.
- **COMPLEXITY:** exact rational arithmetic on integer coefficients, O(n²) per graph; ≤ms.
- **ARGUMENT SHAPE:** free-probability moment–cumulant transform + explicit counterexample kill (not an analogy; the formula is the standard Speicher NC transform).

**Falsifiable consequence.** The Table A rational values reproduce exactly from the stated archived inputs; κ₄(ν_C5)=−25/16<0 and κ₂(C₅⊠C₇)=−910≠κ₂(C₅)κ₂(C₇)=280. Any different value would falsify the computation.

**Falsifier / kill condition.** Arithmetic error in the CP-OPALG-01 script, or (for the wider hope) a *renormalized* free-cumulant functional φ that is multiplicative and satisfies φ(C₇)<ϑ₇ with the W32.3 window; none is known, and the natural one is already killed. This card is a no-go, not a bound.

**Minimal test / compute path.** CP-OPALG-01 in §4.4: exact command from the repo root (stdlib only; CPU, <1 s); inputs: p2_2_c7_cubed_exact_poly.txt:1, leeyang_atlas_part1.json (keys C_5xC_5, C_5xC_7, C_7xC_7), cycle closed forms for C₅,C₇. Expected output: Table A and “PASS p3/p4=97/1133” and “FAIL kappa4(C5) = -25/16 < 0”. No repo artifacts written; output lives in this memo (artifact path = this section). Independent rerun by VER.

**path_to_theta.** Only conditional: if a scalar φ built from a multiplicative cumulant-type invariant were multiplicative and φ(C₇)<ϑ₇ with φ(C₅)=√5 and φ(C₇bar)∈(2.1099,√5], it would be a point of Δ(G) and force Θ(C₇)≤φ(C₇)<ϑ₇ (W32.3). The natural free-cumulant candidates fail positivity/multiplicativity at the values above, and the raw-moment cumulants fail at order 2; no live path. Missing lemma for any revival: a nonlinear renormalization φ making the cumulant invariant multiplicative and below θ; none is claimed.

**Assumption ledger.**
| id | assumption | status |
|---|---|---|
| A1 | standard Ursell moments p_n=−n[zⁿ]log I_G(−z) (Mayer–Viennot convention) | definitional; matches Stage18 Mayer–Ursell cluster convention; recurrence implemented |
| A2 | I_G real-negative-rooted on the six listed graphs | recorded NUMERICAL (C5,C7 exact; C5²,C7² real-rooted in atlas; C7³ quadruple-certified in Stage37 P2.2) |
| A3 | empirical root measure ν_G has equal weights 1/α | chosen definition; free cumulants depend on it |
| A4 | exact C7³ coefficient list from p2_2_c7_cubed_exact_poly.txt | recorded exact (Stage37); used as data, not re-certified here |
| A5 | C5²/C5×C7/C7² coefficients from leeyang_atlas_part1.json | recorded exact; used as data |
| A6 | archived decimal pair (0.97,0.924898) differs from our p₃/p₄ normalization | flagged discrepancy; does not affect the exact equality p₃/p₄=97/1133 |

**Prior art / historical backlinks.**
1. memory/WORKING_STATE.md:176 — “Ursell moments `p_1, p_2` are exact $\boxtimes$-multiplicative; `p_3/p_4` ratios match identically on `C_5^2` vs `C_7^2`” (Ursell moments; relation: extends/computes).
2. research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_2_WILSON_LOOP_WHOLECUBE_AND_LEEYANG.md:22 — “we computed ALL 34 exact integer coefficients of $I(C_7^{\boxtimes 3}, z)$ (`343` vertices, degree `33`” (exact C7³ polynomial; relation: requires).
3. research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_2_WILSON_LOOP_WHOLECUBE_AND_LEEYANG.md:172 — “Extracting $\ln I(C_7^{\boxtimes 3}, z) = \sum_{k \ge 1} a_k z^k$ from our $i_0 \dots i_7$ gives” (Mayer coefficients; relation: extends).
4. research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md:180 — “**(Non-Multiplicativity of Free Cumulants under $\boxtimes$):**” (free cumulants not ⊠-multiplicative; relation: extends).
5. research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md:178 — “**$C_7$ in $M_3(\mathbb{C})$:** eigenvalues `[3.317667, 1.841166, 1.841166]`, Voiculescu cumulants $(\kappa_1, \kappa_2, \kappa_3, \kappa_4) = (2.333333,\; 0.484457,\; +0.238434,\; -0.117349)$” (Lovász umbrella cumulants; relation: calibrates).
6. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md:488 — “`free_prob_mult_conv_B_star` hits 3.266129 on C7 (G1–G3 PASS) but fails G4 on `C7^{⊠2}`” (prior free-convolution failure; relation: extends the no-go).
7. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:380 — “| J04 | **NUMERICAL** | Hard-core independence polynomial I(C₇^⊠n,z) is negative real-rooted on C₅, C₇, C̄₇, C₇×C̄₇, C₇², G27; Ursell moments p₁,p₂ multiplicative, p₃/p₄ match C₅² and C₇²” (J04 rootedness/Ursell status; relation: extends).
8. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:390 — “The archive has no positive free-probability or random-matrix bound beyond the ≤θ collapse” (no positive free-probability bound; relation: extends).
9. research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact_poly.txt:1 — “POLY C_7^3 DEG 33 COEFFS 1 343 54194 5242755 348220117” (exact coefficients; relation: requires).
10. Ledger C7-HIST-032 [NUMERICAL] hard-core roots/Ursell.
Nearest prior: S29-A2.2 free-cumulant nonmultiplicativity (for Lovász umbrellas), WORKING_STATE:176 Ursell moments, OAI-287 free convolution 3.266129. Why new: no prior free-cumulant expansion of the independence-polynomial root measure; no prior exact table or positivity refutation.

**Cross-seat links.**
| cite_id | target | label | reply | reason |
|---|---|---|---|---|
| CITE-OPALG-STAT-01 | W1-STAT-03 | calibrates | accepted (w1-stat) | W1-STAT-03 Lee–Yang/real-rootedness no-go; exact I(C₇ⁿ,z) coefficients/roots calibrate the Ursell moments. |
| CITE-IT-OPALG-02 | W1-IT-02 | calibrates | accepted (w1-it) | nonlinear SDPI / entropy-power response functional paired with the free-cumulant/Ursell nonlinear invariant (distinct cite from W1-IT-02↔W1-OPALG-01). |

**Calibration quartet.** C5: **PASS as calibration data** — C₅ gives κ₄=−25/16<0 and is included; no over-kill because no bound is asserted. G27: **N/A** — no G27 coefficients used; the recorded real-rootedness observation includes G27 (WORKING_STATE:176) but the card makes no bound. vac: **PASS** — computation is non-vacuous: free cumulants are not moments and the positivity test fails; no tautology. prior: **PASS (author)** with caveat; queries §0.2; nearest prior listed.

**Dependencies.** Exact coefficients from Stage37 P2.2 and atlas JSON (recorded; independent rerun in CP-OPALG-01). No unproved premise used for the finite tables.
**Grader.** VER/independent seat; CRO/RT-PA; independent rerun of CP-OPALG-01 required.
**Evidence.** EV-W1-OPALG-03: Table A, CP-OPALG-01 output; positivity counterexample.
**Novelty / dup_check block.** queries §0.2. hits: S29:180, WORKING_STATE:176, P2.2:22/172, OAI:488; no prior free-cumulant-of-independence-polynomial hit; Ursell cumulant and noncrossing partition graph returned zero. object_key “NC-CUMULANT-TRANSFORM | POSITIVITY=refuted | COMPLEXITY=exact rationals | ARGUMENT=counterexample kill”. reviewer pending; verdict candidate NOVEL. **Decision:** draft.

---

## 3. Theorem candidate and proof obligations

### 3.1 Theorem candidate T-OPALG-1 (claim W1-OPALG-01)

**Exact statement.** For every vertex-transitive finite graph G, the degree-3 anchored cyclic tracial moment SDP value obeys Tracial_NC(G) ≤ ϑ(G). Hence for all n≥1, Tracial_NC(C₇^{⊠n}) ≤ ϑ₇ⁿ = (7cos(π/7)/(1+cos(π/7)))ⁿ.

**Hypotheses.** (H1) G vertex-transitive with adjacency E and Fourier-consistent definition of Tracial_NC as in rep_tracial_quantum/README.md:70-87. (H2) θ-body identification lemma L1: the relaxation R(G) obtained by deleting the zero-pattern ρ₂|_E=0 and cyclic A3 constraints has optimum ϑ(G). (H3) ϑ(G^n)=ϑ(G)^n for C₇. (H4) feasible-set inclusion Tracial_NC⊆R.

**Proof-obligation DAG.**
- O1 [given/definition] Write Tracial_NC SDP and R as above. Feasibility set inclusion Tracial_NC⊆R; same objective Nρ₁. Thus Tracial_NC≤R. (trivial)
- O2 [PROVED classical] ϑ(C₇^{⊠n})=ϑ₇ⁿ. (strong-product multiplicativity; baseline B01)
- O3 [MISSING LEMMA L1] For every vertex-transitive G, R(G)=ϑ(G). Sub-obligations: (a) construct a θ-body Gram matrix/dual from any feasible (ρ₁,ρ₂,M), using the bordered block L; (b) prove the reverse inequality (θ-body feasible point extends to R). The recorded n=2 ablation (R=11.00691587=ϑ₇²) is the only numerical support at n≥2.
- O4 [assembly] Tracial_NC(G)≤R(G)=ϑ(G) for all n; with O2, Tracial_NC(C₇^n)≤ϑ₇ⁿ.
- O5 [falsification target] test n=4 gap: find feasible Nρ₁>ϑ₇⁴=121.15219320529195 or prove dual ≤.

**Missing lemma (exact).** L1: “For every vertex-transitive finite G, the SDP obtained from the Tracial_NC definition by dropping ρ₂(d)=0 on E(G) and the cyclic A3 equalities has optimal value ϑ(G).” Equivalently: the θ-body Gram-completion theorem applies to this anchored mixed block SDP. This is the single load-bearing unproved step.  
**Dependency list:** S29 definition (recorded); C7-HIST-005 (PROVED θ); C7-HIST-016 (NUMERICAL n=4 feasible point); no circular dependencies. **Grader:** Verification Lead / independent theorem referee; Formal Proof Lead if it becomes Lean-ready.

---

## 4. Pre-registered kill tests and reproducible computation

### 4.1 Pre-registered kill test KT-OPALG-01 (for T-OPALG-1)

**Exact test.** Re-solve/re-run the n=4 reconstructed Tracial_NC SDP (rep_tracial_quantum definition) starting from the recorded valid feasible point xf with objective Nρ₁=121.14885761; take homotopy predictor/corrector steps toward larger Nρ₁ and/or obtain a certified dual upper bound. **Pass threshold (card survives):** every certified feasible value ≤ ϑ₇⁴=121.15219320529195, equivalently the current gap 0.003335595292 (2.753227e−5 relative) cannot be closed. **Fail/kill threshold:** a valid feasible point with Nρ₁>121.15219320529195 certified within tolerance (positive margin > numerical error), or an exact rational feasible point; then W1-OPALG-01 is REFUTED. **What it kills:** the θ-ceiling conjecture and the quiet reading of the tracial route. **Cost:** recorded n=4 B4-Wedderburn SDP: 20 irreps, 75+75 blocks, svec dim 103,297, max block 60; prior SCS 3849.6s / CLARABEL 11380.9s; a local homotopy step is cheaper. **Status here:** NOT RUN in this seat (no cvxpy/CLARABEL on this host); arithmetic threshold pre-registered and frozen in §4.3. Recorded but invalid SCS heuristic 121.234920 is NOT evidence.

### 4.2 Pre-registered kill test KT-OPALG-02 (for W1-OPALG-02)

**Exact test.** At C₇², using the recorded certified Tracial-NPA₂ upper bound UB=10.0670168, check which finite matrix ranks r can still realize a value>10: a value>10 would need ≥10+1/r. The snippet in §4.3 prints True (cannot exceed) for r≤14, False for r≥15. Then search for actual projections in M_r(C) (r≥15) or a II₁-factor system with Στ(P_v)>10; equivalently H₇>9 or C₇³>33. **Pass (conjecture survives):** no explicit system above α. **Fail/kill:** any explicit projections with Στ(P_v)>α(G) (certified ranks/traces or a factor identity). **Cost:** small O(r)/U(r) stationarity searches CPU-minutes; recorded r=16 (161/16=10.0625) and r=20 (181/20=9.05) hit O(1) walls. **Status:** threshold arithmetic run below; no new projection search run.

### 4.3 Threshold arithmetic actually run (stdlib; reproducible)

Command (from repo root):
~~~
python3 -B - <<'PY'
import math
th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print(th, th**4, 121.15219320529195-121.14885761)
print((121.15219320529195-121.14885761)/121.15219320529195)
ub=10.06701680
print([(r, ub < 10+1/r) for r in (14,15,16)])
PY
~~~
Result: th=3.317667207394096; th⁴=121.15219320529195; gap=0.003335595291957816; relative=2.7532273281307106e−05; [(14, True), (15, False), (16, False)].

### 4.4 Small reproducible compute path CP-OPALG-01 (free-cumulant/Ursell table)

Run from the repo root (pure stdlib, CPU, <1 s; no repo file written):
~~~
python3 -B - <<'PY'
from fractions import Fraction
import json, math

def ursell(coeffs,K=7):
    a=[Fraction(c)*((-1)**k) for k,c in enumerate(coeffs)]
    D=[Fraction(0)]*(K+1)
    for n in range(1,K+1):
        rhs=n*a[n] if n<len(a) else 0
        D[n]=rhs-sum(D[j]*a[n-j] for j in range(1,n) if n-j<len(a))
    return [Fraction(0)]+[-D[n] for n in range(1,K+1)]

def free_cumulants(M,N):
    def mul(A,B):
        C=[Fraction(0)]*(N+1)
        for i,x in enumerate(A):
            if x:
                for j,y in enumerate(B[:N+1-i]):
                    if y: C[i+j]+=x*y
        return C
    P=[[Fraction(0)]*(N+1) for _ in range(N+1)]
    P[0]=[Fraction(1)]+[Fraction(0)]*N
    for k in range(1,N+1): P[k]=mul(P[k-1],M[:N+1])
    kap=[Fraction(0)]*(N+1)
    for n in range(1,N+1):
        kap[n]=M[n]-sum(kap[k]*P[k][n-k] for k in range(1,n))
    return kap

def cyc(N):
    return [int(Fraction(N,N-k)*math.comb(N-k,k)) for k in range(N//2+1)]
data={'C5':cyc(5),'C7':cyc(7)}
j=json.load(open('research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/leeyang_atlas_part1.json'))
for nm in ('C_5xC_5','C_5xC_7','C_7xC_7'): data[nm]=j[nm]['coeffs']
s=open('research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact_poly.txt').read()
data['C7^3']=list(map(int,s.strip().split('COEFFS ')[1].split()))
K=7
for nm,c in data.items():
    P=ursell(c,K); alpha=len(c)-1
    M=[Fraction(1)]+[Fraction(P[n],alpha) for n in range(1,K+1)]
    kap=free_cumulants(M,K)
    print(nm, 'p=', [str(x) for x in P[1:5]], 'kappa=', [str(x) for x in kap[1:K+1]])
P=ursell(data['C_5xC_5'],4); Qp=ursell(data['C_7xC_7'],4)
print('PASS p3/p4', P[3]/P[4], P[3]/P[4]==Qp[3]/Qp[4])
k5=free_cumulants([Fraction(1)]+[Fraction(x,2) for x in ursell(data['C5'],4)[1:5]],4)
print('kappa4(C5)=',k5[4],'FAIL positivity' if k5[4]<0 else 'pass')
PY
~~~
**Expected output (abridged):** the six rows of Table A (p₁..p₄ and κ₁..κ₇ as Fractions); PASS p3/p4 97/1133 True; kappa4(C5)= -25/16 FAIL positivity. **Artifact:** this memo §2.3 Table A and this CP-OPALG-01 block (no other file written). Independent re-run by VER; if numbers differ, kill the table.

---

## 5. Short report to lead (≤200 words)

**W1-OPALG (task-9, tree-bba8c42c2ad1a828 / w1-opalg).** Cards: **W1-OPALG-01** (CONJECTURE) θ-body domination Tracial_NC(G)≤ϑ(G), all-n W8 ceiling; theorem candidate T-OPALG-1 with missing lemma L1 (drop-constraints θ-body SDP=ϑ(G)); kill test: n=4 feasible 121.14885761 vs θ⁴=121.15219320529195, gap 0.003335595292 (not run—no solver). **W1-OPALG-02** (CONJECTURE) Tracial rigidity α_tr(G)=α(G) (Universe I; predicts α_tr(C₇²)=10; finite r≤14 eliminated only by recorded UB 10.0670168). **W1-OPALG-03** (REFUTED positivity) free-cumulant/Ursell transform: exact table n≤3, κ₄(ν_C5)=−25/16<0, p₃/p₄=97/1133 exact; CP-OPALG-01 reproducible (<1s). Links: ≥4 exact historical backlinks/card; accepted two-way cross-seat links with W1-SPEC-03, W1-CONIC-02, W1-TENSOR-01, W1-IT-02, W1-REP-03, W1-STAT-03 (+W1-WILD, W1-GAME). Blockers: L1 unproved; solver unavailable here; independent review pending. Next: n=4 homotopy/dual test; audit the p3/p4 decimal discrepancy; no corridor movement. No commit; only this file written.

---

## 6. Assumption/discrepancy register (for CRO/archivist)

1. L1 (θ-body identification) is the single unproved load-bearing step of T-OPALG-1; no theorem status is claimed until an independent proof.
2. The archived Tracial_NC definition is a reconstruction (rep_tracial_quantum/README.md:70-87; original Stage29 code does not survive). Its n=1,2 numbers are reproduced there; n=3,4 values are recorded from Stage23/S29 not re-solved here.
3. The archived decimal pair (0.97, 0.924898) at WORKING_STATE.md:176 for “p₃/p₄ ratios” does not match the standard Ursell normalization used here (both ratios equal 0.0856134157… = 97/1133 exactly). The equality/match claim is reproduced; the two quoted decimals need reconciliation (likely a different normalization).
4. The recorded SCS n=4 value 121.234920 is infeasible and is NOT used or counted.
5. Archive index: scripts/archive_search.py hardcodes /home/callard/shannon; after Lead STOP I used read-only sqlite only. Lead repaired the index (92,406 chunks); independent search rerun still advised.
6. External arXiv 2401.16518 quantum independence ≠ classical is NOT a counterexample to W1-OPALG-02 (different parameter; it is a quantum coclique/colour representation, not a tracial projection packing). arXiv 2107.02567 tracial Haemers/packing is the relevant external object; no strict α_tr>α example was found in the fetched abstracts.
7. No edits outside this file; no commit; no git command changed state.
