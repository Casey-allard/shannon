# WAVE 1 — W1-WILD — Wildcard Cross-Domain

**Seat:** W1-WILD · **Shared task:** task-19 · **Timeline:** tree-bba8c42c2ad1a828 / task w1-wild · **Date:** 2026-12-17 (America/New_York)
**Write scope:** research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_WILD.md only · **No commit.**

**Corridor (fixed, never silently moved):** 3.258840066218353 <= Theta(C7) <= vartheta(C7)=7cos(pi/7)/(1+cos(pi/7))=3.3176672073940954; audited d=700 lower checkpoint 3.2588407547461085; both Theta<vartheta and Theta=vartheta remain open.

## 0. Reading receipt

Files read (sections given where partial):

- CHARTER.md (all 38 lines); AMENDMENT_1.md (all); CROSSREF_PROTOCOL.md (sections 1–8, lines 1–235, in two reads); WAVE1_SEAT_BRIEFS.md (section 0–2 and the W1-WILD row).
- HISTORICAL_BASELINE_V2.md: section 1 ground truth (57–70), section 2 merge/split (71–108), section 3 F–J (263–394), section 4 load-bearing holes (448–462), section 5 frontier slate (463–474), section 6 cross-category links (475–495); claim_ledger.seed.jsonl all 38 rows (parsed; cited by physical line number).
- memory/WORKING_STATE.md: sections 1–4 (1–56) and the current-state entries through line 569 (selected).
- research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md (H1–H6 and sections 2–4); research/07_mechanism_campaigns/c7_discovery_lab/IDEAS.md (28–42); research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md (1–16); research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md (1–25); research/07_mechanism_campaigns/c7_discovery_lab/seats/field-history-wildcard.md (1–73).
- docs/REASSESSMENT_2026-12-17.md (10–35); research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md (10–30); docs/notes/RESEARCH_BREAKTHROUGHS.md (113–122).
- research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/BEAT1_T36_3_SET_NONLINEAR_TORUS_AND_ENTROPY.md (104–122); research/05_exact_theta_stages/stage29_grand_discovery/beat1/BEAT1_MULTILETTER_IT_HYPER_NON1M.md (33–42, 118–126).
- research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_twistor/RIEMANNIAN_GRID.md (all 66 lines); .../cycle3_deformation/README.md (1–14); .../cycle3_pointed_flow/README.md (1–16).
- research/06_socratic_steps/socratic_step22_grand_blackboard/round6/wildcard2/README.md (1–16); research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/wildcard_translator/README.md (1–120); research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_branchB.md (230–285).
- Direct reads with exact line numbers of every source used as a historical backlink (quotes machine-checked as substrings; see section 8).

**Archive-search operational note.** scripts/archive_search.py hard-codes /home/callard/shannon. I did not invoke it normally. Every recall recorded in this memo is a read-only FTS5 MATCH query directly against memory/ARCHIVE_INDEX.sqlite (its chunks_fts index) plus direct file reads; W1-WILD made no index writes. The lead's 15:12 warning about the local index is acknowledged. Query strings and hit counts are in section 8.

## 1. One-screen result

| Card | Type | Claim in one line | Status | path_to_theta |
|---|---|---|---|---|
| **W1-WILD-01** | upper-bound / structural (entropic cut) | Import the 3-party holographic entropy inequality (MMI) of the Ryu–Takayanagi entropy cone as a cut on zero-error code entropy vectors. Universal MMI is **false** (explicit 28-code in C7^3 has MMI = −0.149260 nats, exact integer sign); only a high-rate restricted form survives as conjecture. | **REFUTED** (universal W1-WILD-01a); **CONJECTURE** (high-rate W1-WILD-01b); **CONDITIONAL** (rate-cut 01c) | Conditional only: if a holographic-cone inequality holds for every near-θ code and an entropy-LP dual certificate gives rate R_holo<θ, then Θ(C7)≤R_holo<θ. No explicit R_holo yet; missing lemma named below. |
| **W1-WILD-02** | no-go / structural | Causal-order (Alexandrov) antichain-width transfer is unavailable: C7 is not a comparability graph (0 of 128 orientations are transitive), hence no partial order with comparability graph C7^n exists for any n. | **PROVED** | No path from this exact transfer. Sharp no-go; a revival must break the exact-comparability assumption (e.g. homomorphism to a comparability graph), which is not constructed. |
| **W1-WILD-03** | no-go / calibration | Geodesic/single-region volume ceiling: every equal-volume measurable-region certificate with the cliqueness multiplicity bound 2^n gives at best a uniform bound (7/2)^n=3.5^n>θ. θ-blind; this closes single-region geometric bounds and identifies multi-region correlations as the only residue. | **PROVED** | None: (7/2)^n>θ for every n (ratio 1.054944^n→∞). Missing object: a genuine k≥3-point correlation inequality (motivates W1-WILD-01). |

**Pre-registered kill test (executed):** W1-WILD-01's universal form was killed by the exact 28-code MMI test (MMI=−0.1492604814 nats; exact integer comparison N<D). Cost <1 s CPU; command and expected output in sections 5–6. The test was run before writing this memo and is reproducible from this file alone.

**Theorem candidate:** W1-WILD-T1 (finite exact obstruction; PROVED on explicit witness, independent verification requested) in section 5; its all-n conditional target W1-WILD-T1* carries the missing lemma.

**Cross-seat links (all accepted by message, 2026-12-17):** W1-IT-03, W1-STAT-01 and W1-COMB-03 for W1-WILD-01; W1-CONIC-03, W1-COMB-02 and W1-LOGIC-03 for W1-WILD-02; W1-GEOM-02, W1-SPEC-03 and W1-OPALG-01 for W1-WILD-03. W1-CONIC-03 additionally mirrors all three cards (CITE-WILD-CONIC-1/2/3). Details and cite_ids are in each card and in section 7.

---

## 2. W1-WILD-01 — Holographic entropy-cone (MMI) cut on zero-error code entropy vectors

**Claim IDs.** W1-WILD-01 (card); W1-WILD-01a (universal MMI claim, REFUTED); W1-WILD-01b (high-rate MMI restriction, CONJECTURE); W1-WILD-01c (conditional LP rate cut, CONDITIONAL).

### 2.1 Statement and quantifiers

Let C ⊆ (Z/7Z)^n be an independent set of C7^⊠n, X ~ Unif(C), and put h_C(S) := H(X_S) (natural logarithms) for S⊆[n]. For pairwise disjoint nonempty A,B,C⊆[n] define the 3-party monogamy/interaction functional

    MMI_C(A:B:C) := I(X_A:X_B)+I(X_A:X_C)+I(X_B:X_C)−I(X_A:X_{B∪C})
                   = H(X_A)+H(X_B)+H(X_C)−H(X_A,X_B)−H(X_A,X_C)−H(X_B,X_C)+H(X_A,X_B,X_C).

**W1-WILD-01a (universal, REFUTED).** For all n≥3, all independent C⊆C7^n, all such partitions A,B,C: MMI_C(A:B:C) ≥ 0.
**W1-WILD-01b (high-rate, CONJECTURE).** There exist ρ>1 and n0 such that for all n≥n0, all independent C⊆C7^n with |C|≥ρ^n, and all partitions A,B,C: MMI_C(A:B:C)≥0.
**W1-WILD-01c (CONDITIONAL).** If, for every ε>0 and all sufficiently large n, every independent C⊆C7^n with |C|≥(θ−ε)^n satisfies a fixed finite family of holographic entropy-cone inequalities, and if the entropy LP with those inequalities and the zero-error code constraints has all-n rate R_holo<θ, then Θ(C7)≤R_holo<θ.

Type / sign: upper-bound / structural. Expected sign: an added entropy inequality can only lower the LP upper bound; MMI≥0 is the positive sign. Observed sign is negative on a genuine code (kills 01a).

### 2.2 Shared formal structure (not analogy)

| Cross-field slot | Holography (Ryu–Takayanagi / holographic entropy cone) | Zero-error coding object |
|---|---|---|
| OBJECT | boundary-region entropy vector (holographic state / min-cut) | h_C(S)=H(X_S), S⊆[n], uniform X on code C |
| POSITIVITY SIGN | monogamy of mutual information: I(A:B)+I(A:C)+I(B:C)−I(A:BC)≥0 for disjoint A,B,C | same linear functional MMI_C(A:B:C) |
| COMPLEXITY | linear inequalities over an entropy cone (strictly inside Shannon cone) | linear program over the polymatroid/entropy relaxation of α(C7^n) |
| ARGUMENT SHAPE | extra valid linear inequality tightens the LP dual certificate | if valid for near-θ codes, add to entropy LP; dual value is an upper bound on the rate |

**Invariant:** the 3-party interaction information I_3 = H_A+H_B+H_C−H_AB−H_AC−H_BC+H_ABC = MMI, a defined linear combination of eight Shannon entropies; under a code law its sign is computable exactly by integer products (section 5). **Why new after nearest prior:** the archived entropy closure is for Shannon, Zhang–Yeung, Ingleton, DFZ and Copy-Lemma inequalities (exact hits quoted below); Stage 29's "Shannon holographic sheaf" is a Shannon-only 2^n-window argument, not the holographic entropy cone; archive FTS returned 0 relevant hits for "holographic entropy cone", "monogamy mutual information", "Ryu Takayanagi", "MMI inequality". Thus the holographic cone itself was not tested on code entropy vectors; our first exact test now kills its universal form.

### 2.3 Mechanism

A holographic boundary state obeys extra linear entropy inequalities beyond Shannon. The simplest is MMI. Importing it into the zero-error entropy LP is a new Face-II-type cut (not a new spectral point). The implementation is: (i) write the standard zero-error entropy constraints for uniform code laws; (ii) append holographic inequalities for all partitions of [n]; (iii) evaluate the LP rate. **Mechanism outcome:** steps (i)/(ii) cannot be done with universal MMI: an explicit independent set C⊂C7^3 with |C|=28 has MMI<0. The only surviving version restricts MMI to high-rate codes (01b); the LP consequence is conditional (01c) and is not claimed as a bound. This is a sharp negative result about the naive holographic cut, not a corridor move.

### 2.4 Assumption ledger

| id | assumption | status |
|---|---|---|
| A-01-1 | MMI≥0 holds for entropy vectors of all zero-error codes in C7^n, n≥3 | **REFUTED** by the 28-code (W1-WILD-01a) |
| A-01-2 | MMI≥0 holds for all codes with rate ≥ρ (high-rate restriction) | **CONJECTURE** (W1-WILD-01b); data below are not decisive |
| A-01-3 | some other holographic-cone inequality (not MMI) holds for code entropy vectors at all rates | OPEN, untested; MMI failure does not kill the whole cone |
| A-01-4 | the entropy LP with extra inequalities remains a valid all-n upper bound for α(C7^n) | standard entropy-LP soundness; conditional, needs the code constraints written |
| A-01-5 | adding a valid holographic inequality strictly lowers the LP rate below θ | OPEN; no dual certificate computed |
| A-01-6 | a code sequence with rate ≥ρ^n exists for the ρ in 01b (otherwise 01b is vacuous) | OPEN; if no such ρ then 01b is vacuous and must be restated |

### 2.5 Falsifiable consequence and kill test

- Universal prediction (01a): MMI_C(A:B:C)≥0 for every zero-error C, every partition. **First execution:** FAIL at n=3 on a valid 28-code; MMI=−0.14926048144110515 nats (−0.2153373564 bits). Exact integer sign: N=701982420492091392 < D=1519830692593779630926837002576711680000000000000000000000000, so 28·(MMI−log28)=log(N/D)<0; equivalently MMI=log28+log(N/D)/28=−0.149260…<0.
- High-rate prediction (01b): a code of size ≥ρ^n with negative MMI kills it; our 31-code in C7^3 has MMI=+0.7690686198 (positive), so it does **not** kill 01b; 50 fixed-seed random greedy codes (sizes 26–29) had 48/50 negative MMI (min −0.5839656, mean −0.2131297), showing small random codes are not holographic. Whether size 30+ codes can be negative is the open kill test.
- Kill test command: section 6.1 script; passes if printed MMI is ≥0 and N≥D, kills (as executed) if MMI<0 and N<D. Cost: <1 s CPU, pure Python 3 standard library; no solver.
- Card 01's LP route also dies if no valid high-rate holographic inequality and LP dual certificate can be produced (A-01-4/5).

### 2.6 Historical backlinks (≥3 exact path:line; quotes verified substrings)

| # | target source path:line | exact quote | relation | status copied from source |
|---|---|---|---|---|
| 1 | research/07_mechanism_campaigns/c7_discovery_lab/IDEAS.md:35 | Only Shannon-type entropy inequalities. | extends (breaks the named assumption) | working hypothesis, not claimed proved |
| 2 | research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/BEAT1_T36_3_SET_NONLINEAR_TORUS_AND_ENTROPY.md:107 | sealing all Shannon, Zhang–Yeung, Ingleton, DFZ, and Copy-Lemma inequalities simultaneously | extends (nearest prior closure) | archived claim, [CERTIFIED NUMERIC] context |
| 3 | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:49 | linear/entropy inequalities are θ-tight | extends / calibrates | archive closure; H4 says nonlinear SDPI untested |
| 4 | research/05_exact_theta_stages/stage29_grand_discovery/beat1/BEAT1_MULTILETTER_IT_HYPER_NON1M.md:35 | The $2^n$-Disjoint-Window Shannon-Holographic Sheaf Lock | extends (different holography object) | archived mechanism; not the holographic entropy cone |
| 5 | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl:24 | 3-point Bachoc-Vallentin SDP on C_7^2: 10.259448 | calibrates (H category nearest prior) | C7-HIST-024 NUMERICAL |

(Backlinks 1–4 are four distinct archived documents; quotes are ≤240 chars and were substring-verified.)

### 2.7 Cross-seat links (two-way; see section 7)

| cite_id | target claim | seat | label | reply state |
|---|---|---|---|---|
| CITE-WILD-IT-1 | W1-IT-03 (Lambda-Shearer fractional-cover defect, entropy inequality) | W1-IT | extends | accepted (agent message 2026-12-17) |
| CITE-WILD-STAT-1 | W1-STAT-01 (pressure-curvature thermodynamic budget) | W1-STAT | extends | accepted (agent message 2026-12-17) |
| CITE-WILD-COMB-1 | W1-COMB-03 (K-flat design/Fourier-Rao obstruction, 33-code defect spectrum) | W1-COMB | extends | accepted (agent message 2026-12-17) |
| CITE-WILD-CONIC-2 | W1-CONIC-03 | W1-CONIC | calibrates | accepted (agent message 2026-12-17) |

### 2.8 Calibration quartet

| gate | verdict | reason |
|---|---|---|
| C5 | PASS | No bound on C5 is claimed; the counterexample is C7-specific and does not assert Θ(C5)<√5. Any future holographic LP cut must be replayed on C5 (α(C5²)=5) before use. |
| G27 | N/A (reason) | Mechanism is C7 code-entropy-specific; no all-graph multiplicative functional is claimed. If one imposes holographic inequalities on G27 code laws they would have to be tested, not assumed. |
| vacuity / MH-1 | PASS | The condition is non-vacuous: uniform iid has MMI=0, but an explicit valid zero-error code violates MMI; no θ design or MH-1 consistency is claimed. For W1-WILD-01a the collapse is a genuine counterexample. |
| prior-art | PASS | ≥3 exact verified quotes, 4 distinct files, queries logged; nearest prior (Shannon/ZY/DFZ/Ingleton/Copy-Lemma closure; Stage29 Shannon sheaf) addressed and excluded; independent duplicate verdict still pending. |

Extended controls: W32.3 N/A (not a claimed multiplicative functional); G0/A38-3 N/A (no empirical lower-bound code claim; the 28-code is a negative counterexample, not a capacity record); C5⁴ keyed-flat N/A (not triggered; no bound inequality).

### 2.9 Dependencies / grader / dup_check

- Dependencies: C7-HIST-001 (corridor, PROVED), C7-HIST-003 (α(C7^3)=33, PROVED), C7-HIST-005 (θ, PROVED), C7-HIST-024 (3-point SDP, NUMERICAL); no proof rests on an unproved target except the explicitly CONDITIONAL 01c (whose premises are open).
- Grader: independent VER/RT-CX replay of the integer MMI certificate and (if pursued) RT-PA duplicate review. Author does not grade or confirm novelty.
- dup_check (author search; reviewer ≠ author pending): queries recorded in section 8; nearest prior listed above; object_key = ENTROPY VECTOR/MMI POSITIVITY | 3-party interaction sign | linear entropy LP | holographic-cone cut; aliases checked: holographic entropy cone, monogamy of mutual information, MMI, Ryu–Takayanagi, entanglement entropy cone. Verdict (author): candidate/NOVEL then killed (01a); reviewer verdict pending.
- Status lock: all cited archive facts are quoted at their recorded status; no archive CONJECTURE is used as PROVED.

---

## 3. W1-WILD-02 — Causal-order (Alexandrov) antichain-width transfer is unavailable on C7^n

### 3.1 Statement and quantifiers

**W1-WILD-02 (PROVED no-go).** For every n≥1 there is no partial order ≺ on V(C7^n) whose comparability graph is exactly C7^n (i.e. u≺v or v≺u iff u,v adjacent in C7^n). Equivalently C7^n is not a comparability graph for all n≥1. Consequently no family of "causal order = Alexandrov order; independent set = antichain; Dilworth width ≥α" can provide an antichain-width upper bound for α(C7^n) in the exact comparability class.

**Proof.** (1) C7 is an induced subgraph of C7^n (fix all coordinates but one). (2) Comparability graphs are hereditary and perfect; C7 is not perfect (χ(C7)=3 > 2=ω(C7)), so C7 is not a comparability graph, and neither is C7^n. (3) A direct orientation proof: a transitive orientation of a triangle-free graph cannot contain a directed path u→v→w with u≠w, because transitivity would require the chord uw; hence every vertex is a source or a sink. In a cycle each vertex has degree 2, so sources and sinks alternate, forcing n even; C7 is odd. ∎
**Exact finite cross-check:** exhaustive over all 2^7=128 orientations of C7, exactly 0 are transitive; C5 control gives 0/32 (same odd-cycle reason). Script in section 6.2.

**Scope warning (unresolved disagreement is kept, not smoothed):** the no-go is only for the exact comparability class (same vertex set, partial order whose comparability graph is C7^n). It does not exclude: (a) graph homomorphisms C7^n→H with H comparability (then α(C7^n)≤α(H) could in principle help, but then H is a new homomorphism target; no such certificate exists); (b) weighted/poset relaxations with extra constraints; (c) causal structures whose maps are not partial orders. Those are NOT claimed killed.

### 3.2 Shared formal structure

| Cross-field slot | Causal structure / Alexandrov order | Graph object |
|---|---|---|
| OBJECT | causal partial order; antichains (= spacelike sets) | partial order ≺ on V(C7^n) with comparability graph C7^n |
| POSITIVITY SIGN | Dilworth: α ≤ width(P) when every independent set is an antichain | would bound α(C7^n) |
| COMPLEXITY | transitive orientation / comparability graph recognition (perfect graphs) | C7 is an odd hole |
| ARGUMENT SHAPE | transitivity forces chords or bipartiteness; odd cycle blocks it | 0/128 transitive orientations |

**Invariant/sign:** comparability (transitive orientability) / perfectness; sign is negative (non-comparability). **Why new after nearest prior:** archive FTS has no prior use of poset width / causal order for C7 capacity (queries "poset width" 0, "causal order poset" 0; "comparability graph"/"transitive orientation" only in unrelated code comments). Prior wildcard closures (DHJ lines, Kneser/gap-graph cohomomorphisms, topology, twistor/geodesic analogies, Lorentzian θ-handle hybrids: quote at r6_branchB.md:247) do not contain this comparability obstruction. The exact 0/128 count is new; the perfect-graph argument is elementary.

### 3.3 Mechanism

Causal structure in GR is a partial order; the standard order-theoretic way to bound an independent set is to make its elements an antichain and invoke Dilworth/LYM. That transfer requires the graph's edges to be exactly comparable pairs of a transitive relation. Odd cycles are not comparability graphs; C7 embeds in every power, and comparability is hereditary. Therefore any proposed "Alexandrov causal order bound" must fail at the orientation step before producing a number. This closes a whole formal language of causal-order upper bounds rather than a numerical family. A positive route would need a new object outside the exact class (e.g. the homomorphism target in the scope warning).

### 3.4 Assumption ledger

| id | assumption | status |
|---|---|---|
| A-02-1 | every causal-order bound under discussion is an antichain-width bound from a partial order with comparability graph C7^n | defining hypothesis of the no-go; other causal models are not covered |
| A-02-2 | comparability graphs are perfect and hereditary | theorem (standard) |
| A-02-3 | C7 is an induced subgraph of C7^n, n≥1 | trivial |
| A-02-4 | a homomorphism to a comparability graph would give a useful bound | OPEN; not constructed; outside the no-go |
| A-02-5 | there is no other order-theoretic invariant (e.g. weighted poset, fractional width) that avoids the orientation step | OPEN, not claimed |

### 3.5 Falsifiable consequence and kill test

- Prediction: exhaustive enumeration of all orientations of C7 yields 0 transitive orientations; if any solution exists the theorem is killed. **Executed: 0/128; C5 control 0/32.**
- Test: short pure-Python enumeration (section 6.2). Pass threshold: count==0; fail threshold: count>0. Cost <0.01 s CPU.
- A second kill test would be an explicit partial order on V(C7^n) with comparability graph C7^n (none exists by proof).

### 3.6 Historical backlinks

| # | target source path:line | exact quote | relation | status copied |
|---|---|---|---|---|
| 1 | research/07_mechanism_campaigns/c7_discovery_lab/seats/field-history-wildcard.md:15 | every C₇-code is combinatorial-line-free | extends (prior wildcard closure, different order obstruction) | wildcard [Idea], expected refuted |
| 2 | research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_branchB.md:247 | Status: **KILLED** (Thm B2.5). | extends / calibrates (prior killed causal-signature hybrid) | KILLED |
| 3 | research/06_socratic_steps/socratic_step22_grand_blackboard/round6/wildcard2/README.md:9 | Θ(C₇) ≤ Θ*(C₇) ≤ O(C₇) | extends (prior wildcard spectral-point screen) | W6-1 open |
| 4 | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:16 | $\alpha(C_7) = 3$, $\alpha(C_7^2) = 10$, $\alpha(C_7^3) = 33$ | calibrates (exact small powers) | PROVED (Lean) |
| 5 | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl:5 | Lovasz theta upper bound for C_7 | calibrates (θ ceiling) | C7-HIST-005 PROVED |

### 3.7 Cross-seat links

| cite_id | target claim | seat | label | reply state |
|---|---|---|---|---|
| CITE-WILD-CONIC-1 | W1-CONIC-03 | W1-CONIC | calibrates | accepted (agent message 2026-12-17) |
| CITE-WILD-COMB-2 | W1-COMB-02 | W1-COMB | extends | accepted (agent message 2026-12-17) |
| CITE-WILD-LOGIC-1 | W1-LOGIC-03 | W1-LOGIC | extends | accepted (agent message 2026-12-17) |

### 3.8 Calibration quartet

| gate | verdict | reason |
|---|---|---|
| C5 | PASS | C5 is also non-comparability (0/32); the theorem does not over-kill Θ(C5)=√5 because it asserts no upper bound at all. |
| G27 | N/A (reason) | no all-graph bound is claimed; this is an orientation obstruction specific to odd-cycle powers. |
| vacuity / MH-1 | PASS | Non-tautological: it produces a definite negative obstruction (0/128); no uniform object satisfies the would-be comparability structure. |
| prior-art | PASS | ≥3 exact verified quotes across 4 distinct files; queries logged; nearest prior wildcard/geodesic/topology closures addressed. Duplicate reviewer verdict pending. |

Extended controls: W32.3/G0/A38-3/C5⁴ N/A (no multiplicative functional, no numeric code claim).

### 3.9 Dependencies / grader / dup_check

- Dependencies: C7-HIST-003 (exact α small values), C7-HIST-005 (θ); no unresolved premise.
- Grader: independent VER/RT-PA; W1-CONIC/W1-COMB/W1-LOGIC for cross-check.
- dup_check: queries in section 8; object_key = PARTIAL ORDER/ANTICHAIN WIDTH | non-comparability (negative) | perfect-graph/transitive-orientation | orientation obstruction; aliases: comparability graph, transitive orientation, poset width, Dilworth, antichain, Alexandrov order. Nearest prior as table. Author verdict candidate; reviewer verdict pending.
- Status lock: r6_branchB KILLED quoted as KILLED; stage41 α values quoted PROVED.

---

## 4. W1-WILD-03 — Geodesic / single-region volume ceiling is θ-blind

### 4.1 Statement and quantifiers

**W1-WILD-03 (PROVED ceiling; closure).** Let n≥1, V_n=(Z/7Z)^n with d∞(x,y):=max_i min(|x_i−y_i|,7−|x_i−y_i|). Let (X,μ) be a probability space and let {B_x}_{x∈V_n} be measurable sets with:
(i) μ(B_x)=b>0 for every x∈V_n;
(ii) B_x∩B_y=∅ whenever d∞(x,y)≥2 (physically distinguishable pairs);
(iii) every z∈X lies in at most 2^n of the sets B_x.
Then 7^n b≤2^n, and for every independent code C⊆C7^n, Σ_{x∈C} μ(B_x)=|C|b≤1, hence |C|≤(7/2)^n=3.5^n. The bound is a ceiling for every such certificate: it is always ≥(7/2)^n, and the half-open cubes of side 2 attain it. Since (7/2)=3.5>θ=3.3176672, no equal-volume single-region certificate of this form can prove Θ(C7)<θ.

**Proof (2-line double count).** Integrate the multiplicity m(z)=#{x:z∈B_x} over μ: ∫m dz=Σ_x b=7^n b; by (iii) m(z)≤2^n, so 7^n b≤2^n. If C is independent, (ii) gives |C|b≤1. ∎
**Geodesic interpretation:** with the smooth translation-invariant Riemannian metric g from RIEMANNIAN_GRID.md:7–23, open geodesic balls of radius 1 centered at codewords are disjoint; the continuous torus volume form has b=2^n/7^n, exactly the above. This formalizes (and slightly abstracts) the archived Riemannian volume ceiling; it is not a new bound.

### 4.2 Shared formal structure

| Cross-field slot | GR / Riemannian geometry | Graph/code object |
|---|---|---|
| OBJECT | geodesic ball packing in a torus; volume form / causal diamond volume | measurable regions B_x with equal volume b |
| POSITIVITY SIGN | volume doubling: disjointness gives \lvert C\rvert b≤1 and multiplicity ≤2^n | upper bound \lvert C\rvert≤(7/2)^n |
| COMPLEXITY | measure double counting (Bishop–Gromov-style volume comparison) | incidence count Σ_x μ(B_x)=∫m |
| ARGUMENT SHAPE | local clique projection (≤2 letters per coordinate ⇒≤2^n words per point) ⇒ global ceiling | 3.5^n |

**Invariant/sign:** incidence multiplicity bound 2^n; sign is an upper bound that is **weaker than θ**, so the route is killed/θ-blind. **Why new after nearest prior:** RIEMANNIAN_GRID.md:45 proves the same ceiling for equal-volume measurable regions in a probability space (its final sentence explicitly states pointwise geodesic realization leaves the capacity interval unchanged); the present card extends it to an abstract certificate class and records the exact quantitative gap 3.5/θ=1.054944. It is a closure/calibration card, **not claimed as a new mechanism** beyond that abstraction; its role is to identify the missing object: multi-region (k≥3-point) correlations.

### 4.3 Mechanism

Geodesic balls/volume comparisons are the natural geometric import from GR. They collapse to a pure double count. Any attempt to sharpen a volume bound must use relations among several regions (e.g. ball overlaps, two-/three-point incidences), which is exactly the Delsarte/θ and Bachoc–Vallentin territory: the two-point Delsarte LP equals θ (archived), and 3-point spherical SDP values are only finite-n (C7-HIST-024). So the single-region route cannot move the corridor; this card closes it formally and points to W1-WILD-01's holographic (multi-region) attempt.

### 4.4 Assumption ledger

| id | assumption | status |
|---|---|---|
| A-03-1 | a geodesic/volume upper bound is represented by equal-volume measurable regions with the clique multiplicity bound | defining class of the closure |
| A-03-2 | a point can belong to at most 2^n regions (each coordinate's word set is a clique and projects to ≤2 letters) | PROVED (line-45 argument) |
| A-03-3 | (7/2)^n is the best possible single-region volume ceiling | PROVED for the class (cubes attain b=2^n/7^n) |
| A-03-4 | a multi-region refinement needs k≥3-point correlations or non-volume inequalities | OPEN; no new inequality constructed here |
| A-03-5 | θ<7/2 | PROVED (θ=3.317667…) |

### 4.5 Falsifiable consequence and kill test

- Prediction: every certificate in the class has upper rate at least 3.5; if any single-region certificate were to give a rate <θ, the class hypothesis would be broken (impossible by the theorem).
- Kill test: check whether (7/2)/θ<1 (it is 1.054944, so no). Check a proposed single-region certificate on the class conditions (multiplicity ≤2^n; equal volume); if it violates (iii) it is not a valid certificate. A genuine kill would be a two-point correction that lowers the bound; not present here.
- Executed numeric: compute 7/2 / θ = 1.05494387…, and (7/2)^n/θ^n grows as 1.054944^n (unbounded); no all-n gain. Cost trivial.

### 4.6 Historical backlinks

| # | target source path:line | exact quote | relation | status copied |
|---|---|---|---|---|
| 1 | research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_twistor/RIEMANNIAN_GRID.md:45 | Pointwise geodesic realization alone leaves the capacity interval unchanged. | extends (nearest prior, identical ceiling) | PROVED geometric closure |
| 2 | research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_deformation/README.md:3 | Two centers are distinguishable when $d_\infty\ge2$. | calibrates (defines the metric/separation) | archived |
| 3 | research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_pointed_flow/README.md:7 | The ordinary flat torus has zero Ricci curvature and is stationary under Ricci flow. | calibrates (why curvature flow gives no monotone) | archived |
| 4 | docs/notes/RESEARCH_BREAKTHROUGHS.md:117 | Hoffman's spectral bound equals $\vartheta(C_7)$ on $C_7$. | calibrates (the surviving spectral ceiling is θ) | archived theorem summary |
| 5 | docs/notes/RESEARCH_BREAKTHROUGHS.md:118 | ruling out affine-invariant `SPD(n)` geodesic curvature tricks | extends (geodesic closure prior) | archived closure |

### 4.7 Cross-seat links

| cite_id | target claim | seat | label | reply state |
|---|---|---|---|---|
| CITE-WILD-GEOM-1 | W1-GEOM-02 | W1-GEOM | calibrates | accepted (agent message 2026-12-17) |
| CITE-WILD-SPEC-1 | W1-SPEC-03 | W1-SPEC | calibrates | accepted (agent message 2026-12-17) |
| CITE-WILD-OPALG-1 | W1-OPALG-01 | W1-OPALG | calibrates | accepted (agent message 2026-12-17) |
| CITE-WILD-CONIC-3 | W1-CONIC-03 | W1-CONIC | calibrates | accepted (agent message 2026-12-17) |

### 4.8 Calibration quartet

| gate | verdict | reason |
|---|---|---|
| C5 | PASS | The volume ceiling applied to C5 also gives (5/2)^n; it does not assert Θ(C5)<√5. No over-kill. |
| G27 | N/A (reason) | a metric/measure-class closure for C7^n; no all-graph bound claimed (and G27 has a genuine gap, not a volume ceiling). |
| vacuity / MH-1 | PASS | It is a non-trivial quantitative inequality attaining equality (cubes), not an identity; uniform/random null not applicable (no empirical lower-bound claim). |
| prior-art | PASS | the exact archived ceiling quote and 4 further verified backlinks in 4 distinct files; queries logged; nearest prior explicitly supersedes; duplicate verdict pending. |

Extended controls: W32.3 N/A (not a multiplicative Φ); G0/A38-3 N/A (no empirical code claim); C5⁴ N/A.

### 4.9 Dependencies / grader / dup_check

- Dependencies: C7-HIST-005 (θ), C7-HIST-001 (corridor), C7-HIST-024 (3-point finite SDP), and the archived geometric closure (RIEMANNIAN_GRID).
- Grader: independent VER/RT-PA; W1-GEOM/W1-SPEC/W1-OPALG cross-check accepted.
- dup_check: queries in section 8; object_key = MEASURE/PACKING VOLUME | upper bound sign (θ-blind) | double counting | geodesic ball volume ceiling; aliases: geodesic ball, volume ceiling, Riemannian grid, packing density. Author verdict: EXTENDS (abstract restatement + explicit θ-gap); not claimed novel beyond the closure; reviewer pending.
- Status lock: RIEMANNIAN_GRID closure quoted as archived PROVED/final; Hoffman=θ quoted from RESEARCH_BREAKTHROUGHS as archived summary.

---

## 5. Theorem candidate and first executed test

### 5.1 W1-WILD-T1 — exact finite obstruction to universal holographic MMI (PROVED finite statement; independent replay requested)

**Statement.** There exists an independent set C⊂C7^3 with |C|=28 such that for A={1}, B={2}, C={3},
    H(X_1)+H(X_2)+H(X_3)−H(X_{12})−H(X_{13})−H(X_{23})+H(X_{123}) = log 28 + log(N/D)/28 < 0,
where X is uniform on C and N<D are explicit positive integers. Quantifiers: n=3, explicit witness; no limit, no hidden premise.
**Proof obligations.** (i) verify every pair of the 28 words has d∞≥2 (independent set); (ii) verify fibre counts of the three singleton projections and three pair projections; (iii) verify the integer identity 28·(MMI−log28)=log(N/D), hence sign(N−D). All three are checked by the script below.
**Certified data.** m=28. N=701982420492091392 (60 bits), D=1519830692593779630926837002576711680000000000000000000000000 (200 bits), N<D, log(N/D)/28=−3.481464991616309; since 28·(MMI−log28)=log(N/D), MMI=log28+log(N/D)/28=3.332204510175204−3.481464991616309=−0.14926048144110515. **Missing lemma:** none for T1 (proof is the explicit check). **Dependency list:** definitions only (no unproved premise). **Status:** PROVED on the explicit witness; an independent replay by VER/RT-CX is requested (self-verification is not claimed).
**How it was found.** Deterministic Python random greedy seed 20261217 under min-degree tie-break; the code is printed in full below so no RNG replay is needed.

**Additional empirical facts (NUMERICAL, not theorem):** a 31-code in C7^3 found by C++ local search has MMI=+0.7690686198; 50 fixed-seed random greedy codes (sizes 26–29; mean 27.22) had MMI minimum −0.5839656, mean −0.2131297, 48/50 negative; this is why only the high-rate restriction (01b) survives.

### 5.2 All-n conditional theorem candidate (W1-WILD-T1*)

**Statement (CONDITIONAL).** Let R_holo(n) be the supremum of exp(H(X)) over independent C⊂C7^n whose entropy vector satisfies a fixed family of holographic entropy-cone inequalities; if every sequence with rate →θ eventually satisfies those inequalities and limsup_n R_holo(n)^{1/n}=R<θ, then Θ(C7)≤R<θ.
**Proof-obligation DAG:** (1) soundness of entropy LP with code constraints (standard Han–Shearer/Shearer entropy proof → α bound); (2) high-rate validity of the chosen holographic inequalities (W1-WILD-01b analogue; currently CONJECTURE, and MMI is REFUTED universally); (3) an explicit dual LP certificate at some/all n giving R<θ. **Missing lemma:** (3), plus a valid high-rate inequality in (2). **Dependencies:** C7-HIST-019 (LC, CONJECTURE) not required; C7-HIST-005/003 (PROVED). **Status:** CONDITIONAL; no numerical R_holo computed (blocked by 2 and 3).

---

## 6. Small reproducible computation path (CPU only, no dependencies beyond Python 3)

Run from the repo root; both snippets are pure Python standard library, <2 s CPU, no solver, no network, no writes.

### 6.1 Main path — exact 28-code MMI kill test

    import random, math
    from collections import Counter

    random.seed(20261217)
    V = 343
    co = [(i//49, (i//7)%7, i%7) for i in range(V)]
    adj = [0]*V
    for i in range(V):
        m = 0
        for j in range(V):
            if i != j and max(min(abs(co[i][k]-co[j][k]), 7-abs(co[i][k]-co[j][k])) for k in range(3)) <= 1:
                m |= 1 << j
        adj[i] = m

    # deterministic min-degree randomized greedy
    S = 0
    remaining = (1 << V) - 1
    while remaining:
        cand = [i for i in range(V) if (remaining >> i) & 1]
        bd = min((adj[i] & remaining).bit_count() for i in cand)
        b = [i for i in cand if (adj[i] & remaining).bit_count() == bd]
        v = random.choice(b) if len(b) > 1 else b[0]
        S |= 1 << v
        remaining &= ~(adj[v] | (1 << v))
    pts = [co[i] for i in range(V) if (S >> i) & 1]
    assert len(pts) == 28
    assert all(max(min(abs(pts[i][k]-pts[j][k]), 7-abs(pts[i][k]-pts[j][k])) for k in range(3)) > 1
               for i in range(28) for j in range(i+1, 28))

    def H(js):
        c = Counter(tuple(pt[j] for j in js) for pt in pts)
        return math.log(28) - sum(v*math.log(v) for v in c.values())/28
    H1,H2,H3 = H([0]),H([1]),H([2])
    H12,H13,H23 = H([0,1]),H([0,2]),H([1,2])
    H123 = H([0,1,2])
    MMI = H1+H2+H3-H12-H13-H23+H123
    print(len(pts), "indep=True")
    print("MMI", MMI)
    print(pts)

    pts = [(0,2,5),(0,4,5),(0,5,2),(0,6,0),(0,6,5),(1,1,3),(1,2,0),(1,3,3),(1,4,0),
           (2,2,5),(2,4,5),(2,6,0),(2,6,3),(2,6,5),(3,1,0),(3,4,0),(3,4,3),(4,0,2),
           (4,2,2),(4,4,5),(4,6,5),(5,1,0),(5,1,5),(5,5,2),(5,6,0),(6,1,2),(6,3,3),(6,4,0)]
    sing = Counter(); pairs = Counter()
    for pt in pts:
        for j in range(3): sing[(j,pt[j])] += 1
        for a in range(3):
            for b in range(a+1,3): pairs[(a,b,pt[a],pt[b])] += 1
    N = 1
    for v in pairs.values(): N *= v**v
    D = 1
    for v in sing.values(): D *= v**v
    print("N<D", N < D, "Nbits", N.bit_length(), "Dbits", D.bit_length())
    print("log(N/D)/28", math.log(N/D)/28)

**Expected output (exact):** 28 indep=True; MMI -0.14926048144110515; N<D True Nbits 60 Dbits 200; log(N/D)/28 -3.481464991616309. The printed point list matches the constant pts in the checker (the second half of the script re-verifies the exact integer identity without RNG). Note that the printed log(N/D)/28 is MMI−log28; MMI = log28 + that = 3.332204510175204 − 3.481464991616309 = −0.14926048144110515. Pass threshold: MMI≥0 and N≥D; **observed FAIL → W1-WILD-01a REFUTED**. This is the pre-registered kill test, executed.

### 6.2 Secondary path — orientation count for W1-WILD-02

    import itertools
    def transitive_count(n):
        edges=[(i,(i+1)%n) for i in range(n)]
        tr=0
        for bits in itertools.product([0,1], repeat=n):
            arcs=set()
            for b,(u,v) in zip(bits,edges):
                arcs.add((u,v) if b==0 else (v,u))
            ok=True
            for u,v in arcs:
                for w,x in arcs:
                    if v==w and u!=x and (u,x) not in arcs:
                        ok=False
            tr += ok
        return tr
    print("C5", transitive_count(5), "of 32")
    print("C7", transitive_count(7), "of 128")

**Expected output:** C5 0 of 32; C7 0 of 128. Pass threshold: 0 transitive orientations; observed 0 (confirms W1-WILD-02). Cost <0.01 s.

**No files are written by these paths.** If a CRO/OPS artifact is wanted, this section is the complete input and expected output; W1-WILD did not create extra files (write scope). For W1-WILD-03 the only numeric check is θ=3.3176672073940954 < 7/2=3.5; equality example: b=2^n/7^n.

---

## 7. Cross-seat link record (two-way, accepted by agent message; CRO to confirm in graph)

| cite_id | our claim | target claim | seat | label | reply state | evidence |
|---|---|---|---|---|---|---|
| CITE-WILD-IT-1 | W1-WILD-01 | W1-IT-03 | W1-IT | extends | accepted | w1-IT message 2026-12-17; they will mirror in W1_IT.md |
| CITE-WILD-STAT-1 | W1-WILD-01 | W1-STAT-01 | W1-STAT | extends | accepted | w1-STAT message 2026-12-17 |
| CITE-WILD-COMB-1 | W1-WILD-01 | W1-COMB-03 | W1-COMB | extends | accepted | w1-COMB message 2026-12-17 |
| CITE-WILD-CONIC-1 | W1-WILD-02 | W1-CONIC-03 | W1-CONIC | calibrates | accepted | w1-CONIC message 2026-12-17 |
| CITE-WILD-COMB-2 | W1-WILD-02 | W1-COMB-02 | W1-COMB | extends | accepted | w1-COMB message 2026-12-17 |
| CITE-WILD-LOGIC-1 | W1-WILD-02 | W1-LOGIC-03 | W1-LOGIC | extends | accepted | w1-LOGIC message 2026-12-17 |
| CITE-WILD-GEOM-1 | W1-WILD-03 | W1-GEOM-02 | W1-GEOM | calibrates | accepted | w1-GEOM message 2026-12-17 |
| CITE-WILD-SPEC-1 | W1-WILD-03 | W1-SPEC-03 | W1-SPEC | calibrates | accepted | w1-SPEC message 2026-12-17 |
| CITE-WILD-OPALG-1 | W1-WILD-03 | W1-OPALG-01 | W1-OPALG | calibrates | accepted | w1-OPALG message 2026-12-17 |
| CITE-WILD-CONIC-2 | W1-WILD-01 | W1-CONIC-03 | W1-CONIC | calibrates | accepted | w1-CONIC message 2026-12-17 |
| CITE-WILD-CONIC-3 | W1-WILD-03 | W1-CONIC-03 | W1-CONIC | calibrates | accepted | w1-CONIC message 2026-12-17 |

Every card has at least two cross-seat targets from distinct seats (card 01: IT/STAT/COMB/CONIC; card 02: CONIC/COMB/LOGIC; card 03: GEOM/SPEC/OPALG/CONIC). Each target's reply state is accepted by the target seat's message; the CRO still has to enter the edges and confirm the target card text. (w1-IT declined CITE-WILD-IT-2/3 as vague-analogy; w1-GEOM declined CITE-WILD-GEOM-2/3; w1-TCS declined any link. We do not claim those links.)

**Peer-text spot-check at memo write time.** W1_IT.md, W1_GEOM.md, W1_OPALG.md and W1_SPEC.md have landed and contain the mirrored CITE-WILD-IT-1 / -GEOM-1 / -OPALG-1 / -SPEC-1 references to W1-WILD-01 / -03 / -03 / -03 respectively (exact IDs and accepted states confirmed by grep). W1_COMB.md, W1_CONIC.md, W1_STAT.md and W1_LOGIC.md and their mirror lines had not landed when this note was written; their acceptance is recorded only from the peer messages and remains a CRO check.

---

## 8. Duplicate-check / archive-search log (author search; independent reviewer pending)

**Tool note:** read-only FTS5 queries directly on memory/ARCHIVE_INDEX.sqlite (same index archive_search.py uses), quoted stopword-free AND terms; no writes. Query strings below are exact; hit counts are the counts returned.

**W1-WILD-01 (holographic entropy):**
- "holographic entropy cone": 1 hit (Stage29 beat2 unrelated phrase); "monogamy mutual information": 0; "Ryu Takayanagi": 0; "MMI inequality": 0; "multipartite entropy inequality": 1 (Stage27 proposal); "holographic entropy": 7 (all Stage29/operation IT); "entropy inequality": 7; "non-Shannon": 7; "information inequality": 7; "Zhang Yeung": 7; "entropic inequality": 7.
- Relevant hits: Stage36 non-Shannon cone closure (file:107), WALL_AUTOPSY H4 (49), IDEAS:35, Stage29 sheaf (35). No prior holographic-cone test on code entropies.

**W1-WILD-02 (causal order / comparability):**
- "comparability graph": 6 (unrelated code comments); "transitive orientation": 6 (unrelated); "poset width": 0; "Dilworth": 4 (unrelated); "antichain": 2 (unrelated); "causal order poset": 0; "partial order": 6 (unrelated); "causal structure": 7 (stage10/41/... unrelated).
- No prior use of comparability/poset-width for C7 capacity.

**W1-WILD-03 (geodesic/volume):**
- "geodesic": 8; "geodesic ball": 5; "volume ceiling": 5; "Ricci curvature": 5; "curvature C7": 8; "Lorentzian": 8; "geodesic closure": 6; "geodesic & spectral closure": quoted in docs/notes/RESEARCH_BREAKTHROUGHS.md:115.
- Relevant: RIEMANNIAN_GRID.md (entire closure), cycle3_deformation, cycle3_pointed_flow, RESEARCH_BREAKTHROUGHS:115–118; Lorentzian hybrid closure r6_branchB.md:247.

**Common negative/alias checks:** "wildcard" (incl. prior wildcard files), "Hales Jewett", "Kneser", "co-homomorphism", "topology", "twistor", "holographic sheaf lock", "M1-Main". Prior wildcard seats are recorded in section 0; none contains our three mechanisms.

**Unresolved blockers (honest):** (1) independent duplicate review and grader signatures are pending (author cannot confirm novelty or verify own computation); (2) target-card mirror text still must be checked once peer memos land; (3) W1-WILD-01b and T1* have no numerical LP certificate; (4) W1-WILD-02's homomorphism escape and W1-WILD-03's multi-region escape are open, by design; (5) no corridor movement from this seat.

**Status summary:** W1-WILD-01: REFUTED (01a) / CONJECTURE (01b) / CONDITIONAL (01c); W1-WILD-02: PROVED no-go; W1-WILD-03: PROVED closure (θ-blind); W1-WILD-T1: PROVED finite obstruction (independent replay requested).
