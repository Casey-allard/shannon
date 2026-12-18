# W1-LOGIC — WAVE 1 SEAT MEMO (Proof Theory, Logic and Category Theory)

**Seat:** W1-LOGIC · **shared task** `task-18` · **timeline** `tree-bba8c42c2ad1a828` / `w1-logic`
**Date:** 2026-12-17 · **write scope:** this file only · no commit · no other file edited.
**Corridor (fixed, never moved):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := ϑ(C₇) = 3.3176672073940954. Both Θ<θ and Θ=θ remain open. **No claim in this memo moves the corridor.**

---

## 0. Reading receipt

**Required packet read (whole unless a range is given).**
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md` (38 lines), `AMENDMENT_1.md` (27), `CROSSREF_PROTOCOL.md` (235; §1–§8 incl. §2 link contract, §5 Evidence Card, §6 quartet), `WAVE1_SEAT_BRIEFS.md` (197; seat W1-LOGIC at 153–157, mandatory outputs at 30–52).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md`: §0 (13–56), §1 ground truth (57–70), §2 aliases (71–108), §3 C (173–204), E (234–261), K (396–421), §4 load-bearing holes (448–462), §5 frontier slate F1–F5 (463–474).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl`: all 38 rows; key rows C7-HIST-005 (θ), C7-HIST-018/019 (C1, conditional n=2), C7-HIST-030 (L2), C7-HIST-013/014 (char 2).
- `memory/WORKING_STATE.md`: §1–§4 head (1–120), discovery-lab state (545–570).
- `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md`: H1–H6 (22–63), §2 assumption→escape map (65–126).
- `research/07_mechanism_campaigns/operation_c7_crash/phase3/theta-rank/README.md` (1–70), `research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md` (1–30).
- `research/02_discovery_stages/stage15/seminar/pos2_ub_class6.md` (1–50), `research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md` (40–80).
- `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_HISTORY_CHECK_STAGE36.md` (85–123), `research/05_exact_theta_stages/stage38_full_frontier_attack/phase0_blackboard/00_HISTORY_CHECK_STAGE38.md` (80–105), `research/02_discovery_stages/stage19/STAGE19_RESET_BRIEF.md` (45–70), `research/02_discovery_stages/stage20/cycle1/wedge_b_c1.md` (line 60).
- `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md` (whole, 131 lines), `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-topology.md` (whole, 127 lines).
- `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md` (1–45), `BEST_BET.md` (1–24), `MECHANISM_CARDS.md` (80–100), `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md` (158–180), `research/02_discovery_stages/stage18/round1/geometry_r1.md` (125–135).
- Peer Wave-1 texts read directly before linking: `W1_TCS.md` (claims 01–03, §6), `W1_IT.md` (claims 01–03, §6), `W1_SPEC.md` (claims 01–03, §6), `W1_WILD.md` (claims 01–03, §6). W1-REP and W1-WILD claim descriptions also received by agent message.

**Archive-search receipt and host caveat.** The lead warned at 15:17 that `scripts/archive_search.py` hardcodes `/home/callard/shannon` and wiped the local index; I did **not** run that script after the warning and did not write/regenerate the index. My pre-warning searches were read-only SQLite FTS5 `chunks_fts MATCH` queries (the same index, via inline Python); post-warning checks read exact file:line directly from the workspace tree. Every backlink quote below was programmatically checked to be an exact substring of the cited line (length ≤ 240 chars).

---

## 1. One-screen result

| card | type | status | one-line claim |
|---|---|---|---|
| **W1-LOGIC-01** | no-go theorem (F5) | **CONDITIONAL** — proof complete in this memo; independent grader pending | Every degree-d Boolean Nullstellensatz refutation of the independent-set system for size k>α(G) has d ≥ α(G)+1; hence bounded-degree unconstrained-multiplier NS is asymptotically vacuous and cannot move Θ. |
| **W1-LOGIC-02** | proof architecture (F2) | **CONDITIONAL** | Proof-obligation DAG: G2 ∧ C1_alln ∧ SP ⇒ Θ(C₇)<θ; the n=2 C1 certificate is exact on the recorded branch; missing nodes are G2, all-n C1, SP. |
| **W1-LOGIC-03** | categorical no-go (F1) | **PROVED** (known facts, restated; no new numeric claim) | The 2-point coherent-configuration/Delsarte functor collapses to θ; homotopy-invariant functors are blind on C₅ vs C₇; the surviving categorical routes are ≥3-point type functors (W1-REP-03) or a new monoidal spectral point (Vrana corner). |

**Theorem candidate:** T-LOGIC-1 = W1-LOGIC-01 (exact statement + proof-obligation DAG in §4; no missing lemma in the proof, independent verification pending).
**Pre-registered kill test:** the NS dual-feasibility protocol in §5, already run — PASS. **Small reproducible compute path:** pure-Python/Fraction script in §6 (≤5 s CPU, no third-party libraries).
**Link counts:** historical backlinks — W1-LOGIC-01: 7; W1-LOGIC-02: 7; W1-LOGIC-03: 7 (all exact `path:line` + verified quote; ≥3 distinct files each). Two-way cross-seat links — W1-LOGIC-01: 3 seats; W1-LOGIC-02: 2 seats; W1-LOGIC-03: 3 seats (all reply.state accepted by message; CRO to record).
**Unresolved blockers:** independent duplicate review and independent grader pending; char-p (p≤|V|) NS barrier not claimed; T-LOGIC-1 not Lean-formalized; the G2, C1_alln and SP premises are open; W1-LOGIC-03 constructs no new point. Next step: independent verification of Lemmas 1–2 and the pre-registered dual-feasibility run; then (only if the team wants a positive route) extend the restriction barrier to extension-variable/IPS and cutting-plane hierarchies rather than re-running bounded-degree NS.

---

## 2. Consolidated assumption ledger (each card repeats its own)

| id | assumption | status | load-bearing / what breaks it |
|---|---|---|---|
| AL-01a | Boolean ideal encoding: x_v²=x_v, x_u x_v=0 on edges, one equation Σ_v x_v=k. | STANDARD | Different encodings (extension variables, redundant axioms) are outside the theorem; the no-go is exactly for this proof system. |
| AL-01b | Degree = squarefree degree in the Boolean quotient; arbitrary multipliers, no positivity. | DEFINITION | The barrier is about the classical degree-d NS proof system; SOS/Lasserre uses a smaller multiplier cone and is untouched. |
| AL-01c | char F = 0 or char F > |V(G)|. | SCOPE | For char p ≤ |V| the denominator C(N,s) may vanish; no claim made; open test. |
| AL-01d | Restriction x_v↦0 (v∉I) is a ring endomorphism of the Boolean quotient; degree does not increase. | PROVED | Lemma 2. |
| AL-01e | Linear duality over F: no refutation ⇔ dual moment functional exists. | STANDARD | Lemma 1 supplies L_d(x_T)=C(k,|T|)/C(N,|T|). |
| AL-02a | G2: the recorded rational two-phase branch is the global minimiser of m₂(s) on [u₁,.60]. | **OPEN** | n=2 C1>0 certificate is conditional on it; K2 gap 1.35e−4 at .60. |
| AL-02b | C1_alln: C1(n,s)=2Var_p(h)+E_q[a]−Var_q(r) ≥ 0 at every KKT minimiser of m_n(s), all n, all s∈[u₁,.60]. | **OPEN** (W1-IT-01, CONJECTURE) | all-n premise; one KKT counterexample kills it. |
| AL-02c | SP: ∃s₀∈(u₁,.60), c>0, ∀n: Δ_n(s₀):=min_{p∈argmin m_n(s₀)}(H(p)+ln m_n(s₀))/n ≥ c. | **OPEN** | entropy-floor premise (a separate open conjunct, not a separate W1-IT claim). |
| AL-02d | P3 reduction: C1_alln ∧ SP ⇒ Θ(C₇)<θ (recorded proved). | RECORDED PROVED (BEST_BET:10) | the reduction leaf of the DAG; not reproved here. |
| AL-02e | T-09 n=2 certificate: C1(s)=P(s)/Q(s), deg 54/54 (S21) and 38/38 (S20), 0 Sturm roots, positive endpoints on the two rational intervals covering [u₁,.60]. | CONDITIONAL on G2 (quoted from archive) | the exact finite leaf; not re-verified here. |
| AL-03a | G vertex-transitive (C₇ⁿ is), 2-point type = Aut(G)-orbitals; averaging is valid for convex LP functionals. | PROVED | scope of the collapse. |
| AL-03b | "2-point functorial invariant" = value determined by the coherent configuration (orbitals on V×V), with the Delsarte LP as its strongest standard instance. | DEFINITION | scope of W1-LOGIC-03. |
| AL-03c | "Homotopy-invariant" = factors through homotopy type of Ind(G) or Cl(G). | DEFINITION | scope. |
| AL-03d | The next categorical levels are the 3-point type algebra (D₇≀Sₙ; W1-REP-03) and a new monoidal spectral point (Vrana convex corner). | OPEN | not constructed here. |

---

## 3. Mechanism cards (Evidence Card form, CROSSREF_PROTOCOL §5)

### W1-LOGIC-01 — Boolean Nullstellensatz degree barrier (restriction lemma)

- **claim_id / seat / wave / date:** W1-LOGIC-01 · W1-LOGIC · W1 · 2026-12-17. **card_id:** EV-W1-LOGIC-01.
- **category / frontier / type:** K (primary), E, C · F5 · no-go (structural theorem).
- **status:** **CONDITIONAL** — the proof below is complete; independent grader pending, so not upgraded to PROVED.
- **sign:** no corridor move; kills the bounded-degree unconstrained-multiplier NS hierarchy (a would-be non-SDP proof system). A positive bound would need a fixed-degree refutation for all large n; the theorem forbids this for every fixed d.

**Shared formal structure from another field.** Commutative algebra / algebraic proof complexity: Boolean quotient B_F = F[x_v]/(x_v²−x_v); Nullstellensatz certificate = ideal membership; Farkas linear duality = existence of a moment functional; restriction to a face. Four-part correspondence:
- **OBJECT:** a Boolean-ring certificate 1 = Σ_{uv∈E} f_{uv} x_u x_v + f_0 (Σ_v x_v − k) of squarefree degree ≤ d, proving there is no independent set of size k.
- **POSITIVITY SIGN:** none — multipliers are arbitrary polynomials, not SOS; a certificate proves α(G) < k (upper-bound direction).
- **COMPLEXITY:** squarefree degree d = max(deg f_{uv}+2, deg f_0+1).
- **ARGUMENT SHAPE:** restrict the certificate to a maximum independent set I by x_v↦0 (v∉I); the graph system becomes the pure cardinality contradiction on α variables; its degree-d dual moment functional c_s=C(k,s)/C(N,s) exists for d≤N. Hence d≥α+1.

**Statement (exact).** Let G be finite simple, α=α(G), k>α, F a field with char F=0 or char F>|V(G)|. Let I_G(k) ⊂ B_F be generated by {x_u x_v : uv∈E(G)} ∪ {Σ_v x_v − k}. If
  1 = Σ_{uv∈E} f_{uv} x_u x_v + f_0 (Σ_v x_v − k)   in B_F
with deg_sqfree(f_{uv})+2≤d and deg_sqfree(f_0)+1≤d, then **d ≥ α(G)+1**. Hence for d≤α(G) there is no degree-d refutation of any k (k≤α has an actual independent set; k>α is excluded by the inequality). Define ν_d(G)=∞ if degree d admits no refutation, otherwise ν_d(G)=min{k−1 : a degree-d refutation of size k exists}. Then ν_d(G)=∞ whenever d≤α(G). In particular for every fixed d, ν_d(C₇ⁿ)=∞ for all n with α(C₇ⁿ)>d (all sufficiently large n, since α(C₇ⁿ)≥3ⁿ by the 3-word code); the fixed-degree NS hierarchy is asymptotically vacuous.

**Invariant / sign.** ν_d(G)−α(G) ∈ {∞} for d≤α(G); no upper-bound improvement. Sign = no-corridor-move / proof-system killed.

**Mechanism / proof (two lemmas).**
- **Lemma 1 (cardinality dual).** For N Boolean variables, k>N and d≤N, define L_d on squarefree monomials x_T (|T|≤d) by L_d(x_T)=C(k,|T|)/C(N,|T|), L_d(1)=1. For |T|=s≤d−1, the identity (N−s)C(k,s+1)/C(N,s+1) = (k−s)C(k,s)/C(N,s) gives
  L_d(x_T (Σ_i x_i − k)) = (N−s)c_{s+1} + s c_s − k c_s = 0.
  Thus L_d vanishes on every degree-d multiple of the size equation; by linear duality no degree-d NS refutation of the N-variable cardinality contradiction exists for d≤N (the minimal degree is N+1; the N=1..4 exhaustive check attains it).
- **Lemma 2 (restriction).** Given a degree-d refutation for G, choose a maximum independent set I (|I|=α) and apply ρ: x_v↦0 (v∉I), x_i↦x_i (i∈I). Since I is independent, every x_u x_v term maps to 0. Then 1 = ρ(f_0)(Σ_{i∈I} x_i − k) is a degree-d NS refutation of the α-variable cardinality system at k>α. Lemma 1 forces d≥α+1. ∎

**Why new after nearest prior.** (i) `research/02_discovery_stages/stage15/seminar/pos2_ub_class6.md:21` considered `deg_NS(G,k)` as a scalar graph parameter and killed it as a bound (integrality / C₅² failure); it did not prove a degree-hierarchy barrier. (ii) `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_HISTORY_CHECK_STAGE36.md:112` records that growing-degree (Θ(n)) characteristic-0 / positivity-coupled polynomial methods were never built; `research/05_exact_theta_stages/stage38_full_frontier_attack/phase0_blackboard/00_HISTORY_CHECK_STAGE38.md:87` repeats this as Door 4. (iii) `HISTORICAL_BASELINE_V2.md:414` and `:416` say the proof-complexity lane is an [Idea] programme only and no proof-theory theorem exists in the archive. (iv) `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md:51` records the NS degree audit as "(NS degree, killed as a bound on C₅²)". (v) `research/02_discovery_stages/stage20/cycle1/wedge_b_c1.md:60` proves a **grid** Nullstellensatz degree barrier (a different encoding, not the Boolean independent-set ideal). No searched line states the restriction barrier or the α+1 lower bound. Candidate verdict: NOVEL (independent dup review pending). Nearest prior: stage15:21; stage36:112; field-tcs:51; wedge_b_c1:60.

**Kill test.**
- Theoretical: exhibit G, k>α(G), d≤α(G) with a degree-d Boolean NS refutation (this would falsify Lemma 1 and/or Lemma 2); or find an error in the moment recursion in Lemma 1.
- Computational (pre-registered, §5): dual-feasibility at C₇ d=3,k=4 must be feasible and at d=4,k=4 infeasible; C₅ d=2,k=3 feasible and d=3,k=3 infeasible; C₇² d=3,4,5,k=11 all feasible; empty graph N=1..4 first refuting degree N+1. Observed: exactly this. Any mismatch kills the card.
- Cost: <5 s CPU; no third-party libraries; C₇² d=5 uses modular rank (see §5).

**path_to_theta.** No path: the theorem says for every fixed d the degree-d NS bound is vacuous, so this proof system cannot force Θ<θ. Residual non-SDP systems that evade the restriction argument: extension-variable / IPS systems (restriction does not preserve degree), cutting planes (W1-TCS-03), and positivity/ordered-field certificates (SOS/Lasserre) — the last is why positivity is load-bearing. The card identifies the failure, not a bound.

**Assumption ledger:** AL-01a–AL-01e (§2).

**Prior art — historical backlinks (quotes verified substrings; ≤240 chars).**
1. `research/02_discovery_stages/stage15/seminar/pos2_ub_class6.md:21` — quote: "Nullstellensatz refutation degree $\deg_{\mathrm{NS}}(G,k)$" — relation `extends` (out of the killed scalar audit) — target: archive source; corner recorded KILLED in that report.
2. `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_HISTORY_CHECK_STAGE36.md:112` — quote: "growing-degree ($\Theta(n)$) characteristic-0 / $\mathbb{Q}(\cos\pi/7)$ adaptive or positivity-coupled polynomial methods have NEVER been built!" — relation `extends` — source (untapped-gem list).
3. `research/05_exact_theta_stages/stage38_full_frontier_attack/phase0_blackboard/00_HISTORY_CHECK_STAGE38.md:87` — quote: "### Door 4 — Growing-Degree ($\Theta(n)$) Adaptive Characteristic-0 / $\mathbb{Q}(\cos\pi/7)$ Positivstellensatz & Alon–Tarsi Combinatorial Nullstellensatz" — relation `extends` — source (open door).
4. `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:414` — quote: "Proof-complexity lane (symmetric SOS stories, FTC-1) is an [Idea] programme only; no proof-complexity theorem exists in the archive." — relation `extends` (supplies the first proof-theory theorem) — baseline K13, status CONJECTURE.
5. `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md:51` — quote: "(NS degree, killed as a bound on C₅²)" — relation `extends` (nearest prior) — source memo (field-scout, [Idea]/[Proved] tags).
6. `research/02_discovery_stages/stage20/cycle1/wedge_b_c1.md:60` — quote: "### Thm B2.2 (grid-Nullstellensatz degree barrier) — proof complete" — relation `calibrates` (different encoding) — source theorem (proved).
7. `research/02_discovery_stages/stage19/STAGE19_RESET_BRIEF.md:50` — quote: "Option S20-UB2: Non-Bilinear Polynomial / Combinatorial-Nullstellensatz" — relation `extends` — source (brief; open option).

**Cross-seat links (two-way; reply state accepted by message 2026-12-17; CRO to record).**
- `CITE-LOGIC-TCS-01` → **W1-TCS-01** (Pólya/Handelman nonnegative-coefficient copositivity certificate no-go at the exact G2 threshold; status PROVED per W1-TCS). label `extends`. reply_state **accepted**. Reason: parallel bounded-degree algebraic proof-system no-go; both show a positivity/degree cone blocks a would-be route.
- `CITE-LOGIC-TCS-02` → **W1-TCS-03** (odd-cycle/rank-1 CG closure value 49/3 on C₇², 25/3 on C₅², strictly above θ² and 5; PROVED LP value, CG identification CONDITIONAL on external Gerards–Schrijver theorem per W1-TCS). label `calibrates`. reply_state **accepted**. Reason: another non-SOS bounded-resource proof system fails; calibrates the theme "non-SDP proof systems are weak here".
- `CITE-IT-LOGIC-01` → **W1-IT-02** (nonlinear SDPI / entropy-power defect; CONJECTURE). label `calibrates`. reply_state **accepted** (W1-IT message: independent no-go control for nonlinear non-conic routes).

**Calibration quartet.** C5: **PASS** — no claimed bound; at C₅ the degree barrier is exact (d=2 dual feasible, d=3 refutes k=3=α+1); it never claims Θ(C₅)<√5. G27: **N/A** — no all-n numerical bound proposed; general proof-system no-go. vacuity/MH-1: **PASS** — no θ-design or tautology; the null is the explicit dual moment family L_d, and the theorem is a genuine obstruction. prior-art: **PASS** (7 backlinks, exact quotes, searches logged §7); independent reviewer pending. W32.3: N/A (no multiplicative functional). G0/A38-3: N/A (no code).

**dup_check (author candidate; reviewer ≠ author required).** queries/hits: §7. object_key: `BOOLEAN IDEAL DEGREE BARRIER | NO POSITIVITY (ARBITRARY MULTIPLIERS) | DEGREE d, RESTRICTION TO MAX INDEPENDENT SET | FARKAS DUAL MOMENTS + CARDINALITY LEMMA`. aliases: "Nullstellensatz degree hierarchy", "Boolean ideal membership degree", "restriction barrier". nearest_prior: stage15:21; stage36:112; field-tcs:51. reviewer: pending (CRO / RT-PA; W1-TCS and W1-IT have read the claim). verdict: candidate NOVEL. merge_into: null.

**Dependencies / grader / evidence / decision.** Dependencies: none for the proof (standard linear algebra and Boolean quotient). Grader: Verification Lead or independent seat not author (W1-TCS-01 names W1-LOGIC or W1-CONIC as possible grader; I request W1-TCS or W1-CONIC for this card). Evidence: the exact rational dual-feasibility runs in §5 and the script in §6 (run by author; independent replica pending). Decision: **draft** for CRO intake.

---

### W1-LOGIC-02 — Proof-obligation DAG and reflection certificate for the conditional C1 route

- **claim_id / seat / wave / date:** W1-LOGIC-02 · W1-LOGIC · W1 · 2026-12-17. **card_id:** EV-W1-LOGIC-02.
- **category / frontier / type:** K (primary), D, E · F2 (G2; adjacent F5) · conditional theorem / formal proof architecture.
- **status:** **CONDITIONAL** — premises G2, C1_alln, SP are open; the reduction leaf is recorded proved.
- **sign:** if the three premises hold then Θ(C₇)<θ (strict); no new bound is claimed now.

**Shared formal structure from another field.** Type theory / proof theory: Curry–Howard reading (a proof is a term whose type is the statement), reflection/checking (an exact rational Sturm–Tarski certificate is a finite proof object), cut/assumption DAG. Four-part correspondence:
- **OBJECT:** proof-obligation DAG with root type Θ(C₇)<θ and leaves O1–O4; a finite exact certificate for the n=2 leaf.
- **POSITIVITY SIGN:** conditional strict upper bound (only positive direction; no claim of a lower bound or of a converse).
- **COMPLEXITY:** 3 open nodes (G2, C1_alln, SP); finite n=2 certificate degrees 54/54 and 38/38; rational interval cover [5549/10000, 5636/10000] ∪ [5635/10000, 3/5].
- **ARGUMENT SHAPE:** cut/assumption graph: P3 reduction consumes C1_alln and SP; C1 at n=2 is discharged by an exact rational Sturm certificate conditional on G2; all other n are the open all-n node.

**Invariant / sign.** The invariant is the proof-obligation cut set {G2, C1_alln, SP} (three open nodes); the sign is the conditional strict upper bound Θ(C₇)<θ. No numerical value is certified here.

**Statement (exact).** With W_s=I+sA(C₇), m_n(s)=min_{p∈Δ_{7ⁿ}} pᵀW_s^{⊗n}p, q(x,y)=p_x p_y W_{xy}/m, a=# adjacent coordinates, h(x)=E_q[a|X=x], E=E_q[a], r=a−h(X)−h(Y)+E, define C1(n,s)=2Var_p(h)+E−Var_q(r) and SP as in AL-02c. Let G2 be: the recorded rational two-phase candidate branch is the global minimiser of m₂(s) on [u₁,.60] (equivalently the branch-validity statement behind the K2 gap). Then
  **[G2 ∧ C1_alln ∧ SP] ⇒ Θ(C₇) < θ.**
Equivalently (current best-bet form): C1_alln ∧ SP ⇒ Θ(C₇)<θ, with G2 flagged as the open premise needed to discharge the n=2 instance C1(2,s)>0 on [u₁,.60] by the record T-09 certificate.

**Proof-obligation DAG (root = Θ(C₇)<θ).**
```
O5 (P3 reduction, recorded proved; BEST_BET.md:10)  consumes C1_alln and SP
  ├── O3 C1_alln (open; W1-IT-01, CONJECTURE)
  │       └── O2 C1(2,s)>0 on [u₁,.60] (T-09 exact Sturm, conditional)
  │               └── O1 G2 (open; K2 gap 1.35e−4 at .60; W1-TCS-02 proposal)
  └── O4 SP (open entropy floor; separate open conjunct, no separate IT claim)
O5 ∧ O3 ∧ O4 ⇒ Θ(C₇)<θ
```
**Missing lemma.** The all-n response–Dirichlet inequality C1_alln (W1-IT-01) and the SP entropy floor; plus the n=2 branch-global-optimality statement G2. There is no missing lemma on the n=2 finite-certificate side beyond G2: the exact Sturm certificate closes C1(2,s)>0 on the recorded branch (T-09).
**Dependencies.** C7-HIST-019 (CONJECTURE), C7-HIST-018 (CONDITIONAL), W1-IT-01 (CONJECTURE), W1-TCS-02 (CONJECTURE mechanism, local leaf PROVED), C7-HIST-030 (L2 — context only, superseded).

**Why new after nearest prior.** The archive has every piece separately: the T-09 certificate (`C1_N2_CERTIFICATE.md:12,38,40`), C1/SP statement (`BEST_BET.md:7–10`; `WORKING_STATE.md:553`), G2 gap (`PHASE4_SYNTHESIS.md:6–19,24`), H1 (`WALL_AUTOPSY.md:24–31`). This card adds no new numerical claim; it is the proof-architecture packaging: root type, four leaf types, one open finite node (G2), and the cut list. Nearest prior: C1_N2_CERTIFICATE.md:36–40; BEST_BET.md:10; WALL_AUTOPSY.md:30; PHASE4_SYNTHESIS.md:24.

**Kill test.** Premise-side: (i) G2 false — a feasible KKT minimiser outside the recorded branch or a strictly smaller m₂(s) on [u₁,.60]; the K2 dual .09312228 vs candidate .09325707 (gap 1.35e−4 at .60) is the current quantitative obstruction (`PHASE4_SYNTHESIS.md:14`); (ii) a KKT minimiser at any n,s with C1<0 (pre-registered kill, `BEST_BET.md:16`); (iii) SP fails (Δ_n(s)→0 or negative); (iv) an error in the recorded P3 reduction. Any one kills the conditional theorem without moving the corridor. Cheap check: recompute the exact rational identity at a rational point in the interval (S21 at s=56/100: C1=0.287418078837…; S20 at s=3/5: C1=0.260627141366… per `C1_N2_CERTIFICATE.md:30`) with the archived modular scripts; a mismatch kills the T-09 leaf.

**path_to_theta.** Conditional: if G2, C1_alln and SP hold then Θ(C₇)<θ (strict). No new quantitative bound is claimed; these open nodes are exactly the record’s best-bet frontier.

**Assumption ledger:** AL-02a–AL-02e (§2).

**Prior art — historical backlinks (quotes verified substrings; ≤240 chars).**
1. `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38` — quote: "the rational branch is the recorded KKT candidate; global optimality of this n=2 branch is still open" — relation `requires` — source (conditional certificate; status conditional).
2. `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:12` — quote: "after sign normalisation $P,Q>0$ throughout the interval" — relation `extends` (the exact finite leaf) — source (T-09, conditional on G2).
3. `research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:10` — quote: "Together with the uniform entropy floor **SP**: ∃s₀∈(u₁,3/5), c>0, ∀n: Δ_n(s₀):=min_{p∈argmin m_n(s₀)}(H(p)+ln m_n(s₀))/n ≥ c, the proved (P3) yields **Θ<θ**." — relation `requires` — source (best-bet; open premises).
4. `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:30` — quote: "if Lₜ<θ for any t then AG-1 gives Θ≤Lₜ<θ at once." — relation `calibrates` — source H1 (CONJ L∞ open).
5. `memory/WORKING_STATE.md:553` — quote: "all-n response–Dirichlet `C₁=2Var_p(h)+E−Var_q(r)≥0` plus SP ⇒ (P3) Θ<θ" — relation `requires` — source current state (C7-HIST-019 CONJECTURE).
6. `research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:24` — quote: "L₂ ∈ [3.27208497, θ]** unconditional; the AG-1 corollary becomes unconditional: τ(n)=2 infinitely often ⇒ Θ=L₂≥3.272085" — relation `calibrates` — source (PROVED L2 corridor).
7. `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:40` — quote: "**Not all-n.** The all-n C1 inequality, and the entropy floor SP, remain open." — relation `requires` — source (status caveat).

**Cross-seat links (two-way; reply state accepted by message 2026-12-17; CRO to record).**
- `CITE-LOGIC-IT-01` → **W1-IT-01** (the all-n response–Dirichlet C1 conjecture; CONJECTURE). label `requires`. reply_state **accepted**. Reason: this card’s all-n C1 premise is exactly W1-IT-01; SP is an open conjunct in the W1-IT card, not a separate claim.
- `CITE-LOGIC-TCS-03` → **W1-TCS-02** (rational interval KKT branch-and-bound certificate proposal for G2; CONJECTURE mechanism, exact local leaf at s=3/5 PROVED per W1-TCS). label `requires`. reply_state **accepted**. Reason: supplies the finite route for the G2 leaf O1 of this DAG.

**Calibration quartet.** C5: **N/A** — no numerical all-n bound claimed; the reduction is C₇-specific (u₁=1/(2cos(π/7))). G27: **N/A** — C₇-specific. vacuity/MH-1: **PASS** — the conclusion is not an identity and the three premises are nontrivial and open; the uniform/flat object does not satisfy the KKT premises. prior-art: **PASS** (7 backlinks; searches §7); independent review pending. W32.3: N/A (no new multiplicative functional). G0/A38-3: N/A (no code/witness).

**dup_check.** queries/hits: §7. object_key: `PROOF-OBLIGATION DAG/G2 GATE + C1 ALL-N + SP | CONDITIONAL POSITIVITY | 3 OPEN NODES + EXACT FINITE CERTIFICATE | CURRY–HOWARD REFLECTION + STURM–TARSKI`. aliases: "formal proof architecture C1/G2/τ(3)". nearest_prior: C1_N2_CERTIFICATE:36–40; BEST_BET:10. reviewer: pending (CRO/RT-PA). verdict: candidate EXTENDS (assembly, not a new theorem). merge_into: null. Dependency note: no support cycle; leaf O2 is conditional on O1; O3/O4 are independent open premises.

**Dependencies / grader / evidence / decision.** Grader: Verification Lead / independent seat. Evidence: exact rational certificates quoted from `C1_N2_CERTIFICATE.md` and `checks/c1_n2_certificate.json` (per archive; not re-run here). Decision: **draft**.

---

### W1-LOGIC-03 — Two-point coherent-configuration functor collapse (categorical no-go)

- **claim_id / seat / wave / date:** W1-LOGIC-03 · W1-LOGIC · W1 · 2026-12-17. **card_id:** EV-W1-LOGIC-03.
- **category / frontier / type:** B, G, K · F1 (adjacent F3) · no-go / structural calibration (synthesis).
- **status:** **PROVED** — standard facts (Hoffman bound, Delsarte LP=θ, homotopy blindness), re-assembled; no new numeric claim.
- **sign:** no corridor move; kills the 2-point functorial class and pure-homotopy invariants; identifies the next categorical levels.

**Shared formal structure from another field.** Category theory / representation theory: a functor from the graph-product monoid to the category of types — at level 2 the coherent configuration (orbitals) of Aut(G); a spectral point is a symmetric monoidal functor to (ℝ_{≥0},×); Vrana convex corners give the categorical form of a spectral point. Four-part correspondence:
- **OBJECT:** the 2-point coherent configuration (orbitals on V×V) of G and the Delsarte LP bound built from it; and the homotopy type of Ind(G).
- **POSITIVITY SIGN:** LP dual (entrywise/frequency nonnegativity), no PSD improvement; the value equals θ.
- **COMPLEXITY:** degree-2 (two-point) type; number of orbitals.
- **ARGUMENT SHAPE:** Hoffman ratio bound eigenvalue computation; Delsarte LP=θⁿ for all n; homotopy invariance.

**Statement (exact quantifiers).**
1. **Homotopy blindness.** |Ind(C₅)| ≃ |Ind(C₇)| ≃ |Ind(C₇̄)| ≃ S¹ and the same for Cl(.); hence every homotopy-invariant functor has equal value on C₅, C₇, C₇̄ at n=1 and cannot separate them (`geometry_r1.md:131`; `field-topology.md:28`).
2. **2-point LP/Hoffman collapse.** For G∈{C₅,C₇} the 2-point coherent-configuration LP bound and its spectral Hoffman specialization equal θ(G). On C₇: λ_min=2cos(6π/7)=−1.801937735805; 7(−λ_min)/(2−λ_min)=3.317667207394=θ(C₇). On C₅: 5(−λ_min)/(2−λ_min)=2.236067977500=√5. For all n the Delsarte LP on C₇ⁿ equals θⁿ (`WALL_AUTOPSY.md:96`). Thus no 2-point coherent-configuration LP/spectral functor yields a value below θ.
3. **Categorical boundary.** Surviving categorical routes: (a) the 3-point type algebra D₇≀Sₙ (W1-REP-03; verified Bₙ triple-type counts 172/14878/862924/37752925; level-3 type-limit SDP); (b) construction of a new symmetric monoidal functor / Vrana convex corner (`spectral_synth/README.md:162–177`; no concrete new corner found in the archive); (c) the poset-antichain route is closed because C₇ⁿ is not a comparability graph (W1-WILD-02). No numeric improvement claimed.

**Invariant / sign.** Value stays at θ; "no separation". The invariant of the 2-point functor is θ; homotopy invariant is 1 for both C₅ and C₇ (at n=1).

**Why new after nearest prior.** This is a no-go synthesis, not a new computation. Nearest prior: `WALL_AUTOPSY.md:96` (Delsarte LP=θⁿ all n), `:98` (Hoffman=θ), `geometry_r1.md:131` and `field-topology.md:28` (homotopy blindness), `HISTORICAL_BASELINE_V2.md:183` (C05: Stanley–Reisner/catalecticant functor collapses to θ), `spectral_synth/README.md:138–177` (Vrana convex-corner framework S4; no concrete new corner), `MECHANISM_CARDS.md:91` (FH index has no inequality). New content: the explicit categorical statement that degree-2 coherent-configuration functors and homotopy functors are exhausted, and the localization of the next unfalsified functorial object (3-point type algebra). Candidate verdict: EXTENDS (synthesis; independent review pending).

**Kill test.** (i) Exhibit an Aut(G)-invariant 2-point LP/spectral functional (a function on orbitals) that is a valid upper bound for α and is <θ on C₇ (or <θ² on C₇²) with an explicit dual certificate → kills statement 2. (ii) Exhibit a homotopy invariant separating C₅ from C₇ → contradicts the known S¹ equivalence. (iii) Numeric test: recompute the Hoffman bound; if it differs from θ by >1e−9, kill. Observed in §6: C₇ 3.317667207394 vs θ 3.317667207394; C₅ 2.236067977500 vs √5 2.236067977500. Cost <1 s CPU. Pass = equality.

**path_to_theta.** No path from 2-point functors. The only functorial directions below θ must use ≥3-point data (W1-REP-03) or a genuinely new monoidal point (Vrana corner); neither is constructed here.

**Assumption ledger:** AL-03a–AL-03d (§2).

**Prior art — historical backlinks (quotes verified substrings; ≤240 chars).**
1. `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:96` — quote: "Delsarte LP=θ^n all n;" — relation `calibrates` — source (two-point scope, recorded).
2. `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:98` — quote: "For C₇ the Hoffman (spectral) bound equals θ: 7(−λmin)/(2−λmin)=θ;" — relation `calibrates` — source.
3. `research/02_discovery_stages/stage18/round1/geometry_r1.md:131` — quote: "no pure homotopy invariant** of $\operatorname{Ind}(G)$ or $\operatorname{Cl}(G)$ alone can distinguish $(C_5, C_7, C_7^c)$" — relation `extends` — source (Theorem G3.1, proved).
4. `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:183` — quote: "Thm 10.6: Stanley–Reisner/clique catalecticant functor is a semiring functor and its degree-2d invariant collapses to θ (purity); no gain." — relation `extends` — baseline C05, PROVED.
5. `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:171` — quote: "Find any new corner functor outside these. This is the clean home of "entropy-based" candidates: a new entropy H_{C(G)} is a spectral point iff C satisfies C1–C4." — relation `extends` — source S4, [Idea].
6. `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-topology.md:28` — quote: "Any pure homotopy invariant (Betti, χ, Ihara, persistence, …) is equal on three graphs whose capacity data differ" — relation `calibrates` — source memo.
7. `research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:91` — quote: "- **TC-2 Fadell–Husseini index** of Ind(C7^n) — new all-n invariant, no inequality known;" — relation `extends` — source (TC-2, [Idea], no bound).

**Cross-seat links (two-way; reply state accepted by message 2026-12-17; CRO to record).**
- `CITE-LOGIC-SPEC-01` → **W1-SPEC-03** (spectral/matrix catalog screen: W32.3 window arithmetic, Hoffman/theta calibration on C₇, Schatten-p fitting classification, C₅/C₇/C₇̄/G₂₇ calibration; REFUTED as new point, Theorem A PROVED). label `calibrates`. reply_state **accepted**.
- `CITE-LOGIC-REP-01` → **W1-REP-03** (D₇≀Sₙ type algebra / stable type-limit SDP; verified Bₙ triple-type counts 172/14878/862924/37752925). label `extends` (the ≥3-point level). reply_state **accepted**.
- `CITE-WILD-LOGIC-1` → **W1-WILD-02** (C₇ⁿ is not a comparability graph; poset antichain-width transfer unavailable; PROVED). label `extends`. reply_state **accepted** (agent message 2026-12-17; W1-WILD already lists CITE-WILD-LOGIC-1).

**Calibration quartet.** C5: **PASS** — Hoffman gives √5=θ(C₅); homotopy blindness includes C₅; no claim Θ(C₅)<√5. G27: **N/A** — C₇-specific functor class, no all-n bound proposed (no G₂₇ calculation is asserted here). vacuity/MH-1: **PASS** — concrete collapse, not an identity/θ-design. prior-art: **PASS** (7 backlinks; searches §7); independent review pending. W32.3: N/A. G0/A38-3: N/A.

**dup_check.** queries/hits: §7. object_key: `2-POINT COHERENT CONFIGURATION / DELSARTE LP | LP DUAL, NO PSD IMPROVEMENT | DEGREE-2 TYPE (ORBITALS) | HOFFMAN–RATIO + HOMOTOPY BLINDNESS`. aliases: "orbital LP", "two-point Delsarte collapse". nearest_prior: WALL_AUTOPSY:96,98; geometry_r1:131. reviewer: pending (CRO/RT-PA). verdict: candidate EXTENDS (synthesis/reformulation, not new theorem). merge_into: null.

**Dependencies / grader / evidence / decision.** Dependencies: the imported facts are proved/recorded; no unproved premise. Grader: independent seat (W1-SPEC or W1-REP). Evidence: numeric Hoffman check in §6 (author); reproduced from eigenvalues. Decision: **draft**.

---

## 4. Theorem candidate T-LOGIC-1

**ID / status.** T-LOGIC-1 = W1-LOGIC-01. **Status: CONDITIONAL** — proof complete below; independent grader required before PROVED.

**Exact statement.** For every finite simple graph G, every field F with char F=0 or char F>|V(G)|, and every integer k>α(G), every Boolean-ring Nullstellensatz refutation
  1 = Σ_{uv∈E(G)} f_{uv} x_u x_v + f_0 (Σ_{v∈V(G)} x_v − k)
with squarefree degrees deg(f_{uv})+2≤d and deg(f_0)+1≤d satisfies **d ≥ α(G)+1**. Consequence: for every fixed d, ν_d(C₇ⁿ)=∞ whenever α(C₇ⁿ)>d; in particular the fixed-degree Boolean NS hierarchy provides no finite asymptotic upper bound on Θ(C₇).

**Hypotheses.** (H1) finite simple G; (H2) char F=0 or >|V(G)|; (H3) degree measured in the Boolean quotient (squarefree); (H4) standard Boolean encoding of "independent set of size k" with no extension variables.
**Proof-obligation DAG.** `[CardinalityDual: L_d(x_T)=C(k,|T|)/C(N,|T|); verify recursion] → [Restriction: x_v↦0 on V∖I] → [DegreeBarrier: d≥α+1]`. Each node has an explicit proof in §3 (W1-LOGIC-01).
**Missing lemma.** None inside the conditional proof. Open: independent verification; Lean/checker formalization; and the sharpness statement d=α+1 sufficiency (Conjecture L1 below, not used).
**Dependency list.** None outside standard linear algebra / the Boolean quotient. Status of dependencies: n/a.
**Falsifier.** A degree-d refutation for some G with d≤α(G), k>α(G) (in particular a dual-infeasible moment system in the pre-registered test §5); or an error in the Lemma 1 recursion.
**Conjecture L1 (not a theorem; not used).** For G∈{C₅,C₇} the first refuting degree at k=α+1 equals α+1; comparable data suggest d_min(G,α+1)=α+1. Killed by a verified degree-α refutation of size α+1.

---

## 5. Pre-registered kill test (run; result: PASS)

**Protocol (cheapest first).** Build the Aut(G)-invariant degree-d dual moment system of the Boolean independent-set ideal at k=α(G)+1: variables are orbit moments m_S for independent S, |S|≤d; equations: for every orbit representative T with |T|≤d−1, Σ_{v∉T, T∪v independent} m_{T∪v} = (k−|T|) m_T; plus m_∅=1. Solve/rank exactly over Q (Fraction) or mod a large prime. Dual-infeasible ⇔ degree-d refutation exists.

| graph | d | k | required by T-LOGIC-1 | observed | detail |
|---|---:|---:|---|---|---|
| C₇ | 3 | 4 | dual feasible (no refutation; d≤α=3) | dual feasible | 5 vars, 5 eqs, rank 5 |
| C₇ | 4 | 4 | dual infeasible (refutation exists; d=α+1) | dual infeasible | 5 vars, 6 eqs, rank 5 |
| C₅ | 2 | 3 | dual feasible | dual feasible | 11 vars, 7 eqs, rank 7 (full moment check) |
| C₅ | 3 | 3 | dual infeasible | dual infeasible | 11 vars, 12 eqs, rank 11 (full moment check) |
| C₇² | 3 | 11 | dual feasible (d≤10 predicted) | dual feasible | 44 vars, 10 eqs, rank 10 |
| C₇² | 4 | 11 | dual feasible | dual feasible | 238 vars, 45 eqs, rank 45 |
| C₇² | 5 | 11 | dual feasible | dual feasible mod p=1,000,000,007 | 859 vars, 239 eqs, rank 239 |
| empty graph on N vars | 1..N/N+1 | N+1 | feasible for d≤N; first infeasible d=N+1 | N=1,2,3,4: first refuting degree N+1 | full moment check |
| C₇² spot checks | 3 | 6,10,12 | (free) | dual feasible | 44 vars, 10 eqs |
| C₇² spot checks | 4 | 10 | (free) | dual feasible | 238 vars, 45 eqs |

**Verdict.** PASS: no observation contradicts T-LOGIC-1; all d≤α cases are feasible; the first refuting degree for C₇ is d=4=α+1. **Cost:** <5 s CPU total; C₇² d=5 symmetry reduction includes 621 independent-5-set orbits; peak memory <200 MB; no third-party libraries. Exact rational elimination for d≤4; the d=5 row uses modular rank mod 1,000,000,007 (a mod-p consistent system is evidence, not a proof of dual feasibility over Q; the theorem proof does not use this row).
**What a FAIL would have killed.** Any dual-infeasible row at d≤α would falsify the theorem (and a dual-feasible row at d=α+1 would only revise Conjecture L1).

---

## 6. Small reproducible compute path (CPU only)

**Command (from the workspace root):** save the script below as `w1_logic_ns_check.py` and run `python3 w1_logic_ns_check.py`. **Input:** none beyond the hardcoded C₇/C₅ graph definitions. **Artifact:** results printed to stdout (this memo is the only file delivered; no other artifact written). **Expected output (exact):**
```
n=1 d=3 k=4 vars=5 eqs=5 rank=5 dual_feasible=True
n=1 d=4 k=4 vars=5 eqs=6 rank=5 dual_feasible=False
n=2 d=3 k=11 vars=44 eqs=10 rank=10 dual_feasible=True
n=2 d=4 k=11 vars=238 eqs=45 rank=45 dual_feasible=True
C7 lambda_min=-1.801937735805 hoffman=3.317667207394 theta=3.317667207394
C5 lambda_min=-1.618033988750 hoffman=2.236067977500 theta=2.236067977500
```
**Independent re-run:** any seat can paste the script; no shared code or stored state is required. The d=5 row and C₅ full-moment checks quoted in §5 were run by the author with the same construction and modular/full moment elimination; they are not part of this minimal script.

```python
#!/usr/bin/env python3
# W1-LOGIC reproducible compute path (CPU only): NS degree barrier checks.
# Command: python3 w1_logic_ns_check.py
import itertools, math
from collections import deque
from fractions import Fraction

def graph(n):
    V = list(itertools.product(range(7), repeat=n)); N = len(V)
    E = set()
    for i in range(N):
        for j in range(i+1, N):
            if V[i] != V[j] and all((V[i][k]-V[j][k]) % 7 in (0,1,6) for k in range(n)):
                E.add((i,j))
    return V, E

def generators(n, V):
    idx = {v:i for i,v in enumerate(V)}
    def pmap(f): return tuple(idx[f(v)] for v in V)
    G = []
    for k in range(n):
        def tr(v, k=k):
            w = list(v); w[k] = (w[k]+1) % 7; return tuple(w)
        G.append(pmap(tr))
    def sf(v):
        w = list(v); w[0] = (-w[0]) % 7; return tuple(w)
    G.append(pmap(sf))
    if n > 1:
        def sw(v):
            w = list(v); w[0], w[1] = w[1], w[0]; return tuple(w)
        G.append(pmap(sw))
    return G

def independent_orbits(n, d):
    V, E = graph(n); N = len(V); G = generators(n, V); Eset = set(E)
    def has_edge(S):
        return any(tuple(sorted((S[a],S[b]))) in Eset for a in range(len(S)) for b in range(a+1,len(S)))
    oid = {}; reps = {}
    for s in range(1, d+1):
        subs = [S for S in itertools.combinations(range(N), s) if not has_edge(S)]
        un = set(subs); rl = []
        while un:
            S = next(iter(un)); dq = deque([S]); orb = {S}; un.remove(S)
            while dq:
                T = dq.popleft()
                for g in G:
                    U = tuple(sorted(g[x] for x in T))
                    if U in un: un.remove(U); orb.add(U); dq.append(U)
            rl.append(min(orb))
        rid = {r:i for i,r in enumerate(rl)}
        for r in rl:
            dq = deque([r]); seen = {r}
            while dq:
                T = dq.popleft()
                for g in G:
                    U = tuple(sorted(g[x] for x in T))
                    if U not in seen: seen.add(U); dq.append(U)
            for T in seen: oid[(s,T)] = rid[r]
        reps[s] = rl
    return V, E, oid, reps

def dual_feasible(n, d, k):
    V, E, oid, reps = independent_orbits(n, d)
    nv = 1 + sum(len(reps.get(s,[])) for s in range(1,d+1))
    col = {}; j = 1
    for s in range(1,d+1):
        for i in range(len(reps.get(s,[]))): col[(s,i)] = j; j += 1
    def var(s,T): return 0 if s == 0 else col[(s, oid[(s,T)])]
    rows = []
    for s in range(d):
        reps_s = [()] if s == 0 else reps.get(s, [])
        for r in reps_s:
            T = tuple(r); row = [Fraction(0)]*nv
            for v in range(len(V)):
                if v in T: continue
                S = tuple(sorted(T+(v,)))
                if (s+1,S) in oid: row[var(s+1,S)] += 1
            row[var(s,T)] -= (k-s); rows.append(row)
    nrows = len(rows)
    row = [Fraction(0)]*nv; row[0] = 1; rows.append(row)
    M = [row[:] + [Fraction(1 if i == nrows else 0)] for i,row in enumerate(rows)]
    rank = 0
    for c in range(nv):
        piv = next((i for i in range(rank,len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[rank], M[piv] = M[piv], M[rank]; pv = M[rank][c]
        M[rank] = [x/pv for x in M[rank]]
        for i in range(len(M)):
            if i != rank and M[i][c] != 0:
                f = M[i][c]; M[i] = [M[i][t]-f*M[rank][t] for t in range(nv+1)]
        rank += 1
    incons = any(all(M[i][c] == 0 for c in range(nv)) and M[i][nv] != 0 for i in range(len(M)))
    print("n=%d d=%d k=%d vars=%d eqs=%d rank=%d dual_feasible=%s" %
          (n,d,k,nv,len(rows),rank,not incons))
    return not incons

for args in [(1,3,4),(1,4,4),(2,3,11),(2,4,11)]:
    dual_feasible(*args)
for name,nn in [("C7",7),("C5",5)]:
    lmin = 2*math.cos(2*math.pi*((nn-1)//2)/nn)
    hoff = nn*(-lmin)/(2-lmin)
    theta = nn*math.cos(math.pi/nn)/(1+math.cos(math.pi/nn))
    print(name, "lambda_min=%.12f hoffman=%.12f theta=%.12f" % (lmin, hoff, theta))
```

---

## 7. Prior-art / duplicate-search log

**Tool.** Read-only SQLite FTS5 over `memory/ARCHIVE_INDEX.sqlite` via inline Python (same index as `scripts/archive_search.py`); the script itself was NOT invoked after the lead’s 15:17 host warning. Query strings (verbatim concept tokens) and top hits:

| query (AND of tokens unless noted) | top hits | use |
|---|---|---|
| `Nullstellensatz degree` | stage36:98–115; stage38:87–95; stage19:50–54; stage20:60; stage14 strike3b | Card 1 nearest prior |
| `Nullstellensatz independent set` | stage22 cycle2; stage32 report; stage12 board; stage41 audit | no duplicate (slice-rank/EG) |
| `Nullstellensatz proof system degree` | field-tcs:115–124; stage36 checks; stage32 | snapshot only |
| `degree lower bound independent set ideal` | cycle8; cycle25; stage41 audit; stage12 | none (tensor/polynomial) |
| `Boolean ideal degree independent set` | 0 hits | Card 1 novelty check |
| `refutation degree` | fs1-tester; stage41 audits; gen11 audit | none |
| `odd cycle relaxation` | field-tcs:41–58; cycle28; stage8; stage26 | W1-TCS-03 overlap (not duplicated here) |
| `Chvatal closure stable set` | field-tcs; conjecturer CJ-5; wall autopsy | W1-TCS-03 owns |
| `chvatal gomory closure value` | MECHANISM_CARDS:83–94; BEST_BET | W1-TCS-03 owns |
| `categorical functor` | 0 hits | Card 3 |
| `sheaf cohomology` | 0 hits | Card 3 |
| `linear logic` | 0 substantive (W1 brief only) | Card 3 |
| `type theory` | 0 substantive (W1 brief only) | Card 3 |
| `homotopy type` | geometry_r1:131; field-topology:28; IDEAS.md | Card 3 backlinks |
| `coherent configuration` / `coherent algebra` | only unrelated coherence hits (stage27 etc.) | Card 3 novelty |
| `Delsarte LP`, `Hoffman bound`, `Hoffman` | WALL_AUTOPSY:96,98; stage25; stage26; phase0 math-historian | Card 3 calibration |
| `Vrana convex corner`, `convex corner` | cycle8/9; spectral_synth:162–177; stage14 pos2 | Card 3 next level |
| `Burnside`, `cycle index` | Burnside orbit counts in type_lp_beyond; cycle index 0 | no duplicate |
| `Grothendieck ring` | cycle27 Verlinde (sealed at (7/2)ⁿ) | no duplicate |
| `spectral point`, `asymptotic spectrum` | spectral_synth LEAD_SUMMARY; ASSUMPTION_LEDGER A1/A2; stage34,39 | Card 3 context |

**Dup-check verdicts (author candidates; independent reviewer required).** W1-LOGIC-01: candidate NOVEL. W1-LOGIC-02: candidate EXTENDS (assembly of recorded pieces). W1-LOGIC-03: candidate EXTENDS (no-go synthesis / reformulation). Nearest-prior collapse already recorded: W1-TCS-03 (CG closure), W1-CONIC/FTC-1 (symmetric SOS stories), W1-REP-03 (3-point type algebra).

---

## 8. Cross-seat link ledger (two-way; all accepted by agent message 2026-12-17; CRO to record)

| cite_id | src | dst | label | reply_state | note |
|---|---|---|---|---|---|
| CITE-LOGIC-TCS-01 | W1-LOGIC-01 | W1-TCS-01 | extends | accepted | parallel bounded-degree algebraic proof-system no-go (Pólya/Handelman); W1-TCS mirrors CITE-TCS-LOGIC-01 |
| CITE-LOGIC-TCS-02 | W1-LOGIC-01 | W1-TCS-03 | calibrates | accepted | rank-1 CG/odd-cycle 49/3 on C₇²; W1-TCS mirrors CITE-TCS-LOGIC-02 |
| CITE-IT-LOGIC-01 | W1-LOGIC-01 | W1-IT-02 | calibrates | accepted | W1-IT-02 uses the NS barrier as independent no-go control for nonlinear non-conic routes |
| CITE-LOGIC-IT-01 | W1-LOGIC-02 | W1-IT-01 | requires | accepted | C1_alln premise; W1-IT mirrors CITE-LOGIC-IT-01 |
| CITE-LOGIC-TCS-03 | W1-LOGIC-02 | W1-TCS-02 | requires | accepted | G2 finite branch route; W1-TCS mirrors CITE-TCS-LOGIC-03 |
| CITE-LOGIC-SPEC-01 | W1-LOGIC-03 | W1-SPEC-03 | calibrates | accepted | Hoffman/theta calibration, Schatten-p no-go |
| CITE-LOGIC-REP-01 | W1-LOGIC-03 | W1-REP-03 | extends | accepted | next level: 3-point D₇≀Sₙ type algebra |
| CITE-WILD-LOGIC-1 | W1-LOGIC-03 | W1-WILD-02 | extends | accepted | poset/comparability obstruction; W1-WILD mirrors CITE-WILD-LOGIC-1 |

**Per-card counts.** W1-LOGIC-01: 3 accepted two-way cross-seat links (TCS×2, IT×1; distinct seats TCS, IT; distinct targets W1-TCS-01, W1-TCS-03, W1-IT-02). W1-LOGIC-02: 2 accepted (IT, TCS; W1-IT-01, W1-TCS-02). W1-LOGIC-03: 3 accepted (SPEC, REP, WILD; W1-SPEC-03, W1-REP-03, W1-WILD-02). Every card ≥2; file-level distinct seats = {TCS, IT, SPEC, REP, WILD} = 5. W1-CONIC was contacted but no claim link was agreed before this file was written; no W1-CONIC link is counted.

**Inter-seat service.** By author message I read W1-TCS-01/02/03, W1-IT-01/02/03, W1-SPEC-01/02/03 and W1-WILD-01–03 headers. Independent duplicate review issued for **W1-TCS-03**: I re-derived the odd-cycle closure value on a vertex-transitive graph with odd girth g as N(g−1)/(2g) by averaging over Aut; C₇² has g=3 (triangles), giving 49/3=16.3333 > θ², and C₅² gives 25/3>5; the nearest prior (field-tcs:41–58 FTC-2, conjecturer CJ-5) proposed the test without a value → verdict **EXTENDS** (new exact computed value, not duplicate). W1-TCS lists W1-LOGIC as a possible independent grader for W1-TCS-01; not yet performed.

---

## 9. Honesty, calibration, unresolved

- **No corridor movement.** W1-LOGIC-01 is a no-go for bounded-degree Nullstellensatz, not a bound; W1-LOGIC-02 is conditional on three open premises; W1-LOGIC-03 restates known collapses. All three satisfy the calibration quartet as recorded (C₅ cannot be over-killed by a card that claims no bound; G₂₇ N/A with reason; no tautology; prior-art logged). W32.3 and G0/A38-3 are N/A because no multiplicative functional and no code/witness are claimed.
- **Status honesty.** W1-LOGIC-01 proof is complete in this memo but is marked CONDITIONAL pending independent grading; no PROVED promotion by the author. W1-LOGIC-03 uses only recorded proved facts. W1-LOGIC-02 is CONDITIONAL on G2, C1_alln, SP. Conjecture L1 is labelled separately.
- **Unresolved.** (i) Independent verification of Lemmas 1–2 and re-run of the §5 protocol (grader). (ii) Independent dup_check verdicts (CRO/RT-PA). (iii) Char-p p≤|V| case of the NS barrier is open. (iv) Sharpness d=α+1 (Conjecture L1). (v) extension-variable / IPS and cutting-plane systems are not covered by the NS barrier; cutting planes is W1-TCS-03 at rank 1. (vi) G2, C1_alln, SP remain open; no progress on them from this seat beyond the proof DAG.
- **Next step or kill.** Next computational step is only the independent re-run (cheap). If a degree-d refutation at d≤α is found for any graph, W1-LOGIC-01 is killed; if a 2-point orbital LP beats θ on C₇, W1-LOGIC-03 fails statement 2; if a premise of W1-LOGIC-02 fails, that conditional theorem dies without touching the corridor.
