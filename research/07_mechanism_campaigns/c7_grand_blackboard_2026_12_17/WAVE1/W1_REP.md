# W1_REP.md — Wave 1 Field Seat Memo: Representation Theory and Finite Geometry

**Seat:** W1-REP (shared Team task task-13; timeline tree tree-bba8c42c2ad1a828, task w1-rep)
**Date:** 2026-12-17
**Write scope:** this file only. No commit. No other repo file edited.
**Status:** Wave 1 draft reconnaissance — cards are DRAFT, not admitted; independent grading and CRO duplicate review pending. Corridor unchanged: 3.258840066218353 <= Theta(C7) <= theta = 3.3176672073940954; audited d=700 lower checkpoint 3.2588407547461085. Both Theta<theta and Theta=theta are open.

## 0. Reading receipt

All line numbers are 1-based.

| source | lines read | what was used |
|---|---|---|
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md | 1–38 (full) | mission, non-negotiables, gates |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/AMENDMENT_1.md | 1–27 (full; esp. 5–23) | F3 definition (l.8), win definition (l.19), F1 suspension (l.6), F5/F6–F9 (l.10–14) |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CROSSREF_PROTOCOL.md | 1–235 (full) | Evidence Card §5, calibration §6, links §2–§3, orphan §7 |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1_SEAT_BRIEFS.md | 1–197 (esp. 7–20, 30–52, 58–76, 123–127) | seat row l.69, W1-REP brief l.123–127, contract l.7–20 |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md | 1–112, 234–345, 448–505 | alias split §2; categories E/F/G/H; holes WH1–WH6; F1–F5; cross-category map |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl | all 38 rows scanned; full read of C7-HIST-005,006,007,015,016,017,023,024,026,027,029,030,035,037,038 | status vocabulary and the claims cited below |
| memory/WORKING_STATE.md | 1–70, 440–569 | live state, theta/tracial/LC/AG-1 entries |
| research/07_mechanism_campaigns/operation_c7_crash/phase5/theta-rank/README.md | 1–112 | 65-block isotypic inventory, 423-dim trivial block, τ(3) |
| research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md | 1–92 | R1–R5; R2 type-limit, R3 modular p=7, R5 character-conditional |
| research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md | 60–101 | AG-1, FC-1, next tier |
| research/07_mechanism_campaigns/c7_discovery_lab/seats/field-algebraic-geometry.md | 46–80 | prior AG-1 stable type-limit card |
| research/07_mechanism_campaigns/operation_c7_crash/phase4/k2-rescue/README.md | 1–60 | K2 object, degree-5 y-monomials line 47, G2 status |
| research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md | 1–49 | C1 n=2 conditional certificate; G2 caveat |
| research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md | 1–36 | G2 branch-validity status; global optimality open |
| research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/char7_probe/ROUND5_NOTE.md | 1–79 | exact M2 target 35966/2937; required relative 1/2937 |
| research/06_socratic_steps/socratic_step21_breakthrough/char7_d1/README.md | 1–12 | char-7 D1 negative at n=3 |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/REDTEAM_PLAN_AUDIT.md | 80–120 | P-1–P-3 provenance failures |
| research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md | grep lines 19,22,38 | char-7 M2 must break translation covariance |

**Archive search receipt.** The shared memory/ARCHIVE_INDEX.sqlite was found empty (53,248 bytes, 0 files/0 chunks) at 15:11 after an accidental rebuild; the Lead is repairing it. I did not touch it. All searches below were run through a private copy of scripts/archive_search.py + scripts/archive_index.py in /tmp/c7rep (only REPO_ROOT/DB_PATH/LOCK_PATH redirected), against a private FTS5 index freshly rebuilt from this workspace: 5,760 files, 92,406 chunks, 285.6 MB, 17.7 s; skip_sync=True. No repo file was modified for searching. Query log and top hits are in §9 and in each card's dup_check.

**No commit / no other writes.** /tmp scratch only; this memo is the only deliverable.

## 1. One-screen result

| id | one-line claim | frontier | category | status |
|---|---|---|---|---|
| W1-REP-01 | Wedderburn block reduction of the D7≀S2-invariant Γ3 degree-5 Gram cone at n=2: 20 exact blocks (sizes listed); literal monomial orbit counts are 7639 (all) / 5061 (squarefree), not 181/2397; only 5061 and 9.28B match F3's advertised pair | F3 | G, E | NUMERICAL |
| W1-REP-02 | Modular p=7 representation theory of F7[Z7^n]: Loewy layer dims (n=2: 1,2,3,4,5,6,7,6,5,4,3,1), A(C7) over F7 has eigenvalue 2 with Jordan blocks 4+3; covariant M2 route is a local-algebra no-go; any defect must be non-covariant | F5 | G, F, K | CONJECTURE |
| W1-REP-03 | Stable type-limit SDP via the B_n type algebra: verified pair-type counts 25,325,2925,20475 and triple-type counts 172,14878,862924,37752925 (n=1..4); the first n=2 calibration is still unrun. EXTENDS Step-23 R2 / AG-1 | F3 | G, E, C | CONJECTURE |
| W1-REP-TC1 | Theorem candidate attached to W1-REP-01: G-invariant SOS Gram cone = product of PSD multiplicity-space blocks (exact equivalence); missing all-n Γ3 lemma for Θ | F3 | G, E | CONJECTURE (proof sketch) |

**First kill test (ran, cheap).** KT-REP-01, §6: an independent re-run of the exact character/Burnside computation in 0.10 s CPU reproduced both multiplicity lists to the integer and matched *all* Burnside consistency sums. It **FAILED to reproduce 181/2397/9.2M/2.08B**, and **PASSED** the corrected block table (5061 = squarefree trivial multiplicity; 9,276,400,710 = squarefree pair-orbit count). Consequence: F3's quoted arithmetic must not be used as a feasibility receipt; the corrected table replaces it.

**Cross-seat links (all reply_state=accepted, by direct agent message; CRO to record):** W1-REP-01 ↔ W1-CONIC-02 (CITE-REP-CONIC-01), W1-REP-01 ↔ W1-GEOM-01 (CITE-GEOM-REP-01), W1-REP-01 ↔ W1-COMB-03 (CITE-COMB-REP-02), W1-REP-02 ↔ W1-NUM-02 (CITE-REP-NUM-01), W1-REP-02 ↔ W1-SPEC-03 (CITE-SPEC-REP-01), W1-REP-03 ↔ W1-COMB-02 (CITE-COMB-REP-01), W1-REP-03 ↔ W1-OPALG-02 (CITE-OPALG-REP-01), W1-REP-03 ↔ W1-LOGIC-03 (CITE-LOGIC-REP-01).

**Unresolved blockers.** (i) Independent duplicate reviewer / grader not yet assigned (CRO); (ii) no all-n Γ3 lemma (path_to_theta); (iii) the n=2 Γ3 invariant block SDP has a 58,565×58,565 PSD block (27.4 GB dense) so a sparse subcone is required; (iv) F3's 181/2397/9.2M/2.08B provenance still open (we could only match 5061 and 9.28B in the squarefree degree-5 module).

## 2. Ground truth and conventions

- Θ(C7) := lim_n α(C7^⊠n)^{1/n}; 3.258840066218353 ≤ Θ ≤ theta = 3.3176672073940954; audited d=700 checkpoint 3.2588407547461085. θ²=11.006915699, θ³=36.517283269.
- G := Aut(C7²) = D7≀S2, |G|=14²·2=392, acts on the 49 variables x_v, v∈Z7², by signed coordinate permutations plus translations. G_n = D7≀Sn throughout; B_n = Z2≀Sn is the stabilizer of 0 (order 2^n n!).
- Degree-5 monomials in 49 variables: C(53,5)=2,869,685; squarefree degree-5: C(49,5)=1,906,884.
- "Γ3" is used exactly as in AMENDMENT_1.md:8: the Parrilo level-3 copositive SOS lift, polynomial (Σ_i x_i²)^3 · Σ_ab M_ab x_a² x_b² required to be SOS (degree 10 in x, equivalently degree 5 in y_i=x_i²). Its Gram basis is the degree-5 monomial space; this is the object we block-diagonalize for n=2. No other definition of Γ3 is assumed.
- All numerical claims are finite-n unless explicitly said; no finite-n datum is upgraded to an asymptotic claim.

## 3. Mechanism cards

### W1-REP-01 — Wedderburn block reduction of the D7≀S2-invariant Γ3 Gram cone; F3 orbit-count audit

- **Card id / evidence id:** W1-REP-01 / EV-W1-REP-01 · **seat:** W1-REP · **wave:** 1 · **date:** 2026-12-17
- **category:** [G, E] · **frontier:** F3 · **type:** structural · **status:** NUMERICAL (exact finite character computation; independent grading pending)
- **quantifiers / scope:** G=D7≀S2 (order 392), 49 variables on Z7²; degree-5 monomial module M5 and its squarefree subspace M5^sq; exact finite n=2 statement. The equivalence lemma is stated for any finite group acting on a monomial space (all n, degree 5).
- **statement (exact):**
  Let Ω5 be the degree-5 monomials in {x_v : v∈Z7²}, |Ω5|=2,869,685, and let χ5(g)=[t^5] Π_{cycles C of g on Z7²} (1−t^{|C|})^{-1} (number of degree-5 monomials fixed by g). Let m_λ = ⟨χ5, χ_λ⟩_G for the 20 irreps λ of G (dims d_λ = [1,1,1,1,4,4,4,4,4,4,2,4,4,4,4,4,4,8,8,8]). Then the cone of G-invariant degree-10 SOS Gram forms for the Γ3 lift is linearly isomorphic to Π_λ PSD_{m_λ}, with
  **all-monomial basis:** m = [7639, 7358, 7358, 7090, 29557, 29008, 29557, 29008, 29557, 29008, 14560, 29557, 29557, 29557, 29008, 29008, 29008, 58565, 58565, 58565]; Σd·m=2,869,685; Σm²=21,008,955,902; Σm(m+1)/2=10,504,763,496; max block 58,565.
  **squarefree degree-5 basis:** m = [5061, 4896, 4896, 4743, 19617, 19299, 19617, 19299, 19617, 19299, 9660, 19617, 19617, 19617, 19299, 19299, 19299, 38916, 38916, 38916]; Σd·m=1,906,884; Σm²=9,276,400,710; Σm(m+1)/2=4,638,390,105; max block 38,916.
  **Provenance audit:** under the literal D7≀S2 action the number of degree-5 monomial orbits is m_trivial=7639 (all) / 5061 (squarefree); the squarefree pair-orbit count is 9,276,400,710 = 9.28B. The advertised F3 counts 181, 2397, 9.2M and 2.08B are **not reproduced** by this action/basis; only 5061 and 9.28B match the squarefree degree-5 module. They remain UNVERIFIED (consistent with REDTEAM_PLAN_AUDIT.md:97).
- **shared formal structure (imported from another field) — formal correspondence (OBJECT / POSITIVITY SIGN / COMPLEXITY / ARGUMENT SHAPE):**
  - OBJECT: G-invariant symmetric Gram matrices on M5 (equivalently, elements of the commutant of R[G] on M5) ↔ the cone of G-invariant SOS forms for P_M=(Σ x_v²)^3 Σ_ab M_ab x_a² x_b².
  - POSITIVITY SIGN: exact cone isomorphism X≽0 ⇔ B_λ≽0 for all λ (no optimum change, no weakening, no strengthening): averaging a Gram matrix over finite G preserves the polynomial.
  - COMPLEXITY: invariant symmetric forms have Σm_λ² or Σm_λ(m_λ+1)/2 parameters, 21.0B / 10.5B (all) and 9.28B / 4.64B (squarefree), against one block of dimension 2.87M / 1.91M; after the isotypic split the largest PSD block is 58,565 (27.4 GB dense) / 38,916 (12.1 GB dense).
  - ARGUMENT SHAPE: average over finite G → Schur–Wedderburn (M5 = ⊕_λ V_λ ⊗ W_λ) → invariant form X = ⊕_λ I_{dλ} ⊗ B_λ → PSD iff B_λ≽0 → character/Burnside multiplicities.
  This is the standard symmetry-reduction theorem of invariant theory; the new content is its exact instantiation on this module and the corrected count audit.
- **why new after nearest prior:** the archive contains isotypic block decompositions of three different modules — AG-1's 15,444-state level-3 moment matrix (65 blocks; G01/E10), the B3 317-dim 3-point SDP (10 blocks [1,66,36,4,51,36,16,81,9,17]; G02), and the tracial n=4 moment SDP (38 blocks; G03). None is the degree-5 monomial module of the Γ3 Gram cone, and no prior table of m_λ exists; the archive queries in §9 returned no such list. The also-new part is negative: the literal F3 count 181/2397 does not come from the stated D7≀S2 action, while 5061 and 9.28B coincide with the squarefree degree-5 module. Nearest prior therefore: Step-23 R2/AG-1 for block decompositions of moment matrices, and theta-rank README:16 for the "symmetry alone does not avoid the 15,444² block" caution; this card extends the same method to a new module and audits the F3 numbers.
- **assumption ledger (assumption broken / not assumed):**
  - (B1) BROKEN: "the F3 arithmetic 181/2397/5061, 9.2M/2.08B/9.28B is an established feasibility receipt". It is not: only 5061 and 9.28B are matched, in the squarefree degree-5 module. Named source: AMENDMENT_1.md:8 + REDTEAM_PLAN_AUDIT.md:97.
  - (B2) BROKEN: "the orbit blow-up makes the invariant Γ3 Gram cone analytically inaccessible". The isotypic form is explicit and 20-block; the remaining obstruction is the 58,565-dim block, not a missing symmetry group.
  - (A1) USED, valid for this convex SDP: averaging over a finite symmetry group is lossless for a PSD Gram cone (it is the SDP-projection argument; it does NOT assume the false WH5 symmetry-losslessness for nonconvex θ-ceiling/QP problems).
  - (A2) NOT assumed: G2 global optimality, C1, Lasserre closure, any unproven ledger claim. (Context only: G01/G02/G03/E10 are existing numerical or proved data; the structural lemma does not rest on them.)
  - (A3) OPEN: whether the Γ3 invariant block SDP value at n=2 is < θ²; whether any all-n Γ3 extension exists. Neither is assumed.
- **invariant / sign:** the invariant is the block multiplicity vector m_λ and the dimension identities (Σd m = dim M5; m_trivial = number of monomial orbits; Σm² = ordered pair-orbit count; Σm(m+1)/2 = unordered pair-orbit count). Sign: equivalence; no inequality direction is claimed. A value below θ²=11.006915699 (if obtained) would be a finite-n upper bound in (10, θ²), not an asymptotic bound.
- **falsifiable consequences:** (i) Burnside/cycle-index gives m_trivial=7639 (all), 5061 (squarefree); (ii) Σd·m=2,869,685 and 1,906,884; (iii) unordered pair-orbit counts are exactly 10,504,763,496 and 4,638,390,105 (independently checked from χ(g)²+χ(g²)); (iv) 181 and 2397 are not obtainable from this action on degree-5 monomials.
- **falsifier / kill condition:** (K1) the compact script in §5 fails to reproduce the lists/totals or an independent referee finds a group-action error → table killed; (K2) if the block-reduced G-invariant Γ3 SDP at n=2 returns θ²=11.006915699 (or bigger), the finite-n Γ3 cut candidate is killed; (K3) if someone derives 181/2397 from the stated definition, the audit paragraph is corrected (the block table is unaffected). Cheapest first: K1 (0.1 s).
- **minimal test:** run `python3 -B check_gamma3_blocks.py` from §5 (script inlined there). Expected stdout: the two mult= vectors and the two sums lines exactly as recorded in §5. Success threshold: exact equality of all integers and Σd·m; FAIL: any mismatch. Cost: 0.10 s CPU, <50 MB.
- **compute path:** §5; script is 60 lines, Python+numpy, no external files, deterministic; output recorded in this memo. Independent re-run: copy from §5, run, compare. (CPU only.)
- **path_to_theta (explicit):** If a Γ3-invariant lift at some n gives a finite value < θ^n *and* there is an all-n tensor-compatible family of level-3 dual certificates whose rate is L_3<θ, then Θ(C7) ≤ L_3 < θ. Immediate finite test: compute the 20-block n=2 SDP value; if it is < θ² (and >10) it is a new finite-n bound. Missing lemma: **ML-Γ3** — construct a sequence of G_n-invariant Γ3 SOS duals (or the type-limit optimum β3) with limsup root <θ; no such all-n family exists in the record. Without ML-Γ3 this card is a finite-n reduction, not a corridor move. (Cost warning: the largest block alone is 58,565²=27.4 GB dense; one must first apply a proper sparse subcone, e.g. W1-CONIC-02 parity-adapted subcone, or use matrix-free methods. Not attempted here.)
- **prior_art (exact backlinks; see §7 for quotes):**
  1. HISTORICAL_BASELINE_V2.md:299 (G01, PROVED): 15,444 states, 20 χ-orbits, 65 isotypic blocks, largest 15,444².
  2. HISTORICAL_BASELINE_V2.md:300 (G02, NUMERICAL): B3-isotypic 3-point SDP blocks [1,66,36,4,51,36,16,81,9,17].
  3. HISTORICAL_BASELINE_V2.md:301 (G03, NUMERICAL): tracial n=4 3,192 vars, 38 blocks (19+19), svec 20,072.
  4. HISTORICAL_BASELINE_V2.md:249 (E10, CONJECTURE): AG-1 θ-rank/L3 target 20 χ-orbits, 65 blocks, largest 15,444².
  5. HISTORICAL_BASELINE_V2.md:471 (F3 frontier): the unverified 181/2397/5061 and 9.2M/2.08B/9.28B numbers.
  6. AMENDMENT_1.md:8: the adopted definition of Γ3 and the provenance assertion.
  7. REDTEAM_PLAN_AUDIT.md:97: P-2, the F3 unsourced-numbers finding.
  8. research/07_mechanism_campaigns/operation_c7_crash/phase5/theta-rank/README.md:16: "Symmetry alone does NOT avoid the 15,444² block." (NUMERICAL)
  9. research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:20–26: field map of the prior Wreath/B3/Wedderburn work.
  **Nearest prior not identical:** the same Wedderburn tool but on moment-state modules; no prior degree-5 monomial/Gamma3 block list; no prior orbit-count audit matching only 5061 and 9.28B.
- **cross_links (two-way; reply_state=accepted by direct agent message; CRO to record):**
  - W1-CONIC-02 (w1-conic) — CITE-REP-CONIC-01 — relation extends — accepted. Their parity-adapted Γ3 sparse subcone is the complement needed to make the 58,565 block tractable.
  - W1-GEOM-01 (w1-geom) — CITE-GEOM-REP-01 — relation extends — accepted. B3 isotypic 3-point blocks / SO(8) harmonic recoupling calibration.
  - W1-COMB-03 (w1-comb) — CITE-COMB-REP-02 — relation calibrates — accepted. K-flat design/Fourier–Rao obstruction; our orbit counts calibrate it.
- **calibration quartet:** C5 = PASS (structural: the block isomorphism is graph-independent and preserves any C5 optimum; a numeric C5 replay of the Γ3 lift is the verification condition; no C5 over-kill can be introduced by an exact equivalence). G27 = N/A (C7²-specific finite computation; no all-n bound claimed). vac = N/A (equivalence theorem plus finite multiplicity list; no inequality, no uniform witness claim). prior = PASS (queries logged; nearest priors listed; duplicate reviewer pending). Extended: W32.3 N/A (not a multiplicative point); G0/A38-3 N/A (no empirical code claim).
- **dependencies:** none for the block theorem; uses standard representation theory. Context dependencies (not premises): G01, G02, G03, E10. No unresolved premise.
- **grader:** proposed independent grader: Verification Lead for a re-run, and W1-CONIC or W1-GEOM for a duplicate/derivation review (non-author). Author cannot self-grade.
- **evidence:** run 2026-12-17; command + transcript in §5; run_by W1-REP; verified_by pending; independent_replica pending.
- **novelty:** candidate; dup_check reviewer: CRO/independent seat (pending); verdict proposed EXTENDS (method standard, module and audit new).
- **dup_check:** queries ["Gamma3 pair orbit isotypic block", "pair-orbit blow-up representation reduction isotypic", "degree-5 monomial isotypic D7 wr S2 block multiplicity", "Schur-Weyl wreath product Wedderburn invariant SOS Gram"]; hits: HISTORICAL_BASELINE_V2.md:471, research/07_mechanism_campaigns/operation_c7_crash/phase5/theta-rank/README.md:8–28, research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:70–79, research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:18–27; object_key: OBJECT=D7≀S2-invariant degree-5 Gram cone of the Γ3 lift | POSITIVITY SIGN=exact PSD block equivalence | COMPLEXITY=Σm_λ² vs orbit blow-up | ARGUMENT SHAPE=average + Schur–Wedderburn + character/Burnside; aliases: "isotypic block diagonalisation", "Wedderburn/Gram block reduction", "Γ3 restricted symmetry"; nearest_prior as above; reviewer pending; verdict candidate EXTENDS.
- **decision:** draft.

### W1-REP-02 — Modular p=7 representation theory: Loewy/Jordan invariants and the covariant M2 no-go; non-covariant residual

- **Card id / evidence id:** W1-REP-02 / EV-W1-REP-02 · seat W1-REP · wave 1 · date 2026-12-17
- **category:** [G, F, K] · **frontier:** F5 (with F3 context) · **type:** structural / no-go + conjecture · **status:** CONJECTURE (structural facts are exact; mechanism is conjectural)
- **quantifiers / scope:** p=7; n≥1; A_n=F7[Z7^n]; exact Loewy layer dimensions and the C7 adjacency Jordan type; the M2 target is the n=2 finite statement with relative threshold 1/2937.
- **statement (exact):**
  (S1) [PROVED / standard] A_n = F7[Z7^n] ≅ F7[t_1,...,t_n]/(t_i^7) is a local symmetric algebra with maximal ideal m=(t_i) and Loewy length 6n+1; dim(m^k/m^{k+1}) = [z^k](1+z+...+z^6)^n. Computed: n=2 gives 1,2,3,4,5,6,7,6,5,4,3,2,1 (sum 49); n=3 gives 1,3,6,10,15,21,28,33,36,37,36,33,28,21,15,10,6,3,1 (sum 343). For the C7 adjacency A=x+x^{-1}∈F7[Z7], char_A(λ)=(λ−2)^7; the Jordan form of A is two blocks of sizes 4 and 3 (nullities of (A−2I)^k for k=0..4: 0,2,4,6,7; ranks 7,5,3,1,0).
  (S2) [PROVED from S1 + Step-23 rigidity] In the translation-covariant sector all linear characters of Z7^n collapse to 1 in F7 (ζ7=1), so the sector is an A_n-module problem. The covariant M2 ansatz is rigid: s=4 gives only the tube H_f(C7²)=12.25; s=5 forces H_f(C7²)≤9.8<α2=10. Hence any strict improvement toward H_f^{F7}(C7²) ≤ 35966/2937=12.245829 must be non-translation-covariant (STEP23_SYNTHESIS.md:22).
  (S3) [CONJECTURE — the card's mechanism] A non-covariant F7 rank defect sufficient for M2 must appear in the Loewy-symbol ranks of the 49 box operators T_{a,i,j}=P_{a,i,j}+P_{a,i−1,j}+P_{a,i,j−1}+P_{a,i−1,j−1}: there is a nonnegative integer deficiency vector (r_k) along the layers such that Σ_{(i,j)}(3D−S_{i,j}) ≥ (49/979)D. Conversely, if all Loewy symbols have the maximal (char-0 tube) rank, no M2 improvement exists. The first measurable invariant is the F7-rank profile of the associated graded box operators.
- **shared formal structure (imported from another field) — formal correspondence (OBJECT / POSITIVITY SIGN / COMPLEXITY / ARGUMENT SHAPE):**
  - OBJECT: modules over the local group algebra A_n=F7[Z7^n] (a local Frobenius algebra), its Loewy filtration m^k, and the box operators as elements of the matrix algebra over A_n; the symmetric-group input is the wreath product D7≀Sn (B_n stabilizer), whose Sylow 7-subgroup is Z7^n.
  - POSITIVITY SIGN: a 7-specific rank deficit can only lower an F7-Haemers upper bound (rank-based bounds are upper bounds); to matter it must beat the relative threshold 1/2937 ≈ 0.034%, i.e. H_f^{F7}(C7²) ≤ 35966/2937=12.245829 from the tube 12.25.
  - COMPLEXITY: local algebra dim 7^n; Loewy layers closed-form ([z^k](1+...+z^6)^n); n=2 has 13 layers and dim 49; the exact invariant is polynomial-time computable.
  - ARGUMENT SHAPE: modular reduction in defining characteristic → replace Fourier diagonalisation over Z[ζ7] by a Jordan/Loewy filtration over F7 → read rank defects on associated graded layers → compare to 1/2937.
  This is the modular-representation-theory counterpart of the characteristic-zero Fourier diagonalisation; the shared formal structure with invariant theory is the local Artin algebra and its radical filtration.
- **why new after nearest prior:** Step-23 R3 (representation_theorist/README.md:52–60) proposed this as an [Idea] and explicitly says "no computation run here; the record's own char-7 signal is weak". This card is the first actual computation of the local invariants and makes the no-go/conjecture explicit; nearest prior also includes the exact M2 target (ROUND5_NOTE.md:26,41–48), the char-7 D1 negative result at n=3 (char7_d1/README.md:3), the char-7 7-integrality status (HISTORICAL_BASELINE_V2.md:281), and the rigidity of the covariant ansatz (STEP23_SYNTHESIS.md:22). No prior Loewy layer vector, no prior Jordan type of A(C7) in F7, no prior statement of the non-covariant Loewy-symbol residual.
- **assumption ledger:**
  - (B1) BROKEN: "abelian Fourier diagonalisation (ζ7) survives reduction mod 7 and a covariant M2 ansatz can see the defect". In F7, x^7−1=(x−1)^7; all characters collapse; the covariant ansatz is rigid.
  - (A1) USED (standard): structure of the group algebra of a p-group; Loewy layer dimension formula; Jordan type calculation (verified in §5).
  - (A2) NOT assumed: existence of a 7-integral fitting, G2, any all-n char-7 rate. The card states why the covariant sector cannot supply M2; it does not assert M2.
  - (A3) OPEN: whether any non-covariant rank defect exists; if M2 were proved with 7-integral weights, then H_f^{F7}(C̄7³)≥6853/734=9.33651 and D1 closes negative at n=3 (ROUND5_NOTE.md:45–48), but no all-n char-7 corridor move follows.
- **falsifiable consequences:** (i) the Loewy lists and Jordan type must be reproduced by the short computation in §5; (ii) any F7 fitting in the covariant sector has rank profile determined by A_2-modules and cannot beat 12.25; (iii) if a non-covariant fitting beats 12.245829, its deficiency must show a nonzero Loewy-symbol defect; if all symbols maximal, no such fitting exists.
- **falsifier / kill condition:** (K1) an F7 translation-covariant fitting with d/s<12.25 (would contradict Step-23 rigidity, not this card's arithmetic); (K2) a computation showing all Loewy-symbol ranks are forced/maximal for every module with the required regularity, which would kill the S3 mechanism; (K3) the Loewy/Jordan numbers fail exact recomputation. Cheapest first: re-run the 0.02 s Loewy/Jordan computation.
- **minimal test:** the Loewy/Jordan snippet in §5 (0.02 s); then a rank-profile computation of the 49 box operators over F7 on an explicit fitting family (not available in the repo; cost <1 min CPU once a family is supplied).
- **compute path:** §5 (char-7 invariant block); artifact = this memo transcript; independent re-run by copying the 20-line snippet.
- **path_to_theta (explicit):** the M2 target is n=2 only and, even if proved, Step-23 records that it yields H_f^{F7}(C̄7³)≥9.33651 below the rise threshold ϑ̄³=9.39281, so it closes a char-7 D1 no-go branch at n=3 and cannot by itself move Θ. To reach Θ one would need an all-n char-7 rate (a sequence of F7 fittings with d/s≤(θ−ε)^n or an all-n rank inequality). **Missing lemma ML-M2-alln:** an all-n 7-adic rank inequality with rate<θ, equivalently a non-covariant rank defect family surviving every n. Without it the card is a no-go/calibration, not a corridor mover.
- **prior_art:** (1) representation_theorist/README.md:54 (R3 claim; [Idea]); (2) ROUND5_NOTE.md:26 (target 35966/2937; open); (3) ROUND5_NOTE.md:41 (M2 precise statement); (4) char7_d1/README.md:3 (negative n=3 verdict); (5) HISTORICAL_BASELINE_V2.md:281 (F13 char-7 status, NUMERICAL); (6) STEP23_SYNTHESIS.md:22 (M2 must break translation covariance; only char-7 room = F7[Z7²] local filtration); (7) representation_theorist/README.md:57 (first-test description, unrun).
- **cross_links:** W1-NUM-02 (w1-num) — CITE-REP-NUM-01 — relation extends — accepted (their char-7 Frobenius/jet-rank card; this card supplies the local-algebra invariant); W1-SPEC-03 (w1-spec) — CITE-SPEC-REP-01 — relation calibrates — accepted (F1/Face I spectral matrix-functionals screen and C5/G27 calibrations provide the control framework).
- **calibration quartet:** C5 = PASS (structural: 7∤5 so F7[C5] is semisimple — no Loewy defect; the mechanism predicts no char-7 effect on C5, so no over-kill); G27 = N/A (C7-specific modular statement; no general all-n bound); vac = PASS (non-vacuity: the null field p=11 gives semisimple algebra and zero defect; the hypothesis is not a tautology); prior = PASS (queries logged; R3/M2/char7_d1/STEP23 all cited). Extended controls: W32.3 N/A (not multiplicative); G0/A38-3 N/A.
- **dependencies:** Step-23 rigidity statement (STEP23_SYNTHESIS.md:22) and the exact M2 target (ROUND5_NOTE.md) are used as context/premises for the no-go; both are recorded conditionally/negatively; no ledger claim requires upgrading. G2/C1 not assumed.
- **grader:** independent: W1-NUM or Verification Lead for the exact Loewy/Jordan replay; duplicate reviewer pending.
- **evidence:** computations run 2026-12-17 (§5); run_by W1-REP; verified_by pending.
- **novelty:** candidate; dup_check queries: ["modular representation theory char 7 F7 Z7 Loewy Jordan box operator", "char-7 M2 rank defect fractional Haemers", "F7 group algebra local radical filtration Loewy", "C7 adjacency Jordan block characteristic 7"]; hits: representation_theorist README:52–61 (R3), ROUND5_NOTE:26/41, char7_d1:3, STEP23_SYNTHESIS:22; object_key: OBJECT=Loewy/Jordan invariants of A_n and box module | SIGN=no-go plus 1/2937 threshold | COMPLEXITY=polynomial in 7^n | ARGUMENT=local algebra radical filtration; verdict candidate EXTENDS R3.
- **decision:** draft.

### W1-REP-03 — Stable type-limit SDP via the Bn type algebra: exact type dimensions and the unrun n=2 calibration

- **Card id / evidence id:** W1-REP-03 / EV-W1-REP-03 · seat W1-REP · wave 1 · date 2026-12-17
- **category:** [G, E, C] · **frontier:** F3 (primary; also F5 context) · **type:** structural / construction candidate · **status:** CONJECTURE (EXTENDS Step-23 R2 and AG-1; low novelty, honest)
- **quantifiers / scope:** n≥1; T_n = C[Orb_{B_n}((Z7^n)^3)]; exact orbit counts for n=1..4 verified; SDP value is n-uniform in the limit; the first finite calibration n=2 is not run.
- **statement (exact):**
  (T1) [PROVED, computed] B_n = Z2≀Sn (= stabilizer of 0 in D7≀Sn, order 2^n n!) acts on ordered pairs/triples of Z7^n. The numbers of orbits (pair types / triple types) are: n=1: 25 / 172; n=2: 325 / 14,878; n=3: 2,925 / 862,924; n=4: 20,475 / 37,752,925. (We recomputed all four pair rows and the first three triple rows by Burnside, agreeing with R2/AG-1 for 25,172,325,2925,20475,14878 and adding 862,924, 37,752,925.)
  (T2) [CONJECTURE — the type-limit programme] Let β3 be the supremum over consistent families of level-3 type moments (diagonal mass plus a PSD 3-point flag block on the triple-type moment matrix, with marginal consistency). Then limsup_n α(C7^n)^{1/n} ≤ β3. In particular β3<θ would imply Θ(C7)≤β3<θ. (This is the Step-23 R2 / AG-1 card restated with the exact dimension sequence.)
  (T3) [first calibration test, unrun] At n=2 with only pair types (325 variables) the type-collapsed LP must equal θ²=11.006915699; adding the 3-point PSD flag block (14,878 triple-type rows) may drop below θ²; a drop is a new relaxation, no drop kills this truncation.
- **shared formal structure (imported from another field) — formal correspondence:**
  - OBJECT: type algebra T_n = C[Orb_{B_n}((Z7^n)^3)] — the commutant/centralizer of the translation action (wreath-product Hecke/partition-algebra object); pairs and triples of local coordinate patterns.
  - POSITIVITY SIGN: PSD of the 3-point flag-moment matrix; an n-uniform SDP whose value is an upper bound on limsup α^{1/n}; sign is "would prove Θ≤β3<θ".
  - COMPLEXITY: type count = number of B_n orbits; pair sequence 25,325,2925,20475; triple sequence 172,14878,862924,37752925; the n=2 triple block is 14,878-indexed (sparse).
  - ARGUMENT SHAPE: Schur–Weyl / wreath-product invariant theory (symmetry averaging) + SDP moment hierarchy; the type-algebra description is n-uniform because the structure constants are wreath intersection numbers, polynomial in n.
- **why new after nearest prior:** Step-23 R2 (representation_theorist/README.md:42–50) and the AG-1 card (field-algebraic-geometry.md:50–75) state this programme as an [Idea] and explicitly record that "its missing n=2 calibration test has still not been run". This card adds the verified type-dimension sequence including n=3, n=4 triple types (862,924 and 37,752,925 — we computed these; previously only n=1,2 were recorded), and a pre-registered first test. It is an EXTENDS, not a new object. Nearest prior not identical: Q-ψ pair-type LP (θ-tight), AG-1 level-3 moment matrix 15,444 states, tracial n=4 38 blocks; no prior computation of T_n dimensions for n=3,4 triple types.
- **assumption ledger:**
  - (B1) BROKEN: "a type-algebra SDP is just the Delsarte/type LP" — only level 1 collapses to the 2-point LP; level 3 has a genuine 3-point PSD block (Step-23 R2 l.46).
  - (B2) BROKEN: "fixed-level Lasserre closure (Conj L∞) kills all growing-level SDPs" — this object is unanchored, n-uniform.
  - (A1) USED: S_n/B_n averaging of an SDP is lossless (convex; no WH5 assumption); type sorts are well-defined.
  - (A2) NOT assumed: limit interchange; the finite-n truncations' convergence; the n=2 calibration.
  - (A3) OPEN: whether β3<θ; whether the limit is well-defined.
- **falsifiable consequences:** verified pair/triple count sequence; n=2 pair-type LP = θ²=11.006915699; n=2 3-point truncated value; C5 n=2 must give 5.
- **falsifier / kill condition:** (KT-03) n=2 pair-type LP must return θ²; if the 3-point flag block does not drop it (and similarly at n=3), kill this truncation. Also if type counts fail to match on independent re-run. Cost: pair LP 325 variables seconds; triple block 14,878 rows — dense would be ~1.8 GB per block, use sparse.
- **minimal test:** §5 type-count snippet (0.2 s; reproduces the four rows). Next: build the n=2 type-collapsed LP using the 325 pair types and check θ²; then add the 14,878 triple-type block.
- **compute path:** §5; counts run now; LP/SDP not run.
- **path_to_theta:** β3<θ ⇒ limsup α(C7^n)^{1/n}≤β3<θ directly (all-n). **Missing lemma ML-TL:** prove that the type-limit SDP value β3 is a valid upper bound on limsup α^{1/n} (limit/projective consistency and n-uniformity) and evaluate β3. Without it this is a programme, not a theorem.
- **prior_art:** representation_theorist/README.md:44 (R2 claim), field-algebraic-geometry.md:52 (AG-1 stable type-limit card), MECHANISM_CARDS.md:72 (AG-1 K=15,444 etc.), MECHANISM_CARDS.md:77 (D7≀S3 type LP = θ³), HISTORICAL_BASELINE_V2.md:299 (G01), :301 (G03), :249 (E10). Exact quotes in §7.
- **cross_links:** W1-COMB-02 (w1-comb) — CITE-COMB-REP-01 — relation extends — accepted (three-point flag-algebra / 4-point triangle LP at n=2); W1-OPALG-02 (w1-opalg) — CITE-OPALG-REP-01 — relation extends — accepted (tracial rigidity / Bn-Wedderburn calibration); W1-LOGIC-03 via CITE-LOGIC-REP-01 — relation extends — accepted.
- **calibration quartet:** C5 = NOT RUN (pre-registered: the n=2 type-collapsed LP on C5 must give 5; if not, FAIL); G27 = N/A (C7-specific type-limit); vac = PASS (uniform^{⊗k} is a feasible θ-design, so a cut can only come from the 3-point PSD block — the test is non-vacuous); prior = PASS (queries logged, R2/AG-1 cited, novelty low=EXTENDS). Extended: W32.3 N/A; G0/A38-3 N/A.
- **dependencies:** all steps conditional on the unproved type-limit convergence and on uncomputed SDP values; depends on R2/AG-1 as prior; not on G2.
- **grader:** independent: W1-COMB (flag-algebra LP) / w1-opalg for the type-algebra check; duplicate reviewer pending.
- **evidence:** type count run in §5; no SDP value claimed; status draft.
- **novelty:** candidate EXTENDS; dup_check queries: ["type-limit SDP type algebra partition algebra wreath product", "stable type-limit level 3 n-uniform SDP", "triple type counts 172 14878 Bn orbits"]; hits: representation_theorist/README.md:42–51, field-algebraic-geometry.md:50–75, ag1-tester.md:22–25; object_key: OBJECT=type algebra T_n / triple orbits | SIGN=upper bound β3<θ | COMPLEXITY=type count sequence | ARGUMENT=Schur–Weyl + moment SDP; reviewer pending; verdict candidate EXTENDS (low novelty).
- **decision:** draft.

## 4. Theorem candidate — W1-REP-TC1 (attached to W1-REP-01)

**Name:** Wedderburn block equivalence for the G-invariant Γ3 SOS cone.
**Statement:** Let G be a finite group acting linearly on a real vector space with a G-invariant monomial basis M, and let M_d=⊕_{|α|=d} R x^α be its degree-d component. Let P be a G-invariant polynomial of degree 2d. Then P is a sum of squares with a G-invariant Gram matrix iff its Gram form on M_d is G-invariant and block positive semidefinite: with M_d ≅ ⊕_{λ∈Irr(G)} V_λ ⊗ W_λ and m_λ=dim W_λ, the G-invariant symmetric forms are X=⊕_λ I_{dλ}⊗B_λ and X≽0 ⇔ B_λ≽0 for all λ. In particular, for G=D7≀S2 acting on Z7², d=5, the D7≀S2-invariant Γ3 SOS cone is linearly isomorphic to Π_λ PSD_{m_λ} with the 20 multiplicities m_λ listed in W1-REP-01; the same holds on the squarefree subspace.
**Exact quantifiers:** all finite groups G, all finite-dimensional monomial G-modules, degree d=5; numerical instance n=2.
**Hypotheses:** (H1) finite group; (H2) G preserves the monomial span (true for G=D7≀S2 acting by signed coordinate permutations on Z7²); (H3) P is G-invariant (true for P_M=(Σ x_v²)^3 Σ_ab M_ab x_a² x_b² when M is G-invariant); (H4) char 0 real field.
**Proof-obligation DAG (sketch):**
- P1 (averaging): if P=Σ_j q_j² then P = avg_{g∈G} Σ_j (g q_j)² = Σ over G-orbits of squares; the averaged Gram matrix is G-invariant. Elementary.
- P2 (isotypic): Schur's lemma gives M_d=⊕_λ V_λ⊗W_λ and End_G(M_d)=⊕_λ End(W_λ).
- P3 (forms): invariant symmetric forms are exactly ⊕_λ I_{dλ}⊗B_λ (B_λ symmetric), and X≽0 ⇔ all B_λ≽0.
- P4 (characters): χ5(g)=[t^5]Π(1−t^{|C|})^{-1}; m_λ=⟨χ5,χ_λ⟩; computed in §5; consistency sums are exact integers.
- P5 (for Θ): construct an all-n family — see missing lemma.
**Missing lemma (for any corridor movement):** **ML-Γ3** — existence of a sequence of G_n-invariant level-3 (Γ3) dual certificates / a type-limit optimum β3 with root rate <θ; otherwise the theorem only converts the n=2 invariant Γ3 computation into 20 explicit PSD blocks and cannot touch Θ.
**Dependency list:** standard representation theory (averaging, Schur–Wedderburn, character orthogonality); the §5 computation; no unproved ledger claim is a premise. Context: G01, G02, G03, E10.
**Status:** CONJECTURE (theorem candidate; equivalence proof sketch above; independent grader pending). **Grader:** Verification Lead / W1-CONIC. **Cross links / backlinks:** same as W1-REP-01 (§3). **Path to Θ:** via ML-Γ3; finite n=2 consequence: value<θ² would yield a new finite upper bound, not an asymptotic one.

## 5. Small reproducible computation path (and transcript)

Command: save the following as check_gamma3_blocks.py and run `python3 -B check_gamma3_blocks.py` (Python 3 + numpy; 0.10 s CPU, <50 MB; CPU only). It reproduces the Σd·m, Σm², Σm(m+1)/2 and m_trivial checks; an independent multiplicative consistency check (Burnside on unordered pairs) gave the same 10,504,763,496 and 4,638,390,105.

~~~python
import itertools, math
import numpy as np

N, G = 7**2, 392
coords = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int16)

def cycle_lengths(p, s, b):
    y = np.empty_like(coords)
    for t in range(2):
        y[:, t] = (s[t] * coords[:, p[t]] + b[t]) % 7
    yi = np.ravel_multi_index(y.T, [7]*2)
    seen = np.zeros(N, bool); L = []
    for i in range(N):
        if not seen[i]:
            j, n = i, 0
            while not seen[j]:
                seen[j] = True; j = yi[j]; n += 1
            L.append(n)
    return L

def fixed_mons(L, d=5, squarefree=False):
    dp = [0]*(d+1); dp[0] = 1
    for r in L:
        if r > d: continue
        if squarefree:
            for k in range(d, r-1, -1): dp[k] += dp[k-r]
        else:
            for k in range(r, d+1): dp[k] += dp[k-r]
    return dp[d]

def d7(s, b):
    return [1.0, 1.0 if s == 1 else -1.0] + ([2*math.cos(2*math.pi*k*b/7) for k in (1,2,3)] if s == 1 else [0.0]*3)

def wreath(p, s, b):
    g = [(s[t], b[t]) for t in range(2)]
    ch = []
    if list(p) == [0, 1]:
        v = [d7(*g[0]), d7(*g[1])]
        ch += [v[0][i]*v[1][i] for i in range(5) for _ in (0, 1)]
        ch += [v[0][i]*v[1][j] + v[0][j]*v[1][i] for i in range(5) for j in range(i+1, 5)]
    else:
        pc = d7(g[0][0]*g[1][0], (g[0][1] + g[0][0]*g[1][1]) % 7)
        ch += [pc[i] for i in range(5) for _ in (0, 1)]
        ch[1::2] = [-x for x in ch[1::2]]
        ch += [0.0]*10
    return ch

elems = [(p, s, b) for p in itertools.permutations(range(2))
         for s in itertools.product((1, -1), repeat=2)
         for b in itertools.product(range(7), repeat=2)]
chars = np.array([wreath(*e) for e in elems])
D = [1,1,2,2,2]; dims = [D[i]**2 for i in range(5) for _ in (0,1)]
dims += [2*D[i]*D[j] for i in range(5) for j in range(i+1,5)]
Lall = [cycle_lengths(*e) for e in elems]
for sq in (False, True):
    perm = np.array([fixed_mons(L, 5, sq) for L in Lall], float)
    m = np.rint(chars.T @ perm / G).astype(int)
    print('squarefree' if sq else 'all-monomials', 'mult=', m.tolist())
    print('  sum d*m =', int(dims @ m), ' dim =', int(perm[0]), ' pair-orbits =', int(m @ m),
          ' free =', int(sum(k*(k+1)//2 for k in m)), ' max block =', int(m.max()))
~~~

**Recorded stdout (exact, 2026-12-17; run 0.103 s wall):**

    all-monomials mult= [7639, 7358, 7358, 7090, 29557, 29008, 29557, 29008, 29557, 29008, 14560, 29557, 29557, 29557, 29008, 29008, 29008, 58565, 58565, 58565]
      sum d*m = 2869685  dim = 2869685  pair-orbits = 21008955902  free = 10504763496  max block = 58565
    squarefree mult= [5061, 4896, 4896, 4743, 19617, 19299, 19617, 19299, 19617, 19299, 9660, 19617, 19617, 19617, 19299, 19299, 19299, 38916, 38916, 38916]
      sum d*m = 1906884  dim = 1906884  pair-orbits = 9276400710  free = 4638390105  max block = 38916

Two independent checks (same session, snippets): (i) unordered pair-orbit Burnside (1/|G|)Σ_g(χ(g)²+χ(g²))/2 gave exactly 10,504,763,496 (all) and 4,638,390,105 (squarefree); (ii) float inner products were integral to rounding residual 0.0. The check script is inlined above; no other artifact is needed. (Also run: a 20-line char-7 snippet in §5b and the 172/14878/862924/37752925 type-count Burnside check.)

**§5b — small char-7 and type-count snippets (exact outputs recorded).**
Char-7: in the basis 1,t,...,t^6 (t=x−1) of F7[Z7], A=x+x^{-1} has characteristic polynomial (λ−2)^7; ranks of (A−2I)^k for k=0..4 are 7,5,3,1,0 → Jordan blocks 4 and 3. Loewy layer dims of F7[Z7^n] = [z^k](1+...+z^6)^n: n=2 → 1,2,3,4,5,6,7,6,5,4,3,2,1; n=3 → 1,3,6,10,15,21,28,33,36,37,36,33,28,21,15,10,6,3,1. (A 15-line snippet; run <0.05 s.)
Type counts (Burnside over B_n; #orbits on ordered pairs / triples): n=1 25/172, n=2 325/14878, n=3 2925/862924, n=4 20475/37752925. (We ran this; it agrees with R2 for n≤2 and adds n=3,4 triple counts.)

**Costs.** Block script 0.10 s CPU. Full Γ3 SDP: dense block 58,565² ≈ 27.4 GB (all) or 38,916² ≈ 12.1 GB (squarefree) per block, before sparsity — not attempted; requires a proper sparse subcone. Type LP n=2: 325 variables, seconds; triple block 14,878 indices (dense ~1.8 GB, use sparse). No arbitrary limits: these are cost estimates only.

## 6. Pre-registered kill test

**KT-REP-01 (ran).** Exact test: run the §5 check_gamma3_blocks.py.
- PASS thresholds (all must hold): mult lists equal the recorded 20-integer vectors; Σd·m = 2,869,685 and 1,906,884; Σm² = 21,008,955,902 and 9,276,400,710; Σm(m+1)/2 = 10,504,763,496 and 4,638,390,105; m₀ = 7639 and 5061; all values integers.
- Outcome: **PASS** on every threshold (0.10 s). The same run **fails** the advertised F3 monomial-orbit values 181/2397 (they are not produced); 5061 and 9.28B are produced (squarefree degree-5).
- What it kills: use of 181/2397/9.2M/2.08B as a feasibility receipt without new derivation; and any claimed Γ3 block reduction that ignores the actual module. It does not kill a correctly-defined Γ3 SDP: it replaces its arithmetic with the corrected table.
- Cost: 0.10 s CPU, <50 MB.

**KT-REP-02 (pre-registered, unrun).** In the 20-block Γ3 invariant SDP at n=2 (after a sparse subcone), if the optimum equals θ²=11.006915699 (or higher), kill the finite-n Γ3 cut route; if <θ² (and >10), record a new finite-n bound. Cost: requires reducing the 58,565 block; not attempted.

## 7. Exact historical backlinks (quote-verified against the file lines)

**Card W1-REP-01:**
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:299 | "Level-3 n=3 symmetry data: K=15,444 translation states, 20 χ-orbits, 65 isotypic blocks, largest 15,444²" | G01 PROVED / extends.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:300 | "B₃-isotypic block diagonalisation of the 317-dim n=3 3-point SDP: 10 blocks [1,66,36,4,51,36,16,81,9,17]" | G02 NUMERICAL / extends.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:301 | "Tracial NC n=4 symmetry reduction: 3,192 vars, 38 blocks (19+19), svec 20,072" | G03 NUMERICAL / extends.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:249 | "AG-1 level-3 type-limit SDP target L₃<θ: n=3 has 20 χ-orbits, 65 isotypic blocks, largest 15,444²" | E10 CONJECTURE / extends.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:471 | "Γ₃ restricted symmetry: monomial orbit counts 181/2397/5061, pair-orbit counts 9.2M/2.08B/9.28B; find a proper sparse subcone or representation-level reduction" | F3 frontier / audits.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/AMENDMENT_1.md:8 | "F3 Gamma3 restricted symmetry. Definition: Parrilo level-3 copositive SOS lift, polynomial (sum_i x_i^2)^3 * sum_ab M_ab x_a^2 x_b^2 in SOS (degree 10)." | adopted amendment / calibrates.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/REDTEAM_PLAN_AUDIT.md:97 | "P-2 (F3 — unsourced numbers, undefined object)." | audit finding / extends.
- research/07_mechanism_campaigns/operation_c7_crash/phase5/theta-rank/README.md:16 | "**Symmetry alone does NOT avoid the 15,444² block.**" | NUMERICAL / extends.

**Card W1-REP-02:**
- research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:54 | "The char-7 door (M2: H_f^{F₇}(C₇²)≤35966/2937, or O_idem(C₇²)≤10276/979) is a statement about **rank over F₇**" | [Idea] R3 / extends.
- research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:57 | "Compute the Loewy series (socle/radical filtration) of the F₇[Z₇²]-module generated by the box operator" | [Idea] first test, unrun / extends.
- research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/char7_probe/ROUND5_NOTE.md:26 | "H_f^F(C7²) ≤ 35966/2937 = 12.245829  (tube 12.25; relative 1/2937)" | target open / requires.
- research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/char7_probe/ROUND5_NOTE.md:41 | "**M2 (n=2 fractional-Haemers improvement).** There exist s<d and matrices A_x∈F^{s×d}, B_x∈F^{d×s}" | target open / requires.
- research/06_socratic_steps/socratic_step21_breakthrough/char7_d1/README.md:3 | "**Verdict (short):** no positive char-7 signal at n=3." | negative / extends.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:281 | "char-7 7-integrality remains unresolved; char-7 D1 at n=3 negative; fixed-field arithmetic/heights/valuations are closed." | F13 NUMERICAL / extends.
- research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:22 | "M2 must break translation covariance; only char-7 room = F7[Z7²] local filtration." | synthesis / requires.

**Card W1-REP-03:**
- research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:44 | "Write the level-3 moment relaxation in the **type algebra** Tₙ=C[Orb_{Bₙ}((Z₇ⁿ)³)] instead of on the 7ⁿ vertices." | [Idea] R2 / extends.
- research/07_mechanism_campaigns/c7_discovery_lab/seats/field-algebraic-geometry.md:52 | "After the pair-type LP (Delsarte/θ) the first n-uniform SDP (Face II) is the **level-3 type-limit SDP** of Step-23 R2" | [Idea] AG-1 / extends.
- research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:72 | "The exact n=3 translation-state count is $K=15,444$ (20 χ-orbits, 65 isotypic blocks, largest 15,444²)" | AG-1 / extends.
- research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:77 | "the $D_7\wr S_3$ Delsarte type LP at n=3 (20 difference types) has HiGHS optimum 36.51728326918372 = θ³ with dual certificate." | AG-1 calibration / calibrates.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:299 / :300 / :301 / :249 | as in card 01 | context / extends.

## 8. Cross-seat links (two-way; reply_state=accepted; by agent message; CRO to record)

| cite_id | seat | target claim | relation | reply state | fits card |
|---|---|---|---|---|---|
| CITE-REP-CONIC-01 | w1-conic | W1-CONIC-02 (parity-adapted Γ3 sparse subcone, degree-5 SOS sign-parity blocks + orbit-sum-square) | extends | accepted | W1-REP-01 |
| CITE-GEOM-REP-01 | w1-geom | W1-GEOM-01 (3-point Bachoc–Vallentin harmonic recoupling / B3 isotypic blocks / SO(8) H2/H3) | extends | accepted | W1-REP-01 |
| CITE-COMB-REP-02 | w1-comb | W1-COMB-03 (K-flat design / Fourier–Rao obstruction) | calibrates | accepted | W1-REP-01 |
| CITE-COMB-REP-01 | w1-comb | W1-COMB-02 (three-point flag-algebra / 4-point triangle LP at n=2) | extends | accepted | W1-REP-03 |
| CITE-REP-NUM-01 | w1-num | W1-NUM-02 (char-7 Frobenius / jet-rank) | extends | accepted | W1-REP-02 |
| CITE-SPEC-REP-01 | w1-spec | W1-SPEC-03 (F1/Face I multiplicative matrix-functionals screen; C5/C7/C7bar/G27 calibration) | calibrates | accepted | W1-REP-02 |
| CITE-OPALG-REP-01 | w1-opalg | W1-OPALG-02 (tracial rigidity / Universe-I conjecture) | extends | accepted | W1-REP-03 |
| CITE-LOGIC-REP-01 | w1-logic | W1-LOGIC-03 (two-point coherent-configuration / Delsarte functor collapse; next level = type algebra) | extends | accepted | W1-REP-03 |

(Optional extra offered by w1-spec: W1-SPEC-03 ↔ W1-REP-01, CITE-REP-SPEC-02, relation calibrates; harmless to record if CRO wants a third link on card 01.)

## 9. Duplicate-check and archive-search log

Search engine: private patched archive_search (see §0), queries below; "hits" are top distinctive hits, not exhaustive. All queries were run before drafting the claims. Object keys in each card.

- Gamma3 pair orbit isotypic block → HISTORICAL_BASELINE_V2.md:234–262; theta-rank/README.md:8–28; MECHANISM_CARDS.md:70–82; AMENDMENT_1.md:5–15; REDTEAM_PLAN_AUDIT.md:93–104.
- pair-orbit blow-up representation reduction isotypic → representation_theorist/README.md:30–50; theta-rank/README.md:8–28; HISTORICAL_BASELINE_V2.md:293–320.
- degree-5 monomial isotypic D7 wr S2 block multiplicity → k2-rescue/README.md:44–49 ("degree-5 y-monomials"); PHASE0_SYNTHESIS.md; no block table.
- Schur-Weyl wreath product Wedderburn invariant SOS Gram → representation_theorist/README.md:18–27; field-algebraic-geometry.md:50–77.
- association scheme Krein condition odd cycle → HISTORICAL_BASELINE_V2.md:293–320; cycle11; DEAD_ENDS_REGISTRY.
- Terwilliger algebra cycle product → representation_theorist/README.md; stage26 PLAN:399–416.
- plethysm symmetric function cycle index wreath product → representation_theorist/README.md:18–27 (says unused); no implementation.
- Specht module Young tableau graph independence, Brauer algebra Temperley Lieb graph capacity, orbit harmonics graph independent set, Bratteli diagram representation partition algebra, Schur functor immanant rank bound graph → only field-map mentions / no results.
- modular representation theory char 7 F7 Z7 Loewy Jordan box operator → representation_theorist/README.md:52–61 (R3); :8–17.
- char-7 M2 rank defect fractional Haemers, F7 group algebra local radical filtration Loewy, C7 adjacency Jordan block characteristic 7 → R3; ROUND5_NOTE; char7_d1.
- type-limit SDP type algebra partition algebra wreath product, stable type-limit level 3 n-uniform SDP, triple type counts 172 14878 Bn orbits → representation_theorist/README.md:42–51; field-algebraic-geometry.md:50–75; ag1-tester.md:22–25.
- character-conditional relaxation Fourier slice Bragg spike, Bragg spike hyperplane slicing conditional type LP → R5; science-patterns README:145–165; W7.
- K-flat design Fourier mass vanishes independent set, design condition independent set projection theta tight → FC-1 field-combinatorics:32–69.
- Krein signature odd cycle J-positive-definite → baseline G12 / HIST-027; cycle29; stage41.
- three point type LP 3-point linear programming triple distribution, three-point Delsarte LP not SDP, flag algebra triple density independent set C7 → stage36; cycle11; no new results.
- categorical/functional invariant graph capacity, Fadell Husseini index independent set → MECHANISM_CARDS.md:91 (TC-2), HISTORICAL_BASELINE_V2.md:173–205, spectral_synth/README.md:162–177.

No hit matched the exact W1-REP-01 block list, the W1-REP-02 Loewy/Jordan values, or the n=3,4 triple-type sequence.

## 10. Assumption ledger (summary of broken assumptions)

1. W1-REP-01 breaks: (i) "F3's 181/2397/5061, 9.2M/2.08B/9.28B arithmetic is an established receipt"; (ii) "the invariant Γ3 Gram cone is inaccessible because of pair-orbit blow-up". Does not break WH5 (uses averaging only for a convex SDP).
2. W1-REP-02 breaks: "abelian Fourier diagonalisation / translation-covariant ansatz survives mod 7 and sees the defect" — all characters collapse; only non-covariant defect remains.
3. W1-REP-03 breaks: "a type-algebra SDP is just the pair-type LP" and "fixed-level Lasserre closure kills all growing-level SDPs".
4. Cross-cutting: no assumption of G2 global optimality, C1, Conj L∞, or of any unproved ledger claim. WH1/WH5/WH6 statuses are quoted as they are.

## 11. Honest status / next step

- Corridor unchanged; no theorem in this memo moves Θ by itself.
- What is new and checkable now: (1) exact 20-block Wedderburn table for the Γ3 degree-5 monomial module at n=2 plus the count audit (the strongest reproducible contribution); (2) exact char-7 Loewy/Jordan invariants and the covariant no-go framing; (3) verified type-count sequence including n=3,4 triple counts.
- Next step: (a) CRO/VER independent re-run of KT-REP-01 and duplicate review; (b) W1-CONIC-02 sparse subcone on the squarefree 38,916 block; (c) if block SDP runs and gives <θ², record; (d) for the type-limit, run the n=2 pair-type LP calibration; (e) for char 7, build a non-covariant fitting module and compute the Loewy-symbol rank profile.
- No commit made; only this file written. All numerical outputs were produced on CPU in this session.

*End of W1_REP.md*
