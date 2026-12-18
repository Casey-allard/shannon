# Step 23 Convocation — seat `algebraic_geometer` (task-28): θ-bodies, θ-rank, flat extension, and the projection-variety reading of O(C₇)

**Seat:** algebraic_geometer · **Date:** 2026-12-16 · **Anchor:** origin/main `58723bb` · **Dir:** `research/06_socratic_steps/socratic_step23_convocation/algebraic_geometer/`
**Read:** STEP23_BRIEF; ROUND7_TRAcial; ROUND5/6 syntheses; BLACKBOARD; HYPOTHESIS/KILL/ASSUMPTION ledgers; WORKING_STATE tail; Step-21 STATE_SYNTHESIS §3–4; face2_level3 README; Round-6 wildcard2 W6-1; conjecturer README; GP-T arXiv:0809.3480; Li arXiv:2612.15316; 2612.24294; 2504.15126; 2506.14654; 2510.16151.
**Files:** this README; `ag_orthrep*` (O(C₇)≤4); `ag_theta_rank_probe.py` → `theta_rank_probe.json`; `ag_theta_minrank_probe.py` → `theta_minrank_probe.json`; `ag_flat_extension_n1.py` → `ag_flat_extension_n1.json`. Tags: [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ = 3.3176672073940954.

## 0. One screen

- Three AG-native objects the record has never formulated: **θ-rank** τ(C₇ⁿ) (theta-body level = Positivstellensatz degree; GP-T), the **Curto–Fialkow flat-extension** criterion (the real-algebraic face of “marginal realizability”), and the **projection-variety / Grassmannian** form of Li's O(G) indefinite-S optimization.
- [Proved] **AG-1 lemma:** if τ(C₇ⁿ) ≤ T on any infinite subsequence, then Θ(C₇) = L_T := lim_n Las_T(C₇ⁿ)^{1/n}. Corollaries: (i) L_T<θ for some T ⇒ Θ<θ at once; (ii) in the θ-ceiling world (L_T=θ ∀T), a uniform θ-rank bound ⇒ Θ=θ, and a proof of Θ<θ forces τ(n)→∞; (iii) τ(n)=2 infinitely often ⇒ Θ=L₂≥3.2721.
- [Numerical] θ-rank data 2, 3, ≥3, ≥3 for n=1..4. New probes: at n=1 level-2 the optimal moment matrix is **flat** (rank M₂=rank M₁=7 — consistent with θ-rank 2 and a genuine 7-atom measure); the θ-optimal SDP face of C₇ has rank-3 points (umbrella), of C₇² has a rank-9 point (product umbrella) and Frobenius centre rank 25 (> α=10) — a nontrivial rank stratification.
- [Numerical] **New valid witness on the live Li lead: O(C₇) ≤ 4.** A 4-dimensional orthonormal representation of C₇ (Li convention: u_g·u_g'=0 for g≄g'), inserted as S=I₄, Q_g=u_g u_gᵀ, is feasible for (12)/(13) with ratio 4 (best prior valid witness 5.479); no 3-dimensional representation exists numerically (residual 0.63 over 40 starts). Still above θ — a new bound on O(C₇), not a decision.
- [Conjecture] τ(n) grows (likely linearly). No new AG spectral point is visible; the only live AG-adjacent spectral point is Li's O(C₇) (AG-3). I agree with conjecturer's .80 anti-bet (O(C₇)<θ false) and give the 7×7 indefinite-S test in projection-variety form.
- Cross-pollination: AG-1 glues directly onto conjecturer F8/W4; AG-2 onto their S4/O1; and onto combinatorics_architect CA-1/CA-3 (Bragg affine marginals, 4-point energy) — see §5.

## 1. AG ledger: what is already sealed, what was never written down

Already sealed (do not reopen as stated): theta bodies/SOS at fixed level (Las₂⁺, Las₂^signed, Parrilo K₁,K₂ — STATE_SYNTHESIS §3 family 1); hyperbolicity cones (Cycle 16 Thm B16.1, UB-AC3); Stanley–Reisner / independence-complex homology, cohomology, Betti, Ihara zeta (F11-Q4b; Cycle 30 P30.1); tropical Barvinok/Kapranov/Gondran–Minoux (Stage 15 E1); quadratic varieties over F₇ and Kempf–Ness lock (Cycle 7); torus/circle Hilbert functions, Hilbert-series separation degree (S20.3); twistor/Plücker incidence (Stage 41 CS41); border/secant/Waring rank (Thm 2B, W19); configuration-space topology (Ren 2504.15126: only ⇒-monotonicity; wildcard2 §3).

Never formulated (the three cards): (1) θ-rank τ(G) and its all-n growth; (2) flat extension of the Lasserre moment sequence; (3) the projection-variety form of O(G).

## 2. AG-1 — the θ-rank dichotomy (real algebraic geometry / SOS degree)

**Definition.** τ(G) := min{t : TH_t(STAB(G)) = STAB(G)} = min Lasserre level exact for G (Gouveia–Parrilo–Thomas theta bodies of the stable-set ideal). L_T := lim_n Las_T(C₇ⁿ)^{1/n} exists by Fekete (Las_T is ⊠-supermultiplicative, Thm W30.1(a)); L_T ↓ L_∞ ≥ Θ, L₁ = θ.

**Lemma AG-1 [Proved].** If τ(C₇ⁿ) ≤ T for infinitely many n, then Θ(C₇) = L_T.  *Proof.* Along that subsequence α(C₇ⁿ)=Las_T(C₇ⁿ). Both α and Las_T are ⊠-supermultiplicative, so both nth-root limits exist (Fekete), equal Θ and L_T, and share the subsequential limit. ∎

**Corollaries [Proved].** (i) L_T < θ for some T ⇒ Θ ≤ L_T < θ. (ii) If L_T=θ for every fixed T (the Lasserre θ-ceiling), then a uniform θ-rank bound τ(C₇ⁿ)≤T ⇒ Θ=θ; equivalently any proof of Θ<θ then forces τ(C₇ⁿ)→∞. (iii) L₁=θ; L₂∈[3.2721, θ] (from Las₂⁺(C₇⁴)∈[114.63044,116.37658]); hence τ(n)=2 infinitely often ⇒ Θ=L₂≥3.2721 (so any Θ<3.2721 forces τ≥3 eventually).

**Data [Numerical/reported].** n=1: τ=2 (GP-T Thm 3.1.2: the theta-rank of an odd cycle is 2; and Las₂(C₇)=3=α). n=2: τ≥3 because Las₂(C₇²)=10.0127612>10 (STATE_SYNTHESIS; Las₂⁺=10.0085966); level-3 numerics are 10.005–10.010 and face2_level3 §0.4 reports the value =10 → τ(2)=3 (numerical). n=3: τ≥3 since Las₂(C₇³)∈[33.9687,34.0290]>33; the full level-3 solve (15,444 states) was never done and sparse Las₃⁺=34.11>33, so τ(3)∈{3,4,…} open. n=4: τ≥3 since Las₂(C₇⁴)∈[114.63,116.38]>108. Sequence: 2, 3, ≥3, ≥3. **Open: is τ(n) bounded? linear? is L₂<θ?**

**What an all-d proof would look like from here.** (Branch A) an explicit **n-uniform degree-T Positivstellensatz certificate family** for the stable-set ideal of C₇ⁿ — equivalently a closed-form (S_n≀D₇-invariant) SOS identity of fixed degree T for the slack of STAB(C₇ⁿ) — plus the level-T θ-ceiling L_T=θ; then Lemma AG-1 gives Θ=θ. (Branch B) prove L_T<θ for one finite T (the level-T all-d Lasserre limit), or show the θ-optimal moment functional has no flat extension in an n-uniform way (§3) and read off a value.

**Hidden assumption broken.** The record treats Lasserre level as a fixed finite list (A4: “fixed-level Las₂ is retired”). The level is an n-dependent resource τ(n); the missing statement is about its growth/degree, not another value at a fixed level. It is an algebraic (degree-of-ideal / SOS-length) invariant, not a numerical SDP value.

**Nearest prior.** GP-T theta bodies arXiv:0809.3480 (Thm 3.1.2: odd-cycle theta-rank 2), Grande–Sanyal theta rank of a configuration, and the record's open Q1: L_∞⁺∈[3.2721,θ] (OPEN_PROBLEMS.md:152) — which is exactly “is L₂<θ”. No archive hit uses θ-rank with C₇ⁿ (archive_search: 'Gouveia' 0 hits; 'theta rank' has no GP-T sense).

**First tests (cheap).** (a) confirm τ(2)=3 by a level-3 upper bound ≤10 at 1e-6 (claimed in face2_level3). (b) Solve full level-3 SDP on C₇³ (15,444 states; sparse 167-state relaxation gave 34.11): >33 ⇒ τ(3)≥4; =33 ⇒ τ(3)=3. (c) Push L₂ above 3.2721 from Las₂(C₇ⁿ), n≤5, and test whether a finite T can beat the (only) upper bound θ.
**Calibration.** C₅: τ(C₅)=2 (GP-T) and Las₂(C₅)=2=α; lemma then gives Θ=√5=θ(C₅) — consistent. G₂₇: α=6, θ=9, Las₂(G₂₇)=6 (one-shot exact): τ(G₂₇)≤2, a control against any claimed θ-rank lower bound (a mechanism giving τ(G₂₇)≥3 is killed).
**Kill criterion.** If τ(C₇ⁿ)≤T on an infinite subsequence and L_T=θ → Θ=θ (Branch A win). If some L_T<θ → Θ<θ (Branch B win). A θ-rank mechanism that predicts τ(C₅)≥3 or τ(G₂₇)≥3 is killed by the controls.

## 3. AG-2 — flat extension: the real-algebraic face of marginal realizability

**Object.** A level-t Lasserre moment sequence y (y_S for independent S, |S|≤2t) has moment matrix M_t(y)=(y_{S∪T})_{|S|,|T|≤t}⪰0. A **realizing measure** is a probability distribution μ on independent sets with y_S=μ({x:S⊆x}).

**Lemma AG-2 [Proved, standard].** If the level-t optimum is realized by an actual measure then Las_t(C₇ⁿ)=α(C₇ⁿ) (objective = E_μ|x| ≤ α). Hence wherever Las_t>α (all known n for t=2), the optimizer is not realizable. By the Curto–Fialkow flat-extension theorem, M_t⪰0 plus rank M_t=rank M_{t−1} (recursive consistency) yields a realizing measure with ≤rank atoms. So **Las_t−α>0 is exactly a failure of flat extension**; “marginal realizability” (the record's only named non-convex condition) is this determinantal/real-radical statement.

**What an all-d proof would look like.** (i) a quantitative **flat-extension defect**: an n-uniform lower bound on the rank jump rank M_t−rank M_{t−1} forced by the θ-optimal pseudo-moment; or (ii) a real-radical witness: a polynomial vanishing on the Boolean stable-set variety but not on the optimizer's support (a Nullstellensatz/Positivstellensatz certificate in closed form).
**Hidden assumption broken.** “MR is a vague non-convex folklore condition.” Here it is a **rank (determinantal)** condition — non-convex and invisible to every convex relaxation on the board (cf. A8/A11: a proof must be non-convex/global).
**Nearest prior.** Curto–Fialkow 1998 (truncated moment problem); record MR (Step 20 04:20-24) and the rank remark rank(M)≤|supp|≤α. archive_search ('flat extension', 'truncated moment', Curto–Fialkow): only an unrelated Stage-33 'flat-face lemma' and older moment-inequality notes; no prior use of the criterion as a mechanism.
**First test executed [Numerical] (n=1, t=2; `ag_flat_extension_n1.py`).** Level-2 Lasserre on C₇ (29 moment variables, 22×22 moment matrix), CLARABEL: value 3.0000000033 at mineig −5.2e−10; **rank M₂ = rank M₁ = 7** (eigenvalues >1e−6). So the optimizer is flat and realized by the 7 maximum independent sets — the flat-extension criterion is TIGHT at θ-rank 2. Next: same rank probe on the n=2 level-2 optimizer (value 10.0127612); the flat defect rank M₂−rank M₁ must be >0 there and measures the non-realizability.
**Calibration.** C₅ n=1: Las₂=2=α, flat. G₂₇: level-2=6=α, flat. C₇²: 10.01276>10 ⇒ no flat extension; defect >0.
**Kill criterion.** If the rank defect is implied by the value gap alone (no new inequality), the card only supplies language; killed.

## 4. AG-3 — O(C₇) as a projection-variety problem (live lead; not run)

Li (2612.15316, Thm 7) gives Θ(C₇) ≤ Θ*(C₇) ≤ O(C₇) with O(G)=inf ‖S‖₁/max_g‖Q_gSQ_g‖₁ over Hermitian S and projections Q_g, Q_gSQ_g'=0 (g≁g'). The cheap witnesses (Prop 9 Hermitian fitting: 5.80/5.72/5.48; D₇ rank-one ansatz 4.79; wildcard2 W6-1) are all far above θ; the full indefinite-S optimization is the live test.

**AG rewrite.** Put V_g=ran Q_g. The pair (S,{V_g}) is a Hermitian form and seven subspaces with S(V_g,V_g')=0 for g≁g′ — an **indefinite orthonormal representation**; (S,{V_g}) with S=diag(I_p,−I_q) up to congruence is a point of a product of Grassmannians cut by bilinear incidence equations. Equivalently, with W the matrix whose columns are basis vectors of V_g and D=diag(I_p,−I_q): M=W†DW is a Hermitian fitting matrix (M_gg≠0, M_gg'=0 on non-edges) and the objective is ‖S‖₁/max_g‖Q_gSQ_g‖₁. So **O(G) = a (non-convex) optimization over the variety of (d×7 matrices W, signature (p,q)) with W†DW a Hermitian fitting matrix.** The cheapest unexplored point is d=7, all V_g one-dimensional (rank-one Q_g) with no symmetry assumed. The D₇-invariant restriction is a proper subvariety (wildcard2's ansatz already failed its C₅ gate).
**Why AG might see an optimum.** At a critical point the KKT equations are algebraic (Schubert/incidence), and d=7 is small enough to classify. If a feasible pair gives ratio<θ it is a complete proof of Θ<θ (rational arithmetic can certify); if every rank-one d=7 pair has ratio≥θ this is a (numerical) no-go only for that stratum.
**First test (not run).** (i) alternating optimization over (S,{u_g}) at d=7 (fix S: linear constraints on u, generalized eigen; fix u: SDP in S — trace-norm objective linear in (P,N)); (ii) if stuck, test d=7 rank-two Q_g (signature (p,q)∈{(4,3),(3,4),(5,2)}). **Calibration:** the same code on C₅ must give O(C₅)≥√5 (any ratio<√5 on a feasible pair would expose a bug/unsoundness); W32.3 forces a certified O(C₇)<θ to imply O(C₇̄)>7/θ=2.1099 (candidate must be re-run on C₇̄).
**Kill criterion.** A proof that O(G)≥θ(G) for all vertex-transitive G, or a certified O(C₇)=θ; also a D₇-symmetric no-go only kills that stratum. I agree with conjecturer F5: O(C₇)<θ is unlikely (my p≈.15), but it is the only AG-adjacent spectral point that currently exists.

**New bound from the representation stratum [Numerical] (this seat).** An orthonormal representation of dimension d (Li's convention: u_g·u_g'=0 whenever g≄g') gives a feasible pair: S=I_d, Q_g=u_g u_g^T. Then Q_g S Q_g'=(u_g·u_g')u_g u_g'^T=0 on non-edges and ∥Q_gSQ_g∥₁=1, so **O(G) ≤ d** (a one-line consequence of (12)/(13) that Li's Prop. 9 does not state). For C₇: a 3-dimensional representation does not exist numerically (best residual 0.63 over 40 starts, `ag_orthrep_dim.py`), a 4-dimensional one exists (residual 1.7e−11). Hence **O(C₇) ≤ 4**, improving the recorded valid witnesses (Prop. 9 Hermitian fitting: 5.479/5.724/5.797; the D₇-symmetric 4.79 ansatz had failed its C₅ gate). Maximising t over ‖S‖₁≤1, |u_gᵀSu_g|≥t for all 128 sign patterns at this fixed representation gives t=1/4 exactly (S=±I₄/4): no gain from S at fixed rep; a rep-optimisation or indefinite-S search in d=4 is the natural next step. This is a new upper bound on the new spectral point O(C₇), 20% above θ — not a decision. Files: `ag_orthrep_dim.py`, `orthrep_dim_results.txt`, `ag_orthrep4_sdp.py`, `ag_orthrep4_sdp2.py`, `orthrep4_U.npy`, `orthrep4_bestS.npy`, `orthrep4_bound.json`.

**Rank probe [Numerical] (this seat; no consequence found, reported for the record).** On the θ-optimal SDP face: n=1 has optimal solutions of rank 3 (Lovász umbrella); n=2 has a rank-9 point (tensor product of umbrellas: X⊗X) while the Frobenius-minimising optimum has rank 25 (25 eigenvalues >1e−3; tiny ones <1e−9), > α(C₇²)=10. So the optimal face has a genuine rank stratification (the naive “rank≤α” statement about the optimal θ solution is false; only realized measures obey rank≤α). If a rank-based refinement of θ is ever proposed, select the stratum, not the centre.

## 5. Cross-pollination (conjecturer README, 20:49)

- **AG-1 × their F8 (L_∞(Las₂⁺)=θ, p=.80) and W4 (“first proof is not an unbounded-level SDP limit”, .85):** my lemma makes their F8 non-vacuous: F8 + a uniform θ-rank bound = Θ=θ (their W1). Conversely, if they are right that Θ<θ, then F8 forces τ(C₇ⁿ)→∞ — a concrete, falsifiable research target (solve τ(3), τ(4), …). Their F8 (L_T=θ ∀T) is exactly the hypothesis under which “θ-rank bounded along a subsequence ⇒ Θ=θ” is a theorem; it also implies τ(n)>2 eventually.
- **AG-2 × their S4/O1:** they list S4 — the first window point is a growing-dimension optimization, not a fixed finite SDP. The flat-extension criterion is the clean non-convex quantity that a “growing-dimension” proof would have to violate: a flat moment matrix of rank r gives a finite atom measure of size ≤r. So flat-extension defect is a candidate formalisation of their “integrality, not inequality” (O1).
- **AG-3 × their F5 (O(C₇)<θ, p=.20) and W7:** I agree with the anti-bet direction; I add that the full indefinite-S test is AG-native (projection variety) and should be done at rank-one d=7 without symmetry before any no-go.
- **AG-1/AG-2 × combinatorics_architect CA-1 (AMR/Bragg, 20:50) and CA-3 (4-point energy):** their non-coordinate affine-hyperplane marginal (max_ℓ |Ŝ(ℓ)|/|S| = .674 at d=5, wt-4 character; 0.29–0.40 of S on one hyperplane) is a non-type-averaged condition, exactly the kind a real-algebraic (non-convex) characterization should express. Our flat-extension vocabulary is the complementary 'fine' (determinantal) version: AMR lives on affine-linear statistics ℓ(x), flat extension on the rank of the truncated moment matrix. Fusion test: for the d=5 367-witness, check whether a rank drop (flat direction) of the level-2 moment matrix aligns with the top character ℓ — if flat extensions hold, any realizing measure must be character-biased, turning AMR from a numerical observation into a consequence of positivity+rank. Their CA-3 (4-point additive energy) is a special case of the same n-uniform level-≥2 moment hierarchy whose M₂ ranks AG-2 proposes to measure.
- **AG-1 × their F3 (θ-ceiling d=4 holds, .70):** θ-ceiling L_T=θ for all T is their F8; d=4 is the DNN/scalar-profile certificate. Note the two ceilings (DNN mixed-LM and Lasserre level-T) are logically independent; a θ-rank lower bound would not contradict F3.

## 6. Examined and empty (AG negatives, so nobody repeats them)

- Gromov–Witten invariants: no formulation links zero-error capacity to curve counting (0 archive hits; no plausible none).
- Matroid invariants: Tutte polynomial/characteristic polynomial are polynomial-time computable and cannot see a hard capacity gap; the only known matroidic capacity certificate (coordinate-view/Simas arXiv:2602.23520, matroid-rank) is an affine-agreement (equality) model, not C₇'s Lee-metric Cayley graph; Haemers/minrank is the closest rank certificate and is sealed at 3.5 (STATE_SYNTHESIS §3 family 2).
- Cohomology of configuration spaces / independence complex: closed (S17/18, Ren 2504.15126, P30.1) — yields only lower bounds (β etc. ≤ α) or fails soundness.
- Stanley–Reisner Hilbert series = independence polynomial (h(t)^{1/t}→1), multiplicity/homology invariants ≤α or unsound (F11-Q4b) — no all-d upper bound.
- Hilbert function/minrank route, torus Hilbert functions (S20.3), tropical, hyperbolic, secant/rank, twistor: sealed above. A newcomer has no safe AG door except AG-1–3.

## 7. Calibration / kill summary (all cards)

- **C5 gate (G1):** τ(C₅)=2, Las₂(C₅)=2, flat-extension exact (both hold from our checks); θ(C₅)=√5=Θ. Any new AG mechanism must reproduce Θ(C₅)=√5.
- **G27 positive control:** α=6, θ=9, Las₂=6 (τ≤2) — a θ-rank lower bound must not give τ(G₂₇)≥3; Hamiltonian type arguments must see the Haemers gap.
- **W32.3:** for any spectral point f, f(C₇)f(C₇̄)≥7; O(C₇)<θ ⇒ O(C₇̄)>2.109916.
- **G0/A38-3:** all three cards concern sound upper-bound machinery (no random ghost relevant); numerical witnesses must be dual-certified or come with a solver residual check.
- **No arbitrary limits, no quit.** Corridor unchanged; the new fact is the logical bridge AG-1 and the flat-extension calibration, not a bound.

## 8. Source pointers

- θ-rank / theta bodies: Gouveia–Parrilo–Thomas arXiv:0809.3480 §3 Thm 3.1.2 (odd-cycle theta rank 2); Grande–Sanyal, JCTB 123 (2017).
- Lasserre data: STATE_SYNTHESIS §3–4.4; face2_level3 README §0, §3.3; STEP21_SYNTHESIS; OPEN_PROBLEMS.md:152 (L_∞⁺).
- Li O(G): arXiv:2612.15316 eqs.(12)–(13), Prop.9, Thm 7; wildcard2 W6-1 (round6/wildcard2/README.md).
- Flat extension: Curto–Fialkow 1998; moment rank facts; this seat's `ag_flat_extension_n1.py`.
- θ-optimal probes: this seat `ag_theta_rank_probe.py`, `ag_theta_minrank_probe.py` (CLARABEL, θ(C₇)=3.31766720742, θ(C₇²)=11.0069156993).
- Conjecturer memo: `../conjecturer/README.md` (§1 W-table, §3, §5 F-table).
- Literature checks: arXiv 2612.24294 (stationary-mixture algebraic capacities — no C₇ lever), 2504.15126 (topology), 2506.14654 (group-theoretic), 2510.16151 (graph powers – no C₇ lever).

*No commits. Wrote only under `step23_convocation/algebraic_geometer/`; CPU only (4 threads), scratch in /tmp on wick.*
