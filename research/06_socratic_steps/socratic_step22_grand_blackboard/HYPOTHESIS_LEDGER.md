# HYPOTHESIS LEDGER — Step 22 (after Round 1)

States: raised → tested → survived/refuted → promoted. Round 1 seats: 8/8 complete, tasks 15–22.

| ID | short name | owner | state | note |
|---|---|---|---|---|
| H22-001 | weighted-pentagon fixed-type gap | spectral_architect | tested (no drop; parked) | λ(C5,p*)=.141752247; n=2,3 type test vacuous at p* (needs n≥23); 50-type scan all Haemers-tight |
| H22-002 | Q-ψ + idempotence Cauchy–Schwarz | type_lp_beyond | tested (valid, toothless) | min RHS/LHS 1.2553 at 25 cells d≤8; no drop |
| H22-003 | exact-size integrality/capacity cuts | type_lp_beyond | tested (valid, no drop) | M0 feasible d≤8; exhaustive d≤4 + sampled d≤8 |
| H22-004 | moving-subspace / representation graph (scalar) | coding_hierarchy | refuted for scalar instantiation | C7² bound 21.9758 > LP 11.0069; n=1 family 3.384 > θ |
| H22-005 | E=std frame-profile (honeycomb Thm 6.4) n=2 | coding_hierarchy | **raised/live** | true pair H=C₂≀S₂ non-strong, mult 2; not computed |
| H22-006 | pass-band leakage / signed BCK certificate | geometry_fourier | **survived first test (not promoted)** | P_pass≥(θ/7)^d proved; V ratios .947→.998; needs uniform δ_d |
| H22-007 | quantised sign-uncertainty | geometry_fourier | refuted | radius pinned 1 |
| H22-008 | two-replica 1RSB + annealed–quenched gap | stat_mech | refuted | gap=(α_n−(7/3)^n)/(2n): .333,1.139,3.383 |
| H22-009 | C₁₄→C₇ twist thermodynamics | stat_mech (anatomy) | naive twist killed | R1=.9976, R2=2.68e−13; structural twisted-SDP only |
| H22-010 | real-space RG / block decimation | stat_mech | refuted | trivial fixed point; no RG eigenvalue |
| H22-011 | nonlinear entropy-power inequality (SDPI) | stat_mech | raised (not executed) | deferred to Round 2 |
| H22-012 | tracial n=4: Tracial_NC(C7⁴) | rep_tracial_quantum | raised/partial | n=2 corrected 10.30136962; B4 reduction 103,297 svec → solve next |
| H22-013 | wreath decomposition level-3 moment matrix | rep_tracial_quantum | raised (not reached) | |
| H22-014 | quantum capacity point / Θ* / θ_α | rep_tracial_quantum | screened out (no candidate) | θ_α≥ϑ |
| H22-015 | mixed Lovász–Motzkin Θ_mix(θ) | spectral_architect | raised/anchor | Psi_{2,1}(C7;1)=7+θ; C5=5; affineness undecided; G27/G0 not run |
| H22-016 | effective sum–product test | extremal_additive | tested, no route | additively structured, multiplicatively random; ε>2/3 needed ⇒ vacuous |
| H22-017 | sunflower / OA additive construction | extremal_additive | negative (partial) | OA profile; Hadamard no OA; no construction |
| H22-018 | Stepanov–Bombieri multiplicity + rank increase | extremal_additive | refuted | m=1 ⇒ |S|≤7^d/2, base 3.5; Frobenius trivial on F7 |
| H22-019 | valuation-weighted Smith–Haemers point | wildcard_translator | refuted | non-multiplicative (14<16, 8<9); G1 fails (C5=3); H(C7)=4 |
| H22-020 | adelic product-formula ledger | wildcard_translator | refuted as admissibility source | per-matrix only |
| H22-021 | two-error rank stability | geometry_fourier | not attempted (raised) | |
| H22-022 | Hadamard → OA/keyed-coset | extremal_additive | negative | all orders ≢0 mod49 |
| H22-023 | 7-loop holonomy profile | stat_mech | raised (not executed) | |
| H22-024 | growing-degree Positivstellensatz | type_lp_beyond | raised (not attempted) | |
| H22-025 | wildcard out-of-field mechanism | wildcard_translator | tested (Fisher–Rao n=1 negative) | blocked |
| H22-026 | char-7 7-integrality of Step-1 certificate | rep_tracial_quantum | raised (not reached) | |
| H22-027 | α(U_lowe_K6) exact | lead / compute | running (CP-SAT, ~17:11 ET) | t=1 subproblem UNKNOWN after 900s |
| H22-028 | pass-band gap × type-LP/OA (Round-2 fusion candidate) | R2 | raised | from H22-006 × H22-002/003 |
| H22-029 | frame-profile × Fourier/mixed-LM (Round-2 fusion candidate) | R2 | raised | from H22-005 × H22-006/H22-015 |
| H22-030 | tracial n=4 × wreath-decomp (Round-2 fusion candidate) | R2 | raised | from H22-012 × H22-013 |


---

## Round 2 state changes (after cross-pollination court)

- **H22-006 — WITHDRAWN** (pass-band inequality is Delsarte-LP-implied: any LP-feasible a has P_pass≥(θ/7)^d with equality at optimum; OA strength does not raise the floor; BCK at LP-tight P_null gives θ^d exactly). Only finite-d excess δ_d (integrality data) remains.
- **H22-005 / H22-CH-2 — WEAKENED** (E=std frame-profile built: m=1 optimum 39.817305 > LP 11.0069; random m=2/3/4 never λ>s; scalar profile corrected 21.975837→18.048229; θ-ceiling conjecture open).
- **H22-012 — PROMOTED (deep dive)**: B4 reduction improved to 3,192 vars / 38 blocks / svec 20,072; isotypic basis missing; extrapolated root_4 3.301–3.304.
- **H22-015 — open** (anchor Ψ_{2,1}(C7;1)=7+θ confirmed; affineness undecided; minimisation nonconvex).
- **H22-001 — parked** (p* needs n≥23; no full-support rational type n≤64).
- **H22-011 — deprioritized**; **H22-023** only physics door left; **H22-024** no cheap test; **H22-026** unattempted.
- **New H22-type_lp_beyond-4**: OA(T) ⇒ 7^T | |S| (boundary qualifier, no rate lever).
- **H22-027** CP-SAT still running (~17:11 ET).


## Round 3 state changes
- H22-012 tracial n=4: reduction validated at n=2 (10.30137002) and n=3 (35.24365523; full-matrix check passed); n=4 reduced SDP running (3,192 vars; 38 blocks; svec 20,072; PID 1034847); result pending.
- H22-015 mixed LM: affineness open; d=4..6 local-KKT values reported; (6,3) 1227.873 (needs 1263.828); G27 control not run.
- H22-023 holonomy: reconstructed; Γ1=1/3, Γ2=.4 exact, Γ3∈[.340,.365], Γ4∈[.141,.185]; no violation; park.
- H22-CH-2: θ-ceiling partial (LP-sharpened scalar family min=θ² numerically); E=std m≥2 not tried.
- H22-027 CP-SAT: FEASIBLE, alpha_lb=367, alpha_ub=377 (no proof). H22-011 not executed. H22-026 unattempted.


## Round 4 state changes
- H22-015 mixed LM: G27 control PASS (Ψ11=6, Ψ21=54→7.3485, Ψ22=36→6); affineness open; sufficient (L) convexity + (E) endpoint; d=4,5 convex, d=6 fails; new falsifier: affine ⇒ Θ=Θ_mix(1/2)^2/θ ⇒ implied Θ≈3.278704 from Aitken.
- H22-CH-2 θ-ceiling: d=2 (∗) certified numerically via 138 LP vertices + DNN (P⪰0,N≥0); (∗) false for signed q; q-independent witness SDP infeasible; d≥3 & E=std m≥2 open.
- H22-026 char-7 7-integrality: UNRESOLVED; inverse-box identity and char-free floor 28/3 recovered; missing cut 147D→146.949944D.
- H22-027 α(U_lowe_K6): still unresolved (367..377); all 304 single-removal LPs invisible; 13/23 pairs LP-pruned; 6-solver SAT 230s unknown; t=1 file junk (ignore).
- H22-012 tracial n=4: solve running (PID 1034847, >30 min).

- Round 4 status: n=4 CLARABEL alive (PID 1034847; ~41 min, 5h CPU, 15.8 GB); diagnostic shows it is in IPM iterations (KKT LDL bottleneck; not stuck; ETA guess 20-90 min). SCS fallback launched (eps 1e-4, 30k iters; PID 1169429); n=3 SCS validated 35.24327 at eps 1e-5 (3350 iters, 35s). See ROUND4_STATUS.md.


## Round 5 state changes
- H22-CH-2 θ-ceiling certified numerically at d=2 and d=3 (DNN certificate for d=3 with 2 LP-vertex support; P eigmin −2.2e−8, residual 3.5e−8). OA(1)-sharpened d=2: 13 vertices, min=θ², no DNN cert yet. d=4 breaks; exact rational P,N open.
- H22-015 mixed LM: Ψ65=1217.583865; d=6 convex for k≤5; endpoint Ψ66=1109 only violation; gap (L_int)+(E′); falsifier Θ=3.278704 consistent.
- H22-012 tracial n=4: SCS eps=1e-4 value 121.5245 INVALID (22/38 blocks negative; infeasible); tight SCS and CLARABEL still running; no valid value yet.
- H22-026 char-7: new structural inference H_f^F(C_q²)≤(q/2)²(1−1/N_q); missing lemma M2 (C7² FracHaemersRep d/s≤35966/2937 or O_idem(C7²)≤10276/979); new char-free ΣrkP≤((7ⁿ−1)/2ⁿ)D.
- H22-009 twisted C14 structural SDP CLOSED (negative).
- H22-027 α(U_lowe_K6) unchanged.


## Round 6 synthesis (while n=4 solvers run)
- **CT-A [Proved+Num]** DNN-θ ceiling for mixed-LM: Z=X^⊗d/θ^d dual-feasible; λ_DNN(M_{d,k})≤θ^{-d} ∀d,k; equality d≤2. "One cone, three ceilings" (Delsarte=LP-sharpened scalar profiles=DNN-state mixed-LM).
- **Archive:** α(U_lowe_K6)≤370 (was 367..377) via Track-M θ∈[370.2877,370.3533]; K7≤373,K8≤377. ILas₂ executed first time: C7³ Las₂⁺ near-optimum violates integrality proxy (371/406 in (0,1/343)); ILas₂(C7²)=10, ILas₂(C7³)≤34, C7⁴≤116. Tracial n4 gates: max(108,TN2²=106.118,3TN3=105.731) ≤ TN4 ≤ 121.152193. Mixed-LM old bound & concavity. Weighted-pentagon zone-uniform ceiling. θ-ceiling d4 via 35-type eigenmatrix. char7 n=2 bracket [89/8,12.2458]. SDPI 1D spectrum.
- **W6-1 [Idea]:** Li 2612.15316 O(G), O_p(G) entanglement-assisted spectral point: Θ(C7)≤Θ*≤O(C7); O(C7)<θ open; cheap Prop-9 Hermitian fits fail (5.797/5.724/5.479, C5 3.847); live target full indefinite-S SDP (7×7). Meiburg route refuted.
- **Ledger:** Tracial_NC supermultiplicative ⇒ L_NC≥a3=3.278639; TN4 diagnostic only; A12 fails mixed-LM; A1 false in general after Li.


## Round 7 (solver completion)
- n=4 CLARABEL: NumericalError, 124.286 invalid. tight SCS: 121.23492047, block mineig −7.19e−5, dual gap 6.2e−4 → still infeasible; NOT a valid bound. Value is 0.068% above θ⁴ (root 3.318233>θ). Whether Tracial_NC≤θ^n proven is under check.


## Round 7b — tracial n=4 adjudication (rep_tracial_quantum)
- θ⁴ ceiling for Tracial_NC: NOT A THEOREM (retract ROUND5_TRAcial.md:41 + archive_synth L3 quote: no Stage29 record; only n≤3 observed + an assert in spectral_synth/screen_candidates.py). TN4>θ⁴ is a priori possible.
- CLARABEL NumericalError 124.286 invalid (M −0.00643, L −0.00389); tight SCS 121.234920 invalid (block mineig −7.188e−5, eq 3.1e−8, minrho2 5.86e−6); its dual is only approximate (b^Ty=121.234297, block eigmin −1.5e−13, ||A^Ty+c||₂=0.0432) → not certified.
- NEW valid feasible point 121.130202 (r7_penalty.py; φ=5e−33; block mineig −7e−17; eq 0; minrho2 5.55e−6) ⇒ Tracial_NC(C7⁴) ≥ 121.130202 (was 108), a4 ≥ 3.3175166. θ⁴=121.152193 lies between this and the SCS heuristic 121.2349 ⇒ TN4 vs θ⁴ OPEN.
- H22-012: solvers ended without a valid SDP value; lower bound 121.1302; the 118.8–119.1 extrapolation is refuted. See wave1/rep_tracial_quantum/ROUND7_TRAcial.md.


---

## 2026-12-17 — C7 DISCOVERY LAB (lead; see research/07_mechanism_campaigns/c7_discovery_lab/)

- **H-DL-01 (CJ-1/FP-2′, best bet) [Conjecture]** all-n response–Dirichlet LC budget: for every KKT minimiser, C₁=2Var_p(h)+E−Var_q(r)≥0 (equiv. Φ_n≥E_q[a]); with SP ⇒ Θ<θ via (P3). T-04 passes at 10 Phase-5 rows and n=3 33-code .60/.62. n=2 exact Sturm/SOS certificate for C₁ still open (T-08 target fixed).
- **H-DL-02 (FI-4) [Conjecture]** fractional-cover block-Marton log|C|≤Σ_j α_j Λ_{B_j}(q_j). T-03 corrected uniform-code passes (+.034898), 108-code n=4 α=1/3 passes (+.108763). Natural weighted-theta Shearer route FSθ numerically false (T-07); missing code-aware Λ-Shearer defect. θ-strength only.
- **H-DL-03 (NT-1) [Idea]** Hasse-norm relaxation D_HN; first n=2 test partial (face dim 8, HN LP feasible at M=11, no admissible point, local test unvalidated).
- **H-DL-04 (FS-1) [Idea]** polynomial cohomomorphism + connectedness; recovered degree-2 relations do not isolate θ; degree≤6 isolator must be divisible by mθ; degree-3 candidate = Θ=θ.
- **H-DL-05 (AG-1) [Idea]** level-3 type-limit SDP; n=3 pair-type calibration = θ³ closed; actual 15,444-state level-3 value open.
- **H-DL-06 (next tier)** FC-1 K-flat design, AG-2 Box-θ, FTC-2 CG closure, AG-3 exchangeable θ-design, FTC-1 symmetric SOS, NT-3 L_pc, FHW-4 gap-graph cohomomorphism. See TOURNAMENT.md.
- **Negatives recorded in lab KILL_LOG:** MH-1 vacuous (T-01), CSB false (T-02), FSθ false (T-07), CNA/conditional real-rooting false, height-gap exponent, annealed PL, Arikan, FC-2/FC-3, topology TC-1/TC-4, etc.
- **H-DL-01 follow-up (2026-12-17)** [Proved conditional G2]: exact n=2 C1 Sturm certificate closed on the recorded branch (S21 54/54, S20 38/38; 0 roots P,Q; C1>0 on [u1,.60]). All-n C1 and SP remain open. See C1_N2_CERTIFICATE.md, T-09.
