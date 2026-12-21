# SCREENING_LEDGER — Pod 4 upper-bound frontiers (agent qd-p4-w22)

**Scope.** Prior-art and screening ledger for every Pod-4 mechanism in `COMMON_BRIEF.md` L116-L127 / `TARGETS.md` L54-L57,
screened against the full **Buckets 1–37** obstruction map (`MASTER_OBSTRUCTION_MAP_2026-12-20.md`) and the named prior
theorems. Read-only synthesis; **no new numerical claims**. Round-1 isolation respected (no other pods' Round-1 outputs read).

## 0. Bottom line

- **Killed** (closed by exact prior theorems): fractional Haemers over every F_p and every blowup k≥3 (P4-01);
  CVZ/Strassen quantum functionals & support functionals on C7 and C7^⊠2 for all T-fitting / G3-closed tensors (P4-02, P4-03);
  Vrana E_α^QR / convex-corner interpolations (P4-04); Schrijver θ′(C7^⊠3) = θ(C7)^3 exactly (P4-06);
  Lovász–Schrijver N_+ hierarchy (P4-08); all T-fitting tensor/slice/partition/geometric ranks (P4-10);
  CLP polynomial method (P4-15); tested non-polystable border degenerations (P4-13).
- **Finite-d diagnostic only** (cannot move Θ): fixed-level higher-order Lasserre/Schrijver SDPs on C7^⊠3 (P4-07).
- **Genuinely open residual** (no prior theorem excludes them, but **no concrete candidate or computation exists**):
  new non-complement-symmetric asymptotic-spectrum point in the W32.3 window (P4-05); growing-degree / proportional-degree
  `deg = c n` non-univariate SOS (P4-09); genuinely sub-partition-rank tensor invariants `Q~ < pr~` on non-tight/non-fitting tensors (P4-11).
- **Partly killed / open only in a new form**: 'asymmetric subrank' lifts beyond single-copy CLP (P4-12; exact phrase has 0 archive hits);
  new non-polystable diagonal-subrank-preserving degenerations (P4-13).
- **Provenance finding (P4-14):** `exp168`–`exp173` are **absent from this checkout**. Only the campaign brief/targets cite them.
  The prior experiment ledger stops at **exp133**; the archive index (7,318 files / 140,719 chunks) contains exp numbers 79–133
  and **0 hits** for exp134–142, exp168–173. They cannot screen any Pod-4 mechanism here.

## 1. Provenance audit: exp168–exp173

| Check | Result |
|---|---|
| Archive index snapshot | `memory/ARCHIVE_INDEX.sqlite`, 7,318 files / 140,719 chunks, built 2026-12-20 17:52 (predates campaign) |
| LIKE scans `%exp168%`…`%exp173%` | **0 chunks each** |
| LIKE scans `%exp134%`…`%exp142%` | **0 chunks** |
| Experiment numbers found in index | 79–133, **max = 133** (gaps 95,105,115,118,132) |
| Workspace occurrences of exp168–173 | only `COMMON_BRIEF.md` L117/L127 and `TARGETS.md` L55 (prompt citations), plus the roster entry naming this assignment |
| Prior experiment ledger | `MASTER_OBSTRUCTION_MAP` L5 covers `exp79`–`exp133`; bucket 28 is `exp131`–`exp133` |
| Prior campaign precedent | `lq-p1-w23` (2026-12-21 prior campaign) already recorded exp143/144 dangling and 'prior exp ledger/index stops at exp133' |

**Conclusion.** exp168–173 cannot be screened as closed work. Any claim that relies on exp168–173 must supply the actual
experiment records. No Pod-4 mechanism is marked closed on their basis; the screen below rests solely on Buckets 1–37 and
the named prior theorems. Absence is not evidence of openness either.

## 2. Mechanism screening table

Status legend: **killed** = closed by a prior exact theorem under its recorded hypotheses; **finite-d only** = finite-copy
computation that does not move the asymptotic bound; **open residual** = not excluded by any prior theorem, but no concrete
candidate exists in the record.

| ID | Mechanism | Closed Buckets / exps | Status | Verdict |
|---|---|---|---|---|
| P4-01 | Fractional Haemers over F_p (p in {2,3,5,7,11}) at blowup k>=3, on C7 and its strong powers. | B2, 16, 28 / exp107 (k-block Haemers fits, k>=1); exp131-exp133 (C7^2 minrank/catalytic Haemers) | killed | see §3 P4-01 |
| P4-02 | Non-Lovasz quantum functionals (CVZ F_theta, Strassen support zeta^theta/rho^theta, asymptotic slice rank) on C7 from clique-supported / T-fitting 3-tensors. | B2, 3, 8, 14, 24, 30, 31 / exp79-exp89; exp106; exp125 | killed (all T-fitting and G3-closed tensor classes) | see §3 P4-02 |
| P4-03 | Non-Lovasz quantum functionals / Strassen support functionals on C7^{boxtimes 2} (2-copy fitting tensors, E_alpha^QR). | B2, 3, 10, 24, 28, 30, 36 / exp131-exp133 | killed for T-fitting tensor pullbacks; residual only via non-fitting objects | see §3 P4-03 |
| P4-04 | Vrana graph quantum Renyi functionals E_alpha^QR / Vrana convex-corner interpolation between known graph parameters (TH, Haemers, QSTAB, VP). | B3, 16, 24, 36 / — | killed for the tested corner pairs (and generically for Pel/vertex-transitive graphs) | see §3 P4-04 |
| P4-05 | General new asymptotic-spectrum point Phi in Delta(G) (non-Lovasz, non-fitting, non-conic) in the W32.3 window; Strassen-Zuiddam duality search. | Bnone directly; bounded by 1-37 exhaustiveness of standard mechanisms / — | genuinely open (residual) | see §3 P4-05 |
| P4-06 | Symmetry-reduced Schrijver theta'(C7^{boxtimes 3}) (single SDP, D7 wr S3 quotient, 343 vertices, group order 2058). | B10, 24, 27 / — | killed (exact value = theta(C7)^3) | see §3 P4-06 |
| P4-07 | Symmetry-reduced higher-order Lasserre / Schrijver-level SDPs on C7^{boxtimes 3} (343 vertices, D7 wr S3 order 2058), e.g. Las_k^+, S3-coupled 3-point Lasserre-2, Terwilliger vartheta_3; check finite-d ceilings vs theta^3 = 36.517283. | B20, 25, 26, 27, 31 / exp129-exp130 (Terwilliger/Lasserre-k; bucket 27); exp127-exp128 (2-point LP wall) | finite-d diagnostic only; killed as all-n / Theta-moving mechanism | see §3 P4-07 |
| P4-08 | Lovasz-Schrijver N_+ lift-and-project (Schrijver LP/hierarchy, 'Schrijver hierarchy') on C7^n. | B10, 25, 26, 27 / — | killed | see §3 P4-08 |
| P4-09 | Growing-degree / proportional-degree Lasserre-Positivstellensatz (deg = c n) or non-univariate SOS / non-SOS Boolean inequality on C7^n. | Bnone; explicitly listed as surviving in Stage 41 / — | genuinely open (residual) | see §3 P4-09 |
| P4-10 | Tensor rank / flattening rank / slice rank / partition rank / geometric rank / analytic rank / border rank of T-fitting tensors on C7^{boxtimes 3} (s>=2, all orders). | B2, 6, 8, 14, 24, 30, 31, 33 / exp79-exp89; exp100; exp106; exp116; exp125 | killed (all T-fitting tensor-rank and G3-closed support classes) | see §3 P4-10 |
| P4-11 | Genuinely sub-partition-rank tensor invariants: asymptotic/border subrank Q~ of non-tight / non-fitting clique m-tensors (Q~ < pr~), W1-TENSOR-03 border-subrank defect functional. | Bnone directly (explicit residual of Buckets 30/31) / — | genuinely open (residual, no concrete candidate) | see §3 P4-11 |
| P4-12 | 'Asymmetric subrank' / asymmetric slice-rank lifts beyond single-copy CLP on C7^{boxtimes 3} (multi-copy, non-symmetric, non-polystable degenerations). | B8, 11, 30, 31 / exp100 (CLP/slice rank over F7; D<=9 infeasible, D=10 first feasible -> Gamma_7(10/3)=7.0) | partly killed; genuinely open only as a new non-fitting / multi-copy asymmetric object | see §3 P4-12 |
| P4-13 | Non-polystable border-rank / border-degeneration spectral attacks on T-fitting tensors (e.g. eps->0 degenerations, W-state-type tensors). | B2, 24, 30, 31 / exp79-exp89 (P3 3-tensor/nullcone) | killed / theta-tight as recorded; only a specific non-polystable diagonal-subrank-preserving variant is open | see §3 P4-13 |
| P4-14 | Provenance audit of 'exp168-exp173' (cited in COMMON_BRIEF.md and TARGETS.md as closed prior work). | B— / — | provenance finding: NOT PRESENT IN THIS CHECKOUT (dangling citation; no screenable content) | see §3 P4-14 |
| P4-15 | Croot-Lev-Pach / Tao polynomial method (multiplicity-CLP, slice rank, degree filtration) on F_7^n / C7^{boxtimes 3}. | B8, 11, 30 / exp89; exp100 | killed | see §3 P4-15 |

## 3. Per-mechanism detail

### P4-01 — Fractional Haemers over F_p (p in {2,3,5,7,11}) at blowup k>=3, on C7 and its strong powers.

- **Family:** A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals
- **Status:** killed
- **Closed Buckets:** 2, 16, 28
- **Closed exps:** exp107 (k-block Haemers fits, k>=1); exp131-exp133 (C7^2 minrank/catalytic Haemers)
- **Does the proposal break the closed assumption?** no

**Why open or killed.** Closed by an exact universal theorem, not by a numerical check. Theorem A21.1 proves minrk_F(C_{2m+1}[Kbar_k]) = ceil((2m+1)k/2) for every field F, every odd hole C_{2m+1} (m>=2) and every blowup k>=1; hence H_f^F(C7) = lim_k minrk_F(C7[Kbar_k])/k = 7/2 over every field, including F_2,F_3,F_5,F_7,F_11 (the proof is the characteristic-free subspace modular identity, not a rank search). Theorem A22.1 strengthens the 2-copy statement to H_f^F(C7^{boxtimes 2}) >= 797/72 = 11.069444 > theta(C7)^2 = 11.006916 across all fields and all k>=1, and lifts to H_f^F(C7^{boxtimes 3}) >= 797/24 = 33.208333. One-shot fitting ranks are also sealed: minrk_F(C7^{boxtimes 2}) >= 12, >= 13 over F_2, and minrk_{F_2,F_3,F_5,F_7}(C7^{boxtimes 3}) >= 37. There is no finite-field or finite-k exception for k>=3; k>=1 is already covered.

**Exact closed assumption the proposal would have to break.** The closed assumption is that the characteristic or a finite blowup k can drop the fractional-Haemers rate below the characteristic-free limit ceil(nk/2) and below theta(C7)=3.317667. The A21.1 proof uses only nondegeneracy of the standard dot product over an arbitrary field and submodularity of subspace dimension, so finite characteristic and k>=3 cannot break it. Escaping would require a different (non-submodular / non-fitting / non-field) rank notion, which is outside this mechanism.

**Key numbers.** `H_f^F(C7)` = 3.5 (all fields, k>=1); `H_f^F(C7^2) lower bound` = 797/72 = 11.069444 > theta^2 = 11.006916; `H_f^F(C7^3) cycle22 lower bound` = 797/24 = 33.208333; `minrk_F(C7^2)` = >=12 (>=13 over F2); `minrk_{F2,F3,F5,F7}(C7^3)` = >=37 > 36.517283

**Citations.**
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/cycle21_algebra.md` L9-L27 — Thm A21.1: minrk_F(C_{2m+1}[Kbar_k])=ceil((2m+1)k/2), all F, all k>=1; H_f^F(C7)=7/2.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle22/algebra/cycle22_algebra.md` L10-L32 — Thm A22.1: H_f^F(C7^{boxtimes 2}) >= 797/72 > theta^2, all F, all k>=1; lifts to C7^3 >= 797/24.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle22/algebra/cycle22_algebra.md` L41-L42, L75-L76 — Table values 797/72 and 797/24; M22-A1 retires 2-copy fractional Haemers.
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L21, L35, L47 — Buckets 2, 16, 28: H_f^F(C7)=7/2 all fields/blowups; k-block fits; C7^2 rank-11 killed.
- `research/08_open_exploration/2026-12-20_classical-spectral-point-vs-entanglement/README.md` L20-L28 — All-field H_f(C7)=7/2 record.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle10/critic/critic_algebra.md` L8-L21 — minrk_{F_2,F_3,F_5,F_7}(C7^{boxtimes 3}) >= 37 (one-shot Haemers cannot beat theta^3).

**Expected outcome.** No improvement possible; expected outcome exactly H_f=3.5>theta on every power. Do not run.

**Recommended action.** Do not run. Cite A21.1/A22.1 and Buckets 2/16/28.

### P4-02 — Non-Lovasz quantum functionals (CVZ F_theta, Strassen support zeta^theta/rho^theta, asymptotic slice rank) on C7 from clique-supported / T-fitting 3-tensors.

- **Family:** A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals
- **Status:** killed (all T-fitting and G3-closed tensor classes)
- **Closed Buckets:** 2, 3, 8, 14, 24, 30, 31
- **Closed exps:** exp79-exp89; exp106; exp125
- **Does the proposal break the closed assumption?** no

**Why open or killed.** The CVZ quantum functional F_theta is only a valid strong-product upper bound on a clique-supported / T-fitting tensor. Theorem 9 (gen1) proves a universal peeling-Haemers collapse: for every T-fitting s-tensor T (any order s, blowup b, tight or slack rank r, any field), H_f^F(G) <= sr~(T)/b <= rho^theta(supp K)/b and H_f^C(G) <= Phi_{T,theta}^f(G) for all theta in Delta_s. On C7, H_f = 7/2 = 3.5, so no F_theta / zeta^theta / slice-rank bound from a T-fitting tensor can go below 3.5. Theorem W2-12(c) (gen23) closes the G3-closed complex 3-tensor supports E_ab^+(C7) for every theta in Delta_3: zeta^theta(T) >= F_theta(T) >= rk_G(T) >= sr~(T) >= gr~(T) >= 3.5. Explicit cycle-7 numerics agree: the disjoint clique-cover tensor gives F_theta=4.0, symmetric C7 tensors >=7.0, DFT-zeroed circulant tensors >=5.03. Family-379 Euclidean tensor prices reduce on 3-site triangles to F_theta and were closed on all T-fitting tensors in gen2 (Thm 11/R-F379/W5.1).

**Exact closed assumption the proposal would have to break.** The closed assumption is that a tensor-based (non-Lovasz) functional optimized over G3-closed/T-fitting tensors can drop below the matrix/Haemers floor H_f(C7)=3.5. Closed by the flattening-rank/peeling inequality + LP-dual Jensen (zeta^theta>=rk_G>=sr~/2) + Kempf-Ness moment-polytope duality (F_theta>=rk_G). To be genuinely new the tensor must be non-fitting (outside T-fitting), or the construction must use a non-G3-closed support, shifted-crossing sum, border degeneration, or a catalyst (Escape B) or an intrinsic Delta(G) point outside tensor pullbacks (Escape C); none of these is a 'quantum functional on C7/C7^2' in the usual sense.

**Key numbers.** `CVZ F_theta(C7 clique-cover tensor)` = 4.0; `CVZ F_theta(C7 symmetric)` = >=7.0; `CVZ F_theta(C7 DFT-zeroed circulant)` = >=5.03376; `H_f(C7) floor` = 3.5; `theta(C7)` = 3.3176672074

**Citations.**
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md` L15-L19, L38-L49, L154-L155 — Thm 9: sr, sr~, rho^theta, F_theta all >= H_f = 3.5 on all T-fitting s-tensors.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/wild2/gen23_wild2_report.md` L13-L21, L51-L58, L105 — Thm W2-12(c): every zeta^theta, F_theta, rk_G, sr~, gr~ >= H_f = 3.5 on E_ab^+(C7), all theta.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/cycle7_banach.md` L11-L18, L34-L43 — CVZ F_theta on clique-supported 3-tensors: C7 clique-cover 4.0, DFT-zeroed asymmetric >= 5.03, symmetric >= 7.0.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle23/packing/cycle23_packing.md` L20 — theta^+ = theta = theta' on all 7 benchmark graphs incl. C7, C7^2.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/spectrum/gen2_proposal.md` L29-L30 — Theorem 10: complete closure of Escape A (partition rank and border partition rank).
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/redteam/gen2_final_verdict.md` L27-L33 — Complete Family-379 T-fitting barrier verified.

**Expected outcome.** Killed for every T-fitting/G3-closed tensor class. Any survival must be a non-fitting Escape-B/C construction (see P4-05, P4-11).

**Recommended action.** Do not re-run T-fitting CVZ/support-functionals; route any escape to P4-05/P4-11.

### P4-03 — Non-Lovasz quantum functionals / Strassen support functionals on C7^{boxtimes 2} (2-copy fitting tensors, E_alpha^QR).

- **Family:** A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals
- **Status:** killed for T-fitting tensor pullbacks; residual only via non-fitting objects
- **Closed Buckets:** 2, 3, 10, 24, 28, 30, 36
- **Closed exps:** exp131-exp133
- **Does the proposal break the closed assumption?** no

**Why open or killed.** The same Theorem 9 collapse applies at every power d: on C7^{boxtimes 2} every T-fitting tensor has F_theta / rho^theta / sr~ >= H_f(C7)^2 = 3.5^2 = 12.25 > theta(C7)^2 = 11.006916. Independently H_f^F(C7^{boxtimes 2}) >= 797/72 = 11.069444 > theta^2 (A22.1). Vrana E_alpha^QR(C7^2) = 13.75, 16.19, 18.76, 20.28, 21.23 for alpha=0.10,...,1.00, all >= theta^2; TH<->Haemers interpolation at alpha=0.5 gives 11.61 > theta^2. TH<->VP(0.5) gives 10.491 < theta^2 but is non-submultiplicative (fails G1 on C5 and G3 on product pairs), hence not a spectral point. No quantum-functional computation below theta^2 exists.

**Exact closed assumption the proposal would have to break.** Same closed assumption as P4-02, plus the 2-copy submultiplicativity gate G3: a value below theta^2 must come from a valid ⊠-multiplicative functional, not from a finite-copy non-submultiplicative relaxation. The only non-excluded escape is a non-fitting tensor / intrinsic Delta(G) point (Escape B/C).

**Key numbers.** `H_f(C7^2)` = >= 797/72 = 11.069444 > theta^2 = 11.006916; `E_alpha^QR(C7_sq) alpha=0.5` = 18.764476; `TH<->Haemers(0.5) on C7_sq` = 11.611835; `TH<->VP(0.5) on C7_sq` = 10.491385 (fails G3, non-submultiplicative)

**Citations.**
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md` L38-L49, L154-L155 — Thm 9 holds for all b and all d; F_theta(T) >= H_f(G)=3.5 per copy.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md` L37-L56 — Vrana E_alpha^QR values on C7_sq; E_alpha^QR >= theta; TH<->Haemers >= 11.61; TH<->VP non-submultiplicative.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle22/algebra/cycle22_algebra.md` L10-L32, L41-L42 — H_f(C7^2) >= 797/72 > theta^2 across all F and k>=1.
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L21, L47, L278 — Buckets 2, 28, 36: all-field Haemers; rank-11/catalytic; entropic/Renyi floor >= theta.

**Expected outcome.** Killed for all T-fitting 2-copy tensors. No sub-theta^2 quantum functional exists in the record.

**Recommended action.** Do not run 2-copy fitting CVZ; only P4-05/P4-11 escapes remain.

### P4-04 — Vrana graph quantum Renyi functionals E_alpha^QR / Vrana convex-corner interpolation between known graph parameters (TH, Haemers, QSTAB, VP).

- **Family:** A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals
- **Status:** killed for the tested corner pairs (and generically for Pel/vertex-transitive graphs)
- **Closed Buckets:** 3, 16, 24, 36
- **Closed exps:** —
- **Does the proposal break the closed assumption?** no

**Why open or killed.** Cycle 23 Theorem B23.2: (a) E_alpha^QR(G) >= theta(G) for all alpha in (0,1] (monotone in alpha), and the C7 value at alpha=0.5 is 4.331798 > chi_bar(C7)=4, failing the gate; (b) on any vertex-transitive graph every spectral point attains its maximum probabilistic refinement at uniform P*, so Vrana's log-convex interpolation collapses to the geometric mean of the endpoints. TH<->Haemers and TH<->QSTAB endpoints both exceed theta on C7 and C7^2 (Haemers = 3.5^n), locking all alpha above theta (3.407614 at alpha=0.5). TH<->VP drops below theta (3.154838) but VP is non-submultiplicative and fails G1/G3. Map Bucket 36 records the general Renyi floor min_M 2^{H_alpha(M/n)} >= theta(G) for all alpha>=0.

**Exact closed assumption the proposal would have to break.** The closed assumption is that Vrana probabilistic refinement / Petz-Renyi interpolation between standard corners can yield a sub-theta strong-product-submultiplicative point on C7. Closed by upper-monotonicity (E_alpha^QR >= theta), vertex-transitive collapse to the geometric mean, and non-submultiplicativity of VP. A new mechanism would need a genuinely non-convex / non-vertex-transitive / non-Renyi corner pair with an independent submultiplicativity proof.

**Key numbers.** `C7 E_0.5^QR` = 4.331798; `C5 E_0.5^QR` = 2.834576; `C7 TH<->Haemers(0.5)` = 3.407614; `C7 TH<->VP(0.5)` = 3.154838 (fails G1/G3); `theta(C7)` = 3.317667

**Citations.**
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md` L37-L56 — Thm B23.2: E_alpha^QR >= theta for all alpha; vertex-transitive corner collapse; TH<->VP fails G1/G3.
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L43, L278 — Bucket 24 (scalar 3-tensor functors exhausted; only Clique3 F=7 and P3 F=6.349) and Bucket 36 (Renyi floor >= theta).
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/cycle7_banach.md` L11-L18 — CVZ F_theta definition and multiplicative calibration.

**Expected outcome.** Killed for all standard corner interpolations; VP endpoint invalid as upper bound.

**Recommended action.** Do not re-run; only a genuinely new corner family with submultiplicativity could reopen this.

### P4-05 — General new asymptotic-spectrum point Phi in Delta(G) (non-Lovasz, non-fitting, non-conic) in the W32.3 window; Strassen-Zuiddam duality search.

- **Family:** A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals
- **Status:** genuinely open (residual)
- **Closed Buckets:** none directly; bounded by 1-37 exhaustiveness of standard mechanisms
- **Closed exps:** —
- **Does the proposal break the closed assumption?** yes-would-have-to

**Why open or killed.** By Zuiddam duality Theta(C7)=min_{Phi in Delta(G)} Phi(C7); a strict bound Theta<theta is equivalent to a multiplicative, monotone, normalized graph parameter Phi with Phi(C7)<theta(C7). Stage 41's permanent-seal audit lists as one of only three mechanism shapes not excluded by any Stage 34-41 theorem: (a) a non-complement-symmetric asymptotic-spectrum point Phi in Delta(G) inside the W32.3 window Phi(C7bar) in (2.109916, sqrt(5)] with Phi(C5)=sqrt(5). No such point has ever been constructed in the repository (Stage 29 'White Space 3'; Stage 37 Vrana-Zuiddam connectedness note gives no new C7 value). All known points are theta, H_f (3.5), chi_bar_f, or non-submultiplicative relaxations.

**Exact closed assumption the proposal would have to break.** It must break the 'standard spectrum' closure: all known constructions factor through conic/SDP relaxations (collapse to theta), field-linear fitting ranks (collapse to H_f=3.5), or submodular/entropy/cover/abelian structures. A valid point must simultaneously pass normalization (Kbar_m -> m), C5 gate (>=sqrt5), and complement duality (Phi(C7)Phi(C7bar)>=7, forcing a strict complement surplus Phi(C7bar)>2.109916). No construction in the record passes all three with Phi(C7)<theta.

**Key numbers.** `theta(C7)` = 3.3176672073940954; `W32.3 window for Phi(C7bar)` = (2.109916..., sqrt(5)=2.2360679]; `known valid points below theta` = none

**Citations.**
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md` L107-L124 — Permanent Stage 41 seals; the only three surviving mechanism shapes (non-complement-symmetric spectrum point, sub-partition-rank, growing-degree SOS).
- `research/05_exact_theta_stages/stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md` L128-L138 — White Space 3: non-fitting, non-conic Strassen spectrum Delta(G) in the W32.3 window; no point constructed.
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L102-L114 — Five-axiom asymmetric dual corner C(G); missing lemma, complement squeeze.
- `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/literature.md` L91-L98 — Vrana-Zuiddam asymptotic-spectrum connectedness gives no new C7 value.
- `research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/report.md` L67-L73, L98-L103 — Non-fitting, non-O(N)-invariant Delta(G) candidates filtered by W32.3; all naive deformations pinned.

**Expected outcome.** Only truly open asymptotic route, but no concrete functional/candidate exists; requires a new multiplicative graph parameter. High risk, potentially unbounded search.

**Recommended action.** Open; do not claim closure. Any proposal must name the exact multiplicative monotone functional and pass the 3 gates on C5/C7/C7bar.

### P4-06 — Symmetry-reduced Schrijver theta'(C7^{boxtimes 3}) (single SDP, D7 wr S3 quotient, 343 vertices, group order 2058).

- **Family:** B. Schrijver theta' / Lasserre-Schrijver hierarchy on C7^{boxtimes 3}
- **Status:** killed (exact value = theta(C7)^3)
- **Closed Buckets:** 10, 24, 27
- **Closed exps:** —
- **Does the proposal break the closed assumption?** no

**Why open or killed.** theta' equals theta identically on C5, C7, C7bar and C7^{boxtimes 2} (Bucket 10; the optimal Lovasz X_th is entrywise nonnegative, so the nonnegative strengthening does not bite). Schrijver's theta' is supermultiplicative: theta'(G boxtimes H) >= theta'(G) theta'(H) (gen7 Thm S22; bucket-10/24 records). Therefore theta'(C7^{boxtimes 3}) >= theta'(C7^2) theta'(C7) = theta(C7)^2*theta(C7) = theta(C7)^3, while theta' <= theta and theta is multiplicative gives <= theta(C7)^3. Hence theta'(C7^{boxtimes 3}) = theta(C7)^3 exactly; a symmetry-reduced SDP can only reproduce 36.5172832692, not beat it. Independent finite-d records are consistent: 2-vertex-conditioned theta' on C7^3 = 36.077424 (a conditioned subgraph bound, not full theta'), and Schrijver union-SDPs over 33-code orbits 33.92-35.78 do not bound theta(C7^3) and cannot lift to n->inf (covering family of size 7^{Theta(n^2)}). Thm S33 also proves complete Schrijver collapse lim_m theta'(G^{boxtimes m})^{1/m}=theta(G) on strict-gap Hamming graphs (even N).

**Exact closed assumption the proposal would have to break.** The closed assumption is that adding nonnegativity to the Lovasz SDP (Schrijver theta') can produce a strict drop below theta on a strong power of C7. The record proves theta'=theta at n=1,2 and theta' supermultiplicative + theta'<=theta, hence theta'=theta^3 at n=3 exactly. No additional nonnegativity constraint can lower theta' below theta^3; a newly defined stronger-than-theta' relaxation would be a different mechanism (Lasserre/higher order, P4-07/P4-09).

**Key numbers.** `theta'(C7)` = theta(C7)=3.3176672074; `theta'(C7^2)` = theta(C7)^2=11.006915699; `theta'(C7^3)` = theta(C7)^3=36.5172832692 (by supermultiplicativity + theta'<=theta); `2-vtx conditioned theta'(C7^3)` = 36.077423848 (max over 16 B3 orbits; finite-d only); `2-vtx conditioned theta(C7^3)` = 36.282338013

**Citations.**
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L29, L43, L47 — Bucket 10: theta'=theta=theta+ on C5,C7,C7bar,C7^2; optimal X_th entrywise nonnegative, Delsarte LP=theta'=theta.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/spectrum/gen7_proposal.md` L1-L13 — thm S22: Schrijver theta' is supermultiplicative; thm S24 ambient pole; nonnegative-dual submultiplicativity note.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/cycle8_banach.md` L14 — Verified |theta(C7)-theta'(C7)|<1e-6 because Lovasz optimal primal already in DNN.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle23/packing/cycle23_packing.md` L20 — theta^+=theta=theta' on all benchmark graphs.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum/gen9_proposal.md` L21-L31, L76-L117 — Thm S33: closed-form Schrijver collapse; odd-N graph obstruction left open.
- `research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_w196_and_2vtx_cond.json` L85-L88 — Finite-d 2-vertex conditioned theta' on C7^3 = 36.07742385 (not full theta'(C7^3)).
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle6/sift/cycle6_sift.md` L21-L33 — Schrijver union-SDP theta'(U) only for subsets U of C7^3; no all-n lift (7^{Theta(n^2)} covering).

**Expected outcome.** Exact equality theta'(C7^3)=theta^3; no strict drop. A D7 wr S3 symmetry-reduced solve would just confirm 36.5172832692.

**Recommended action.** Do not run as an upper-bound engine. Only a strictly stronger hierarchy (P4-07/09) could differ.

### P4-07 — Symmetry-reduced higher-order Lasserre / Schrijver-level SDPs on C7^{boxtimes 3} (343 vertices, D7 wr S3 order 2058), e.g. Las_k^+, S3-coupled 3-point Lasserre-2, Terwilliger vartheta_3; check finite-d ceilings vs theta^3 = 36.517283.

- **Family:** B. Schrijver theta' / Lasserre-Schrijver hierarchy on C7^{boxtimes 3}
- **Status:** finite-d diagnostic only; killed as all-n / Theta-moving mechanism
- **Closed Buckets:** 20, 25, 26, 27, 31
- **Closed exps:** exp129-exp130 (Terwilliger/Lasserre-k; bucket 27); exp127-exp128 (2-point LP wall)
- **Does the proposal break the closed assumption?** no (fixed level); yes only if level grows with d

**Why open or killed.** Fixed-level Lasserre/Terwilliger hierarchies cannot move Theta: Bucket 27 proves for every fixed level k, vartheta_k(C7^{boxtimes d}) / theta^d >= 1 - O(k(3/7)^d) -> 1, so lim_d vartheta_k^{1/d}=theta(C7). Stage 41 A41-4 further retires fixed level-2 quantitatively: Las_2^+(C7^{boxtimes 4}) >= 114.63044 gives L_inf^+ >= 3.2721 > C23, so no fixed-level-2 Lasserre bound can ever certify Theta(C7)<3.2721. Finite-d values on C7^3 already recorded: Las_2^+(C7^3) in [33.90314580 (gen19 certified LB), 35.08033846 (gen20 UB)] (earlier [33.9687,34.0290]); sparse Las_3^+(C7^3) <= 34.194152 (K=167; full level-3 K=15,444 unsolved); S3-coupled 3-point Lasserre-2 35.128204; Terwilliger vartheta_3(C7^3)=35.127881 (root 3.2750); vartheta_3(C7^2)=10.259286. All are below theta^3=36.517283 by a few percent but remain finite-d (and > alpha(C7^3)=33). The variable-split closure VSC(C7^3)=36.512219 < theta^3 (0.0139% gap; SCS only) is an even weaker finite-level drop and is explicitly not submultiplicative (VSC(C5)=2<sqrt5 but VSC(C5^2)=5>4).

**Exact closed assumption the proposal would have to break.** The proposal must break the fixed-level / O(1)-vertex-conditioning ceiling (level k constant while d grows gives rate theta) and the supermultiplicativity barrier for Las_t: finite-d relaxations give only lower bounds on L_inf and a finite-n value < theta^n proves nothing about Theta without an n-uniform rate. It would have to be a genuinely growing-level construction (level proportional to d, or non-univariate non-SOS), i.e. exactly Stage 41's surviving shape (c), not a fixed degree-3/4 D7 wr S3 SDP. The 2058-element D7 wr S3 quotient is already the standard symmetry reduction (B_3 = {+-1}^3 wr S3 is index 2; prior 3-point/Terwilliger and conditioned-SDP records use B_3/D7 wr S3 orbits); symmetry alone does not change the collapse.

**Key numbers.** `theta(C7)^3` = 36.5172832692; `Las_2^+(C7^3) certified sandwich` = [33.90314580, 35.08033846]; `Las_2^+(C7^3) earlier record` = [33.9687, 34.0290]; `sparse Las_3^+(C7^3) upper bound` = 34.194152 (K=167; full K=15,444 unsolved); `3-pt Terwilliger vartheta_3(C7^3)` = 35.127881; `S3-coupled 3-pt Lasserre-2 C7^3` = 35.128204; `VSC(C7^3)` = 36.5122192204 (SCS only); `VSC(C7^2)` = 10.936722073; `L_inf^+(C7) floor` = 3.2721 (A41-4); `alpha(C7^3)` = 33

**Citations.**
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L39, L44-L46, L117-L118 — Buckets 20,25,26,27: degree-2/Shor walls; fixed-level Lasserre/Terwilliger asymptotic kill; d>=4 needs 3-point/4-point PSD.
- `research/06_socratic_steps/socratic_step21_breakthrough/face2_level3/README.md` L14-L23, L49-L55, L108-L156 — Las_3^+ finite-n values; Las_2^+(C7^3) in [33.9687,34.0290]; L_inf^+ >= 3.2721; finite n cannot decide; monotone chain.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/spectrum/gen19_phase_d.md` L21-L23 — Certified LB Las_2^+(C7^3)>=33.90314580 (all 20 blocks PSD); all-n floor 3.23653270.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/spectrum/gen20_phase_d.md` L20-L21 — Dual sandwich 33.99858735 <= Las_2^+(C7^3) <= 35.08033846 < theta^3.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/spectrum/gen15_spectrum_report.md` L47-L61, L116-L122 — Slice-infeasible orbit classification; pure-LP proof Las_2^+(C7^4)<theta^4; G15-S1 full C7^3 test.
- `research/08_open_exploration/2026-12-18_split-closure/README.md` L13-L21, L76-L90, L116-L118 — VSC(C7^2)=10.936722, VSC(C7^3)=36.512219 (SCS only); not submultiplicative, no all-n implication.
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md` L29, L64, L112, L124 — A41-4: fixed-level-2 Lasserre retired (L_inf^+>=3.2721); must break via growing-degree deg=c n.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md` L10-L25 — 3-point Terwilliger vartheta_3 values (C7^3=35.127881) and proof it is supermultiplicative / fails gates.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum/gen9_proposal.md` L12-L18, L64-L70 — Thm S32: S3-coupled 3-point Lasserre-2 bounds on C7^3 (35.128204) and C7^4 (119.6667).
- `research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_w196_and_2vtx_cond.json` L85-L88 — 2-vertex conditioned theta'=36.0774, theta=36.2823 on C7^3 (finite-d diagnostics).
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle6/sift/cycle6_sift.md` L21-L33 — Schrijver union-SDP subset values 33.92-35.78 and 7^{Theta(n^2)} covering-entropy block.

**Expected outcome.** Finite-d ceiling only (a few percent below theta^3 at d=3), shrinking relatively with d; cannot move Theta. Fixed-level computation is diagnostic, not a proof of Theta<theta.

**Recommended action.** Do not present a finite-d D7 wr S3 SDP ceiling as a Theta bound. Only a growing-level/proportional-degree variant (P4-09) is genuinely open.

### P4-08 — Lovasz-Schrijver N_+ lift-and-project (Schrijver LP/hierarchy, 'Schrijver hierarchy') on C7^n.

- **Family:** B. Schrijver theta' / Lasserre-Schrijver hierarchy on C7^{boxtimes 3}
- **Status:** killed
- **Closed Buckets:** 10, 25, 26, 27
- **Closed exps:** —
- **Does the proposal break the closed assumption?** no

**Why open or killed.** Thm S37(e) proves permanent all-n closure of the full Lovasz-Schrijver N_+(C7^{boxtimes n}) at theta(C7)^n; Thm S48 proves the sublinear-round N_+^{k(n)} / k-box closure is also theta-tight; docs/BREAKTHROUGHS 3.4 records sublinear N_+^{o(n)} and the 1-vertex Schrijver (3/7)^d collapse. N_+ is thus not a source of a strict all-n drop.

**Exact closed assumption the proposal would have to break.** Would need to break the all-n closure theorem for N_+ (all rounds) and the sublinear-round closure; no finite-round or sublinear-round variant can beat theta. A superlinear-round non-conic lift would be a new mechanism outside the closed Schrijver/Lovasz-Schrijver hierarchy.

**Key numbers.** `N_+(C7^{boxtimes n})` = theta(C7)^n for all n (closure)

**Citations.**
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/spectrum/gen11_phase_d.md` L10-L11 — Thm S37(e): permanent all-n closure of FULL Lovasz-Schrijver N_+(C7^{boxtimes n}).
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/spectrum/gen16_spectrum_report.md` L23-L24 — Thm S48: sublinear-round Lovasz-Schrijver N_+^{k(n)} & k-box closure.
- `docs/BREAKTHROUGHS.md` L80-L83 — Sublinear N_+^{o(n)} and 1-vertex Schrijver (3/7)^d collapse.
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/REDTEAM_PLAN_AUDIT.md` L242-L245 — Wall H1 theta-rank/fixed-level Lasserre limit not a frontier entry.

**Expected outcome.** Killed; N_+ gives no improvement.

**Recommended action.** Do not run Lovasz-Schrijver N_+ rounds as an upper-bound engine.

### P4-09 — Growing-degree / proportional-degree Lasserre-Positivstellensatz (deg = c n) or non-univariate SOS / non-SOS Boolean inequality on C7^n.

- **Family:** B. Schrijver theta' / Lasserre-Schrijver hierarchy on C7^{boxtimes 3}
- **Status:** genuinely open (residual)
- **Closed Buckets:** none; explicitly listed as surviving in Stage 41
- **Closed exps:** —
- **Does the proposal break the closed assumption?** yes (this is the surviving shape)

**Why open or killed.** Stage 41's permanent seals state the exact hidden assumption that must break: 'genuinely growing-degree (deg = c n) non-univariate SOS or non-SOS asymptotic spectrum points'. Audit A's surviving shapes include (c) non-univariate, growing-degree (deg=c n) multivariate SOS / classical Boolean non-submodular inequalities. Prior conjectures (F05-C1 B_n-orbit level-3 Lasserre limit; F08-C1 proportional-degree profile; theta-rank C3) were left open, with upper limits from fixed-level results. No construction with a proved all-n rate below theta exists.

**Exact closed assumption the proposal would have to break.** It breaks the fixed-level assumption (degree independent of d; the O(1)-vertex-conditioning ceiling gives rate theta) and the univariate fixed-matrix trace-polynomial SOS restriction (A41-18 / CS41-Chebyshev barrier). It must also pass the standard gates: soundness on alpha(C7^n), C5 calibration, and a genuinely all-n rate < theta (a finite-d ceiling is not enough).

**Key numbers.** `fixed-level-2 ceiling` = L_inf^+ >= 3.2721 > C23 (A41-4); `theta(C7)` = 3.3176672074; `known all-n growing-degree bound below theta` = none

**Citations.**
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md` L112, L124 — Must break: growing-degree (deg=c n) non-univariate SOS or non-SOS spectral point; three surviving shapes.
- `research/08_open_exploration/2026-12-18_pan-math-synthesis/wave1/LEDGER.md` L157-L166, L217-L226 — F05-C1 B_n-orbit level-3 Lasserre limit (conjecture); F08-C1 proportional-degree Lasserre profile.
- `research/07_mechanism_campaigns/operation_c7_crash/phase2/proof-architect3/README.md` L111-L119 — C3 theta-rank: uniform-degree Positivstellensatz; tau(n)->infinity required.
- `research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D6_COUPLED_IDEMPOTENCE_AND_THETA_N_PSATZ.md` L92-L95 — Proportional-degree Theta(n) ordered-field Positivstellensatz framework (conditional escape).
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L39, L44-L46 — Buckets 20,25,26: certifying Phi_d<1 at d>=4 provably requires degree-3/4 moments (finite-d motivation only).

**Expected outcome.** Genuinely open but high risk: no explicit ansatz or rate in the record; requires a new all-n theorem.

**Recommended action.** Open; any attempt must be growing-degree/non-univariate and prove an all-n rate, not just a d=3 ceiling.

### P4-10 — Tensor rank / flattening rank / slice rank / partition rank / geometric rank / analytic rank / border rank of T-fitting tensors on C7^{boxtimes 3} (s>=2, all orders).

- **Family:** C. polynomial / tensor-rank methods on C7^{boxtimes 3}
- **Status:** killed (all T-fitting tensor-rank and G3-closed support classes)
- **Closed Buckets:** 2, 6, 8, 14, 24, 30, 31, 33
- **Closed exps:** exp79-exp89; exp100; exp106; exp116; exp125
- **Does the proposal break the closed assumption?** no

**Why open or killed.** Every clique/fitting tensor contains the diagonal-slice Haemers matrix: M_{ij}=T_{i,j,...,j} satisfies M_{ii}=1 and M_{ij}=0 on non-edges, so every flattening rank is >= minrk_F(G) (>=4 for C7; >=3.5 per copy asymptotically). Bucket 30 records the diagonal-slice/middle-cut floor at H_f^F(C7)=7/2. Theorem 9 closes all T-fitting tensors under sr, sr~, rho^theta, F_theta; Theorem 10 closes partition rank and border partition rank; gen23 Thm W2-12 closes rk_G, sr~, gr~ and all zeta^theta/F_theta on G3-closed supports; Stage 34 Thm 34-T2.2 seals slice rank for all s>=2; Stage 41 extends all-s>=2 closure of ⊠-sound partition rank and all OpenAI R1 crossing sums. Finite analytic rank (ar) fails G3 outright (gen23 W2-13). One-shot C7^3 ranks are also pinned: minrk_{F_2,F_3,F_5,F_7}(C7^{boxtimes 3}) >= 37 > theta^3 = 36.517. For reference the full chain is Theta(G) <= Q~(T) <= F_theta(T) <= rho^theta((AxBxC)T) <= R_border(T) <= R(T) (cycle24).

**Exact closed assumption the proposal would have to break.** The closed assumption is that higher-order tensor rank (weaker than matrix rank, e.g. slice/partition/geometric/analytic rank) can drop below the 2-flattening Haemers floor because rank methods are more permissive for cap sets. Closed by the diagonal-slice embedding + peeling/Jensen + the partition-rank closure. To escape one needs a genuinely sub-partition-rank invariant (Q~ < pr~), a non-fitting (non-clique-supported) tensor, or a non-diagonal-slice construction — not another T-fitting tensor rank.

**Key numbers.** `minrk_F(C7)` = 4 (all fields); `H_f(C7)` = 3.5; `minrk_{F2,F3,F5,F7}(C7^3)` = >=37; `slice/partition/geometric/support floors` = >=3.5 per copy on all T-fitting tensors; `analytic rank` = fails G3 (not a spectral bound)

**Citations.**
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L21, L27, L33, L43, L272 — Buckets 2,8,14,24,30: rank/Haemers/CVZ collapse, char-p slice rank, clique 3-tensor functor, diagonal-slice Haemers floor.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md` L15-L19, L38-L49, L154-L155 — Thm 9: universal peeling-Haemers collapse for all T-fitting s-tensors.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/spectrum/gen2_proposal.md` L29-L30 — Theorem 10: complete closure of partition rank & border partition rank.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/wild2/gen23_wild2_report.md` L13-L21, L51-L58, L62-L70 — W2-12: all zeta^theta/F_theta/rk_G/sr~/gr~ >=3.5 on G3-closed supports; W2-13: analytic rank fails G3.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/cycle7_banach.md` L20-L43 — Thm B7.1: flattening rank >= minrank_F(C7)=4; CVZ values.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle10/critic/critic_algebra.md` L8-L21 — minrk_{F2,F3,F5,F7}(C7^{boxtimes 3}) >= 37.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle9/sift/cycle9_sift.md` L11-L26 — minrk(C7^2)>=12 (>=13 over F2); C7^3 prime-field closure.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle24/algebra/verify_cycle24_algebra.py` L1-L58 — Chain Theta <= Q~ <= F_theta <= rho^theta <= R_border <= R; tighter clique-cover tensor hits chi_bar.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/cycle28_algebra.md` L21-L35 — 3-tensor fitting collapses; fractional Haemers tensor rank -> (2k+1)/2.

**Expected outcome.** Killed for all T-fitting tensors; no higher-order rank method on C7^3 can beat theta^3.

**Recommended action.** Do not re-run T-fitting slice/partition/geometric rank; only P4-11 (sub-partition-rank/non-fitting) remains open.

### P4-11 — Genuinely sub-partition-rank tensor invariants: asymptotic/border subrank Q~ of non-tight / non-fitting clique m-tensors (Q~ < pr~), W1-TENSOR-03 border-subrank defect functional.

- **Family:** C. polynomial / tensor-rank methods on C7^{boxtimes 3}
- **Status:** genuinely open (residual, no concrete candidate)
- **Closed Buckets:** none directly (explicit residual of Buckets 30/31)
- **Closed exps:** —
- **Does the proposal break the closed assumption?** yes-would-have-to

**Why open or killed.** Stage 41 lists 'genuinely sub-partition-rank tensor invariants (Q~ < pr~)' as one of only three mechanism shapes not excluded. W1-TENSOR-03 (F9, 2026-12-17) defines a border-subrank defect functional Phi_Q (asymptotic subrank Q~ of non-tight clique m-tensors, P3 star); its status is CONJECTURE, with one large missing lemma and no computed value below theta. Theorem 8 (gen1) only seals tight-rank even blowups C_{2m+1}[Kbar_{2t}] (all spectral points Phi, incl. Q~, >= H_f there); slack-rank tensors and non-tight coefficients remain open. Stage 30 §5.1 names the central bottleneck: a non-fitting spectral point escaping both Thm W26.1 (fitting rank) and Thm S30-3C.1 (monomial border-subrank of T_G^{(k)}).

**Exact closed assumption the proposal would have to break.** It must break the T-fitting / diagonal-slice Haemers floor: find a non-tight (or non-fitting) fitting tensor T whose asymptotic subrank Q~(T) < pr~(T) and < H_f(C7)=3.5 (so that Theta(C7) <= Q~(T) < theta), with a proof of strong-product (sub)multiplicativity and a valid finite-copy certificate. Every tight-rank or T-fitting tensor is closed by H_f; only slack-rank / non-fitting tensors or genuinely non-polystable diagonal-subrank-preserving degenerations could break it.

**Key numbers.** `H_f(C7)` = 3.5; `Pr~ / sr~ floor on fitting tensors` = >=3.5; `computed Q~ below theta` = none; `W1-TENSOR-03 status` = CONJECTURE, open

**Citations.**
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TENSOR.md` L255-L268, L281-L284, L322-L343, L441-L456, L457-L478 — W1-TENSOR-03 border-subrank defect functional Phi_Q; status CONJECTURE; assumption ledger; BS open.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md` L88-L98, L149-L175 — Thm 8 (tight-rank odd-cycle rigidity) and the exact surviving escape frontier (slack rank, non-wire, intrinsic Delta(G)).
- `research/05_exact_theta_stages/stage30_exact_breakthrough/STAGE30_EXACT_BREAKTHROUGH_REPORT.md` L148-L161 — Exact central bottleneck: non-fitting spectral point escaping fitting rank and T_G^(k) border subrank.
- `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md` L185-L215 — Thm S30-3C.1 monomial border-subrank seal for all k>=3; S30-3C.2 obstruction at order k=2.
- `research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T2_SUPERMODULAR_NONPSD_SPECTRUM.md` L226-L265 — CS39-T2-7 all-order subrank theorem and C5 minimal-flattening rigidity.
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md` L124 — Surviving mechanism shape (b): genuinely sub-partition-rank tensor invariants (Q~<pr~).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md` L83-L135, L546-L554 — OpenAI-379/tensor prices: no capacity bound below corridor; residual is border subrank Q~<pr~.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md` L21-L25 — Supermultiplicativity of 3-point Terwilliger implies lower-bound direction; no upper bound.

**Expected outcome.** Genuinely open but no concrete candidate or computation; requires a new invariant + proof. Not a screening-pass; high risk.

**Recommended action.** Open; only pursue with a concrete non-fitting/slack-rank tensor and a proposed submultiplicative proof.

### P4-12 — 'Asymmetric subrank' / asymmetric slice-rank lifts beyond single-copy CLP on C7^{boxtimes 3} (multi-copy, non-symmetric, non-polystable degenerations).

- **Family:** C. polynomial / tensor-rank methods on C7^{boxtimes 3}
- **Status:** partly killed; genuinely open only as a new non-fitting / multi-copy asymmetric object
- **Closed Buckets:** 8, 11, 30, 31
- **Closed exps:** exp100 (CLP/slice rank over F7; D<=9 infeasible, D=10 first feasible -> Gamma_7(10/3)=7.0)
- **Does the proposal break the closed assumption?** only in the non-fitting/multi-copy form (not defined in record)

**Why open or killed.** The exact phrase 'asymmetric subrank' has 0 hits in the archive index snapshot (query D03_asymmetric_subrank: n_chunks=0); only generic 'asymmetric'+'subrank' notes exist. The nearest standard objects are asymptotic subrank Q~ (open only in the non-fitting/slack regime, see P4-11), border subrank, and 'asymmetric multi-copy Strassen degenerations' recommended in cycle29/cycle30 as an open direction. Single-copy CLP/slice-rank lifts are explicitly on the kill list (PRIOR_STATE.md L93; COMMON_BRIEF.md L64-L65) and every T-fitting slice rank, CLP polynomial degree method and G3-closed 3-tensor support collapses to >=3.5 (Thm 9, Thm 10, W2-12; gen13 Thm G37 closes all non-convolutional bivariate multiplicity-CLP for every field and s(n)>=1; stage36 Thm S43 closes adaptive F7 CLP/slice rank; cycle25 Thm A25.1b: D>=4n exact CLP/Tao slice-rank obstruction over F7^n).

**Exact closed assumption the proposal would have to break.** It must break the single-copy/fitting-tensor assumption: use multi-copy non-symmetric (non-polystable) diagonal-subrank-preserving degenerations or a genuinely non-fitting tensor class, and prove a valid submultiplicative invariant. A single-copy CLP or slice-rank lift is already closed; only an asymmetric multi-copy object outside the fitting/T-fitting class could be open, and no definition or numerical candidate exists in this checkout.

**Key numbers.** `archive hits for 'asymmetric subrank'` = 0; `Gamma_7(10/3)` = 7.000000 (3-var CLP infeasible for D<=9); `Gamma_7(2)` = 6.156205 (D2=4); `single-copy CLP` = on explicit kill list

**Citations.**
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/COMMON_BRIEF.md` L58-L68, L116-L127 — Kill list: single-copy CLP slice rank and Bukh-Cox k=2 are explicitly forbidden to re-run.
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/PRIOR_STATE.md` L84-L98 — Guardrails inherited: do not re-run single-copy CLP slice rank; Bukh-Cox k=2.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/fourier/gen13_proposal.md` L8-L11 — Thm G37: complete closure of arbitrary non-convolutional bivariate multiplicity-CLP over every field, every s(n)>=1.
- `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_HISTORY_CHECK_STAGE36.md` L100-L109 — Thm S43: all adaptive I-dependent F7 CLP/slice rank and canonical degree-6d ambient slice rank dead.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra.md` L92-L113 — Thm A25.1b: Alon-Furedi D>=4n and exact CLP/Tao slice-rank obstruction over F7^n.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle29/critic/cycle29_scoreboard.md` L25-L33 — Open recommendation: non-polystable / asymmetric multi-copy Strassen degenerations preserving diagonal subrank.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle30/CYCLE30_PLAN.md` L37-L40 — M30-A1 non-polystable border-degenerations / support zeta^theta test (target A).
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle28/sift/cycle28_sift.md` L39-L44 — Strong-product-admissible 3-tensor slice-rank / CLP degree dichotomy.
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w22/captured/screening_search.json` query D03_asymmetric_subrank — Zero archive-index hits for the exact phrase 'asymmetric subrank'.

**Expected outcome.** Single-copy CLP/slice-rank killed. A genuinely new multi-copy/asymmetric non-fitting subrank would be open, but no definition, theorem or candidate exists; speculative.

**Recommended action.** Do not run single-copy CLP. Only pursue if a precise asymmetric subrank definition and non-fitting tensor candidate are supplied.

### P4-13 — Non-polystable border-rank / border-degeneration spectral attacks on T-fitting tensors (e.g. eps->0 degenerations, W-state-type tensors).

- **Family:** C. polynomial / tensor-rank methods on C7^{boxtimes 3}
- **Status:** killed / theta-tight as recorded; only a specific non-polystable diagonal-subrank-preserving variant is open
- **Closed Buckets:** 2, 24, 30, 31
- **Closed exps:** exp79-exp89 (P3 3-tensor/nullcone)
- **Does the proposal break the closed assumption?** no (as tested); unclear for a new non-polystable construction

**Why open or killed.** The 2026-12-20 global-band-repacking-and-rank4-degeneration README records that the rank-4 tensor track was stopped by prior theorem (A29.1/F09): the W-state tensor has F=1.8899 but subrank 1, and F09 marks border-rank/Strassen/CVZ/non-polystable degeneration as killed or theta-tight; no new degeneration tensor was constructed. Cycle 30 M30-A1 tested non-polystable eps->0 border-degenerations preserving diagonal subrank and support zeta^theta; both targets stayed theta-tight (C5=5, C7=7) and no challenge to the corridor was found. Only the cycle29 critic's specific open recommendation (asymmetric multi-copy Strassen degenerations preserving diagonal subrank) remains as a speculative direction.

**Exact closed assumption the proposal would have to break.** It must break the 'all border/degeneration constructions either stay >= H_f = 3.5 on T-fitting tensors or lose valid diagonal subrank / multiplicativity' barrier. A surviving proposal needs an explicit non-polystable orbit degeneration preserving the strong-product diagonal-subrank bound and beating 3.5; tested ones did not.

**Key numbers.** `W-state F` = 1.8899; `W-state subrank` = 1; `degeneration calibration` = C5=5.0, C7=7.0

**Citations.**
- `research/08_open_exploration/2026-12-20_global-band-repacking-and-rank4-degeneration/README.md` L84-L98 — Rank-4 tensor track stopped by prior theorem A29.1/F09; border-rank/Strassen/CVZ/non-polystable degeneration killed or theta-tight.
- `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md` L185-L205 — Thm S30-3C.1 exact monomial border-subrank degenerations from unit diagonal tensors for all k>=3.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle29/critic/cycle29_scoreboard.md` L25-L33 — Open direction: non-polystable/asymmetric multi-copy Strassen degenerations preserving diagonal subrank.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle30/CYCLE30_PLAN.md` L37-L40 — M30-A1 test of border-degenerations and support zeta^theta.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle30/critic/cycle30_scoreboard.md` L9-L25 — Standalone verification ledger: border-degeneration eps->0 gives 5.0 on C5, 7.0 on C7.

**Expected outcome.** Killed / theta-tight for tested degenerations; only a new diagonal-subrank-preserving non-polystable construction is open.

**Recommended action.** Do not re-run tested border-degenerations; only a concrete new non-polystable construction could be considered.

### P4-14 — Provenance audit of 'exp168-exp173' (cited in COMMON_BRIEF.md and TARGETS.md as closed prior work).

- **Family:** D. provenance audit
- **Status:** provenance finding: NOT PRESENT IN THIS CHECKOUT (dangling citation; no screenable content)
- **Closed Buckets:** —
- **Closed exps:** —
- **Does the proposal break the closed assumption?** n/a (provenance finding)

**Why open or killed.** exp168, exp169, exp170, exp171, exp172 and exp173 do not exist in this checkout. (1) A read-only walk of the archive index snapshot (memory/ARCHIVE_INDEX.sqlite; 7,318 files / 140,719 chunks; built 2026-12-20 17:52, predating the campaign) gives 0 LIKE hits for each of %exp168%..%exp173% and 0 for %exp134%..%exp142%; the experiment numbers present are 79..133 with max 133 (gaps 95, 105, 115, 118, 132). (2) A target scan of the current working tree excluding .git and the sqlite index finds exp168..exp173 only in this campaign's COMMON_BRIEF.md L117/L127 and TARGETS.md L55 (plus the roster description of this assignment); no experiment file, script, redirect, or report exists. (3) The prior experiment ledger explicitly covers exp79-exp133 (MASTER_OBSTRUCTION_MAP L5; bucket 28 is exp131-exp133), so it stops at exp133. (4) The previous campaign's own provenance audit (lq-p1-w23 README, read-only) already recorded that exp143/exp144 are dangling and that 'prior exp ledger/index stops at exp133'. (5) scripts/archive_search.py hardcodes /home/callard/shannon and attempts writes, so it is unusable here; the same FTS5 database was queried read-only via this agent's scripts/archive_query.py and scripts/screening_search*.py (immutable=1 URI).

**Exact closed assumption the proposal would have to break.** Not a mathematical mechanism. The only 'closed assumption' is that exp168-173 are legitimate prior work available for screening; that assumption fails in this checkout. They must not be cited as evidence that a Pod-4 mechanism is closed (or open) without supplying the actual records. The Pod-4 screen in this ledger therefore rests solely on Buckets 1-37 and the named prior theorems above.

**Key numbers.** `exp numbers present in archive index` = 79..133 (max 133; gaps 95,105,115,118,132); `LIKE hits exp168..exp173` = 0 each; `LIKE hits exp134..exp142` = 0; `files/chunks indexed` = 7,318 / 140,719; `prior ledger max exp` = 133

**Citations.**
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/COMMON_BRIEF.md` L117, L127 — Only prompt citations of exp168-173.
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/TARGETS.md` L55 — Only other prompt citation of exp168-173.
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L5, L47 — Scope exp79-exp133; bucket 28 is exp131-exp133; prior experiment ledger stops at exp133.
- `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod1_lower_records/agents/lq-p1-w23/README.md` L23-L35 — Prior provenance audit: exp143/144 dangling; prior exp ledger/index stops at exp133.
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w22/captured/screening_search.json` exp_scan; queries L01-L08 — Archive index: max exp number 133, numbers found 79..133; zero hits for exp168..173, exp134..142.
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w22/captured/screening_search.txt` L1610-L1661 — Human-readable exp scan listing (numbers_found, max_exp=133).
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w22/captured/screening_search2.txt` L954-L960 — LIKE scan M01-M03 results for exp16x/exp129/exp133.
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w22/scripts/archive_query.py` L1-L25 — Read-only immutable SQLite query helper (usable replacement for archive_search.py on this macOS checkout).

**Expected outcome.** Provenance record only; exp168-173 cannot screen Pod-4 mechanisms. Any external existence is unknown/unverified here.

**Recommended action.** Record dangling citation. Cite only Buckets 1-37 and named prior theorems; no Pod-4 mechanism is marked closed on exp168-173.

### P4-15 — Croot-Lev-Pach / Tao polynomial method (multiplicity-CLP, slice rank, degree filtration) on F_7^n / C7^{boxtimes 3}.

- **Family:** C. polynomial / tensor-rank methods on C7^{boxtimes 3}
- **Status:** killed
- **Closed Buckets:** 8, 11, 30
- **Closed exps:** exp89; exp100
- **Does the proposal break the closed assumption?** no

**Why open or killed.** The polynomial/CLP route is closed in the record at every level examined: exp100 shows the 3-variable F7-fitted polynomial is infeasible for total degree D<=9 and first feasible at D=10, giving Gamma_7(10/3)=7.0 (and Gamma_7(2)=6.156 with D2=4); gen13 Thm G37 proves complete closure of arbitrary non-convolutional bivariate multiplicity-CLP over every field and every s(n)>=1; stage36 Thm S43 closes all adaptive I-dependent F7 CLP/slice rank and the canonical degree-6d ambient slice rank; cycle25 Thm A25.1b proves Alon-Furedi D>=4n and an exact CLP/Tao slice-rank obstruction over F7^n; the Hasse-multiplicity k=4 lift and F7 degree-filtration computations (bucket 30) also stay >= 3.5. Single-copy CLP is explicitly on the kill list.

**Exact closed assumption the proposal would have to break.** The closed assumption is that a polynomial-degree / multiplicity-CLP filtration over F7^n (or an adaptive I-dependent polynomial) can yield an asymptotic exponent below theta. Closed by the exact degree/rank obstructions (D>=4n, D=10 threshold, Gamma_7 values >=7 etc.) and the no-CLP theorem G37/S43. A new mechanism would have to be non-polynomial or outside slice-rank/CLP.

**Key numbers.** `Gamma_7(10/3)` = 7.000000; `Gamma_7(2)` = 6.156205; `first feasible 3-var degree` = D=10; `Alon-Furedi threshold` = D>=4n

**Citations.**
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L27, L30 — Bucket 8 exp89 char-p P3 slice rank; Bucket 11 exp100 CLP/Tao slice rank over F7: D<=9 infeasible, D=10 feasible, Gamma_7(10/3)=7.0, Gamma_7(2)=6.156.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/fourier/gen13_proposal.md` L8-L11 — Thm G37: complete closure of arbitrary non-convolutional bivariate multiplicity-CLP over every field and every s(n)>=1.
- `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_HISTORY_CHECK_STAGE36.md` L100-L109 — Thm S43: all adaptive I-dependent F7 CLP/slice rank and canonical degree-6d ambient slice rank dead.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra.md` L92-L113 — Thm A25.1b: Alon-Furedi D>=4n and exact CLP/Tao slice-rank obstruction over F7^n.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/fourier/gen12_proposal.md` L41-L45 — Prop G35(c): non-convolutional bivariate multiplicity-CLP scope boundary.
- `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/PRIOR_STATE.md` L84-L98 — Kill list: single-copy CLP slice rank prohibited to re-run.

**Expected outcome.** Killed; no polynomial-method bound below theta on C7^n.

**Recommended action.** Do not re-run CLP/slice-rank polynomial degrees; closed by G37/S43/A25.1b.

## 4. Calibration anchors used for screening

- **policy:** No new numerical upper-bound claim is made by this ledger. Calibration records the mandatory 3-gate filter and the exact anchors against which every Pod-4 mechanism was screened.
- **gate_1_normalization:** phi(Kbar_m)=m and phi(G boxtimes H) <= phi(G)phi(H) (or multiplicative). All screened mechanisms checked for this; mechanisms with a non-submultiplicative relaxation (TH<->VP, Vrana E_alpha, Terwilliger vartheta_3) are rejected as bounds.
- **gate_2_C5:** phi(C5) >= sqrt(5) = 2.2360679775. theta(C5)=sqrt5 exactly; H_f^F(C5)=5/2=2.5 > sqrt5; CVZ C5 clique-cover=3.0; E_0.5^QR(C5)=2.834576; TH<->VP(0.5) on C5=2.114743 < sqrt5 (fails G1).
- **gate_3_complement_duality:** phi(C7)phi(C7bar) >= 7 (ComplementDuality.lean). theta(C7)*theta(C7bar)=7 exactly (3.3176672073940954*2.109916264=7). Any phi with phi(C7)<theta(C7) must have phi(C7bar) in (2.109916264..., sqrt(5)=2.236067977]; W32.3 window. No screened mechanism produces such a point.
- **positive_control_Haemers_G27:** Haemers G27: alpha=6, Theta<=H_f^R=7, theta=theta'=9. The rank/fractional-Haemers methods screened are calibrated to give >=7 on G27 (not below), and theta-based methods cannot beat 9 there.
- **corridor_anchors:** {'Theta(C7) lower certified': 3.2588407547461085, 'Theta(C7) upper theta': 3.3176672073940954, 'theta(C7)^2': 11.006915699, 'theta(C7)^3': 36.5172832692, 'theta(C7bar)': 2.109916264, 'theta(C7)': 3.3176672073940954, 'sqrt5': 2.23606797749979, 'floor(theta^d) d=1..7': [3, 11, 36, 121, 401, 1333, 4424], 'alpha(C7)': 3, 'alpha(C7^2)': 10, 'alpha(C7^3)': 33}
- **screened_mechanisms_passing_all_three_gates:** 0
- **screened_mechanisms_claiming_new_theta_move:** 0

## 5. What would have to be true for a genuinely new Pod-4 mechanism

From the record, the only non-excluded mechanism shapes (Stage 41 §3 / Audit A) are:

1. A **non-complement-symmetric asymptotic-spectrum point** Φ ∈ Δ(G) inside the W32.3 window
   `Φ(C7) < θ(C7)`, `Φ(C7bar) ∈ (2.109916, √5]`, passing normalization and `Φ(C5)=√5` (P4-05).
2. A **genuinely sub-partition-rank tensor invariant** `Q~(T) < pr~(T)` on a non-tight/non-fitting fitting tensor (P4-11).
3. A **genuinely growing-degree (deg = c n) non-univariate multivariate SOS** or classical-Boolean non-submodular
   inequality giving an all-n rate below θ (P4-09).

A finite-d ceiling on C7^3 (e.g. Las_2^+ ≈ 34–35.08, sparse Las_3^+ ≤ 34.194, VSC = 36.5122, 2-vtx θ′ = 36.0774,
3-point Terwilliger = 35.1279, all below θ³ = 36.517283) is **not** a new asymptotic mechanism; supermultiplicativity/
fixed-level collapse shows such values cannot move Θ(C7).

## 6. Limitations

- FTS archive index snapshot memory/ARCHIVE_INDEX.sqlite (7,318 files / 140,719 chunks, built 2026-12-20 17:52) predates this campaign; absence of hits is not proof of absence of prior art. Queries are recall aids only.
- No new SDP/numerical verification was performed. Numerical prior values (e.g. Las_2^+, 2-vtx theta', VSC) are cited as recorded by prior campaigns; several are marked numerical/SCS-only or conditional in their source records.
- Round-1 isolation respected: no other Pod-1..5 Round-1 outputs were read; synthesis relies on prior repository sources and this campaign's brief/targets. One filesystem grep surfaced a path in pod6_audit but it was not opened or used.
- 'Asymmetric subrank' is not an established term in this repository (0 archive hits); mapping it to asymptotic/border subrank and multi-copy Strassen degenerations is an interpretation to be confirmed by the lead.
- exp168-173 absence here does not prove they do not exist externally; they are simply unverifiable from this checkout. No mechanism is marked closed on their basis.
- scripts/archive_search.py hardcodes /home/callard/shannon and writes a lock; it was not run. The same index was queried read-only via this agent's archive_query.py / screening_search*.py.
- Some closed statements are conditional in their source (e.g. Stage 41 A41-4 conditional A41-1; Stage 41 all-s partition rank closure); the ledger records the status as written and does not re-audit hypotheses.

