# OPERATION C₇ CRASH — Phase 3 · seat `theta-rank` (task-59): θ-rank / uniform Positivstellensatz, reopened

**Date** 2026-12-16 · **Anchor** origin/main `9bdadb2` · wick, CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase3/theta-rank/README.md`
**Read:** PHASE3_BRIEF; PHASE0/1/2 syntheses; phase2/proof-architect3 (C3); phase2/arithmetic-mechanism (MC-3); phase1/itgap-proof; Step-23 `algebraic_geometer` §2 (AG-1) + STEP23_SYNTHESIS; Stage-41 report + Audit A (A41-1) + Audit B (B41-3); face2_level3 README; phase3/wild-fallback (WF-A); archive_search (`theta rank`, `theta bodies`, `Lasserre strong product`).
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted].

## 0. One screen — what this seat adds

1. **AG-1 re-derived; hypotheses named; the load is elsewhere.** [Proved] For each fixed T,
   L_T := lim_n Las_T(C₇ⁿ)^{1/n} exists (Thm W30.1(a) ⊠-supermultiplicativity + Fekete), Θ ≤ L_T ≤ θ,
   L₁=θ, L_T↓L_∞≥Θ. AG-1: τ(n)≤T on an infinite subsequence ⇒ Θ=L_T. It is a Fekete sandwich, not a
   bound: its two closure routes are (i) ∃T: L_T<θ ⇒ Θ<θ (needs no τ at all), or (ii) the θ-ceiling
   L_T=θ ∀T (unproved) + a uniform-degree SOS bound τ(n)≤T (none exists). Every "any Θ<θ proof forces
   τ(n)→∞" is conditional on (ii), not on AG-1 alone. The θ-rank lane supplies no new inequality.
2. **τ(2)=3 is now numerically solid [Numerical, new].** A converged level-3 C7² SDP (K=233, 10
   complex-Hermitian blocks, n_vars=2164, nnz=253,250; 5000 iters, 559 s) gives an ergodic dual bound
   Las₃⁺(C₇²) ≤ 10.000025 and a feasible primal 9.994137; with α(C₇²)=10 the bracket is
   **[10, 10.000025]** (gap 2.5e−5). The old τ(2)=3 claim rested on an unconverged 10.005/10.010 value;
   the corrected bracket [10, 10.0103] proved nothing. Now a 400× tighter dual gap supports τ(2)=3
   (level-2 was 10.009; level 3 closes the level-2 gap to ≤2.5e−5). Still numerical, not exact.
3. **τ(3), τ(4) remain ≥3 only.** Full level-3 C7³: K=15,444 translation-orbit states (1+158+15,285;
   406 B₃-orbits of triples) ⇒ Fourier blocks ≈15,444² complex (3.8 GB per block) — out of reach; n=4
   worse. Only sparse level-3 exists (K=167→34.194; K=243→34.130, both above full level-2 34.029: no
   information on the full level-3). τ data: (2, 3, ≥3, ≥3).
4. **A41-1: first measurement.** [Numerical, new] C7⁴ Wedderburn transform defect:
   max over the 35 k-orbit full Q_all of ‖QᵀQ−I‖₂ = 1.026e−14 (‖QQᵀ−I‖₂ = 1.008e−14) — 20× smaller
   than the G27 2.23e−13 quoted in A41-1. Random-y reconstruction: relative off-block leakage 2.65e−15,
   reconstruction 1.31e−15 (stable over a 10× scale range). With the feasible trace bound
   ‖DMD‖_F ≤ 275.2 this suggests absolute leakage ~7e−13 < the strict margin λ=4.62e−12 and < the
   tolerance 6.30e−12 that keeps the θ-shift LB above C23⁴=112.7853 (3.27209 needs δ≤λ). ⇒ A41-1 is
   plausibly closable, not closed: y_strict was never saved, so δ_b was never computed for it.
5. **Next test (NT-1):** one C7⁴ rerun certifying the 35 full 1161×1161 Fourier matrices M_full^{(k)}
   by certified Cholesky directly (no Q at all), or reporting δ_b explicitly (~1.5 CPU-h). NT-2: τ(3)
   needs a representation-reduced level-3 C7³ SDP, not a bigger sparse ladder. NT-3: an exact level-3
   dual of value 10 would make τ(2)=3 a theorem. No corridor move.

## 1. AG-1 — exact statement, proof, hypotheses

**Notation.** α(G)=α; Θ:=lim_n α(C₇ⁿ)^{1/n} exists (Fekete; α(C₇^{m+n})≥α(C₇^m)α(C₇^n)). For T≥1 let
Las_T(G) be the level-T Lasserre (theta-body) value, Las_T^+ its non-negative variant,
τ(G):=min{T: Las_T(G)=α(G)} the GP-T theta rank (both variants; finite, ≤|V(G)|),
L_T := lim_n Las_T(C₇ⁿ)^{1/n}, L_T^+ likewise.

**Lemma AG-1 [Proved].** Fix T. If τ(C₇^{n_k}) ≤ T for an infinite sequence n_k→∞, then Θ = L_T.
*Proof.* W30.1(a) [Proved] gives Las_T(G⊠H) ≥ Las_T(G)Las_T(H) via
y_{G⊠H}(S)=y_G(π_G S)·y_H(π_H S) (valid for Las_T and Las_T^+). Fekete ⇒ L_T exists (= sup_n ...^{1/n}).
On n_k, α=Las_T, so α(C₇^{n_k})^{1/n_k}=Las_T(C₇^{n_k})^{1/n_k}; both sequences converge to their
limits (α→Θ, Las_T→L_T), hence equal. ∎

**Hypotheses, exactly.** (H1) T fixed, independent of n (a sequence T_n=n gives nothing); (H2) infinitely
many n — not all n (Fekete's limit form makes i.o. equivalent to limsup n_k=∞); (H3) ⊠-supermultiplicativity
of Las_T — proved for every T (W30.1(a)); (H4) positivity (trivial, α≥1); (H5) Fekete. **No θ-ceiling is
used in AG-1 itself.**

**Corollaries.**
(C1) [Proved] Θ ≤ L_T ≤ θ for all T; L₁=θ; L_T nonincreasing in T; L_∞:=lim_T L_T ≥ Θ.
(C2) [Proved] ∃T: L_T<θ ⇒ Θ<θ. (No τ hypothesis needed: Θ≤L_T.)
(C3) [Proved, conditional on the θ-ceiling L_T=θ ∀T (open, p≈.80)] τ(n)≤T on an infinite subsequence
     ⇒ Θ=θ; equivalently Θ<θ ⇒ τ(n)→∞. Without the ceiling this is a non sequitur (A5).
(C4) [Proved] τ(n)=2 i.o. ⇒ Θ=L₂ (≥3.27209, A41-1-conditional); τ(n)=3 i.o. ⇒ Θ=L₃ (≤L₂).
(C5) [Proved] Uniform bound (∃T∀n: τ(n)≤T) ⇒ Θ=L_T; if also L_T<θ then Θ<θ; if L_T=θ then Θ=θ.
(C6) [Proved] If L_T<θ and Θ<L_T then τ(n)>T eventually.
(C7) [Proved] τ(n)≥2 for all n: τ(n)=1 would give α(C₇ⁿ)=θⁿ, but θ has degree 3
     (θ³+7θ²−49θ+49) so θⁿ∉Z while α∈Z.
(C8) [Proved] If L_∞=Θ (asymptotic exactness at the limit), then τ(n)≤T i.o. ⇒ Θ=L_T for a finite T:
     the 'uniform θ-rank' question is exactly whether the fixed-level hierarchy reaches its limit.

## 2. The L_T ladder: all that is known

| T | L_T | source |
|---|---|---|
| 1 | L₁=θ=3.3176672074 | Lovász theta; Lasserre level 1 = θ; Las₁(C₇ⁿ)=θⁿ |
| 2 | L₂∈[3.27209, θ] | sup_n (Las₂⁺(C₇ⁿ))^{1/n}: n=2 10.00102^{1/2}=3.162439, n=3 33.96868^{1/3}=3.238617, n=4 114.63044^{1/4}=3.272088 (A41-1-conditional); L₂≤L₁ |
| ≥3 | Θ ≤ L_T ≤ L₂ | no finite-T data beyond level 2 |

* The n=4 term is bounded above by 116.37658^{1/4}=3.284478, but that bounds the term, not L₂.
* Certified-LB root sequence (pos): 3.162439, 3.238617, 3.272088; gaps θ−root .15523, .07905, .04558;
  n²·gap .621, .711, .729 (ratios .509, .577): the θ-ceiling (L₂=θ) is the numerically supported case
  (same reading as wild-fallback WF-A; 3 points, wide brackets: evidence, not proof).
* No T has L_T<θ and no T has an upper bound below θ. The θ-ceiling L_T=θ ∀T is unproved.

## 3. τ data after this seat: (2, 3, ≥3, ≥3)

| n | deciding level | deciding bracket | τ(n) |
|---|---|---|---|
| 1 | level 1: θ=3.31767>3=α | Las₂(C₇)=3 (theta rank of an odd cycle = 2, GP-T Thm 3.1.2) | 2 [Proved] |
| 2 | level 2: Las₂⁺∈[10.00102, 10.01098]>10=α | level 3: [10, 10.000025] | 3 [Numerical, new] |
| 3 | level 2: Las₂⁺∈[33.96868, 34.02903]>33=α | level 3 = 15,444 states (uncomputed) | ≥3 [Numerical] |
| 4 | level 2: Las₂⁺∈[114.63044, 116.37658]>α₄≤112 | level 3 infeasible | ≥3 [Numerical] |

**τ(2)=3 — new level-3 computation.** The face2_level3 translation-Fourier scheme for Las₃⁺(C₇²):
K_tot=233=1+20+212 translation-orbit reps of independent sets of size ≤3; C=10 χ-orbits of Z₇²/B₂;
10 complex-Hermitian 233×233 blocks (+ one real 234×234 χ=0 block); n_vars=2164; nnz=253,250.
5000 over-relaxed ADMM iterations (559 s, rho 2.08) → obj 10.000018, p_res 3.3e−6, d_res 1.2e−5;
ergodic-dual UB 10.000025; feasibility polish → certified primal 9.994137 (blend 3.5e−4; 10/10 blocks
min eig ≥1.0e−10, #neg_y=0). With α(C₇²)=10: **10 ≤ Las₃⁺(C₇²) ≤ 10.000025**, i.e. τ(2)=3 to 2.5e−5.
* The earlier 1600-iter/70-s run stopped at obj 10.0417, dual UB 10.010273, feasible LB 8.776875 ⇒
  bracket [10,10.010273]: τ(2)=3 was NOT established by it (red-team3 was right); the '10.005138'
  record value was also an unconverged ADMM output. Converged, level 3 lands at 10.000025 — the old
  conclusion τ(2)=3 is restored, now on a valid numerical basis.
* Exact τ(2)=3 would need a level-3 dual of value exactly 10 (numerical dual 10.000025). Open.
* τ(3)≥3: α(C₇³)=33 (Lean-certified), Las₂⁺(C₇³)∈[33.96868,34.02903]. Level-3 C7³: K=15,444
  (1+158+15,285; 406 B₃-orbits of triples); Fourier blocks ≈15,445² complex ⇒ 3.8 GB/block,
  O(10^12) flops per eigh ⇒ not computable now. Sparse level-3 (K=167: 34.194; K=243: 34.130) is
  weaker than full level-2 (34.029) ⇒ no information on full level-3. Hence τ(3)∈{3,4,…}.
* τ(4)≥3: Las₂⁺(C₇⁴) LB 114.63044 > 112≥α(C₇⁴) (Tier II), A41-1-conditional; level-3 state count ≫10^5.
* τ(2)=3 makes 'τ(n)=3 for all n' (a uniform degree-3 SOS family) the data-consistent extreme.
  τ(3)=3 ⇔ full level-3 C7³ = 33, open.

## 4. A41-1 residual condition for L₂ ≥ 3.2721 — what the condition costs

**The condition.** The primal LB 114.63044 (= L₂ endpoint 3.272088) is a certified-Cholesky statement
about the *computed* blocks W_b = √deg_b·Q0ᵀ M Q0. The exact transform Q is orthogonal only in exact
arithmetic: QᵀMQ = W + E. A41-1 asks for a rigorous bound δ_b ≥ ‖E_b‖₂. If the exact moment matrix's
min eig is only λ−δ (λ := strict_certified_min_eig_lb = 4.62076e−12), the θ-shift family
y(θ)=(1−θ)y_strict+θ y_anchor (μ=1.07498e−10, anchor value 1.8) has value (1−θ)V+θ·1.8 and min eig
(1−θ)(λ−δ)+θμ. Solving value=C23⁴=112.785315:
* **δ ≤ λ = 4.62e−12** ⇒ no shift, LB 114.63044 → L₂ ≥ 3.272088;
* **δ ≤ 6.303e−12** (θ*=0.016353) ⇒ θ-shift still keeps LB > C23⁴, i.e. L₂ > 3.258841;
* δ=1e−11 → θ=0.0523, LB 108.73 (root 3.229, below C23); δ=2e−11 → 97.76. (1e−11 is already fatal.)

**New measurements [Numerical].** (No θ-ceiling or Q claim is used here; all from fresh engine init.)
* C7⁴ Wedderburn transform: for each of the 35 k-orbits, Q_all=[all Q_j, all subblocks] is
  1161×1161; max_k ‖Q_allᵀQ_all−I‖₂ = **1.0258e−14**, ‖Q_all Q_allᵀ−I‖₂ = 1.0083e−14 (k=0)
  (the G27 value 2.23e−13 quoted in A41-1 is not the C7⁴ value).
* Reconstruction test (random y; M = the Fourier moment matrix; R=Σ_b (1/√deg_b)Σ_j Q_j W_b Q_jᵀ):
  ‖M‖_F=0.00199 → rel err 1.23e−17; ‖M‖_F=447.07 → 1.309e−15; ‖M‖_F=4472.8 → 1.303e−15;
  cross-block off-block residual: 1.67e−17 / 2.646e−15 / 2.644e−15 (relative to ‖M‖_F);
  within-isotypic j≠j' leak max|Q1ᵀMQ1−W|/max|W| = 1.2e−14 / 1.9e−14 / 2.7e−14.
* Relation check (5 random y): min_b λ_b = min eig M_full exactly (same argmin block k=[0,0,1,1],
  √stab_deg=1). In general the Q-basis block eigenvalues are λ_b/√stab_deg_b (stab_deg∈{1,2,3,6};
  from M=Σ_b(1/√deg_b)Σ_j Q_j W_b Q_jᵀ, verified to 1.3e−15), so the printed margin equals the
  moment-matrix margin only if the argmin block has deg 1 (true in all 5 tests). If not, the margin
  is at worst 4.62e−12/2.449=1.89e−12 and the δ budgets shrink to 1.89e−12 / 3.61e−12 accordingly.
* For every feasible y, Tr(D_ℓ M D_ℓ) ≤ 1+2.392376·(N y₁) = 275.25 at N y₁=114.63044 ⇒ ‖M‖_F ≤ 275.25.
  Scaling the measured relative leak: 275.25·1.31e−15=3.6e−13 (reconstruction), 275.25·2.65e−15=7.3e−13
  (off-block) — both BELOW λ=4.62e−12 (6× margin).
* **Verdict: A41-1 is plausibly closable by this data, not closed.** These are empirical constants
  from random y, not an a-priori bound, and the actual y_strict (and its Q, E_b) was never saved
  (Stage-41 scratch npz deleted), so δ_b for the reported LB cannot be evaluated ex post. A rerun is
  needed (NT-1). The same formal caveat applies to the n=2,3 LBs, but their margins 2.67e−7, 5.10e−7
  are 5 orders above the leak scale, so τ(2)≥3 and τ(3)≥3 are safe in practice.

## 5. Uniform τ bound or L_T<θ — can either be approached?

* **TR-B (∃T: L_T<θ): no candidate.** It is stronger than Θ<θ and no fixed-level Lasserre dual
  family below θ exists; all data (the L₂ ladder) points at the ceiling. The only positive statement
  is the contrapositive bookkeeping (C6): if L_T<θ and Θ<L_T, then τ(n)>T eventually.
* **TR-A (uniform τ bound): no candidate.** No finite-degree SOS identity for STAB(C₇ⁿ) for all n
  is known, and none is plausible from structure (unlike C₅ where τ=2, GP-T). τ(1)=2, τ(2)=3 are the
  only values; τ(3),τ(4) unknown beyond ≥3. Open structural question: is θ-rank subadditive under ⊠,
  τ(G⊠H) ≤ τ(G)+τ(H)? Then τ(C₇ⁿ)≤2n (linear, not uniform). No proof or literature hit found.
* What would close the lane: (a) a θ-ceiling theorem L_T=θ ∀T (then τ(n)→∞ is forced by Θ<θ and
  the ladder is only a necessity statement); (b) any L_T<θ (⇒ Θ<θ at once, no τ needed); (c) a
  uniform-degree SOS family τ(n)≤T plus the ceiling (⇒ Θ=θ); (d) a proof of τ(3)≥4 (a full level-3
  C7³ value >33) to see whether τ really grows.
* Facts that do NOT exist: θ-ceiling; L_2<θ; any T with L_T<θ; any n-uniform degree theorem; an
  L_∞ value. [Refuted] the reading of AG-1 as an unconditional engine.

## 6. Next tests (ranked)

**NT-1 — close A41-1 (highest value; ~1.5 CPU-h).** Rerun the C7⁴ Las₂⁺ primal (Stage-41 engine,
  same 183-block pipeline) and either (a) certify PSD of the 35 *full* 1161×1161 Fourier matrices
  M_full^{(k)} directly by a-posteriori Cholesky (no Q transform at all; ‖M‖≤275, so a margin ≥1e−8
  would close it), or (b) compute δ_b = ‖QᵀMQ − blockdiag(W)‖₂ explicitly for the saved y_strict.
  Success: L₂≥3.272088 unconditional; failure: the exact δ_b number replacing 4.62e−12.
**NT-2 — τ(3) (hard, not now).** Full level-3 C7³ has K=15,444 (blocks ~15,445 complex). The only
  route is a representation-reduced (B₃-FFT + stabilizer Artin–Wedderburn) level-3 engine, exactly
  the Stage-41 trick (233→10 blocks) scaled one level up; alternative: tell whether τ(3)=3 by an
  explicit level-3 primal at 33 (unlikely from a sparse ladder).
**NT-3 — make τ(2)=3 a theorem (cheap-ish).** Take the numerical level-3 dual (UB 10.000025) and
  search for a rational/algebraic dual certificate of value exactly 10 (SOS identity); or certify
  Las₃⁺(C₇²) − 10 = o(1) by an exact rational rounding of the moment matrix.
**NT-4 — L₂ ceiling at n=5 (type-Lasserre).** Not presently feasible in the full engine (n_st≈8,283,
  n_vars ~10^7); a S_n-symmetric 'type-Lasserre' LSDP (representation-theorist R2) is the only
  n-uniform access. Prediction to test: L₂=θ (gap scaling n²·gap≈.7); a root <3.28 would reopen TR-B.

## 7. Honest negatives, repro, files

* No corridor move: no new bound, no new spectral point, no new mechanism; AG-1 remains a dichotomy.
* Did not close A41-1; did not prove τ(2)=3 exactly; did not compute τ(3), τ(4).
* The τ(2) bracket relies on α(C₇²)=10 and on a float64 ADMM dual (not Higham-certified); the
  level-3 dual UB 10.000025 is a PSD-projected ergodic average, valid to standard solver accuracy.
* Repro (wick, CPU only; scripts under /tmp/theta_rank, ephemeral, README is the only repo file):
  `/tmp/theta_rank/las3_c72_v2.py` (patched copy of face2_level3 confirm_c72_c52_full_las3_gen21.py,
  adds best_y/y_raw_end saving); `run_las3_c72_v2.py` → out/las3_c72_v2_results.json,
  las3_c72_v2_y.npz (opt_iters=5000, opt_cap_s=600, feas_cap_s=120, rho_init=8);
  `c74_q_orth.py` (35 k-orbit Q_all defect), `c74_leak2.py` (reconstruction/off-block; anchor + 2
  random y), `c74_margin_check.py` (margin semantics), `tr_numbers_calc.py` (root/tolerance numbers).
  Engine: stage41 .../m1_c7_fft_wedderburn_engine.py.
* Key numbers: λ=4.62076169575829e−12, μ=1.0749815602716336e−10, V=114.63044418732723, anchor value
  1.8, C23⁴=112.78531469808308, θ*=0.016353, δmax=6.3031e−12; q_orth 1.0258e−14; leak ratios above.
* Open record items resolved/corrected here: τ(2)=3 was unsupported by its old evidence (now
  supported numerically); the '2.2e−13 Q orthogonality' of A41-1 is a G27 number, C7⁴ is 1.03e−14;
  L₂≥3.2721 remains A41-1-conditional.
