# OPERATION C₇ CRASH — Phase 4 · seat `theta-rank` (task-64): A41-1 CLOSED — direct C7⁴ Fourier Cholesky

**Date** 2026-12-16 · **Anchor** origin/main `8600bba` · wick, CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase4/theta-rank/README.md`
**Read:** PHASE4_BRIEF; PHASE3_SYNTHESIS; phase3/theta-rank; Stage-41 report + Audit A (A41-1) + Audit B (B41-3); stage41 `phase1_moves/scripts/{m1_c7_fft_wedderburn_engine.py, m1_cert_utils.py, m1_wp1_3_c7_pow4_solve.py}`; Step-23 AG-1.
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Tags:** [Proved] / [Numerical] / [Certified-Cholesky] / [Idea] / [Refuted].

## 0. One screen

1. **A41-1 CLOSED for C7⁴ (direct certification, no Q) [Numerical + a-posteriori Cholesky].**
   Rebuilt a feasible level-2 primal `y_rep` (obj = 114.63000000000001, N y₁=114.63; y≥0,
   min y=0) via a 100-iteration ADMM checkpoint (P=118.51641, 896 s) + Stage-41 strict-PD repair
   (160 L-BFGS evals, 838 s, target 114.63). Then directly certified the **35 full 1161×1161
   Fourier moment matrices M_full^{(k)}** with the Higham-type a-posteriori Cholesky: all 35
   strictly PD, **min raw eig 1.32665e−11 (k=[0,0,0,1]), min certified lb 6.61135e−12, zero
   blocks needing a shift**. Also certified the bordered trivial-character matrix
   [[1,bᵀ],[b,M_full^{(0)}]] (1162×1162): raw 9.89287e−12, certified lb 4.59382e−12. Hence y_rep
   is feasible *without* the Q-orthogonality step: **L₂ ≥ 114.63^{1/4} = 3.27208497** (old
   3.27208814 from 114.630444; same to 3e−6). ⇒ **L₂ ∈ [3.272085, θ] unconditionally**; the
   A41-1 caveat is discharged for C7⁴.
2. **Actual A41-1 leakage measured anyway**: max_k ‖E‖₂=1.93291e−15 (k=0), max ‖E‖_F=2.75201e−15,
   reconstruction rel err ≤1.04e−15 — 2500× below the certified margin (cross-check only; the
   closure does not rely on it).
3. **τ(3): not computable; representation reduction quantified.** Level-3 C7³ has K=15,444
   translation-orbit states (1+158+15,285); translation-Fourier gives 20 χ-orbits with stabilizers
   48(1),8(3),4(3),2(9),6(3),1(1). The size-48 orbit (trivial stabilizer) leaves a 15,444² complex
   block (3.8 GB, 3.7e12 flops/eigh); nine order-2 orbits split at best to ~7,712² blocks. No
   dense level-3 C7³ SDP ⇒ τ data remain (2,3,≥3,≥3).
4. **NT-4 type-Lasserre n=5: infeasible, not attempted.** Full engine: n_st=8,283, pair-rep
   orbits ≈17,900, n_vars ~10^7 (n=4: 1.28M); type counts n=5: pair types C(29,5)=118,755
   (n=4: 20,475), triple types >10^6. The n=5 L₂-ceiling test is left untested.
5. **No corridor move.** What changed: the L₂ lower endpoint is now unconditional; AG-1's
   corollary "τ(n)=2 i.o. ⇒ Θ=L₂≥3.272085" is unconditional; any Θ<3.272085 proof forces τ(n)≥3
   eventually. The ladder remains a dichotomy (no θ-ceiling, no L_T<θ, no uniform τ bound).

## 1. A41-1 closure — what was done, exact numbers

### 1.1 The question (from Audit A A41-1 / phase 3)

The Stage-41 primal LB 114.63044 was certified block-by-block after an invariance transform Q;
Q is orthogonal only to float precision (2.2e−13 was the G27 number), so exact QᵀMQ = W+E has an
off-block residual δ_b never bounded. Phase 3 measured the C7⁴ defect (1.0258e−14) and leak ~7e−13,
but y_strict was never saved ⇒ not closed. This phase rebuilds a y and certifies the **full Fourier
moment matrices directly**, so no Q appears in the proof.

### 1.2 Rerun via checkpoint + repair (cheaper than the full 1200-iter pipeline)

* Engine init 21.5 s (8 threads); `solve_admm(signed=False, max_iters=1200, rho_init=5.0,
  alpha=1.0, aa_mem=15, tol=1e-8, log_every=50)` from the anchor.
* Trajectory: it=50 t=389.9 s: P=119.89536 D=109.17422 rp=3.54e−3 rd=1.65e−2 rho=5.00 (aa 40/46);
  it=100 t=896.3 s: P=118.51641 D=116.89578 rp=1.34e−3 rd=2.97e−3 rho=3.12 (aa 88/94);
  it=150 t=1414.5 s: P=117.87987 D=117.19247 rp=5.44e−4 rd=1.05e−3 rho=3.12 (aa 138/144).
  Rate ≈10 s/iter (AA accepted almost always → 2 dr_evals/iter) ⇒ 1200 iters ≈3 h. STOPPED at
  it=150; used the saved it=100 checkpoint y_100 (P=118.51641).
* `repair_primal_strict_pd(y_100, signed=False, delta=1e−5, maxiter=250, target_obj=114.63,
  pin_y1=True)` (target 114.63 = 0.985·116.376): ev=40 t=187.7 s minW=−1.68e−5 val=1.56e−9;
  ev=80 414.9 s −2.37e−6 / 4.14e−11; ev=120 640.8 s −3.68e−7 / 4.92e−13; ev=160 829.2 s −1.94e−10
  / 8.77e−20 → strict-PD reached; repair 838.3 s. Result: **y_rep, N y₁=114.63000000000001**,
  min block eig 9.89277e−12, min block certified lb 4.93612e−12 (183/183 blocks eps=0),
  min y=0.0 (#neg=0).
* Cost: 896 s + 27.6 s init + 838 s ≈ 1762 s ≈ 29 min (vs ~95 min for the full pipeline; the
  full 1200-iteration ADMM was not needed).

### 1.3 Direct certification (the closure)

From y_rep build, for each of the 35 B₄-orbit frequencies k, the 1161×1161 Fourier moment matrix
M_full^{(k)} (same FFT map as `forward_Astar`), and run `m1_cert_utils.certify_psd_shift`:

* all 35: `eps_cert=0` (zero shift), min raw eig over k **1.32665e−11** at k=[0,0,0,1];
  **min certified eig lb = 6.61135e−12**; next raw eigs 2.05007e−11 ([1,1,1,1]), 2.42939e−11,
  2.51884e−11, 2.55792e−11.
* bordered k=0 matrix M_aug=[[1,bᵀ],[b,M_full^{(0)}]], b=apex_w∘y[st_orb] (empty/singleton border,
  1162×1162): raw min eig 9.89287e−12, certified lb 4.59382e−12, eps=0 (matches apex block raw
  9.89277e−12).
* nonnegativity: min y_rep=0.0, #negative=0.
* ⇒ y_rep is a certified level-2 feasible pseudo-moment; N y₁=114.63 ⇒
  **L₂ ≥ 114.63^{1/4} = 3.2720849709881934**, and (always) L₂≤θ ⇒ **L₂∈[3.272085, 3.317667]**.
  Old number reproduced: 114.630444^{1/4}=3.27208814 (new 3.27208497). Both > C23=3.25884075;
  root gap to θ 0.045582.
* Scope: closes the C7⁴ half of A41-1 (the A41-4 endpoint). G27⁴ primal/signed numbers untouched.
* Honest caveat: the Cholesky certificate is a-posteriori for the computed float64 matrices; the
  FFT rounding between M(y) and the exact moment map is O(u·‖M‖)~1e−15, off the 6.6e−12 margin
  (a rigorous interval cover of the FFT is not done). y_rep is one concrete float64 vector.

### 1.4 Cross-check: actual δ_b for this y

* max_k ‖E‖₂=1.93291e−15 (k=[0,0,0,0]); max ‖E‖_F=2.75201e−15; ‖B‖₂=1.64674;
  max relative reconstruction error ‖M−Σ_b(1/√deg_b)Σ_j Q_j W_b Q_jᵀ‖/‖M‖ = 1.0406e−15.
  All ~2500× below the block margin 4.94e−12 ⇒ the original Q route also closes for this y
  (δ_b≈2e−15 ≪ λ). Phase-3 defect measurement (1.0258e−14) stands.

## 2. τ(3): representation-reduced level-3 C7³ — dimension obstruction

* Level-3 state space (translation-orbit reps of independent sets of size ≤3): K=15,444 =
  1+158+15,285; 406 B₃-orbits of triples.
* Translation-Fourier blocks: 20 χ-orbits in Z₇³/B₃ — orbit sizes 1,6,6,6,8,8,8,12,12,12,24×9,48;
  stabilizer sizes 48×1, 8×3, 4×3, 2×9, 6×3, 1×1. Each gives a complex Hermitian 15,444×15,444
  block (χ=0: 15,445).
* Further split by the χ-stabilizer: the size-48 orbit (trivial stabilizer, 1 orbit) has NO
  reduction → 15,444² complex (3.8 GB, eigh≈3.7e12 flops); the nine order-2 orbits split at best
  to ~7,700² blocks, order-4 to ~3,900, etc. No dense level-3 C7³ SDP is computable; the sparse
  level-3 values (K=167→34.194, K=243→34.13) sit above full level-2 34.029 and give no info.
* τ data unchanged: τ(1)=2, τ(2)=3 [Numerical; phase-3 bracket [10,10.000025]], τ(3)≥3, τ(4)≥3;
  τ(3)∈{3,4,…}. A level-3 primal at n=3 (value 33 ⇒ τ(3)=3, >33 ⇒ τ(3)≥4) is the missing test.

## 3. NT-4 type-Lasserre n=5 / full n=5 — not feasible

* Full C7⁵ engine: N=7⁵=16,807; edge differences 3⁵−1=242 ⇒ n_h=(16,806−242)/2=8,282;
  n_st=8,283 (7.1× n=4); pair-rep orbits ≈8,283²/2 / |G_eff|=1920 ≈ 17,900 (n=4: 4,881);
  n_vars ~10^7 (n=4: 1.28M); 56 k-orbits. Not feasible.
* Type-Lasserre (R2): pair types n=5 = C(25+5−1,5)=118,755 (n=4: 20,475); triple types >10^6.
  Not attempted. The n=5 L₂-ceiling prediction (θ−.65/25≈3.2917) stays untested.

## 4. What changes for the θ-rank lane

* AG-1 corollary C4 becomes unconditional: τ(n)=2 i.o. ⇒ Θ=L₂≥3.272085. Also: any Θ<3.272085
  proof forces τ(n)≥3 eventually; no fixed-level-2 Lasserre argument can certify Θ<3.272085.
* L₂∈[3.272085, θ] has both ends unconditional now (modulo float plumbing).
* Nothing else: no θ-ceiling (L_T=θ∀T), no L_T<θ, no uniform τ bound; τ data (2,3,≥3,≥3).
* Next: (i) τ(3) needs a new reduction, not a bigger SDP; (ii) type-Lasserre n=5 for the ceiling;
  (iii) n=2 global-optimality gate is another seat. The ladder remains a dichotomy, not an engine.

## 5. Files / repro (wick; only this README is in the repo)

* `/tmp/theta_rank/m1_c7_round2.py` — copy of `m1_c7_fft_wedderburn_engine.py` with a checkpoint
  save every log_every step (`out/c74_round2_ckpt.npz`: y, v, rho, it).
* `c74_round2_run.py` → `out/c74_round2.log`, `out/c74_round2_ckpt.npz`, `out/c74_y100.npz` (it=100
  checkpoint copy), `out/c74_round2_hist.json`.
* `c74_y100_trial.py` → `out/c74_y100_trial.log`, `out/c74_y100_rep.npz` (= `c74_round2_yrep.npz`)
  (repair from y_100, target 114.63).
* `c74_round2_cert.py` → `out/c74_round2_cert.log/.json` (35 direct 1161² Cholesky + block cert);
  `c74_aug_check.py` (bordered 1162² k=0 check); `c74_delta_actual.py` → `out/c74_round2_delta.json`
  (actual E leakage); `b3_chi_orbits.py` (20 χ-orbits, stabilizer table).
* All numbers above from those logs; phase-3 scripts still in /tmp/theta_rank (las3_c72_v2.*, etc.).
* Times: main ADMM 23:14:28→(it=150)23:38; trial 23:29:40→23:44:25; cert 23:44:35→23:45:00.
