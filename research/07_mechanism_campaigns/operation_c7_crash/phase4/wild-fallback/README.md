# OPERATION C₇ CRASH — Phase 4 · seat `wild-fallback` (task-66): small fresh-mechanism search + if-K2-fails memo

**Date** 2026-12-16 · **Anchor** origin/main `8600bba` · wick, CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase4/wild-fallback/README.md`
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Read:** PHASE4_BRIEF, PHASE3_SYNTHESIS, phase4/m1-lc README, phase3/m1-lc, phase3/m1-global-cert, phase3/theta-rank, /tmp/m1-global-cert K2 logs.
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. ONE SCREEN

1. **K2 status at write time (from `/tmp/m1-global-cert`):** the corrected degree-8 SOS at s=.60 returned
   in 472.6 s, SCS `optimal_inaccurate`, **m = .09312509066** vs candidate .09325707017 ⇒ **gap −1.32e−4** — K2 does not certify the n=2 global optimum at .60 (it is nonetheless 18× closer than DNN and 3.7×
   closer than K1). K2 at .56/.58 (SCS) and CLARABEL .60 were still running. So 'if K2 fails' is live.
2. **Fresh probes this round** (§2): (F-1) the **coupling-SOS degree ladder** — the SOS bounds now read
   DNN .090852 → K1 .092765 → K2 .093125 → candidate .093257, gaps .002405/.000492/.000132,
   ratios .204→.268 (a geometric closure would put K3 near 3.5e−5: **K3 is the natural next certificate**);
   (F-2) **SP_sub**, a sublevel-set entropy reformulation of SP: at n=2, s=.60 it survives a uniform-support
   screen (k≤15 infeasible; k≥16 has H≥ln16=2.7726>H*=2.73547) and a 103-start SLSQP search (no feasible
   p with H(p)<H*) — the only feasible points found have H≥H*=2.73547; (F-3) the Cauchy–Schwarz criterion
   2Var(h)² ≥ (Var−E)·⟨u,Ku⟩ is the sharpest single all-n algebraic target (margin 2.41× at the worst n=5
   plateau point); (F-4) two natural shortcuts are [Refuted] (m1-lc: E[Var(a|X)]≤E_q[a] fails at n=5;
   component-mean variance fails there too) — do not retry.
3. **If K2 fails, the next best fallback bet remains the θ-rank ladder — but the first move is not a new mechanism**:
   (1) **K3 / tighter K2** (the only gate where the numbers are converging: gap ratio ~.25 per SOS level);
   (2) **θ-rank** (if the n=2 gate is abandoned): close A41-1; τ(3); type-Lasserre n=5; (3) **new spectral point O(C₇)** via the
   complement gate O(C₇̄)≤7/θ; (4) **D_pc(7,3)**; (5) **mixed-LM (L_int) Ψ₇₆≥4026.3**; (6) Branch A (no engine).
4. No corridor move. K2's failure is a certificate failure, not a refutation: the candidate remains the
   best point (multistart, face uniqueness, K2 gap 1.3e−4). Accepting it conditionally leaves the *all-n*
   half (LC/Θ_n, SP) as the real M1 bottleneck — so the next bet should not be another n=2 SDP.

## 1. K2 numberline at write time (s=.60, n=2)

| object | value | gap to candidate .093257070 |
|---|---:|---:|
| DNN (level 0) | .090851972 = θ⁻² | 2.4051e−3 |
| K1 (Parrilo 1) | .092765171 | 4.9190e−4 |
| K2 (Parrilo 2, degree 8, SCS) | .093125091 (optimal_inaccurate) | 1.3198e−4 |
| candidate | .093257070 | 0 |

Gap ratios .2045, .2683; a continuation .3 would give a K3 gap ≈3.5e−5. K2's status is `optimal_inaccurate`
(SCS, eps 1e−6, 20000 iters), so its bound is not a certificate; the CLARABEL .60 and SCS .56/.58 runs
were still in flight at write time. Nothing here says the candidate is not the global minimum.

## 2. Fresh-mechanism search (small; run this round)

### F-1 · Coupling-SOS degree ladder (new bookkeeping) [Numerical/Idea]
Define κ(s) := min degree d of a level-d Parrilo/SOS certificate for m₂(s) ≥ m_cand(s).
κ(u₁)=0 (complete proof at the endpoint: W_{u₁}≽0 and W_{u₁}p*=m₁1); at .60: κ>1 (K1), κ>2 (K2);
κ=2 would have closed the n=2 gate. This is the coupling-constant analogue of τ(n) (θ-rank).
Data: the level gaps above decrease geometrically (ratio ~.2–.27). **First test: K3 at .60** (or a
tighter K2 solve: CLARABEL, tighter eps); if K3 closes, the n=2 global-optimality gate is done by a
finite SOS certificate after all. If κ(s)=∞ (K1,K2,K3,... all fail) then the coupling-constant problem
has its own unbounded SOS degree — a new 'θ-rank'-like necessity statement for the n=2 gate.

### F-2 · SP_sub: a sublevel-set entropy reformulation of SP [Idea + Numerical]
SP = '∃s0,c>0 ∀n: Δ_n(s0)≥c' is a statement about the minimiser. Replace it by
  SP_sub(n,s):  min{ H(p) : pᵀW_s^{⊗n}p ≤ m_cand(s) } ≥ H(p*(s))  ( = 2Δ_n(s)−ln m_cand(s) ).
Given n=2 global optimality (m_cand=m_n) SP_sub ⇒ SP. It only involves the sublevel set (an explicit
quadratic inequality), not the minimiser — so it is the form in which an SOS certificate could prove SP.
Screens at n=2, s=.60 (H(p*)=2.7354658, m_cand=.09325707, α₂=10):
 • uniform-on-k-subset screen: pᵀWp=(k+2s·e)/k² so feasibility needs e ≤ (m k²−k)/(2s) and e ≥ k−10
   (remove one endpoint per edge → independent set). k=13: e≤2.29<3; k=14: 3.56<4; k=15: 4.99<5 —
   all infeasible; k≥16 gives H=ln k ≥ ln16=2.7726 > H*=2.73547. **No uniform-support obstruction.**
 • SLSQP sublevel minimization (103 starts, thread-limited, 16 s): 4 feasible points, min entropy 2.735529
   ≥ H*=2.735466; no feasible p with H(p)<H* found. (p* itself is feasible at H*.)
**First test:** write SP_sub at general n; try an SOS/entropy lower bound on the sublevel set — this is
the cleanest finite target for SP that does not mention the minimiser. Note it does *not* bypass global
optimality: R30-1 needs the true m_n, so SP_sub is conditional on (A).

### F-3 · The Cauchy–Schwarz criterion is the sharpest algebraic target [Numerical]
m1-lc: K|_T∈(0,1] ⇒ ⟨u,K⁻¹u⟩≥Var_p(h)²/⟨u,Ku⟩ ⇒ LC follows from **2Var_p(h)² ≥ (Var_q(a)−E_q(a))·⟨u,Ku⟩**.
Margins: 22–38× at n=2, 7.09× (n=5 dir1), 2.41× (n=5 sparse500). This single polynomial inequality at
KKT points would close Φ_n≥0 for all n. It is stronger than Θ_n≥0 and may be no easier; but it is the
weakest hypothesis that numerically holds everywhere tested. First test: evaluate the margin on any
new KKT point; attempt SOS on the 49-variable n=2 locus.

### F-4 · Killed shortcuts (do not retry)
E[Var_q(a|X)]≤E_q[a] (would give Θ≥0 for free) is [Refuted] at the n=5 sparse500 plateau point
(E−cond=−.132; m1-lc); component-mean variance fails at n=5; spectral-gap and coordinate-subspace
bounds already fail. Also dead: bias (T6 negative), support condensation, L₂<θ plateau (L₂→θ).

## 3. If K2 fails: the next-best list (short, ranked)

Immediate move = item 1 (the gate is still converging). If the n=2 gate is abandoned, the fallback
bet is item 2 (θ-rank ladder); items 3–6 are the rest of the Frontier list.

1. **K3 / tighter K2 (stay on the gate one more step).** The only number that is still converging:
   gaps .002405→.000492→.000132 (ratio .20→.27). Read CLARABEL .60 + SCS .56/.58 first; re-solve .60
   with a tighter solver/duality check; then K3 (Parrilo level 3). If κ(.60) finite, the gate closes.
2. **θ-rank ladder (the Phase-3 fallback; now the strongest independent lane).** A41-1 (C7⁴ full
   1161×1161 Fourier Cholesky; currently margin ~6×, not closed) → L₂≥3.2721; τ(3) via the
   representation-reduced level-3 C7³; type-Lasserre n=5. Caveat from Phase 3: the L₂ ladder
   extrapolates to θ (n²·gap .62→.71→.73), so the payoff is the necessity theorem τ(n)→∞, not L_T<θ.
3. **New spectral point — O(C₇) gate.** O(C₇)≤4 (4-dim orthonormal rep), O(C₇̄)≤3 (3-dim rep, Phase 3).
   Compute O(C₇̄): if ≤7/θ=2.109916 the O route is dead by W32.3 (modulo O's ⊠-submultiplicativity);
   otherwise the d=7 indefinite-S alternating optimisation for O(C₇) (calibrate on C₅: must be ≥√5).
4. **Integer boundary: D_pc(7,3)** (57-orbit CP-SAT; D_pc(7,3)∈{33,34,35,36}). The only tooth ever
   (D_int(7,2)=10<11). D_pc(7,3)=36 ⇒ finite-n artifact, arithmetic lane dead. No all-n mechanism.
5. **Mixed-LM (L_int).** The only all-d analytic programme: Ψ₇₆≥4026.3 vs best tensor 3786.6.
6. **Branch A construction.** No engine; no change since Phase 2.

If everything above fails, the honest state is: all convex/conic relaxations are θ-tight, the n=2
gate is a finite-SOS-degree gap, and the surviving doors are non-convex: SOS degree (τ(n) / κ), integer
realisability (D_pc/D_int), or a genuinely new spectral point. No new corridor move this round.

## 4. Repro / files

Probes in `/tmp/wild4/` (wick, ephemeral): `probe0.py` candidate reconstruction (KKT residual 1.4e−17);
`probe4.py` sublevel SLSQP screen; `probe2.py` softmax-penalty screen. **Operational note:** small dense
49-var SLSQP is ~100× slower under default BLAS threading — set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`
(my first two attempts timed out at 600 s; with thread limits the 103-start scan takes 16 s).
Numbers: K2 from `/tmp/m1-global-cert/k2_060_scs_fixed2.log`; candidate/Δ/H from phase3 m1-global-cert;
m1-lc phase-4 README for Θ₅/CS margins; Phase-3 wild-fallback README for the θ-rank/O(C₇̄) data.
