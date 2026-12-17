# ROUND 7 — Tracial_NC(C7^4) adjudication: no θ-ceiling theorem; valid feasible point at 121.130202

**Seat:** rep_tracial_quantum · **Time:** 2026-12-16 ~21:10 ET · seat dir: wave1/rep_tracial_quantum/
**Inputs:** CLARABEL r3_n4_result.json (NumericalError 124.28621, 11380.9 s); tight SCS r5_scs_tight_result.json (121.23492047, 9375 it, 3849.6 s).

## 0. Answers in one screen

1. **CLARABEL result is invalid.** status NumericalError after 11380.9 s; its x gives full M eigmin −0.00643, L eigmin −0.00389 → badly infeasible; its 'value' 124.28621 (=7^4·x0) is not a bound. (r3_n4_fullcheck.json.)
2. **Tight SCS point is also NOT feasible.** block mineig −7.188e−5 (block 19 = L λ=1, m=36), eqres 3.10e−8, min rho2 +5.86e−6; 121.234920 is invalid. Its dual: block eigmin −1.5e−13 (PSD-ok), y_l ≥ −2.6e−23, b^T y = 121.234297, but dual residual r=A^T y+c has ||r||₂=0.0432, ||r||₁=0.4647, max|r|=0.0229 → NOT a certified dual either.
3. **No Tracial_NC ≤ θ^n theorem exists in the record.** Only the n=1,2,3 observations (below θ^n), an assert in spectral_synth/screen_candidates.py ('necessary inequalities: alpha_n <= Tracial_NC(C7^n) <= theta^n'), and MY Round-5 sentence (ROUND5_TRAcial.md:41) that claimed it was 'recorded in Stage29'. I retract that sentence: no such statement in Stage29; archive_synth's Round-6 L3 quoted my sentence (circular). So TN4>θ⁴ is a priori possible.
4. **NEW: a valid feasible point was extracted: Tracial_NC(C7^4) ≥ 121.130202.** From the equality-projected SCS x, L-BFGS on φ(x)=Σ_blocks Σ_{λ<0} λ² converged: φ=5.2e−33, block mineig −7.05e−17, eq = 0, min rho2 5.55e−6 → objective 121.130202 (root 3.31751664; θ=3.31766721; θ⁴−0.02199). [was 108].
5. **TN4 vs θ⁴: still OPEN.** We have 121.130202 ≤ TN4 ≤ (no certified upper). The SCS heuristic says ~121.2349 (above θ⁴ +0.0827); dual heuristic 121.2343. θ⁴=121.152193 lies inside the plausible range. A penalty continuation to push a feasible point above θ⁴ failed numerically (blew up, discarded).
6. **CLARABEL recommendation:** rescale/bounded formulation — see §5.

## 1. Verification detail (new numbers from this round)

- CLARABEL: r3_n4_result.json {n:4, status:'NumericalError', value:124.28621183, rho1:0.05176435, time:11380.9}; r3_n4_fullcheck.json {M_eigmin:−0.0064289, L_eigmin:−0.0038904}. Invalid.
- SCS tight: iter 9375, pobj −121.234920, dobj −121.234297, gap 6.23e−4, res_pri 2.22e−5, res_dual 0.0229, scale 0.0193, lin_sys sparse-direct-mkl-pardiso; block mineig −7.188e−5, eqres 3.10e−8, minrho2 5.86e−6. Invalid as a bound.
- Dual check (r7_dual2.py): with y in SCS ordering, block eigmin −1.52e−13, y_l min −2.6e−23 → y∈K* within tolerance; b^Ty=121.2342974; r=A^Ty+c → ||r||₂=0.04320, ||r||₁=0.46472, max|r|=0.022894; r^T x_feas = +0.000528. Bound: val ≤ b^Ty − r^Tx = 121.234297 − r^Tx; without a bound on r^Tx over feasible x this is weak (crude |r|₁→ 121.699). NOT certified.

## 2. Feasible-point extraction (valid lower bound) — r7_penalty.py

- Start: xp = SCS tight x projected onto the 31 equality constraints (exact, eq=0). xp block mineig −7.048e−5, val 121.234914.
- Parameterise x = xp + Z z, Z = orthonormal nullspace of E (QR, 3192×3161); φ(x)=Σ_blocks Σ_{λ_i<0} λ_i² (+ rho2<0 penalty). L-BFGS-B, analytic gradient; 70 iterations, 22 s.
- Converged: φ = 5.21e−33; block mineig −7.05e−17; E x = 0 (max residual 0); min rho2 = 5.55e−6; **7^4·x0 = 121.130202** (root 3.31751664, 1.51e−4 below θ; θ⁴−0.02199).
- Files: r7_penalty.py/.log, r7_penalty_x.npy. This is a genuine feasible point (validated on the same block matrices; the check did not reuse a solver residual). ⇒ Tracial_NC(C7⁴) ≥ 121.130202 ⇒ a4 ≥ 3.3175166 (a3=3.278639).
- Consequence: the n≤3 extrapolation (root4 3.301–3.304 / TN4 118.8–119.1) was wrong: the sequence jumps to essentially θ at n=4.

## 3. Attempts to push above θ⁴ (unsuccessful)

- Convex combination with a feasible point: built the exact B4-averaged moment of the known 108-code C7⁴ (y; verified feasible: block eigmin −4.4e−15, eq=0, minrho2=0, obj=108; r7_repair.py). The segment (1−t)xp + t y is infeasible for ALL t<1: f(t)=min eig = −7.05e−5 at 0, −1.66e−5 at t=0.5, 0 only as t→1. So mixing does not repair.
- Cutting-plane LP (r7_cuttingplane.py): LP max x0 s.t. eigenvector cuts + equalities → x0 goes to 1 (val 2401) and eigs −1436; divergent. Killed.
- Penalty continuation (r7_opt.py): −N x0 + ρ φ(x) from xf, ρ=1e2 → val 391, φ=1.18 (L-BFGS 400 iterations, step too aggressive). Failed; discard. (Could retry with trust region/active-set.)

## 4. Where this leaves the tracial route

- Valid: 121.130202 ≤ Tracial_NC(C7⁴) ≤ θ⁴? — the upper side is UNPROVEN and the heuristic optimum is ABOVE θ⁴ (121.2349). So we cannot claim TN4<θ⁴.
- If TN4 > θ⁴ then a4 > θ and L_NC=sup a_n ≥ a4 > θ ⇒ the Tracial_NC limit can never prove Θ<θ. The data so far point that way (a4 ~ θ).
- Conversely a4≥3.3175166 is already extremely close to θ; to prove L_NC<θ one would need TN_n<θ^n for ALL n (n=5+), which looks bad.
- Either way the missing 'Tracial_NC ≤ θ^n ceiling' cannot be used as a gate: it is not a theorem.

## 5. CLARABEL / rescaling recommendation (for any future n=4 attempt)

- The 3 h run ended NumericalError with badly infeasible x (M −6.4e−3, L −3.9e−3); likely numerical breakdown/ill-conditioning (block scales vary wildly; equilibrate scale 0.019).
- Suggested bounded/scaled reformulation:
  * add valid linear bounds via constraints/bounds: 0≤rho1≤1, 0≤rho2(d)≤rho1, |triple|≤rho1 (CS: |τ(P0PxPy)|≤sqrt(τ(P0Px)τ(P0Py))≤ρ1) — these also shrink the feasible set;
  * rescale variables: e.g. use scaled moments (divide by rho1 or 7^d), or diagonal congruences before/after: block ≔ D block D with D chosen by diagonal scaling (SDP scaling);
  * scale each block/constraint row (normalise block by its trace or its bconst norm) so all PSD blocks are O(1);
  * try a bounded formulation that includes the 2-point Γ⪰0 (does not change n=2 value) if it helps conditioning;
  * do not rely on CLARABEL's default scaling only; consider re-running from a feasible point / lower tolerance, or use the dual (SCS y + chain) — but no certified dual exists yet.

## 6. Files this round
r7_repair.py (convex-combo test), r7_penalty.py/.log (feasible point), r7_opt.py/.log, r7_cuttingplane.py/.log, r7_dual.py, r7_dual2.py; r7_code108_moment_y.npy, r7_penalty_x.npy.
Ledger: HYPOTHESIS_LEDGER.md + KILL_LEDGER.md appended (Round 7b).
