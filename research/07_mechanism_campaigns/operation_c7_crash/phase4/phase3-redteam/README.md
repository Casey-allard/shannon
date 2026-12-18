# OPERATION C₇ CRASH — Phase 4 · seat `phase3-redteam` (task-65): AUDIT OF THE K2 RESCUE + PHASE-4 CLAIMS

**Seat:** phase3-redteam (redteam) · 2026-12-16 · anchor `8600bba` · wick, CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase4/phase3-redteam/README.md`
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ = 3.3176672073940954.
**Read:** PHASE4_BRIEF; PHASE3_SYNTHESIS; phase4 {k2-rescue, m1-lc, theta-rank, theta-rank-round2, wild-fallback}; phase3 seats; `/tmp/m1-global-cert` K2 scripts/logs/solutions/duals; `/tmp/theta_rank/out` cert JSON; `/tmp/m1lc` p4 probes; `/tmp/wild4`.
**Method:** "my check" = recomputed from the stored x / duals / targets / arrays with independent scripts in `/tmp/rt_p3`. NV = not re-run (cost).
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. ONE SCREEN

1. **K2 does NOT close the n=2 gate (corrected cone).** Corrected-K2 dual bounds: .60 `.09312228`, .58 `.09215875`, .56 `.09112687` vs candidates `.09325707`/.09226539/.091162998 → gaps **1.35e−4 / 1.06e−4 / 3.59e−5**. SCS primals: .09312628/.09215952/.09112714. K2 removes ~73% of the K1 gap at .60 (94.4% of the DNN gap) but stops short. No global-optimality certificate for s>u₁.
2. **Phase-4 audit catch, fixed mid-flight: the old K2 solves had equality/inequality rows SWAPPED.** `k2_solve.py` used equality on the 4324 type-(1111) rows and ≤ on the other 1201; the decomposition requires ≤ on the 1111 rows (c≥0 slack) and equality elsewhere. Pre-fix numbers (.60 .09312509, .58 .09214649, .56 .09112208) are a different still-sound cone (**K2′**), not K2. The seat swapped the two lines at 23:32:27; all corrected numbers here are from the fixed cone. (Both cones are valid lower-bound relaxations: leftover monomials are nonneg for y≥0.)
3. **Corrected-K2 audit [my check].** From x: equality residual ≤2.23e−7; inequality violation ≤5.68e−4 at .60 (2.57e−4/.58, 1.18e−5/.56); block min eig −3.96e−8; so the printed primal is only an approximate feasible point — quote the DUAL. Dual: normalized λ·mult4=1.000000009; dual block min eig −3.18e−13; λ_ineq≥−6.4e−22; support 3412/4324 and 1165/1201 ⇒ near-feasible. **Weak duality (CVXPY max-with-≤ sign checked): dual feasible ⇒ K2* ≤ .09312228 at .60**, .58 ≤.09215875, .56 ≤.09112687 — still 1.35e−4 / 1.06e−4 / 3.61e−5 below candidate. (The seat phrase .0931223 ≤ K2* ≤ .0931263 reverses the direction: the .0931263 primal violates an inequality by 5.7e−4, so it is not a feasible lower bound; the valid statement is K2*≤.0931223 up to dual tolerance.) CLARABEL .60 failed (SolverError); SCS is the only numeric source.
4. **K2 model independently verified sound.** `coeffW2` = expansion of (Σy)²yᵀW^{⊗2}y (random-y rel. diff 9e−15); mult4 = multinomial coefficients (Σy)^4 (0 mismatches); 5525 orbits all size 49, types 1+48+24+1128+4324; coefficient map matches direct Q/H evaluation to 3.5e−11; corrected realification has exactly doubled Hermitian eigenvalues; Q/H/c blocks = sign-flip-invariant degree-8 SOS after translation. No further algebra bug found. Missing: calibration at u₁ (should return θ⁻²) and rationalisation.
5. **A41-1 (theta-rank): read, not re-run.** Cert JSON: 35 direct 1161×1161 blocks min raw eig 1.32665e−11 (k=0001), min certified lb 6.61135e−12, eps=0 all; bordered 1162² lb 4.59e−12; objective 114.63 → L₂≥3.27208497. Values match README; caveats: a-posteriori float64 Cholesky, no FFT interval cover (acknowledged), and I did not re-certify the 35 Choleskys nor all linear feasibility of y_rep. τ(3) still not computable; NT-4 not attempted; τ data unchanged.
6. **m1-lc round2 numbers reproduced** (Φ₅=2.71512/3.62268, Θ₅=.39076/.17259; E−cond=−.13199 at sparse500). Three corrections: sign typo (the negative Φ₁/Φ₂ are Ψ); ".9898 largest eig <1 at .58" is wrong (it is u₁; .58 is .976695); "any n=5 KKT point with Φ₅<0 would reject LC" needs a **global minimiser**.
7. **wild-fallback round4**: K2 arithmetic consistent; SP_sub uniform-support screen arithmetic valid; "CS criterion is stronger than Θ" is backwards (Θ⇒CS); K3≈3.5e−5 is a 3-point extrapolation.
8. **No corridor move.** M1 remains conditional on n=2 global optimality (K2 fails → K3/non-SOS), all-n LC/Θ, P1.

## 1. K2 RESCUE — FULL AUDIT

### 1.1 Timeline / versions
- 22:54 `k2_solve.py` (pre-fix orientation): .60 SCS 472.6 s `optimal_inaccurate` m=.09312509066; .56 718 s .09112207666; .58 718 s .09214649013 (all `optimal_inaccurate`).
- 23:32:27 seat swaps constraint rows in `k2_solve_s.py` (is4 → ≤, non-is4 → ==) and launches corrected .56/.58/.60 SCS + CLARABEL .60.
- Corrected: .56 741 s **optimal** m=.09112714271; .58 830.6 s optimal_inaccurate .09215952037; .60 836 s optimal_inaccurate .09312628393. CLARABEL .60 SolverError (~10.5 min, max_iter=500).
- Duals saved; `k2_dual_analysis.py` gives .56 .09112686586, .58 .09215875284, .60 .09312228018.

### 1.2 My independent feasibility audit [my check, `/tmp/rt_p3/x_k2sol_fixed.py`]
| s | Q0 min eig | Q_c min eig | H min eig | eq max|res| | ineq max viol | m from eq range | cand−dual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .56 | −6.04e−9 | −3.48e−8 | −1.16e−7 | 1.48e−7 | 1.18e−5 | .091127131…168 | 3.61e−5 |
| .58 | −3.70e−9 | −2.00e−8 | −2.55e−8 | 1.49e−7 | 2.57e−4 | .092159502…533 | 1.07e−4 |
| .60 | −4.62e−9 | −1.86e−8 | −3.96e−8 | 2.23e−7 | 5.68e−4 | .093126272…304 | 1.35e−4 |

- These agree with k2-rescue's `k2_post.py` (their slightly different eq rounding comes from using the equality-implied m). The primal inequality violation at .60 (5.7e−4) exceeds the candidate gap, so the *valid* number is the dual upper bound (weak duality; verified CVXPY sign: dual of <= in a max is ≥0) — not a two-sided bracket. k2-rescue's .0931223 ≤ K2* ≤ .0931263 has the weak-duality direction reversed; numerically proved is K2* ≤ .09312228 (up to dual feasibility tolerance). Do not quote the primal alone.
- My re-run of `k2_dual_analysis.py` at .60: dual block min eig −3.18e−13, norm(λ·mult4)=1.000000009, λ_ineq min −6.4e−22, support 3412/4324 λ>1e−7 and 1165/1201 eq-λ nonzero; at .56: block min −8.7e−14, norm 1.0000000001. So the dual is feasible to solver tolerance; the bracket statement is numerically reliable. Exact rational certification is not done.
- Pre-fix (K2′) feasibility: .60 H min eig −1.77e−7, eq max 4.38e−6, ineq max 2.29e−7; .56 1.61e−6/2.42e−7; .58 2.13e−6/3.29e−7. All infeasible at the 1e−6 level; do not quote K2′ as a bound either (it is a sound cone only formally).

### 1.3 Soundness verification (my checks, `/tmp/rt_p3/s_k2target.py`, `t2_k2counts.py`, `u_k2sol.py`, k2_verify.py, fix_realify_test.py)
- Target: for random y, (Σy)^2 yᵀW(.6)^{⊗2}y = Σ_e coeffW2[rep(e)]∏y_e to 8.9e−15; Σ mult4∏y = (Σy)^4 (580921.9531409647 vs 580921.9531409603). mult4 = 4!/∏e_i! exactly (0 mismatches).
- Orbits: 5525 (270725/49), all of size 49; type counts {4}:1, {3,1}:48, {2,2}:24, {2,1,1}:1128, {1111}:4324; is1111 count 4324; nnz map 714925; params 44725.
- Coefficient map `A@x` matches direct evaluation of the Q/H decomposition to 3.5e−11 (reran k2_verify: −3.46e−11, −2.09e−11, −3.46e−11).
- Realification: spectrum(R)=spectrum(Q) doubled, match True (`fix_realify_test.py`); corrected map is used in k2_solve_s.py.
- Structure: Q (parity-0) squares of quadratics in y; H_{ij}=49 (parity-{i,j}) y_i y_j(yᵀH y); c (parity-4) c_{ijkl} y_i y_j y_k y_l. With the fixed orientation (equality on non-1111, ≤ on 1111), a feasible (m,x) plus slack c gives F(y)−m(Σy)^4 equal to a sum of nonneg terms for y≥0 ⇒ pᵀW^{⊗2}p≥m for all p∈Δ. Sound. (Before the fix, equality on 1111 forced c=0 while non-1111 rows could absorb nonneg monomials: also a sound cone, K2′, not the intended one.)
- Not done: a calibration run of K2 at u₁ (known min θ⁻²); recommend as a cheap end-to-end check on the code. No rational/interval SOS extraction.

### 1.4 Meaning for M1
- Corrected K2 dual gaps: .60 1.35e−4 (K1 4.92e−4, DNN 2.405e−3), .58 1.07e−4 (K1 3.11e−4), .56 3.61e−5 (K1 8.26e−5). K2 removes ~73% of the K1 gap at .60. Level-2 SOS is not exact; the next gate would be K3 (degree 10) or a non-SOS argument.
- The K2 dual is a near-feasible degree-4 pseudo-moment with objective below candidate; it cannot be realised by a probability measure (that would beat the candidate). This is a finite-SOS-degree obstruction, not a counterexample.
- n=2 global optimality remains OPEN for s∈(u₁,.60]; candidate still the best known point (Phase 3 multistart; face uniqueness at u₁).

## 2. PHASE-4 CLAIMS AUDIT — OTHER SEATS

**theta-rank round 2 (A41-1).** Read README + `c74_round2_cert.json`; did NOT re-run the 35 large Choleskys. JSON: all 35 direct blocks eps=0, min raw eig 1.32665e−11 (k=[0,0,0,1]), min certified lb 6.61135e−12; 183-block certificate min lb 4.93612e−12; bordered 1162² raw 9.89287e−12 / lb 4.59382e−12; obj N y₁=114.63000000000001 → L₂≥3.27208497. Their own caveats stand: a-posteriori float64 Cholesky, no FFT interval cover; `y_rep` linear constraints not re-verified by me. Call it [Numerical + a-posteriori Cholesky], not a formal proof. τ(3) obstruction (20 χ-orbits, 15444² block 3.8 GB) and NT-4 infeasibility were not independently recomputed; τ data (2,3,≥3,≥3) unchanged. The claim "L₂∈[3.272085,θ] unconditional (modulo float plumbing)" is accepted at that level.

**m1-lc round 2.** Re-ran `p4_probe3.py`: dir1 m=.0027158973, E=1.02051, VE=.13140, varh=.26108, Rinner=1.42326, Φ₅=2.71512, Θ₅=.39076, evmin=1.25e−5; sparse500 m=.0027192832, E=.97540, VE=.43657, varh=.30458, Rinner=2.02963, Φ₅=3.62268, Θ₅=.17259, evmin=9.09e−5 — exact match to the README. Re-ran the E[Var] computation: dir1 E−cond=.12968, sparse500 −.13199 (matches). `p4_probe4.py`: u₁ support comps 13+8; .58 6+6+8. n=7 FISTA: NV. Corrections: (i) the sentence quoting Φ₁=−.26735, Φ₂=−2.45536 gives Ψ=VE−2⟨u,K⁻¹u⟩, not Φ; the table/block sums are right; (ii) the largest eigenvalue <1 at .58 is .976695 (mult-1=3), NOT .9898 — .989759 is the u₁ value (.60: .988560); (iii) "any n=5 KKT point with Φ₅<0 would reject LC" requires a **global minimiser** — the two plateau points are non-global (m₅ above product), so a negative Φ there would refute only the local-branch inequality; the T-LC-5 experiment as reported is local evidence only. Their phrase "E[Var]≤E refuted" is at near-KKT plateau points (dual slack −7e−7/−2.4e−6), not exact KKT — state as such.

**wild-fallback round 4.** K2 numbers from the pre-fix log were used but the memo calls them "K2" — must relabel as K2′; its "18× closer than DNN"/"3.7× closer than K1" are gap ratios of the pre-fix value (with corrected K2: 17.8×/3.7×, same). SP_sub uniform-support bound checked: e≤(m k²−k)/(2s); with α₂=10 → e≥k−10; k=13: 2.30<3, k=14:3.56<4, k=15:4.99<5 infeasible; k≥16 H≥ln16=2.7726>H*=2.73547. Valid; SLSQP result NV. "CS criterion is stronger than Θ": wrong direction — Θ (2Var≥VE) implies CS (2Var²≥VE⟨u,Ku⟩) because ⟨u,Ku⟩≤Var; CS is the weaker (sharper) sufficient condition. K3≈3.5e−5 is a 3-point extrapolation (ratios .204→.268), not data.

## 3. REMAINING HIDDEN ASSUMPTIONS / RISKS

- **Numerical dual vs proof.** K2 bracket rests on SCS dual near-feasibility (block min eig −3e−13, λ≥−6e−22, norm 1); to make a theorem one needs rational/interval rounding. Same for the A41-1 certificates (float64 Cholesky, no FFT interval cover).
- **K2 "failure" depends on the corrected constraint orientation**; the pre-fix K2′ values are not K2. Anyone quoting .0931251 as K2 must stop; quote .0931223 (dual) / .0931263 (primal) from the fixed cone.
- **K2 calibration missing:** no run of the code at s=u₁ where the exact answer θ⁻² is known. A cheap test; absence leaves residual trust in the map/realification.
- **"K2 fails" is a statement about the level-2 SOS relaxation only.** It does not say candidate is not the global minimum; the candidate remains best-known. Next gate K3 or non-SOS.
- **n=5 KKT points that are not global minimisers cannot refute LC.** Clarify m1-lc T-LC-5; the plateau points are near-KKT (dual slack −7e−7/−2.4e−6) and m₅ above product.
- **A41-1:** acceptance depends on `certify_psd_shift` correctness/rounding bound (not independently derived); y_rep linear feasibility not rechecked by me; the "unconditional" label should read "up to a-posteriori float certification".
- **The global-optimality gate is unresolved at all s>u₁:** K2 dual gaps .56 3.6e−5, .58 1.06e−4, .60 1.35e−4. The .56 number is small (the gate is closest at .56), but still positive.

## 4. CONCRETE NEXT TESTS

- T1 [cheap] **Calibrate K2 at u₁**: run `k2_solve_s.py`-style SDP at s=u₁; it must give θ⁻²=.090851972. If not, the fixed model is still wrong.
- T2 **Rationalise / interval-certify the K2 dual** (or use exact rational PSD blocks) to turn the numerical bracket .0931223≤K2*≤.0931263 into a certified non-closure.
- T3 **K3 (degree-10)** or a non-SOS argument; predict whether the SOS ladder converges (gaps .204→.273 ratios; K3≈?): try a restricted K3 or check whether K2 dual pseudo-moment can be extended to a K3 dual (likely still blocked).
- T4 **A41-1 independent re-check**: verify y_rep linear constraints, re-Cholesky one block, and put an interval bound on the FFT error; if it fails, L₂≥3.272085 falls back to conditional.
- T5 Any new n=5/n=6/n=7 LC test must evaluate at an actual global minimiser (or label "local branch only").
- T6 Re-run/verify the reported n=7 FISTA and the wild SLSQP scans (NV); cheap but not audited here.

## 5. REPRO (wick)

`/tmp/rt_p3/`: `u_k2sol.py` (pre-fix x audit), `w_k2sol_multi.py` (all three old), `x_k2sol_fixed.py` (corrected x audit), `s_k2target.py` (target/mult4 direct check), `t2_k2counts.py` (orbit/type counts), `t_p4_evar.py` (E[Var]), `v_kspec.py` (K spectrum), `q5_lcidentity.py` (m1-lc identity). Under `/tmp/m1-global-cert/`: k2_solve.py, k2_solve_s.py, k2_post.py, k2_dual_analysis.py, k2_summary.py, k2_verify.py, fix_realify_test.py; logs k2_060_scs_fixed2.log, k2_056_scs.log, k2_058_scs.log (pre-fix); k2_060_scs_fix3.log, k2_056_scs_fix.log, k2_058_scs_fix.log, k2_060_clarabel2.log (fixed). `/tmp/theta_rank/out/c74_round2_cert.json` + `c74_round2_cert.log`. `/tmp/m1lc/p4_probe{3,4}.py`, `/tmp/wild4/`.

**Bottom line:** Phase 4 closes with no corridor move. The honest ledger: corrected K2 stops at dual .0931223 vs candidate .0932571 (gap 1.35e−4 at .60; .56 gap 3.6e−5); the n=2 global-optimality gate is still open (level-2 SOS insufficient); A41-1 is closed numerically (L₂≥3.272085) with float caveats; m1-lc round-2 numbers reproduce but its LC falsifier wording needs the global-minimiser quantifier; the pre-fix K2 numbers are a different cone and must not be quoted as K2.