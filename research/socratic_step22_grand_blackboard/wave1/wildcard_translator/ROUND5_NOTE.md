# Step 22 — ROUND 5 NOTE: seat `wildcard_translator`

**Date:** 2026-12-16 ~19:00 ET · **Round:** 5 · Read: `ROUND4_SYNTHESIS.md`, `rep_tracial_quantum/ROUND5_TRAcial.md`, `ROUND4_STATUS.md`, `coding_hierarchy/ROUND4_FOLLOWUP.md`, `spectral_architect/ROUND4_FOLLOWUP.md`, updated ledgers/blackboard.
**New files:** `13_c_over_lpmax_search.py`, `14_round5_verify.py`, `results/08_round5_summary.json`. No commits; no other seat dir written; no new jobs.
**Jobs checked (not mine):** CLARABEL n=4 PID 1034847 and tight-SCS PID 1343045 both alive at 18:49; no n=4 result files yet (`r3_n4_result.json`, `r5_scs_tight_result.json` absent). Left running.

## 0. Bottom line (verifications + attacks)

1. **rep_tracial SCS-infeasibility claim: CONFIRMED by rerun.** Re-ran their `r5_verify_scs_x.py`: x (=`r4_scs_n4_x.npy`) has objective 7⁴x₀=121.52453243; eq residual 6.558e−8; min rho2 −2.481e−5; **22/38 blocks have min eig <−1e−8**; global min eig **−3.28449e−4** at block 19 (L, λ=1, m=36); next L λ4 m20 −1.597e−4, M λ4 m19 −9.04e−5. So the SCS point is infeasible and **121.5245 is NOT a valid bound**; the SCS tolerance artifact diagnosis is right. No n=4 value in hand yet.
2. **θ-ceiling d=2 DNN certificate: independently re-verified (arrays).** With `r4_lp_vertices.npy` (reconstructed a via free=[0,1,2,3,4,6,7], i0=9) and `r4_dnn_verified.json`: λ support = 4 LP-optimal vertices {126:.24775, 129:.19708, 134:.33208, 137:.22308} (Σλ=1); M=Σλ(G diag(a)Gᵀ−θ²D⁻¹)=P+N with max|P+N−M|=2.66e−7, P eigmin −2.43e−9, N min entry +1.23e−9; min qᵀMq over 20k Dirichlet = 0.0578. **Certificate stands at solver precision.**
3. **q≥0 is essential — checked: M has eigmin −3.5445** (so the N≥0 part is doing real work; no PSD-only proof exists, consistent with the signed-q QCQP value 1.41421). Also re-verified `c(q)≥LPmax(q)` (the remaining unproved link for the RAW θ-ceiling): 3000 Dirichlet samples min ratio 1.9707; NM from random starts min **1.383744** at q=½e5+½e9 (c=1.692021, LPmax=1.222785) — **no violation found** (matches R4 1.38374). So the raw scalar θ-ceiling at d=2 still rests on this numerical inequality; the LP-sharpened part (B_sharp≥θ²) is DNN-certified.
4. **Affineness falsifier vs lower-bound tracks: nothing is close.** Affine ⇒ Θ≈3.278704. To cross it with a finite code needs e.g. α₅≥**379** (have 367; +3.3%), α₆≥**1243** (have 1109), α₇≥**4074** (3686), α₁₀≥**143,557** (134,753; +6.5%), α₂₀≥**20,608,389,749** (+13.3%); α₄ would need ≥116 but Lean has α₄≤114. Current best rates are all ≈3.2588; **no live lower-bound track is within reach** (there is no active lower-bound track at all — the only active corridor lever is tracial n=4, an upper-bound family).
   - **Near-coincidence worth recording:** the tracial n=3 root is 3.278639, only **6.5e−5 below** the affine-predicted Θ=3.278704. Since Θ ≤ L_NC, a tracial limit below 3.278704 would kill the affine prediction (it would give Θ<3.2787). Currently L_NC≥3.278639, so the two are consistent but the margin is razor thin: **any proof that L_NC<3.2787 (or a better lower bound Θ_lo>3.2787) is an immediate affineness test.**
5. **No ready fusion of mixed-LM × LP-sharpened θ-ceiling was found.** The two objects live on different relaxations (nonconvex simplex QP vs Delsarte LP vertex polytope); the one concrete cross-question is in §2.

## 1. Details of the checks

**SCS x verification (rerun of `rep_tracial_quantum/r5_verify_scs_x.py`, 52 s).** x shape 3192; val 121.52453243006771; eq residual max 6.55806e−8; min rho2 −2.48130e−5; block min eig −3.28455e−4 at (19,'L',1,36); 22 negative blocks (list matches: e.g. block 0 M λ1 m31 −9.08e−5, block 22 L λ4 m20 −1.60e−4). This confirms their §1 table and the conclusion: SCS eps=1e−4 point is infeasible at 1e−4 level → invalid bound. (No action on the CLARABEL/tight-SCS jobs.)

**θ-ceiling d=2 DNN check.** Already-verified numbers above; my re-verification script `14_round5_verify.py` reconstructs the 138 vertices' full a (free=[0,1,2,3,4,6,7], a_i0=1, edges=0), checks the 4 supports all have Σa=θ²=11.006915699, the DNN identity and PSD/nonneg residuals. Signed-q check: eigmin(M)=−3.5445 <0, so (∗) is NOT a PSD fact: the copositive N≥0 part + q≥0 is what makes it true (consistent with R4's QCQP min 1.41421 over signed q).

**Raw θ-ceiling gap `c(q)≥LPmax(q)` (`13_c_over_lpmax_search.py`).** c(q)=(1−s)/(λ(q)−s), λ(q)=min_ν (Pᵀq)_ν/q_ν (support only), s=0.3887395330, P the E=triv scalar transfer; LPmax(q) from the d=2 Delsarte LP. 3000 Dirichlet(0.5) q: min c/LPmax=1.9707; 30 NM local optimisations on logits: min 1.383744 at q=½e5+½e9. **No q with c<LPmax found** ⇒ no counterexample to the raw scalar θ-ceiling; the only unproved remaining link is the analytic inequality c(q)≥LPmax(q).

## 2. Cross-question / possible fusion (not run)

**Fusion candidate Q:** *can the copositive/DNN template that certified (∗) also prove `c(q)≥LPmax(q)` and thereby close the raw scalar θ-ceiling at d=2?* Both are statements on the same q-simplex involving LP quantities. `LPmax(q)=max_a qᵀG diag(a)Gᵀq` (convex quadratic in q), `c(q)` rational in the Rayleigh quotient λ(q); the needed inequality c(q)≥LPmax(q) could in principle be written as a polynomial inequality on q≥0 with a DNN/SOS certificate. If instead a q with c<LPmax exists, the raw θ-ceiling fails (B(q)<B_sharp(q) possible) and only the LP-sharpened version survives. **Cheapest test:** SQRT/SOS or interval minimization of c(q)−LPmax(q) on the 10-simplex (my random+NM search found no violation).

**Affineness falsifier cross-track test.** Values recorded in §0.4: thresholds α_d=ceil(3.278704^d) are 4,11,36,116,379,1243,4074,13355,143557,20608389749 for d=1,2,3,4,5,6,7,8,10,20. Any lower-bound track would have to beat these; none is near. The tracial n=3 root 3.278639 (6.5e−5 below) is the closest datum on the board: if the tracial limit L_NC<3.278704 then Θ≤L_NC<3.2787 and the affine prediction is falsified. (Conversely, a lower bound Θ_lo>3.2787 also falsifies it.)

## 3. Disposition / next

- Remaining live tasks unchanged: read n=4 (CLARABEL/tight-SCS when they finish — both running); affineness (falsifier Θ≈3.2787); θ-ceiling (only c≥LPmax and d≥3 remain); char-7 (0.034% cut); α(U_lowe_K6).
- My Round-5 contribution: independent confirmation of the SCS-infeasibility (so 121.5245 must not be quoted), independent re-verification of the d=2 DNN certificate, q≥0-essentiality check, no counterexample to c≥LPmax, and the affine-threshold table linking the falsifier to all current lower-bound records.
- No new out-of-field mechanism this round. No writes outside seat dir; no commits.
