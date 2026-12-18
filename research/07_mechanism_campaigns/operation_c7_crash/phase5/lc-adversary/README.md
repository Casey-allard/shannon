# OPERATION C₇ CRASH — Phase 5 · seat `lc-adversary` (task-69): adversarial audit of LC / CS, the corrected .62 branch, n=5 .62 search

**Seat:** lc-adversary · 2026-12-17 · anchor origin/main `4ab9c35` · wick CPU only, no commits.  
**Read:** PHASE5_BRIEF; phase4/m1-lc; phase3/m1-lc; phase3/m1-sp5; phase1/itgap-proof; PHASE3_SYNTHESIS; PHASE4_SYNTHESIS.  
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Scripts ephemeral in wick `/tmp/lcadv/`.

## 0. One screen

1. **[Verified] Phase-4 m1-lc n=5 numbers reproduce.** Fresh dense computation from the stored supports gives product u₁: Φ₅=5.17807391, Θ₅=.512043308; product .60: Φ₅=2.930367427, Θ₅=.507959885; plateau dir1: Φ₅=2.715119855, Θ₅=.390761329, CS=7.09243, evmin=1.2533e−5; plateau sparse500: Φ₅=3.622683196, Θ₅=.172590084, CS=2.40626, evmin=9.093e−5. The n=2 phase-3 table also reproduces (all rows).
2. **[Correction to the phase-4 table] two product-row ⟨u,Ku⟩ entries are wrong.** The table prints .13415 (u₁) and .17127 (.60); direct evaluation gives **.100932942** (u₁) and **.131821979** (.60), consistent with block additivity (n=1 + 2·n=2: .034173+2·.033380=.100933; .034101+2·.048860=.131822). Every other entry of those rows matches (E, VE, Var_p(h), ⟨u,K⁻¹u⟩, Φ₅, Θ₅). Only the plateau rows have VE>0, and their CS margins (7.09, 2.41) reproduce exactly, so no conclusion is affected.
3. **[Correction, independently found by red-team5] “P1 fails at .62” is a stale-grid artefact.** The stored n=1 point `p1_0.620000` (5-support) is a saddle (dense tangent evmin=−1.18e−3). Exhaustive support enumeration (all 127 supports) finds the true n=1 minimiser on **{0,1,3,5}** (4-support): m₁=.3091603053 vs grid .3092401642; this also equals Phase-1's own n=1 formula (1+s)/(4+2s)=.3091603. With corrected m₁: **m₁·m₂=.029098808007052623 = stored m₃ (.02909880800705263)**; Δ₃=.166232=(Δ₁_new+2Δ₂)/3; m₄=m₂². So P1 VALUE equality HOLDS at .62. The n=1 branch changes at s₁=(√5−1)/2=.618034; m₁ is log-concave through it (max slope increase −3.1e−5 on a 2001-pt grid [u₁,1]). **Superseded by E3 (p1-proof/red-team5): P1 is false at .60 and .62 anyway** — the 33-code branch gives m₃(.60)=.0286046395 < block .0286234572 and m₃(.62)=.0289781095 < .0290988080 (strict KKT, W³_S eigmin .031–.046; boundary s_c≈.5956882). The block-branch value equality at .62 is true but moot; “P1 fails at .62” holds for a different (correct) reason.
4. **[Numerical] .62 is LC-valid after the correction.** n=1 new p₁: E=.1460748, VE=−.0213379, varh=.0345673, Φ₁=Θ₁=.0904725. n=2: Φ₂=.7193756, Θ₂=.1690074, CS=17.09. n=3 (product, = stored p₃): Φ₃=.8098481, Θ₃=.2594799, evmin=.008329; n=4: Φ₄=2Φ₂=1.438751. (Stored p₃ has the same sorted values as p₁_new⊗p₂ to 3.5e−12, i.e. an arbitrary state permutation; **correction:** red-team5 enumerated all 16464 natural automorphisms (D7³⋊S3) and none maps p₁⊗p₂ to p₃, so p₃ is NOT an automorphism image — it is non-product, unfolding sv ratio .313. Also moot after E3: the 33-code branch is lower at .62.)
5. **[Numerical] n=5, s=.62 multistart search: no counterexample.** 26 FISTA starts (uniform, product, 12 Dirichlet(1), 4 Dirichlet(.3), 4 sparse-500, 4 perturbed products; 300 iters): best = product m₅=.002738840054160534. 20 non-product endpoints lie +7.00e−5…+8.59e−5 above (value .002808894–.002824724); uniform is +6.17e−4. All 26 have Θ>0 (min .0865); among the 25 VE>0 endpoints CS≥1.853. Dense tangent-Hessian checks on 12 non-product candidates all give **evmin<0** (−6.95e−3…−1.35e−2): they are saddles, not local minima; the product has evmin=+2.96e−4. No non-product local minimum was found at n=5,.62; no Φ/Θ/CS violation.
6. **[Gap]** n=6,7,8 searches at .62 and new random-graph scans were not run (lead called time). For n=7 the product branch has VE₇<0 by additivity (u₁ −.00614, .60 −.00386) so LC is trivial there. No running jobs left.
7. **[Late, accepted — E3] P1 is [Refuted] at .60 via p1-proof's 33-code branch.** n=3, .60: 66-support strict KKT point (W³_S eigmin .0460, off-slack 5.71e−5) with m₃=.0286046395 < m₁m₂=.0286234572 (gain 6.57e−4); at .62 .0289781095 < .0290988080 (eigmin .0312). Boundary s_c≈.5956882. Red-team5 terms at the .60 code point: Φ₃=3.1798, Θ₃=.0972, CS=2.67 ⇒ **LC survives there**; observed Δ₃(.60)=.13209 (not .2312). P1 is refuted conditionally on m₂*(.60)≥.093196 (K2 dual .09312228 leaves a 7.4e−5 window). Supersedes any “.62 P1 value holds” reading.

## 1. Independent verification of the phase-4 m1-lc table (n=5, dense rebuild from supports)

Fresh code: load `sp5_locmin_*_S.npy` (+ product supports from grid/npz), build W_xy=s^{d_H} on the support (0 if not adjacent), p normalised, compute q=pW/m, E=p·h with h=(W∘a)p/m, Var=E_q[a²], u=h−E, varh=p·u², uKu=(pu)ᵀW(pu)/m, uKinv from `D^{1/2}WD^{1/2}/m` restricted to (D^{1/2}1)^⊥ (null-space + eigh), Φ=2uKinv−VE, Θ=2varh−VE, CS=2varh²/(VE·uKu).

| point | s | m₅ | E | VE | Var_p(h) | ⟨u,Ku⟩ | ⟨u,K⁻¹u⟩ | Φ₅ | Θ₅ | CS | evmin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| product p₅ | u₁ | .0024879171 | 1.0102496 | −.0223636 | .2448399 | .1009329* | 2.5778552 | 5.1780739 | .5120433 | — | 5.33e−6 |
| product p₅ | .60 | .0026693398 | .8295760 | −.0202039 | .2438780 | .1318220* | 1.4550817 | 2.9303674 | .5079599 | — | 7e−8 |
| plateau dir1 | .60 | .0027158973 | 1.0205149 | .1314031 | .2610822 | .1462796 | 1.4232615 | 2.7151199 | .3907613 | 7.0924 | 1.2533e−5 |
| plateau sparse500 | .60 | .0027192832 | .9753970 | .4365707 | .3045804 | .1766186 | 2.0296270 | 3.6226832 | .1725901 | 2.4063 | 9.093e−5 |

*Rows marked * are the two phase-4 misprints: table says .13415 (u₁) and .17127 (.60). They are the only mismatches found. My values satisfy ⟨u,Ku⟩≤Var_p(h) and block additivity exactly, and reproduce the printed Θ, Φ, uKinv. (Possible slip in the phase-4 table, not used anywhere: no CS number is quoted for VE<0 rows.)

n=2 phase-3 table reproduced at s=.554958/.56/.58/.60 (E,VE,varh,uKu,uKinv,Φ,Θ,CS), e.g. .60: E=.299809, VE=.0163385, varh=.0936716, uKu=.0488603, uKinv=.664502, Φ=1.31266, Θ=.171005, CS=21.98, evmin=.0025. n=1 at u₁ reproduces E=.234113, VE=−.054809, varh=.053137, uKinv=.106275 (grid p1_0.554958 carries a 3e−17 ghost entry, k=6, which gives a spurious zero K eigenvalue; the 5-support q1_p1 is the clean object). u₁ product = additivity (E₁+2E₂ etc.) verified.

## 2. The .62 correction in detail (also found independently by red-team5)

- `phase1/itgap-proof/minimizers_grid.npz` p1_0.620000: support {1,2,3,4,6}, m=.3092401642, H=1.503815, Δ₁=.330178. Gradient at this p is KKT (slack 0) but the restricted tangent Hessian has **evmin −.00118** ⇒ a saddle, not the n=1 minimum.
- Exhaustive n=1 enumeration (127 supports; solve W_S x=1, x>0, slack≥0, ev≥0): best = 4-support {0,1,3,5}: m=.3091603053, p=(.19084,.19084,0,.30916,0,.30916,0), H=1.358027, Δ₁=.184132; the phase-1 analytic formula m₁=(1+s)/(4+2s) for s>s₁ also gives .3091603053 (its own `_logconcavity_check.py` used this formula — the .62 table row used the stale grid point instead).
- With m₁=.3091603053: m₁m₂(.62)=.029098808007052623; stored p3 value .02909880800705263 (difference 7e−18); Δ₃=.166232=(.184132+2·.157282)/3; m₄(.62)=.008858964126=m₂²; so the “n=3 breaks product (Δ₃=.1662 < product .2149)” comparison used the old Δ₁: (old Δ₁+2Δ₂)/3=.214914.
- The stored p3(.62) is not a coordinate tensor product: marginals differ (H marg 1.5005/1.9261/1.9261), axis-0 flattening rank 2, unfolding sv ratio .313. Its sorted values equal those of p₁_new⊗p₂ to 3.5e−12 (same 64-support size, 8 top values .0290988), i.e. an arbitrary state permutation of the product vector. **Correction (red-team5):** all 16464 natural automorphisms (D7³⋊S3) were enumerated; none maps p₁⊗p₂ to p₃, so “automorphism image” is unsupported and p₃ is a non-product minimiser of equal value. It has the same Φ₃, Θ₃ as the product. Moot after E3 (33-code branch lower at .62).
- Branch structure: n=1 changes from 5-support to {0,1,3,5} at s₁=(√5−1)/2=.618034. Corrected .62 terms: n=1 Φ₁=.0904725, Θ₁=.0904725 (VE<0); n=2 Φ₂=.7193756, Θ₂=.1690074; n=3 Φ₃=.8098481, Θ₃=.2594799. All LC quantities positive at .62.
- Consequence for the record: the stated reason “P1 fails at .62” is invalid. **But after E3 the conclusion is right for a different reason: the 33-code branch beats the block at .60 and .62 (s_c≈.5956882), so P1 is false on the recorded [u₁,.60] window anyway; “LC may extend past .60” is withdrawn (E3).**

## 3. n=5 adversarial search at s=.62 (full-state FISTA)

Implementation: W_s^{⊗n} applied by sequential 7-point axis rolls, exact simplex projection (sort), FISTA step 1/(2λmax(W)^n). 26 starts × 300 iters (24 s wall): uniform; product p₁_new⊗p₂⊗p₂; 12 Dirichlet(1); 4 Dirichlet(.3); 4 uniform on random 500-subsets; 4 product×(1+.1N); record best value along iterates.

- best = **product** .002738840054160534 (=m₁m₂²). Nothing lower. 20 non-product endpoints lie in .002808894… .002824724, i.e. +7.00e−5…+8.59e−5; uniform gives .00335544 (+6.17e−4). (Product-basin starts reproduce product to 1e−11.)
- Θ on all 26 endpoints >0: Θ₅=.42849 at the product; the min over all endpoints is **.08652** (endpoint i=18); next .16087, .19757, .20820, .21252. CS=2varh²/(VE·uKu) ≥ **1.853** (i=18); then 2.12, 2.25, 2.55, 2.57. All VE>0 except the uniform.
- Dense tangent-Hessian classification (support p>1e−12, threshold-normalised, evmin of Qᵀ(D^{1/2}WD^{1/2}/m)Q): product +2.96e−4; 12 tested non-product candidates all **negative**: i=3 −6.97e−3, 10 −1.26e−2, 11 −1.35e−2, 12 −6.95e−3, 13 −7.10e−3, 15 −1.32e−2, 16 −8.30e−3, 17 −8.25e−3, 18 −1.38e−2, 19 −1.11e−2, 20 −9.34e−3, 21 −8.22e−3. So FISTA stopped at saddles; no non-product local minimum was found in this batch (12 of the 20 inspected; rest not classified).
- Verdict: no LC, Θ or CS counterexample at n=5, s=.62; no new non-product local minimum. Caveat: FISTA is a heuristic, no lower-bound certificate.

## 4. CS criterion stress (2Var_p(h)² ≥ (Var−E)⟨u,Ku⟩)

- Hierarchy (K|_T∈(0,1] at a local min): Θ=2varh−VE≥0 ⇒ CS ⇒ Φ (CS⇒Φ by Cauchy–Schwarz ⟨u,K⁻¹u⟩≥varh²/⟨u,Ku⟩). CS is the sharpest single sufficient inequality on record.
- Margins 2varh²/(VE·uKu): n=2 phases 22–38×; n=5 plateaus 7.09× (dir1), 2.41× (sparse500); n=5 .62: ≥1.853 among all FISTA endpoints (the product 48.0); n=3 .60 at the 33-code KKT point: CS=2.67 (red-team5; Φ₃=3.1798, Θ₃=.0972). No violation found; smallest verified local-minimum margin remains 2.41 (sparse500, near-KKT).
- The .62 candidates reaching CS=1.85 are saddles (negative evmin), so they do not count as CS tests on KKT points; they do show the margin shrinks when one moves away from the minimiser.
- CS/Θ are NOT universal over p: phase 3 reported 2Var_p(h)≥VE failing for random n=2 p (Dirichlet 1/2000, sparse 401/2000). We did not add a proof or a KKT counterexample; CS remains [Conjecture].

## 5. Is LC C₇-specific? (record synthesis)

- General-graph evidence on record: all 63 labelled 4-vertex graphs log-concave on [0,1] (phase1 `_logconc_allgraphs.py`, 0 bad); all 34 5-vertex classes at n=2; 11 4-vertex classes at n=3; 30 random 6-vertex graphs at n=2 (phase3/m1-lc; zero violations); 1024 5-vertex at n=1 (phase2). m itself can be non-concave (K₃⊔K₁, n=2), but log-concavity passed everywhere tested.
- The only all-graph proof is n=1 (min of affine functions). So current evidence says LC is **not** C₇-specific; no general-graph counterexample exists in the record. What is C₇-specific is only the quantitative route (P1, IT-GAP ladder), not LC. (No new graph scan was run this round.)

## 6. Honest negatives / open

- P1 is now [Refuted] at .60 (E3). No proof of LC, Θ≥0 or CS; no LC counterexample either.
- n=6,7,8 at .62 not searched; n=6,7,8 at .60 remain as in phase 4 (FISTA no value below product).
- Full Hessian classification of all 26 n=5 .62 endpoints incomplete (12 negatives reported).
- After E3 the “P1/LC extend to [.60,.65]” question is moot (P1 is false at .60). LC along the 33-code branch is only spot-checked: .60 gives Φ₃=3.1798, Θ₃=.0972, CS=2.67 (red-team5), slopes fall .60→.70 (p1-proof).
- No new random-graph tests; phase1/2/3 record cited only.

## 7. Repro (wick, ephemeral `/tmp/lcadv/`)

`core.py` (W dense + full-state operators, terms_full, CG for Φ, FISTA); `verify1.py` (n=2 table), `verify2.py` (n=5 table), `v6.py` (n=1 exhaustive + .62 product), `v7.py`/`v11.py` (.62 corrected terms), `srch5_62.py`→`srch5_62.npz` (n=5 .62 26-start FISTA), `e5.py` (Θ/CS), `e7.py`/`e11.py` (dense Hessian), `e10.py` (aborted deflated-Lanczos classification — no result).
Run: `CUDA_VISIBLE_DEVICES= PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B -W error /tmp/lcadv/verify2.py`.

**Bottom line for the lead:** (i) phase-4 n=5 m1-lc numbers verified except two misprinted product-row ⟨u,Ku⟩; (ii) the .62 “P1 failure” is a stale-n=1 artefact (independently red-team5); with the corrected 4-support n=1 minimiser, m₃=m₁m₂, P1 holds at .62, and all LC quantities are positive; (iii) a 26-start n=5 search at .62 finds no counterexample — 20 non-product FISTA endpoints all have Θ>0, CS≥1.85, and the 12 tested are saddles. No n=6–8 .62 search, no proof, no running jobs.