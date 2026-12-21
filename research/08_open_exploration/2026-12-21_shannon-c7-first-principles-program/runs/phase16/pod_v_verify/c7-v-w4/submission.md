# c7-v-w4 — Phase-16 audit: R_rep Jensen collapse, E[Z] identity failure, R_phi/R2 optimization, carried Q_H²

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-119`
**Window:** 2026-12-21 17:40–17:45 EST. Write scope: `runs/phase16/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 8 candidates (`E16-01..E16-03`, `S16-01..S16-04`, `ALL16-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited phase-16 material; no new Q_H² code claims.** `R_rep` Jensen collapse is valid and positive at all tested points but **unproved uniformly**; the proposed closed-form identity for `E[Z]` is **false in general** (p2 counterexample). Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`. `α(C7⁴)=108` never used as upper. Pods: Pod E, Pod S, Pod V only (no Pod A/L).

### R_rep / E[Z] — Pod E
- **E16-01 VALID definitions/Jensen/ordering:** `Z=∏_i C_i` random over `(x,Y_<i)` under q; `C_i=Σq_i²` sequential conditional collisions; `R_rep:=−lnE_q[Z]−nΛln(1/s)`. Jensen: `R_rep≤R2=ΣE[−lnC_i]−target`; hierarchy `R_rep≤R2≤Rphi≤H−L`. Uniform `R_rep≥c n>0` ⇒ R2≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; no unconditional claim. My independent actual-EZ enumeration (p1,p2,H u1,H s=.6,uniform n1–3) matches pilot: `Rrep` p1 `.2049999034`, p2 `.2535581619`, H u1 `.0812512111`, H s=.6 `.1666210574`, uniform n1/2/3 `.7035994108/1.4071988216/2.1107982324`; all `Rrep≤R2`; all positive.
- **E16-02 proposed identity REFUTED:** `E_q[Z]=m^{-2}Σ_{x,y}p_xp_y²W_xy²` is false. Candidate equals `E_q[Σ_y K_x(y)²]` (full-row collision `E_q[∏_i q_i(Y_i)]`), not product of sequential collisions `∏_i Σq_i²`. At **p2 n2**: actual `E Z=.6174995000400595`, candidate `.6129735245949444`, diff `.004525975445115` (actual>candidate). Identity holds special cases n=1, p1 powers, H u1/Hdef (C2=C3=1,C1 const), uniform stationary (C_i const), H×H. w2 fails **43/51**, w4 fails **11/22**; all observed failures actual>candidate ⇒ `−ln(candidate)−target` overestimates Rrep, not valid substitute/lower bound. w3 covariance expression: `E Z=C1 E[c2(X1)]` vs full-row `E[q1(X1)c2(X1)]`; difference `−Cov_{q1}(c2,q1)`. Use actual sequential enumeration/DP.
- **E16-03 actual Rrep positive tests (unproved uniformly; no counterexample):** w2 51, w4 22, w1 29+w5/pilot all positive; **min `.0812512111` at H n3 u1** (EZ `.5878471828`, R2 `.08125121`, Jensen gap0, `c=.02708374`); next H×H `.16250242`, Hdef s=.6 `.16662106`, n2 S20 `.20374654`, p1 `.20499990`, p2 `.25355816`, S62 `.23303594`, S65 `.25151389`, p* `.22822529`; uniform n1/2/3 `.70359941/1.40719882/2.11079823`. Min per n: n1 p1 `.20499990`; n2 S20 `.20374654`; n3 H `.08125121`. Tensor scaling exact: `Z_{p⊗r}=Z_pZ_r` independent ⇒ EZ multiplicative, Rrep/R2/Rphi/Jensen gap additive; H×H `.16250242=2H`, H³ `.24375363`, H⁴ `.32500484`, p1⁴ `.81999961`, p2² `.50711632`, p1²⊗p2 `.66355797` etc; Jensen gap zero constant Z, max `.23585` p1⁴. **No Rrep≤0; no uniform proof; a negative Rrep would kill only this Jensen relaxation, not TRMI itself.** Root honest.

### R_phi/R2 optimization on u1 face — Pod S
- **S16-01 VALID FINITE OPTIMIZATION EVIDENCE:** H n3 u1 remains sampled minimum `Rphi=.15249066295`, `R2=.08125121109`. w1 25 random P3 LP vertices Rphi `.77717–.88824`, R2 `.60421–.72606`; mixtures min Rphi `.316116`; SLSQP from H_eps converges to H `Rphi .15249066296/R2 .08125121109`. w3 12 random vertices Rphi `.811632–.914588`; 60 mixtures min Rphi `.88695961`; H→12 random vertices lines all above H initial slopes `dRphi/dt≥8.88687`, `dR2/dt≥1.99741`; coset translates return to equal H with positive barrier. n2 random vertices best Rphi `.479511`, R2 `.367963 >H`; w2 120 P2 samples best Rphi `.47951`; 80 P3 random vertices min `.79845`; 134 P3 mixtures min `.43222`; all 8 hyperplane directions equal H; mixtures of 8 hyperplanes min `1.17779`; products additive H×H `.304981/.162502` best product; sparse6 evaluator validated HxH to1e-13; **n6 nonproduct mixtures NOT evaluated**. No `Rphi≤0` or point below H found; H local min along sampled directions; **not global proof, not exhaustive**.
- **S16-02 VALID derivative/Hessian interpretation:** H is boundary vertex of P3 (support49; tangent cone `z∈ker W^3, z_x≥0` outside H); levels2,3 have `C_i=1`; `φ(C)` not C² at C=1 (derivative diverges), so ordinary Hessian at H does not exist; finite-diff Hessian at H meaningless. w4 Hessian at **interior mixture** `pδ=.99H+.01uniform` (`Rphi=.211105846>H`, `R2=.106893914>H`): Rphi all218 eigenvalues negative (min `−54638.9`, max `−3261.3`), R2 217 negative one positive `+98.61`; reflects strong nonconvexity/singular boundary curvature near C_i→1; **not counterexample, not Hessian at H, no convexity proof**. Along feasible uniform ray Rphi/R2 increase (t=.001 `.160325/.083812`; t=.01 `.211106/.106894`; t=1 `2.219799/2.110798`), slopes ~9.808/2.561; coset barrier positive. w5 local perturbations increase quantities; no negative descent found; zero-mode invalid perturbation flagged. Root honest.

### Q_H² / docs
- **S16-03 PRIOR/NO UPDATE:** no new Q_H² code or theta-tightness claim in phase16 audited outputs. Phase14/15 carried: G=(1,1,2,3) α15 exact, product225 verified best, lift11025, no code≥226, `α(G²)∈[225,299]` open, θ′ no improvement over299, no theta-tightness. `α(C7⁴)=108` never upper. No new Q_H² claim to audit.
- **S16-04 VALID DOC AUDIT:** Pod E `PHASE16_RESULTS.md/json` present17:42:51 honest (identity false at p2, actual Rrep positive tested min H, no uniform proof/no counterexample, Jensen/order/additivity, conditional only; no overclaim). Pod S root `PHASE16_RESULTS` absent at cutoff17:43:54; worker w1–w5 outputs/READMEs present; w5 independent audit PASS H/p1/p2/uniform/HxH and local perturbations; w2/w3 finite/non-exhaustive/n6 nonproduct not evaluated labeled; w4 boundary-Hessian interpretation correct. No material overclaim; Pod S root pending; values consistent.

### Verdict table
| id | object | verdict |
|---|---|---|
| E16-01 | R_rep definition/Jensen/ordering | **VALID**; independent pilot matches; uniform proof open; conditional only |
| E16-02 | E[Z] closed-form identity | **REFUTED in general**; p2 diff `.004525975`; candidate=full-row collision; actual>candidate failures |
| E16-03 | actual Rrep positivity tests/scaling | **VALID FINITE POSITIVE**, min `.08125121` H; exact product additivity; **UNPROVED uniform**; no counterexample |
| S16-01 | Rphi/R2 u1-face optimization | **VALID FINITE EVIDENCE**, H sampled min; no Rphi≤0/lower point; not global proof; n6 nonproduct untested |
| S16-02 | boundary/Hessian analysis | **VALID INTERPRETATION**: H non-C² boundary; interior-mixture Hessian negative not counterexample/no convexity proof |
| S16-03 | Q_H² updates | **PRIOR/NO UPDATE**: carried product225/α∈[225,299] open; no new claim |
| S16-04 | Pod E/S root/docs | **VALID DOC AUDIT**: Pod E root honest; Pod S root absent cutoff; worker docs honest finite/no proof; w5 PASS; no material overclaim |
| ALL16-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); R_rep identity REFUTED; actual Rrep positive tests unproved; no Θ bound** |

## 1. Independent receipt (`outputs/audit_rrep.out`)
Actual EZ by full x,y-path enumeration and C_i(prefix): p2 actual `.6174995000400595` vs candidate `.6129735245949444`, diff `.004525975445115`; p1/H/uniform identity holds ≤6e-15; `Rrep≤R2` all; Rrep values p1 `.2049999034`, p2 `.2535581619`, H `.0812512111`, H s=.6 `.1666210574`, uniform n1/2/3 `.7035994108/1.4071988216/2.1107982324`; min `.0812512111`; no negative.

## 2. Audit conclusions
1. **R_rep Jensen bound valid but weaker (smaller) than R2; actual Rrep positive all tests min H `.08125121`, unproved uniformly.** Closed-form E[Z] identity false at p2/full-row collision; only sequential actual EZ valid.
2. **Pod S finite optimization supports H as sampled minimum** of Rphi/R2 on P3, no negative/lower point; not global proof; n6 nonproduct mixtures untested; Hessian at interior mixture negative huge is nonconvexity evidence, not counterexample or Hessian at H.
3. **No new Q_H² code/theta-tightness; carried status open.** No Pod A/L; Pod E/S/V only; Pod S root absent cutoff; worker docs honest; no material overclaim.
4. **No complete Θ proof; no unconditional Θ; α(C7⁴)=108 never upper; corridor/H3 unchanged.**

## 3. Coverage
Polled phase16 dirs 17:40–17:45 EST. Pod E root/brief/w1–w5; Pod S lead/workers w1–w5; no Pod A/L. Anything later not audited.
