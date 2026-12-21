# c7-v-w4 — Phase-9 independent audit: Pod S u1-face collision/entropy floors, nonlinear Fourier support, SOS/polynomial methods

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-95`
**Window:** 2026-12-21 16:00–16:07 EST. Write scope: `runs/phase9/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 11 candidates (`S9-01..S9-10`, `ALL9-01`).

## 0. FINAL ANSWER

**No complete proof for n≥2 exists in the audited Pod S phase-9 material; no certified counterexample to the u1-face collision/entropy floor was found.** Corridor unchanged: `3.2588407547461085 < Θ(C7) ≤ 3.3176672073940954`. No unconditional Θ(C7) bound; no finite-only Θ claim.

### New exact results this phase (independently verified)
- **n=1 collision bound PROVED analytically (S9-01, VALID):** for `p∈P_1`, only Fourier modes `0,±3` survive, so `p_x=(1/7)(1+2ρcos(2π·3x/7−φ))`. Among 7 equally spaced angles one is within `π/7` of `π`, so positivity gives `ρ≤1/(2cos(π/7))=u1`. Hence
  **`∥p∥²=(1+2ρ²)/7 ≤ (1+2u1²)/7=0.2308510081056869 < 7^{−2/3}=0.27327588325319846`**, strict margin `.04242487514751156`; attained by p1 vertex (`ρ=u1,φ=0`, support5) with `H=1.5276377847952867 > 1.297273432703542`. I independently reconstructed p1, verified Fourier zeros, sum/min, formula, 3600-angle scan; exact.
- **Exact obstruction to naive degree-2 PSD-multiplier/SOS (S9-02, VALID):** on affine face `Ap=b`, `M=−I+AᵀHA` cannot be PSD because `ker(A)` has dimension `7^n−5^n=2,24,218` (n=1,2,3) and for nonzero `v∈ker A`, `vᵀMv=−∥v∥²<0`. Equivalent copositive problem: `p=7^{-n}1+z`, `z∈V`, `z_x≥−7^{-n}`, target `∥z∥²≤7^{−2n/3}−7^{−n}`. Proof must use `p≥0` genuinely (copositive multipliers), higher-degree SOS, or entropy/nonlinear structure. SCS infeasible n1,2; structural, not tolerance. Face dims independently verified: n2 rank24/kernel25/affine24; n3 rank124/kernel219/affine218.

### Open/negative results
- **S9-03 general floor OPEN:** no proof/no certified counterexample for `∥p∥²≤7^{−2n/3}` or `H≥(2/3)nln7` for all `P_n`, n≥2. n=3 hyperplane `p_H` (support49, vertex rank49) attains **exact equality** `∥p_H∥²=1/49=7^{−2}`, `H=ln49=2ln7`; coset mixtures have collision `Σλ_i²/49≤1/49`, `H≥ln49`; products n4 pass target `7^{−8/3}=.00557705884`; n2 sampled max collision `.0631731563<.0746797084`, minH `2.846534>2.594547`; n3 random max collision `.01415–.01562<1/49`, minH `4.34–4.48>ln49`; n4 structured pass.
- **S9-04 n=2 global certification insufficient:** target `.0746797084`; level-1 moment SDP SCS `.0908520328`; PD autocorrelation LP HiGHS `.09085197228`; pair-majorization top1/top2 bound `.0907952843`; all ≈.0908 > target. Qhull halfspace intersection (24D/49 facets) did not complete; no vertex list; no certified global max/min; no counterexample.
- **S9-05 finite counterexample search negative:** sparse random supports n2 sizes15–25 (300 trials) and n3 sizes21–125 (80 trials) found no feasible nonnegative point (`feasible_nonneg=0`; n2 size25 residual 1.2e-15 but nonneg0; n3 size125 residual 5e-15; not exhaustive). n3 collision ascent 13 starts endpoints collision `.01432–.01562`, H `4.3485–4.4138`, all pass; lead n3 60 sparse LP vertices minH `4.452426`, max collision `.014151`, residuals ~1e-14; w5 independent 250 n2 vertices max collision `.0613628<target`, minH `2.912135>floor`; 100 coset mixtures max collision `.011823<1/49`, minH `4.80495>ln49`. Samples finite, not proof.
- **S9-06 logic distinction:** collision/Rényi-2 bound is **stronger than needed** for TRMI(1/16). At n3 collision/H2 floor `ln49=3.891820`, but sufficient `H≥(17/16)L_n=(17/16)·3lnθ=3.822647`; a point with `H∈(3.822647,3.891820)` would refute the stronger collision/entropy conjecture but still satisfy the TRMI(1/16) entropy route; only `H<3.822647` threatens TRMI via that route. None found. Collision violation alone does not refute H floor.
- **S9-07 structure/constants:** P_n Fourier zeros on `B^n\{0}`, `B={0,±1,±2}`; constraint rank `5^n−1`, kernel `7^n−5^n+1`, affine `7^n−5^n`; vertices support≤`5^n` with independent box characters and positive solution; entropy concave ⇒ min at vertex; n4 target corrected `7^{−8/3}=.00557705884` (not .00491), floor `5.1890937308`; `p_x≤θ^{−n}⇒H≥nlnθ` weaker.
- **S9-08 s>u1/H3/closure:** s>u1 not attempted phase9 beyond conditional reduction; phase-8 status carries (known candidates pass `H≥(17/16)L_n`, outside crystals fail, p_H non-global for s>.6, no certified-global counterexample, global entropy/TRMI open). H3 unchanged: universal C open, no upper C; phase-6 rigorous lower `C≥1.444393409` (Paley13), `C≥1.304518791` (Q cert)>θ(Q)/4; H3 `F2(Q)<θ` dead. No phase9 H3/closure claim.
- **S9-09 root/docs:** Pod S root `PHASE9_RESULTS.md`, BLOCKER, LEDGER, ROSTER, POD_REPORT, README present by 16:05:51; w1–w5 outputs/READMEs present; w5 audit `pass:true`, `discrepancies:[]`. Root honestly states no proof/no certified counterexample, collision/entropy open, stronger relaxations insufficient, s>u1 not attempted. Minor non-material notes: root §2 quotes w2 300 random minH `2.9022` not present in saved outputs (saved w2 best entropy H `2.904345`, best-collision H `2.920041`, p2 minH `2.903958`; all >target); "sparse supports15–24 infeasible" means finite random trials, not exhaustive, and w2 README qualifies correctly; n4 correction explicit. No overclaim affecting conclusions.
- **S9-10 Pod E corroboration:** Pod E phase9 root says no proof of entropy gap/collision/`H≥(2/3)nln7`/any positive linear gap; no certified-global counterexample; all window candidates pass; outside crystals fail; new Paley–Zygmund sufficient mechanism unproved; no unconditional Θ. Consistent.

### Verdict table
| id | object | verdict |
|---|---|---|
| S9-01 | n=1 collision bound analytic | **VALID PROVED EXACT n=1**; strict margin; n1 solved |
| S9-02 | degree-2 PSD-multiplier/SOS obstruction | **VALID EXACT STRUCTURAL OBSTRUCTION**; not proof/counterexample to collision bound |
| S9-03 | general u1-face collision/H2/H floors n≥2 | **OPEN / honest negative**; unproved, no certified counterexample; hyperplane equality |
| S9-04 | n=2 global SDP/LP/Qhull attempts | **VALID NEGATIVE RELAXATION/SEARCH**; relaxations >target; no global cert |
| S9-05 | nonlinear counterexample search | **VALID FINITE LAB / negative**; no violation; sparse finite not exhaustive |
| S9-06 | collision vs entropy/TRMI target distinction | **VALID LOGICAL DISTINCTION/constant check**; collision stronger than needed |
| S9-07 | face structure/vertex criterion/n4 constants | **VALID EXACT/PRIOR**; dims verified; n4 corrected |
| S9-08 | s>u1 / H3 / closure | **PRIOR/OPEN**; s>u1 unattempted; H3 universal C open, rigorous lower bounds stand |
| S9-09 | Pod S root/docs/overclaim | **VALID DOC AUDIT**; root present, w5 PASS, minor immaterial notes; no overclaim |
| S9-10 | Pod E corroboration | **PRIOR/CORROBORATION**; no proof/no certified counterexample |
| ALL9-01 | FINAL | **OPEN / no complete proof n≥2; n1 solved; PSD obstruction; no counterexample; no unconditional Θ** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| n=1 analytic bound/extremal p1 | PASS: p1 weights nonneg sum1; FT k1/k2 ~2e-16; collision `.230851008105687` = formula; 3600-φ scan max `.23085100810568696`; target−extremal `.04242487514751156>0`; H `1.5276377847952867>1.297273432703542` | `outputs/audit_n1_collision.out` |
| face dims/ranks n2,n3 | PASS: n2 24 constraints rank24 kernel25 affine24; n3 124 rank124 kernel219 affine218; matches zero-mode dims 2,24,218 | `outputs/audit_face_dims.out` |

## 2. Audit details
1. **n=1 proof checked line by line** (Fourier parametrization, angle spacing, positivity ⇒ `ρ≤u1`, norm formula, equality at p1). Target is `7^{-2/3}=.2732758833`; extremal `.2308510081`, strict. This closes n=1 only; no extension to n≥2.
2. **PSD obstruction is exact** and only rules out the naive equality-constraint PSD multiplier ansatz; it does not prove/refute collision bound. Copositive `z` geometry and `ker A` dims checked against my Fourier rank audit.
3. **General floor still open.** All n=2/n=3/n=4 evidence passes; w5 audit independently checks face membership/residuals/ranks and reports PASS no discrepancies. w2 sparse supports are random finite trials; `feasible_nonneg=0` not a proof of nonexistence. n2 moment SDP/autocorr LP/pair bound all >target, so no global n2 certificate.
4. **Constants:** n3 hyperplane equality both collision `1/49` and H `ln49`; `(17/16)·3lnθ=3.822647267` vs `ln49=3.891820298` gap `.06917303`; n4 target corrected `.00557705884`. Minor root numeric/wording notes listed in S9-09 are immaterial to bounds.
5. **No unconditional Theta/closure; corridor unchanged.**

## 3. Coverage
Polled phase9 dirs 16:00–16:07 EST. Pod S root PHASE9_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/README, lead probes, w1–w5 outputs/READMEs, w5 audit PASS read. Pod E PHASE9_RESULTS read for corroboration. Anything later not audited.
