# PHASE8_VERIFICATION — Pod V independent audit (Phase 8 / goal round 7)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 8 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-91` (`solve-p8-v`)
**Date:** 2026-12-21. All Phase-8 Pod V writes under `runs/phase8/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof exist in Phase-8 material? NO.**

- Audited Pod E (entropy-gap lemma), Pod S (u1-face entropy/norm floors, nonlinear), Pod L (exact alpha status). Pod A/T Phase-8 dirs absent.
- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
- **Ledger: 32 entries, 0 solution claims** = 6 lead-curated + w2 5 + w3 5 + w4 11 + w5 5; w1 exact audits in `P8-W1-REPRO`. Classes: `VALID_FRAGMENT=11`, `CONDITIONAL=8`, `PROVED_FRAGMENT=7`, `OPEN=2`, `OVERCLAIM=2`, `PRIOR_ART=2`.
- **Entropy-gap/weak-TRMI bottom line:** **NO proof** of `H(p)>=(17/16)L_n`, **NO proof** of `H(p)>=(2/3)n ln7`, **NO proof** of the H2/collision/norm form for all window global minimizers; **no certified-global violation/counterexample found**; verdict honest **OPEN**. All known window candidates pass; tightest is u1 hyperplane (`H=H2=ln49`, gap17 `+.069173`, norm margin `.00146167`, qx margin `.05337606`). H deformation at s=.6 passes the gap floors but is non-global KKT and fails TRMI(1/8). Outside-window crystal s=.7 fails gap17 `-.004812`, so the window is essential. No positive uniform β proved for all global minimizers; Phase-7 conditional Theta bounds remain conditional only; **no unconditional Theta(C7)<theta bound**.
- **Exact alpha(Q_H²) status:** rigorous `21<=alpha(Q²)<=22`, exact **OPEN `{21,22}`**; no 22-set; **no valid α≤21 proof**. Known canonical union 90 Aut-orbits (raw images 23912) all lifts UNSAT; all Phase-8 MILPs `kTimeLimit`/incomplete, w4 all-zero `found_m`/`m` artifacts invalid; w5 SA 2.24M steps 0 new feasible patterns; w3 B&B incomplete. theta-tightness OPEN; no strict multiplicative upper below theta(Q); one-way implication only. Pod L Phase-8 root docs absent.
- **Phase-6/7 carried:** TRMI(1/8) refuted at u1 by exact rational global minimizer p_H (ratio `.0934110919<1/8`); all-KKT/SOSC refuted interior; p_H not global for s>u1 (p1⊗p2 strictly lower); global-minimizer TRMI on strictly `(u1,.6]` OPEN. Only proved TRMI(1/16) subclass: u1 uniform linear-code minimizers (linear K⊥ rate≤1/3, R≥.081726557). H3 route dead (exact rho2(Q) certs); universal C open; G_p `p>=.1238182` proved, rest open; Q~ remaining5 hard numeric.

---

## 1. Detailed audited results

### 1.1 Entropy-gap target and reductions (Pod E; w1,w2,w4,w5 audit)
- Target: for all `n>=1`, `s∈[u1,3/5]`, all global minimizers p: `H(p)>=(17/16)L_n`, `L_n=-ln m_n(s)`; stronger `H(p)>=(2/3)n ln7`.
- **Exact reductions (valid conditional only):** `I_q = L_n - nΛln(1/s) <= L_n` ⇒ `H>=(17/16)L_n` ⇒ `nΔ=H-L_n >= L_n/16 >= I_q/16` ⇒ TRMI(1/16) ⇒ Phase-7 conditional `Theta<=3.3141480544`. `H2=-lnΣp_x²=L_n+ln(1/q_x)` exactly; `H>=H2`; `H2>=(17/16)L_n` ⇔ `ln(1/q_x)>=L_n/16` ⇔ `q_x<=m_n^{1/16}` ⇔ `||p||_2²<=m_n^{17/16}`. `H>=(17/16)n lnθ=1.27421576n` implies target; `H>=(2/3)n ln7=1.29727343n` stronger (margin `.02305768n`) ⇒ target + TRMI(β0=.08172655709)>1/16. Any `H>=L_n+c n` gives TRMI(β) with β≤c/lnθ; β=1/16 needs c≥lnθ/16=.07495386797. u1-face norm floor `||p||²<=7^{-2n/3}` applies **only u1 face**; s>u1 global minimizers not in `ker R_n∩Δ`, separate unproved floor.
- **Known margins (all window candidates pass):** tightest u1 hyperplane n=3 `H=H2=ln49=3.89182029811`, `L=3lnθ=3.59778566274`, gap17 `H-(17/16)L=+.06917303145`, gap23 `H-(2/3)n ln7=0` equality, norm² `1/49=.02040816327 <= m^{17/16}=.02186983` (margin `.00146167`), `q_x=.7452506790 <= m^{1/16}=.79862674` (margin `.05337606`), `Δ=.0980115451`, ratio `.09341109195`. H×H n=6: gap17 `.13834606`, gap23=0, norm margin `.00006180`, qx margin `.08240609`. S62 gap17 `.197186`/gap23 `.076813`; S65 `.228209/.106755`; p* `.265869/.156580`; n2 S20 `.214796/.140919`; p1 `.253422/.230364`; p2 `.298103/.251987`; p1⊗p2 `.551525/.482352`; n4 S20⊗S20 `.429591/.281838`, H2gap `.270026`; u1 p2⊗p2 `H=5.693069`, gap17 `.596206`, gap23 `.503975`, H2gap `.405211`.
- **Outside window fails:** crystal n2 s=.7 `H=2.481728 < (17/16)L=2.486541`, gap17 `-.004812`, gap23 `-.112817`; s=1 fails.
- **H deformation s=.6:** `H=H2=ln49` equality in gap floors but NON-GLOBAL KKT/SOSC (p_H non-global s>u1), ratio `.116945` fails TRMI(1/8); gaps imply only TRMI(1/16)/β0, consistent.
- **No proof / no certified-global violation** in Pod E workers or our audits (w1 entropy candidate 10 in-window rows all hold min margin 4.44e-16 at equality; w2/w4/w5 negative coverage; Pod E READMEs explicitly UNPROVED/negative/partial). Root Pod E PHASE8_RESULTS complete and honest OPEN.

### 1.2 u1-face entropy/norm floors and nonlinear face (Pod S; w1,w3,w5 audit)
- `P_n=ker R_n∩Δ={p>=0,Σp=1,p̂=0 on B^n\{0}}`, `B={0,±1,±2}`, zero modes ±3; affine dims n1=2,n2=24,n3=218; linear kernel dims 3,25,219; ranks `5^n−1`: n2 rank24, n3 rank124. Face norm target `||p||²<=7^{-2n/3}` ⇔ H2≥(2/3)nln7; implies H floor; unproved general.
- **Analytic valid fragment:** `p∈P_n`, `W^{⊗n}p=θ^{-n}1`, W nonnegative diagonal1 ⇒ `p_x<=θ^{-n}` ⇒ `H(p)>=-ln max p >= n lnθ=1.19926n` only; weaker than target. nonlinear extreme points exist (n2 samples support21–25), so Alon–Füredi linear-code classification does not exhaust `P_n`.
- **Samples negative coverage only:** Pod E w2 n1 all7 vertices minH1.5276; n2 400 LP vertices max norm².0610242<bound/max ratio.78032; n3 357 points (56 affine hyperplane cosets+uniform+300 LP) minH=ln49 equality, max norm²1/49, max atom1/49=m cap, max ratio.933165, margins +.069173; n4 40 sampled hyperplanes+80k products max norm².00471125, minH5.419458, margins .32260/.26094; n5 5 lines; 0 violations; n4 full face not enumerated (dim1776,N2401). Pod S w2 300 n2 random LP+descent minH~2.904/2.90396>2.59455, max collision .061334<7^{-4/3}=.07468; n3 120 random LP vertices+descent bestH4.43484>3.89182; n1 exact min-support extreme H1.5276>1.2973; hyperplane/direct n3 equality H=ln49. Pod S w3 500 n1 distinct7 minH1.52764; 1500 n2 distinct supports minH2.846534; 30 n3 samples minH4.48258; Renyi2 n2 best norm².063173<target .07468, n3 hyperplane equality1/49; pair-majorization bound .090795>target insufficient. Pod S w4 60 n2 trials minH2.911296; 40 n3 trials minH4.462745; Frank-Wolfe n3 reaches hyperplane equality. w5 independent kernel parameterization/LP/FW: n1 7 vertices maxnorm².2308510081<target.2732758833, minH1.5276377848; n2 250 LP trials→248 unique maxnorm².0613941105<.0746797084, minH2.8838684685, FW maxnorm².0608110072, minH2.899704; n3 120 LP vertices maxnorm².0137529071, minH4.4628253; FW from uniform/LP/H/random reaches p_H norm²1/49 exact target, Hln49 exact floor, support49, residual3.1e-17; 0 violations n1–3. `n2_extreme_best H=2.901345664>target` with Fourier residual2.9e-15/Werr5.1e-16.
- **Linear relaxations insufficient:** max-atom LP max p0=θ^{-n} (n1 .3014166092,n2 .0908519723,n3 .0273842934); autocorrelation PSD relaxation also max r0=θ^{-n}; all > norm targets (.2732758833,.0746797084,.0204081633). Positivity/Fourier support alone too weak; needs quadratic factorization/entropy; no proof.
- **No proof/no counterexample:** n≤3 sampling supports floor; general nonuniform u1 face OPEN; s>u1 global minimizers separate unproved (not in ker R_n; H floor fails at s=.7 crystals). Pod S root PHASE8_RESULTS appeared 15:57 and matches w5 audit; no POD_REPORT/LEDGER at snapshot. Pod S lead wrote binary `.npy` files in phase8 outputs (hygiene no-binaries violation; not used as certified claims).

### 1.3 Exact alpha(Q_H²) status (Pod L; w3,w5,w1 audit)
- **Rigorous interval carried:** `21<=alpha(Q²)<=22`, `alpha(G')∈[20,21]`; exact OPEN `{21,22}`; no 22-set; no valid α≤21 proof.
- Known canonical union **90 Aut(Q)-orbits**; w3 `verify_known_raw.json`: declared orbit sizes sum **23912**, distinct raw images 23912, per-orbit counts match, all raw valid sum22/clique-feasible, `matches_23912=True`; w5 all 171 Phase-7 collected patterns lie in raw images (171/171) ⇒ canonical 90 orbit-closed over known patterns only.
- w1 `p8_highs_result.json`: `HighsModelStatus.kTimeLimit`, time180.2s, nodes3590, cuts11748, `has_x=false`; `p8_highs_log600` at snapshot 62.3s nodes1430 gap38.79% best inf, no completion.
- w4 `m0eq1_test`/`split_k` all `kTimeLimit`; **ERRATUM:** `m0eq1_test.json found_m` and `split_k.json m` are **ALL-ZERO vectors (sum0)** on HiGHS `kTimeLimit` — invalid no-primal artifacts, **NOT feasible orbits/patterns**; 01/02 logs show `kTimeLimit m[0..] sum0`; ignore for orbit counts; no new feasible orbit.
- w5 SA 914 chains / 2,237,132 steps best penalty0 only known feasible, 0 new; 5 MILP random-objective samples all in raw90 and exhaustive lift CSP UNSAT nodes23..55505; no 22-set. Lead SA ~10.22M steps bestP0, sa_new/sa_new2 empty; lead fixedW_a1/a2 small fixed-W cases Infeasible, a3 at snapshot 178 entries all kInfeasible but a≥4–7 not done — **not full rank/pattern exhaustion, no α=21 claim**. w3 C++ binary B&B found 12 solutions in first 1e6 nodes ~1.8s and did NOT terminate; ternary DFS no first solution short timeout; README explicitly says exhaustiveness/'only90 orbits' NOT proved. No MILP reached infeasible/status2; no M22_FOUND/22-set.
- Phase-4 upper22 chain/lower21 independently valid; theta-tightness OPEN; no strict multiplicative upper below theta(Q); theta=θ'=Delsarte; fractional Haemers `[sqrt21,6.125]`; theta(G') SDP unsolved; no new strict functional; one-way implication only. Pod L Phase-8 root docs absent at final snapshot.
- H3 carried: exact U1=4.062881587604917, U2=4.012217591308461; C≥1.30451879097>theta(Q)/4; C rho2(Q)≥21/U2=5.234013>theta; F2 n=1 route dead for every H3 constant; H3 constant OPEN; Paley13 rigorous C≥1.44439340876. G_p `p≥.1238182048518635` proved; p<p*/G_p≥H_f/top-k product open; no subtheta; Q~ remaining5 hard numeric.

---

## 2. Adversarial corrections register (`P8-CORR-REGISTER`)

1. **Pod E root minor slips (not proof overclaims):** PHASE8_RESULTS §1 outside s=.7 text `H=2.48173<2.54843` wrong threshold; correct `(17/16)L=2.486541` (gap -.004812); 2.54843 unrelated. Table row `p2⊗p2 n4 H=5.470932 gap17 .429591` is actually **n4 S20⊗S20**; u1 p2⊗p2 has `H=5.693069`, gap17=.596206, gap23=.503975, H2gap=.405211; text/LEDGER G3 conflate labels. §0 "w5 independent soon" stale—w5 done PASS5/5. LEDGER G5 80207 products vs w2 README 80247. w5 narrative old approximations S62 L≈3.55965/gap17≈.186, n4≈.374; correct S62 L=3.549597, gap17=.197186, S20²=.429591; own interval/main table correct. w4 README u1 p1 row initially stale .04280/.09160 corrected current .230851/.279650.
2. **Phase-7 pH tie artifact remains corrected:** direct energies p_H vs p1⊗p2 diff +1.699e-6 at .5552, +7.361e-6 at .556, ..., +4.256e-4 at .6; p1⊗p2 strictly lower all s>u1; p_H not global for s>u1; FISTA missed lower basin; global-minimizer TRMI strictly (u1,.6] OPEN; no certified-global interior counterexample.
3. **Pod L w4 all-zero artifacts invalid:** `m0eq1_test.json found_m` and `split_k.json m` are all-zero vectors (sum0) on `kTimeLimit`; invalid no-primal artifacts, not feasible orbits/patterns; logs show `kTimeLimit m[0..] sum0`; ignore for orbit counts; no new feasible orbit. w3 B&B/lead SA incomplete/heuristic; w1 long MILP not completed; raw23912 only exact known-set verification; canonical90; no α=21 claim.
4. **Entropy floors unproved:** `H≥(17/16)L_n`, `H≥(2/3)n ln7`, H2/collision/norm forms UNPROVED for all window global minimizers; no certified-global violation; all known window candidates pass (tightest u1 hyperplane gap17 +.069173, norm margin .00146167, qx margin .05337606); outside s=.7 fails gap17 -.004812; H deformation s=.6 passes gaps but non-global KKT and fails TRMI(1/8); gaps imply only TRMI(1/16)/β0 not 1/8. Face norm floor applies ONLY u1 face; s>u1 separate unproved. Linear K⊥ proves H floor only linear Fourier support u1, not nonlinear face nor s>u1. Pod S analytic `H≥nlnθ` weaker; nonlinear extreme points exist; n4 full face not enumerated; pair-majorization/max-atom/autocorrelation LPs fail/insufficient; lead adaptive npy/w4 relaxation probes no certified claim.
5. **Hygiene:** Pod S lead wrote binary `.npy` files in Phase-8 outputs (`n2_extreme_best.npy`, `n2_best_4000.npy`, `n2_adaptive_best_s2.npy`; no-binaries discipline violation; not used as certified claims). Pod S w1 `01_face_vertices.json` incomplete at early poll then later complete. w4 Phase-8 submission.json (11 candidates), README.md and submission.md all present at final validation; w1/w2/w3/w5 complete. Pod E root complete (PHASE8_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); Pod S root PHASE8_RESULTS/BLOCKER present (no POD_REPORT/LEDGER at snapshot); Pod L Phase-8 root absent; Pod A/T Phase-8 dirs absent. No Pod V pycache.
6. **No positive weak-TRMI β proof; no unconditional Theta(C7)<theta bound;** Phase-7 conditional Theta bounds unchanged and conditional only; no complete proof; corridor unchanged `3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954`.

---

## 3. Open obligations after Phase 8

- **Entropy gap/weak TRMI:** prove `H>=(17/16)L_n` or `H>=(2/3)n ln7` (or H2/collision/norm form) for all window global minimizers; no proof/no certified-global counterexample; nonlinear u1 face and s>u1 global minimizers uncontrolled; any positive β proof would imply Θ(C7)<θ conditionally via Phase-7 integration. Only u1 linear-code subclass TRMI(1/16) proved; linear K⊥ rate≤1/3 ratio≥.081726557; p_H non-global s>u1; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior.
- **Exact alpha(Q_H²):** 21 vs22 open; no 22-set; no valid α≤21 proof/completed enumeration (canonical90, all MILPs kTimeLimit, all-zero found_m artifacts invalid); theta-tightness open; no strict multiplicative upper below theta(Q); theta(G') SDP/H_f(Q_H) unknown.
- **H3:** universal constant open/no upper C; H3→F2(Q)<theta route dead (Phase-6 exact certs); Paley13 rigorous lower C≥1.444393.
- **G_p:** `p≥.1238182048518635` proved; `p<p*`, `G_p≥H_f`, top-k singular-product/e^{-d} unproved; no subtheta.
- **Q~:** remaining5 hard `E77_6,E77_13,E77_16,E77_28,F567_O34_allones` numeric; no Q=3/Q~<θ; no `|O|=7` all-T theorem.
- **C7 corridor:** unchanged; no complete proof.

---

## 4. Worker inventory (Phase 8)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 71 files README/submission/scripts/outputs; manifest sha256 `527ade923…` 67 files; ALL_PHASE8_SELFTESTS_PASSED, PHASE8_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Entropy floors unproved/no in-window counterexample; conditional intervals verified; alpha kTimeLimit/no x; no complete proof |
| **c7-v-w2** | 5 candidates + doc issues, README/submission/scripts/outputs, Pod E snapshot | Exact reductions/margins verified; face/global searches no violation; pH tie artifact corrected; root honest/minor slips; no proof/counterexample |
| **c7-v-w3** | 5 candidates + errata, README/submission/scripts/outputs | Pod L known90 raw23912 all lifts UNSAT, all MILPs incomplete, all-zero artifacts invalid, no alpha=21; Pod S face samples analytic H≥nlnθ partial, target unproved; no proof |
| **c7-v-w4** | 11 candidates, README/submission.json/md, scripts, outputs | Pod S entropy/weak-TRMI audit; pH artifact corrected; face targets unproved/no counterexample; no complete proof |
| **c7-v-w5** | 5 candidates, README/submission/scripts/outputs | Independent u1-face LP/FW checks no violation n≤3; n4 unenumerated; alpha unchanged [21,22]; no proof/counterexample; hygiene .npy flag |

All five workers' `submission.json` integrated. No Pod V `__pycache__`/`.pyc` remained at final check. w4 README.md/submission.md arrived before final validation and are integrated.
