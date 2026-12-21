# c7-v-w3 — Phase-11 independent adversarial audit: CE/entropy positivity, n=2 global claims, KKT/K1/DNN and counterexamples

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-103`
**Write scope:** `runs/phase11/pod_v_verify/c7-v-w3/` only; phase0–10 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 7 candidate verdicts, 6 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)` / weak TRMI / entropy-gap / collision floor after Phase 11; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** No certified counterexample either. All actual known entropy gaps positive; target `H−L_n ≥ (17/16−1)L_n` and `||p||²≤7^{-2n/3}` remain OPEN; n=2 global minimizer remains uncertified.
>
> **Main new negative result — CE diagonal-atom bound is NOT uniformly positive and cannot prove the gap:**
> - `p=uniform 1/7^n` at `u1` is a **genuine global minimizer** (`∈P_n`) for every n. CE RHS `=h((θ/7)^n)−n e1 ln(1/u1)`, `e1=2u1/(1+2u1)=.5260475418`: n1 `+.382019891`; **n2 `−.086832451`; n3 `−.590250355`; n4 `−1.039214`; n5 `−1.435941`; → −∞ as n→∞** (linear negative term dominates `h(t)→0`), while actual gap `H−L=n ln(7/θ)=.746648n>0`.
> - At the tightest candidate p_H n3 CE `+.117455862` is **below weak gap target `.224861604` and strong gap target `.294034635`**. At n3 max-atom vertex CE `−.011131`; random LP vertex `−.042115`; n3 random 15 vertices all CE negative `[−.061648,−.003139]` actual gaps `≥.873`; 8 coset mixtures min CE `−.555359714` actual gap positive. n2 100 LP vertices CE `.136838–.257588`, two below weak target `.149908`.
> - Therefore the valid Gibbs/CE identity is only a weak candidate-level lower bound; **CE positivity is refuted as a uniform proof mechanism**, though the entropy gap itself is not violated (actual gaps positive at all these points).
>
> **n=2 global claims: EXACT KKT strict-local candidates, but GLOBAL OPTIMALITY NOT CERTIFIED.**
> - Exact rational candidates (w1/w2/w4): s=.56 support21 `m=13190812676266797/144694809804295625=.0911629981345412`; s=.58 support20 `m=60526034141811/655999347571844=.0922653877108960`; s=.60 support20 `m=143104/1534511=.09325707016762995`. Exact positive weights, zero on-support residual, positive off-support dual slack; tangent Hessian min eig `.124271/.109744/.096265>0` ⇒ strict local minima. Beat product for s>u1. Not global proof.
> - Lower bounds: DNN numeric `≈θ^{-2}=.09085197228`; K1 `(.091080363,.091954596,.092765173)` at `.56/.58/.60`, gaps to candidates **8.2635e−5, 3.1079e−4, 4.9190e−4**; K1 `.56/.58` floating not interval-certified; `.60` exact rational per Pod A.
> - w5 rational DNN certificate at `s0=.55495813208737` claims `m_rat=908519569864053/10000000000000000=.0908519569864053` for all window s (`P=WintWintᵀ/scale²` PSD; `N=A2(s0)−m_rat J−P≥0` exact); **JSON stores only Wint, no N matrix, so N≥0/identity cannot be independently verified from saved artifact**; reported from w5 log. This lower bound is far below candidates (gap3.11e−4 at .56), not a global optimum. No lower/global counterexample found.

## 1. Pod S verdicts

| id | claim | verdict |
|---|---|---|
| P11-S1 | CE bound obstruction/insufficiency | **VALID IDENTITY/LOWER BOUND; CE UNIFORM POSITIVITY REFUTED.** `audit_p11_ce.py`: uniform n2 CE−.086832451, n3−.590250355, actual gaps1.493296523/2.239944784; n4/n5 negative, diverges−∞; p_H CE+.117455862 < weak.224861604/strong.294034635; w1 100 n2 vertices minCE.136838 (2 below weak.149908), n3 15 vertices all negative; w2 max-atom/random vertices negative; w5 coset minCE−.555359714 actual gap positive. w5 audit PASS; its log note "CE RHS positive" contradicts its own data min_CE_RHS negative/all_CE_positive False (minor typo; root corrects). Not a target counterexample; CE cannot prove positivity/target. |
| P11-S2 | exact n2 `t_x≤1`, `p_x≤θ^{-2}`, fill entropy | **VALID EXACT ANALYTIC WEAKER BOUND.** t_x=θ²p_x, W^⊗2t=1, nonneg diag1 ⇒ t_x≤1 ⇒ p_x≤θ^{-2}=.09085197228222658 exact; H≥−11m lnm−r lnr=2.4016489393520914 > L2=2.398523775160116 (margin+.0031251642); independent audit matches. BUT <(17/16)L2=2.548431511108 (short .14678257) and <floor2.594546865; collision target open; no TRMI/Theta consequence. |
| P11-S3 | t-space / vertex counterexample searches | **VALID NEGATIVE / SAMPLES ONLY.** n3 80 t-space LP vertices all support125, minH4.467653>floor3.89182, maxcollision.013719<target.020408; n4 one vertex H6.1359>floor5.1891,collision.002577<target.005577,tmax.7723 passes; n2 1500+ samples minH2.846534,maxnorm².063173<target; all pass; no counterexample; n4 one vertex/n2 global not exhaustive; w5 audit PASS. |

## 2. Pod A verdicts

| id | claim | verdict |
|---|---|---|
| P11-A1 | exact n2 KKT candidates s=.56/.58/.60 | **VALID LOCAL / GLOBAL OPEN.** w1 01_exact_kkt_candidates exact rational p,m,positive,residual0,dual_feasible, tangent eig min>0; w2 n2_certificates exact m/support21,20,20,sum1,residual0,min off-support slack .0003798/.003274/.006694>0; w4 Hessian eigen `.124271/.109744/.096265>0`; candidates beat product m1². KKT+positive Hessian+dual slack gives strict local minima; global optimality NOT proved. |
| P11-A2 | DNN/K1 lower bounds and w5 rational DNN certificate | **CONDITIONAL/PARTIAL. GLOBAL n2 OPEN.** K1 lower `.091080363(.56)`,`.091954596(.58)`,`.092765173(.60)`; gaps8.2635e−5,3.1079e−4,4.9190e−4; K1 .56/.58 floating not interval certified; .60 exact rational per root. w5 rational DNN `m_rat=.0908519569864053` at s0 slightly below u1; logic valid if identity/N≥0 holds, but JSON stores only Wint, NOT N matrix; cannot independently verify N≥0/identity from artifact; reported. Lower bound below candidates; not global cert. |
| P11-A3 | CE obstruction + collision reduction | **VALID NEGATIVE/OBSTRUCTION + VALID REDUCTION.** w3 independently proves CE not uniformly positive via uniform n≥2 negative/→−∞ and p_H below targets; actual gaps positive. H≥H2=L_n+ln(1/q_x); any exponential collision `q_x≤e^{-cn}` (c>0) gives H−L≥cn>0/positive weak TRMI β=c/lnθ; H≥17/16L_n ⇔ q_x≤m_n^{1/16}; Rényi-2 row bound dominated by H2 (B≤m||p||²). No proof/counterexample of exponential collision; target open. |
| P11-A4 | Pod A overall | **OPEN / CORRECT NEGATIVE STATUS.** No proof any positive uniform c/β or H≥17/16L_n; no certified counterexample; n2 global uncertified; K1/DNN gaps remain; CE not uniform; corridor unchanged; no finite-only Θ claim. Exact finite α(Q²)=21 phase9 only; Θ(Q)=θ open; H3 constant open. |

## 3. Independent receipts in `outputs/`
- `audit_p11_ce.{json,out}` — θ/u1 constants; uniform CE n1..n3 (negative n≥2); p_H CE vs weak/strong targets; n2 fill entropy bound.
- `audit_p10_entropy.{json,out}` — phase10 fill/CE/Delsarte constants carried.
- `phase11_pods_poll.log`; inherited phase4/H3 receipts.

## 4. Errata / scope notes
1. **CE bound uniform positivity REFUTED:** negative at uniform global minimizers n≥2 and →−∞; negative at n3 vertices/cosets; p_H below targets. Valid identity/lower bound only; not a counterexample to actual entropy gap (actual gaps positive).
2. **w5 Pod S ce_audit.log cosets note** says "CE RHS positive" but same data min_CE_RHS=−.555/all_CE_positive False; root PHASE11 reports all negative correctly; log-text typo only.
3. **n2 global not certified:** KKT candidates exact strict local; K1 gaps8.26e−5/3.11e−4/4.92e−4; K1 .56/.58 floating; w5 rational DNN reported but N matrix not saved; no global n2 proof. Candidates beat product for s>u1.
4. **Pod S w3 exact n2 H bound** H≥2.401648939>L2 but <(17/16)L2=2.548431511 and <floor2.594546865; valid weaker bound only.
5. **Samples only:** n4 one t-space vertex; n2 1500+ samples; n3 80 vertices; n3 15/random vertices etc not exhaustive; no counterexample to target.
6. **Theta/corridor:** no finite-only Θ(C7) bound; corridor unchanged; exact α(Q²)=21 phase9 finite only; Θ(Q)=θ open; H3⇒F2 route dead every constant; theta-tightness/fractional Haemers open.

## 5. Bottom line
Phase11 proves the CE diagonal-atom bound is **not uniformly positive** and diverges −∞ along uniform global minimizers n≥2, also negative at several n3 vertices/cosets and below targets at p_H — CE cannot prove entropy positivity or target. Pod S w3 gives exact analytic weaker n2 H>L2 bound but far below target17/16. Pod A gives exact rational n2 KKT strict-local candidates and improved K1/DNN lower bounds, but global n2 remains uncertified (gaps8.26e−5/3.11e−4/4.92e−4); w5 rational DNN reported without stored N. Entropy gap, exponential collision, weak TRMI, n2 global, Θ(C7) remain OPEN; no certified counterexample; corridor unchanged.
