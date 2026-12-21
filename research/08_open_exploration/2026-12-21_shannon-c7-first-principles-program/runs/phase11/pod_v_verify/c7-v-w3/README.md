# c7-v-w3 — Phase-11 independent adversarial audit: CE positivity REFUTED, n=2 KKT/K1/DNN (global open), entropy gap open

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-103`.
**Write scope:** `runs/phase11/pod_v_verify/c7-v-w3/` only (phase0–10 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7)=θ(C7), Θ(C7)<θ(C7), weak TRMI, entropy gap, or collision floor after Phase11; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** No certified counterexample either. All actual known entropy gaps positive; target `H−L_n≥(17/16−1)L_n` and `||p||²≤7^{-2n/3}` remain OPEN; n=2 global minimizer uncertified.

### Pod S — CE bound insufficient, exact weaker n2 bound, no counterexample
- **CE uniform positivity REFUTED (w1/w4/w2/w5 + Pod A w3):** uniform p=1/7^n is a genuine global minimizer at u1; CE RHS `h((θ/7)^n)−n e1 ln(1/u1)`, e1=2u1/(1+2u1)=.5260475418: n1 +.382019891; **n2 −.086832451; n3 −.590250355; n4 −1.039214; n5 −1.435941; →−∞**; actual gaps `.746648n>0`. p_H n3 CE+.117455862 below weak gap target .224861604 and strong .294034635. n3 max-atom CE−.011131; random CE−.042115; n3 15 random vertices all negative actual gaps≥.873; 8 coset mixtures minCE−.555359714 actual gap positive. n2 100 vertices CE .136838–.257588, two below weak target .149908. I independently verified uniform n1–n3/p_H/fill bound (`audit_p11_ce.py`). Valid Gibbs/CE identity/lower bound stands but cannot prove uniform positivity/target; NOT a counterexample to actual entropy gap. w5 audit PASS; its cosets log note "CE RHS positive" contradicts its own min_CE_RHS negative (minor typo; root correct).
- **w3 exact analytic n2 weaker bound VALID:** t_x=θ²p_x, W^⊗2t=1, nonneg diag1 ⇒ t_x≤1 ⇒ p_x≤θ^{-2}=.09085197228222658 exact; fill entropy `H≥2.4016489393520914 > L2=2.398523775160116` (margin+.0031251642); BUT `< (17/16)L2=2.548431511108` (short .14678257) and `<floor2.594546865`; collision target open; no TRMI/Theta consequence.
- **t-space searches NEGATIVE/samples:** n3 80 LP vertices support125 minH4.467653>floor,maxcollision.013719<target.020408; n4 one vertex H6.1359>floor5.1891,collision.002577<target.005577,tmax.7723; n2 1500+ samples minH2.846534,maxnorm².063173<target; no counterexample; not exhaustive.

### Pod A — exact n2 KKT strict-local candidates, K1/DNN gaps remain, CE obstruction
- **n2 exact rational KKT candidates (w1/w2/w4) VALID LOCAL:** s=.56 support21 m=13190812676266797/144694809804295625=.0911629981345412; .58 support20 m=60526034141811/655999347571844=.0922653877108960; .60 support20 m=143104/1534511=.09325707016762995. Exact positive p, on-support residual0, off-support dual slacks .0003798/.003274/.006694>0; tangent Hessian min eig .124271/.109744/.096265>0 ⇒ strict local minima; beat product m1²; support orbits order392 size98 stabilizer4. **Not global.**
- **n2 lower bounds PARTIAL/GLOBAL OPEN:** DNN numeric ≈θ^{-2}=.09085197228; K1 `.091080363(.56)`,`.091954596(.58)`,`.092765173(.60)`; gaps to candidates **8.2635e−5, 3.1079e−4, 4.9190e−4**; K1 .56/.58 floating not interval-certified; .60 exact rational per root. w5 rational DNN certificate at s0=.55495813208737 reports m_rat=908519569864053/10000000000000000=.0908519569864053 for all window s (P=WintWintᵀ/scale² PSD, N=A2(s0)−m_ratJ−P≥0 exact) but JSON stores only Wint, NOT N matrix; cannot independently verify N≥0/identity from saved artifact; reported. Lower bound far below candidate (gap3.11e−4 at .56), not global.
- **w3 CE obstruction + collision reduction VALID:** CE not uniformly positive (uniform n≥2 negative→−∞; p_H below targets; actual gaps positive). H≥H2=L_n+ln(1/q_x); any exponential collision q_x≤e^{-cn} gives H−L≥cn>0/positive weak TRMI β=c/lnθ; H≥17/16L_n ⇔ q_x≤m_n^{1/16}; Rényi-2 row bound dominated by H2 (B≤m||p||²). No proof/counterexample of exponential collision.
- **Overall Pod A:** no proof/counterexample; n2 global uncertified; K1/DNN gaps; CE not uniform; corridor unchanged; no finite-only Θ claim. Exact finite α(Q²)=21 phase9 only; Θ(Q)=θ open; H3 constant open.

## Deliverables
- `submission.json` — 7 candidates, 6 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_p11_ce.py`, `audit_p10_entropy.py`, `audit_phase4_upper22.py`, `build_submission.py`.
- `outputs/` — `audit_p11_ce.{json,out}`, `audit_p10_entropy.{json,out}`, `audit_phase4_upper22.{json,out}`, `phase11_pods_poll.log`.

**Bottom line:** CE diagonal-atom bound is refuted as universal positivity (negative at uniform n≥2,→−∞; below targets at p_H; negative at n3 vertices/cosets) though actual entropy gaps positive. Pod S w3 proves exact weaker n2 H>L2 bound only. Pod A n2 KKT candidates are exact strict local minima; K1/DNN gaps8.26e−5/3.11e−4/4.92e−4 leave n2 global open; w5 rational DNN reported without N matrix. No proof or counterexample for entropy gap/exponential collision/n2 global/weak TRMI; no complete Θ(C7) proof; corridor unchanged.
