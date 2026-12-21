# c7-v-w3 — Phase-20 independent adversarial audit: invalid mixture cap RETRACTED/corrected R_full .40320162; Bellman LP equivalent; no SOS/Handelman certificate; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-131`.
**Write scope:** `runs/phase20/pod_v_verify/c7-v-w3/` only (phase0–19 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase20 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; **pod_l_lower ABSENT**. Pod S root PHASE20_RESULTS present; Pod E root absent at close—worker outputs/READMEs only.

## CRITICAL RETRACTION — mixture R_full=.11489899/c_cap=.01914983 invalid double-p_y
- Phase19 w2 rowmix included p_y then analyze multiplied p_y again => W p_y²; w5 reproduces buggy Cfull .2666796253,Rfull .1148989881.
- Correct 0.8H×H+0.2H2×H2 (H2=ker(1,2,4), support4753): m=theta^-6 .0007498995262, Λ=.341564751681, target=1.206808258269, **C_full=.199885639488, R_full=.403201620267, R_full/6=.067200270044 > c_H=.027083737**; E_Z=.1810153742,R_rep=.502365052926(pern .0837275); root_B(c_H)=.786078<1.
- RETRACT c_cap .01914983; RESTORE c_H=.027083737. H/H×H remain tightest tested per-coordinate .027083737. Pod E brief top URGENT CORRECTION/w2 02/w4/w5/my audit agree; older brief sections stale. w2 initial mislabeled Tmat(H1,H1,.8) printed H×H .162502; later corrected.

## Bellman potentials/LP — valid finite-DAG equivalence, not independent proof
- Harmonic W=remaining-product expectation; scaled V=W/ρ^{n-i} gives TV=ρ³V exactly; root V=exp(-R+nc). Arbitrary super-solution min root exactly Eproduct/ρ^n; root≤1 ⇔ target bound; tautological equivalence.
- w5 backward potentials A/B 8 n3 candidates+H×H n6 residual<1e−9: roots H/H×H=1.000000 saturate at cH; Hdef .91817265; p1³ .5864027; corrected mixture .786078. Independent HiGHS LP n3 H/Hdef196 vars min root matches harmonic<1e−7.
- No admissible root<1 at H/H×H cH; H×H tiny1.0000000178 tolerance/saturation; no strict uniform V/ρ certificate; no cycle counterexample to corrected R_full; cH valid known/unproved uniform.

## SOS/Handelman — NO certificate/dual gap/separating direction
- Pod S root: no actual SOS/Handelman certificate, no rigorous dual gap, no explicit separating direction/counterexample Q_C0*<0. w1 prospective Handelman LP not assembled/solved; w2 sparse Gram/SDP not run; w5 confirms no PSD/rational/primal/dual/gap outputs.
- Size obstruction: P3 343 vars/affine dim218; degree2 SOS monomials59340; dense Gram sym entries1,760,647,470; translation degree≤2 orbits174; translation-invariant quadratic Gram vars5,162,667; Handelman degree3 monomials6,843,880; group order16464; full-group cumulative orbits≤3=586 vs~6.8M. p≥0 multipliers missing; no solver status/gap/dual/separation. Honest null result.

## Tangent Q_C0* — finite/local only
- Normalized Q=1-lnC0-C_full/C0-target. At C0*=.404881769889(w3)/.404881748688(w4): H min +.002224761133,p_outer tie .002224761133; H×H .1505917187; uniform .856718363;p1 .0133502148;p2 .1616844832;p1³ .6075706914;p1xp2 .4632692108. w2 39 points positive min H .0022247389.
- H first-order tangent LP min grad·d=+2.5146266578>0 HiGHS optimal residual7.3e−13; minimizing ray Q .002224761→.0269257(t.01)→.117007(t.05),R_full .08139→.15136 increases. w4 H→uniform rises; w1 SLSQP from .99H+.01uniform returns H status4 boundary; random starts/30 vertices positive; no valid Q<0. C0=C_H p_outer −.35716487 (C0-choice failure,R_full2.18475>0); C0=1 H−.037884. C0* works five known benchmarks finite maximin not global proof; no interval B&B/full Hessian/SOS/separating direction.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p20_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p20_receipts.{json,out}, phase20_pods_poll.log.

**Bottom line:** RETRACT .11489899/.01914983 double-p_y; corrected mixture R_full=.40320162,pern=.06720027>cH; H/H×H tightest cH=.027083737; root1 saturation. Bellman harmonic/LP min root=exp(-R+nc) equivalent to target, no uniform proof. NO SOS/Handelman/PSD certificate/dual gap/separating direction; size obstruction; Q_C0* finite/local positive H first-order only, no global proof. Pod L absent; no Θ(C7) proof; corridor unchanged.
