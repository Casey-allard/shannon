# c7-v-w3 — Phase-21 independent adversarial audit: full 586-orbit Handelman LP sampled-infeasible with robust numerical Farkas; no SOS/primal certificate; no Q<0; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-133`
**Write scope:** `runs/phase21/pod_v_verify/c7-v-w3/` only; phase0–20 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 4 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 21; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase21 dirs only `pod_s_spectral`, `pod_v_verify`; **`pod_e_entropy` and `pod_l_lower` ABSENT**. Pod S root `PHASE21_RESULTS`/README absent at close—worker outputs/READMEs only (w1–w5).
>
> ## Orbit counts — verified
> Group `F7^3⋊(C2^3⋊S3)` order **16464**; monomial orbits degree≤3 counts **[1,1,20,564]**, total **586**; orbit-size sums degree0..3 `[1,343,58996,6784540]`; raw degree-3 monomials **6,784,540**, cumulative≤3 **6,843,880** (=C(346,3)). w1/w2/w4 agree.
>
> ## Full 586-orbit Handelman LP — INFEAISIBLE on samples; robust numerical Farkas obstruction (not exact/global proof)
> - **w1 full586** (180 train +40 test samples): HiGHS `M_train c=q,c≥0` **INFEASIBLE** (status2/model8); rank137; Farkas success `min b^T y=-.002835554827`, `min A^T y=-1.73e-18`, `‖y‖=11.8259`; 42.38 s.
> - **w2 full586 independent** (140 random positive P3 samples): A shape140×586, rank137, `svmax16.806`, `svmin1.40e-16`; primal **INFEASIBLE** HiGHS status2; raw Farkas `q·y=-.0013078848842`, `min A^T y=-8.67e-19`.
> - **Rounded rational Farkas**: `y_num/1000` (max|y|=1, ‖y‖₁=108.266) gives **`q·y=-.001223983704295<0`**, **`min A^T y=+1.184395179073e-9>0`**. I independently recomputed both from saved `handel586_A140.npy`/`q140.npy`/`y_num`—exact match; q actual range `[1.2514463,1.2658223]` all positive.
> - **Meaning/limits:** with reported error bounds `ε_q<1.13e−5`, `ε_A<1.09e−11`, same y certifies infeasibility of exact sampled system if float A/q are accurate within those margins. Thus **no global degree-3 586-orbit-sum Handelman representation `Q=Σc_orbit·orbit,c≥0` can exist** (under float accuracy). **NOT exact rational/interval proof** (sample points/q floats), **NOT `Q<0` counterexample**, only degree-3 orbit-sum ansatz; degree-4/SOS remains open. w2 README explicitly calls this robust numerical obstruction, not rigorous global proof.
> - **Doc mismatch:** w2 README says q range `[.0022,~.85]`; saved array/JSON actual `[1.2514463,1.2658223]`. Use actual q/A; Farkas condition holds on saved values. w1 full586 test40 not used in Farkas; train infeasibility suffices.
>
> ## Other Handelman/dual attempts — no certificate
> - **w1 restricted41** (const +20 pair orbits +1 p_i³ +19 offdiag ordered): train300 LP **INFEASIBLE**, but **`dual_error` matmul bug** → no Farkas from this run; restricted subspace only.
> - **w2 degree2** (22 orbit vars,39 sampled points): primal **INFEASIBLE**; Farkas `q·y=-.869526957562`, `min M^T y≈−3.9e-18` — finite sampled degree2 only, not global.
> - **lead_full586_lp:** status4 Unknown/primal Infeasible — failed solve, no certificate.
> - **w4 rank evaluation 600 points:** rank **137** (tol1e−10; 121 tol1e−7), nullspace449; least-squares coefficients nonnegative/negative (min −209.3,max +195.2, 296 negative,290 positive, residual7.3e−14) — **not** a nonnegative certificate; “unique least-squares” invalid due rank deficiency.
> - **NO PSD/Gram/SOS SDP run; NO primal c≥0 certificate; NO degree4; NO rigorous global primal objective/dual gap; w5 stale pass:false no cert at audit time.** No actual global Handelman/SOS certificate exists; degree3 route numerically obstructed.
>
> ## `Q_C0*` counterexample search — none found; local evidence only
> - w3 SLSQP: **H** stays `Q=.002224761133` (minp0, R_full `.08125121`); uniform `.856718363`; random_vertex_1 start `.463904→min .270833254>0` (minp0, R_full `.276956`); `any_Q_negative=False`.
> - Known `Q_C0*`: H/p_outer `.002224761133` (tie); p1 `.0133502148`; p2 `.1616844832`; p1³ `.6075706914`; p1×p2 `.4632692108`; uniform `.856718363`; H×H `.1505917187`.
> - H first-order tangent LP `min ∇Q(H)·d=+2.5146266578>0`; no explicit separating direction/Q<0/global interval B&B. **Local/no-counterexample only; global `Q≥0` open.**

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P21-H1 | full586 degree≤3 Handelman LP/Farkas/orbits | **VALID CONDITIONAL NUMERICAL OBSTRUCTION.** Orbit counts verified; w1(180) and w2(140) sampled LP infeasible; rounded y/1000 independently recomputed `q·y=−.00122398<0,min A^Ty=+1.1844e−9>0`, rank137; robust numerical Farkas against degree3 orbit-sum Handelman if float samples accurate; not exact/global proof, not Q<0. |
| P21-H2 | restricted/degree2/SOS/PSD/primal certificates | **NO CERTIFICATE.** w1 restricted41 infeasible but dual_error; w2 degree2 sampled infeasible only; lead status4 failed; w4 rank137 nullity449 nonunique negative coeffs not certificate; no PSD/Gram/SDP/primal/degree4/dual gap; w5 no cert. |
| P21-Q1 | Q<0 counterexample/separating direction | **NO COUNTEREXAMPLE/LOCAL ONLY.** SLSQP H `.002224761`, uniform `.856718`, random `.270833>0`; known all positive; H first-order gradient positive; no separating direction/global proof. |
| P21-T1 | Pod L/roots/Theta | **Pod E/L ABSENT; Pod S root absent close; NO Θ(C7) PROOF.** No global SOS/Handelman/primal certificate; degree3 numerically obstructed on samples; no uniform entropy/Bellman gap; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p21_receipts.{json,out}` — orbit count/raw sum verification; independent recompute of rounded Farkas `q·y`, `min A^T y`, rank137 from saved A/q; solver statuses; Q local notes.
- `outputs/phase21_pods_poll.log`; inherited receipts.
- Pod S w1 `01_handelman_lp.json`/`02_full586_lp.json`/scripts, w2 `01_degree2_handelman.json`/`02_handelman586.json`/`03_farkas_round.json`/`04_farkas_slack.json`/`handel586_A140.npy`/`handel586_q140.npy`/README, w3 `01_phase21_summary.json`/`02_slsqp.json`, w4 `orbits_degree0123_reps_sizes.json`/`orbit_rank_eval.json`, w5 verify/README, lead `lead_full586_lp.json`.

## 3. Errata / scope notes
1. **w2 q range README stale:** says `[.0022,~.85]`; actual saved q/JSON `[1.2514463,1.2658223]`, all positive. Farkas recompute uses saved A/q; actual range noted; obstruction unaffected.
2. **w1 restricted41 dual_error bug:** no Farkas from restricted run; full586 Farkas from w1 02/w2 02 separate. lead_full586 status4 no certificate.
3. **Farkas scope:** rounded y/1000 gives margins; error thresholds epsq<1.13e−5,epsA<1.09e−11; robust numerical sampled obstruction only, not rigorous exact/interval rational proof, not Q<0; degree3 orbit-sum only; no PSD/Gram/SOS/degree4/primal.
4. **w4 rank137 nullspace449; least-squares nonunique/negative coefficients not certificate;** 600 random points, residual7.3e−14 doesn’t make nonnegative representation.
5. **Q_C0* local only:** SLSQP H stays `.002224761`, random `.270833>0`; H first-order grad positive; no Q<0/separating direction/global proof.
6. **Scope:** Pod E/L absent; Pod S root absent at close; no Θ(C7)/theta-tightness proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried.

## 4. Bottom line
Phase21 Pod S assembled the full 586-orbit degree≤3 Handelman evaluation system (`[1,1,20,564]` orbits; raw degree3 6,784,540; cumulative 6,843,880). Sampled LP is infeasible independently in w1(180 samples) and w2(140 samples); rounded rational Farkas `y/1000` gives `q·y=−.0012239837<0`, `min A^Ty=+1.1844e−9>0`, rank137—robust **numerical** obstruction to degree3 orbit-sum Handelman certificate IF float sample evaluations accurate; not exact rational/global proof, not Q<0. No PSD/Gram/SOS/primal/degree4 certificate; w1 restricted dual_error; w2 degree2 sampled only; w4 rank137 nonunique. Q local H `.002224761`, random `.270833>0`, H first-order positive; no counterexample/separating direction. Pod E/L absent; Pod S root absent close; no Θ(C7) proof; corridor unchanged.
