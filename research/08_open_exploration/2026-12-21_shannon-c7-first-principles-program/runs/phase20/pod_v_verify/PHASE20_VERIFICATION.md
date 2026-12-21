# PHASE20_VERIFICATION — Pod V independent audit (Phase 20 / goal round 19)

**Campaign:** research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/ · **Phase:** 20 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-131` (`solve-p20-v`)

All Phase-20 Pod V writes under `runs/phase20/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

## 0. Bottom line

**Any complete proof of Shannon capacity of C7 in Phase-20 material? NO.** Certified corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

### 1. CRITICAL correction: c_cap and mixture R_full were spurious — retracted
- Phase-20 brief’s “CRITICAL target update” `c_cap=.0191498317`, from mixture `R_full=.11489899`, is **WRONG/RETRACTED**. Mixture `p=.8 uniform(H×H)+.2 uniform(H2×H2)`, H=ker((1,2,3)·x), H2=ker((1,2,4)·x), supports2401 each, overlap49, union4753; feasible P6 (W6p row mass constant m=θ^{−6}=`.000749899526196`).
- **Correct:** C_full=`.19988563948796` (own recompute `.19988563948794574` matches w1), target=μln(1/u1)=`1.206808258269`, Λ=`.341564751681`, **R_full=`.40320162026673`**, R_full/6=`.06720027004445 > c_H=.02708373702955`; R_full−6c_H=`+.2406992>0`. EZ=`.181015374163`, R_rep=`.502365052926`; roots at c_H A `.711868`/B `.786078`<1.
- **H remains tightest tested per-coordinate R_full** `.08125121/3=.027083737`; H×H `.16250242/6` same saturation; mixture far ABOVE H. **c_H stands, no c_cap reduction needed.**
- Root cause old Cbug `.266679625`/Rbug `.114898988`: Phase-19 c7-e-w2 `01_bellman.py` rowmix entries `w1*w2*p6[y]` already include p_y, analyze() multiplies p[y] again ⇒ weights ∝p_y²W, row sum≠m; Λ/target computed separately correct. Early Phase-20 Pod-V w2 script240 used W once not W² ⇒ Cfull `.381298123`/R_full `−.2426345` **false negative invalid**; w2 corrected receipt241 `.403201620267`. Corrected mixture λ-grid endpoints minimum `.16250242`; no lower cap. Phase-19 record `.11489899→.40320162`; conclusion “mixture positive/no R_full≤0/counterexample” stands. Root Pod E retracts c_cap at18:12:42.

### 2. Bellman potentials — finite-DAG harmonic equivalence only; no strict V/ρ proof
- W_A(π)=E[∏remaining C_j|π], W_B(π)=E[∏remaining q_j(Y_j)|π] are harmonic T W=W (eigenvalue1), W(terminal)=1. V_ρ(π)=ρ^{−(n−i)}W(π) gives `TV_ρ=ρ³V_ρ` exactly, terminal1, root=E[Z]/ρ^n (A) or C_full/ρ^n (B)=exp(−R+cn).
- Converse: nonnegative super-solution TV≤ρ³V, V(terminal)≥1 ⇒ Eproduct·V(terminal)≤ρ^nV(root); with V(root)≤1 gives R≥cn. Minimum root over super-solutions terminal≥1 is exactly Eproduct/ρ^n; normalized certificate iff R≥cn. **Arbitrary-V Bellman LP is equivalent/reformulation of target**, not independent shortcut.
- Operators: A(C_j) controls E[Z]/R_rep; B(q_j(Y_j)) controls C_full/R_full; A≠B at p2 etc.
- At c_H, all tested roots≤1. Fixed E w1 LP min roots equal exact backward harmonic Eproduct/D to≤6e−15: p1 `.8370125904`; p1² `.7005900764`; p2 A `.8192297677`/B `.8132252061`; S20 A `.861070`/B `.855459`; p1³ `.5864027146`; p1⊗p2 A `.6857056300`/B `.6806797363`; H `1.0`; Hdef `.91817265`; uniform `.1313950268`; S62 A `.8591732202`/B `.85187114`; S65 A `.8434432368`/B `.83674678`; p* A `.8633163594`/B `.85462118`; p2² A `.67113742`/B `.66133524`; p1²⊗p2 A `.57394425`/B `.56973752`; S20² A `.74144216`/B `.73180953`; p1⁴ `.49082646`; corrected mixture A `.711868`/B `.786078`; H×H≈1 saturation. H×H float `1.0000000178` tolerance only.
- Nonconstant harmonic V ranges: H[1,1]; Hdef[.91817,.91817]; p1³[.07954,1.64022] root.58640; p1⊗p2 VA[.13215,1.35870]/VB[.12406,1.35545]; S62 VA[.31998,1.40364]/VB[.27252,1.40364]; S65 VA[.26852,1.41870]/VB[.24466,1.41870]; p* VA[.16255,1.32299]/VB[.14732,1.32299]. Individual V(prefix) can exceed1 while weighted root≤1; V=1 fails pointwise p1⁴/p1⁶ future x=5 triple M=1>ρ³(p1)=.609673 ratio1.64022 while harmonic V fixes it.
- No p-independent low-degree V with root≤1 found; full indicator basis includes exact V_ρ, so no “no linear-indicator potential” theorem; restriction meaningful only low-dimensional features. **No strict contraction/uniform proof; no positive-prob cycle/path R_rep/R_full≤0 after correction; no counterexample.**
- Artifacts: E w1 early LP sign bug reversed constraint (`A[0,0]=1,A[0,1:]=−w/D,b=0` gave Vroot≤avg instead of super-solution Vroot≥avg) ⇒ spurious min_root0/negative slack all points; fixed before final, not certificate; harmonic roots correct. w2 script `01_potential_mixture` passed H1,H1 so “mix” label pure H×H; stale ccap_old `.01914983`/`01_potential_mixture.json` ignored. Root Pod E corrected.

### 3. SOS/Handelman — no actual certificate, no LP/SDP run, no dual gap/separation
- Pod S root17:11:51 verdict: **NO actual SOS/Handelman certificate, no rigorous dual gap, no explicit separating direction/counterexample Q_C0*<0 found.**
- Q_C0/m²=1−lnC0−C_full/C0−target≤R_full; C0*=w3 `.4048817698891116` / w4 `.40488174868787347`. Sampled normalized Q_C0*: H min `+.002224761133`, p_outer `+.002224761133` tie, H×H `+.150591718695`, uniform3 `+.856718363490`, uniform6 `+.03989162`, p1 `+.013350214758`, p2 `+.161684483225`, p1³ `+.607570691353`, p1⊗p2 `+.463269210799`; w4 C0* H `+.002224737484` min, p_outer `+.002224811201`.
- At C0=C_H: p_outer `−.357164874894` (C0-choice failure; R_full2.18475>0); C0=1 H−.03788423. C0* known-benchmark maximin not global.
- **H first-order optimal** on P3 feasible tangent cone via analytic gradient tangent LP min∇Q(H)·d=`+2.514626657775>0` (HiGHS optimal, residual7.3e−13); along minimizing direction d_H Q `.002224761→.11700703` at t=.05; w4 H→uniform rises; random P3 vertices/mixtures/coset lines positive (30 random vertices min .44569); SLSQP near H returns H status4 boundary; **no full Hessian/global B&B proof; first-order only.**
- **NO Handelman/SOS SDP solved:** w1 NO actual symmetry-reduced SOS/Handelman certificate/dual gap; Handelman LP NOT RUN; group G=F7³⋊signed perms order16464; monomial orbits degree0..3 `[1,1,20,564]`, cumulative586 nonnegative orbit coefficients; G-invariant equality constraints NOT assembled; no PSD matrices/objective/gap/dual/separation vector; nonsymmetric degree3 C(346,3)=6,843,880; dense quartic Gram M=59,340 monomials/1,760,647,470 entries (1.76e9) not run; translation invariant blocks342×173+174=5,162,667; hyperoct reduction not built; w4 ambient monomial orbits d0..d6 `[1,1,20,564,38276,2501992,143834916]`; 343 positivity multipliers p_i≥0 missing; Q cubic not homogeneous; even P3 proof would not cover nonproduct P6.
- No exact rational/PSD/SOS/Handelman/dual certificate, no interval B&B/rigorous global bound, no Q_C0*<0 counterexample. C0* passes all known benchmarks incl uniform6/p_outer; known points do not refute fixed-C0. Tangent route open; no R_full≤0 counterexample; no Theta(C7) bound.

### 4. Hygiene / carried
- Pod E w1 created `scripts/__pycache__/entropy_lib.cpython-315.pyc` (pycache violation in Pod E scope, flagged by w5; not Pod V writes, not deleted); Pod S w3 `outputs/d_H.npy` binary noted; **no Pod V pycache**.
- Carried: Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; R_full/R_J/R2/Rφ valid positive tested H min `.0812512111`, H×H `.16250242=2H`; R_full/R2 nonordered; w5 raw4.439 witness invalid normalized w2 example R_full1.01614>R2.93996; R_J/R_full direct search no feasible≤0/below-H; SLSQP slack not counterexample; n6 outer p_outer R_J2.239112264/R_full2.184750498 above H×H; dense outer R_J not computed. m4 Q_H² product225 best/no code≥226/α∈[225,299] open (no Phase20 update; Pod A/L/T absent); α(Q_H²)=21 old Q3 exact; m4 Phase13 alpha valid (five exact,0112∈{14,15}); α(C₇⁴)=108 never upper (authority108–112,Lean114); Phase12 B&B LB1/16 invalid true0; Phase11 rational lower `.0908519569864053` valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weak TRMI/collision/PZ open/unrefuted. **No θ-tightness/Θ(C7) bound; NO complete proof.**

**Ledger: 29 entries, 0 solution claims** = 7 lead-curated + w2 6 + w3 5 + w4 7 + w5 4 (w1 audits in `P20-W1-REPRO`). Classes `VALID_FRAGMENT=17`, `OPEN=3`, `OTHER=2`, `REFUTED=3`, `CONDITIONAL=1`, `PRIOR_ART=2`, `OVERCLAIM=1`. Phase20 dirs Pod E/S/V; no Pod A/L/T; Pod E root corrected18:12:42 (PHASE20_RESULTS/BLOCKER/LEDGER/ROSTER); Pod S root complete17:11:51; all five worker submissions present/integrated (w2 six and w4 seven arrived18:14).

## 1. Corrections register
- c_cap `.01914983`/mixture R_full `.11489899` spurious/retracted; correct `.403201620267`, per-n `.067200270044>c_H`; H remains tightest tested; c_H stands. Cause Phase19 w2 double-counted p_y; old Cbug reproduced. Peer early W¹ script false negative `−.2426345` invalid. Phase19 record `.11489899→.40320162`.
- Bellman finite-DAG equivalence only; W harmonic eigenvalue1; scaled equality; arbitrary super-solution equivalent target; all roots≤1 at cH equal harmonic to≤6e−15; H/H×H saturation; no strict/low-degree V/ρ proof/certificate; early LP sign bug fixed; w2 script label bug/stale fields ignored.
- SOS/Handelman: no certificate/LP/SDP run/PSD/rational matrices/objective/gap/dual/separation; Handelman 586 orbit vars unassembled; dense quartic Gram not run; positivity multipliers missing; Q_C0* sampled positive; H first-order tangent LP only; no Q<0 counterexample; no global proof.
- C0* covers known benchmarks incl uniform6/p_outer; earlier “no fixed C0 across n6” (Phase19) corrected; known points do not refute fixed-C0.
- Carried Phase15/16/18/19 results remain; no108 upper; no new Q_H² claims.

## 2. Worker inventory (Phase 20)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 115 files README/submission/scripts/outputs; manifest `886d9210…` 111 files; ALL_PHASE20_SELFTESTS_PASSED, PHASE20_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Mixture corrected `.403201620267`/c_cap spurious; harmonic/LP roots at cH; no strict V/ρ; SOS/Handelman no certificate; no proof |
| **c7-v-w2** | 6 entries arrived18:14, README/submission/scripts/outputs | Mixture bug root cause/corrected receipt241; finite-DAG equivalence; LP potential numerics positive; no uniform contraction/SOS cert; root doc audit; no proof |
| **c7-v-w3** | 5 candidates, README/submission/scripts/outputs | No SOS/Handelman certificate/dual gap/separation; finite-DAG equivalence; mixture corrected; no proof |
| **c7-v-w4** | 7 candidates arrived18:14, README/submission/scripts/outputs | Mixture corrected independently `.403201620267`; Bellman harmonic/LP roots; SOS no cert/local tangent only; no proof |
| **c7-v-w5** | 4 candidates, README/submission/scripts/outputs | Independent mixture check `.403201620267`; Bellman roots; SOS/Handelman null certificate audit; hygiene; no proof |

All five worker submissions integrated. No Pod V `__pycache__`/`.pyc` remained.
