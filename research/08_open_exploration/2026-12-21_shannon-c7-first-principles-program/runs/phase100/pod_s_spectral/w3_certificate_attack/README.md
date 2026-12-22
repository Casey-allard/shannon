# Pod S / W3 Phase 100 — independent hyperplane certificate audit + rank≥2 no-go

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase100; parent `c7-pod-s`) |
| scope | `runs/phase100/pod_s_spectral/w3_certificate_attack/` only |
| status | complete audit: independent residual enumeration for B=n21,n24new,n30new gives **min outside mass .090918980026475** (max zero .909081019973525) matching w1/w4; **all three rigorous outside>Bmax=.004995645777793**, so global hyperplane zero-mass upper bound =1−Bmax=**.995004354222207**; n30 w1 exact branch enumeration completed (146 branches,348342 functionals,48 candidates); rank≥2/3 A=n21 maps excluded on B n21,n24new,n30new; A=n12 ideal>.gamma; no rate<gamma candidate |

## 0. Exact certificate constants (same spectra as Phase99/100)

R21 coset table: c=0 R0=.946897810168119; c=±1 Rmin=.946302473908208; c=±2 1.025850155424488; c=±3 1.070974171844177. Only ±t* below R0. Rhigh=1.002783877191796 is smallest coset aboveR0; c=Rhigh−R0=.055886067023682; p*=.5260475418008436; delta=R0−Rmin=.000595336259905821; **Bmax=delta(1−p*)/(delta+c)=.0049956457777926**. Gain-budget theorem: for distribution q over F7^7, E≥R0−delta A+c B, A=q(±t*), B=q(other nonzero); beating gamma=R0−delta p* requires delta(A−p*)>cB; A≤1−B ⇒ necessary B<Bmax.

## 1. Independent hyperplane residual enumeration

For each B distribution on span(D_B) (rank d), functionals β nonzero on span; p_B=U^wt/Z. If β vanishes on forced low-weight span S, enumerate all functionals in S^⊥ via RREF/nullspace coordinates; outside mass=Σ p rows [β·y≠0]. Script `scripts/01_hyperplane_check.py` does RREF of all rows, nullspace, exhaustive enumeration.
* **B=n21 D7721**: forced rows wt≤6 (41 rows) span rank11 of d13 ⇒ residual q=2 ⇒ 48 functionals. **min outside=.09091898002647507, max zero=.909081019973525**.
* **B=n24new D22755**: wt≤6 (49 rows) span rank12 of d14 ⇒ q=2 ⇒48 functionals. **min outside=.09091898002647505, max zero=.909081019973525**.
* **B=n30new D355543**: wt≤6 (55 rows) span rank16 of d19 ⇒ q=3 ⇒342 functionals in residual branch T=[] (all weight6 inside). **min outside=.09091898002647508, max zero=.9090810199735249**.
Matches w4 Phase100 exact hyperplane gap output n21/n24 (.09091898/.90908101997) and w1 n21/n24 exact; all residual minima >Bmax by factor~18.2.

## 2. n30new completion / all-weights certificate

* Our independent residual enumeration (T=[]) covers all functionals vanishing on wt≤6 span. Weight6 forcing is **not valid for all β** (30 rows wt6, individual mass .00154378, budget allows k=3 missed rows; robustness fails); need handle subsets T of ≤3 weight6 rows missed.
* **w1 Phase100 completed exact n30 certificate** (`w1_hyperplane_bounds/outputs/02_n30_certificate.json`): forced weights0,3,4,5 (span rank9); enumerated weight6 miss subsets/branches; **146 branches, 348,342 functionals**, only **48 candidates after weight7 budget**, **min outside found .09091898002647508**, info T=[] alpha[0,0,1] v=[...], matches our residual minimum to≤1e-16. `rigorous_min_outside_gt_Bmax=True`, `rigorous_max_zero_upper_bound=.9950043542222073`, seconds4.28. Our independent T=[] branch confirms the minimizer and the bound; full 146-branch w1 enumeration cited as completion of weight7 robustness gap.
* **Complete certificate statement:** for every nonzero β on span(D_B), outside mass >Bmax=.004995645777793 for B=n21,n24new,n30new. Therefore every β has zero mass <1−Bmax=.995004354222207. For the forced-compatible residual functionals exact max zero is .909081019973525; functionals missing forced low rows are only bounded by the Bmax certificate (outside>Bmax), so the rigorous global upper bound is .995004354222207, while observed/residual maximum is .909081019973525. The certificate is sufficient to exclude rank≥2 maps; no weight7 or higher exception remains for the no-go (w1 all-branch n30; residual exact n21/n24).

## 3. General rank≥2/3 U no-go

Gain-budget argument: let B distribution, U rank r≥2, A=n21. If t*∉im(U), then no row maps to ±t*, A=0, E≥R0 > target single rate. If t*∈im(U), choose a nonzero linear functional β on im(U) with β(t*)=0. Since rank U≥2, β∘U is nonzero on D_B (need U^T β≠0; β vanishing on t* only not entire image; if im(U) dimension≥2 choose β not vanishing entire im). H=ker(β∘U). Rows y∉H have Uy∉span(t*), hence t=−Uy is nonzero and not±t*, so B-mass on them ≥ outside mass of β∘U >Bmax. Then A≤1−Bmass; E≥R0−delta A+cB ≥R0−delta(1−B)+cB =R0−delta+(delta+c)B >R0−delta+delta(1−p*)=R0−delta p*=target (since B>Bmax). So E>target; rank≥2 cannot beat gamma. Rank≥3 part: any rank r≥3 image contains a rank2 quotient containing t*; same witness β; bound applies. Rank1 U maps handled by Phase98/99 exhaustive/structured searches on B=n21/n30new (and w1 Phase99 for n24new); best single-col on B n21 rate .04507628644>gamma, n30new .04507590835>gamma; baseline at fixed p* exact .045075458809145327895 (rounding-level below rounded gamma only). **A=n12**: ideal min coset rate .555536385034/12=.046294699>gamma for all U; cannot beat. **A=n42/n63** analyzed Phase98/99; no verified lower.
* No counterexample / no candidate rate<gamma found. General exhaustive coverage: explicit B n21,n24new,n30new; rank1 searches Phase98/99; rank≥2 excluded by hyperplane theorem; rank≥3 same; A=n12 ideal bound; other A ideal bounds >gamma per Phase98/99.

## 4. Refutation of earlier certificate gap / stale issues

* Phase99 w1 certificate forced weights≤6 but weight7 robustness failed; that was **not** a counterexample, just incomplete proof. Phase100 w1 branch enumeration closes n30; our residual enumeration independently verifies min. n21/n24 residual dim2 48 functionals complete; n30 residual branch matches.
* Earlier Phase98/99 lower bounds using minR42+minR21 were too optimistic for pure-kernel B=n21 (Phase99 w3 corrected); w2 Phase99 structured minima confirm no rate<gamma. No fake rates retained.
* Recurrence-only; no Θ overclaim/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 5. Files

* `scripts/01_hyperplane_check.py` → `outputs/01_hyperplane_check.json` (+log): independent residual enumeration n21/n24new/n30new, w1 n30 certificate cross-check, rank≥2 no-go summary.
* Read-only citations: Phase99 w1/w4 hyperplane outputs, Phase100 w1 n30 exact branch certificate, Phase100 w4 gap; Phase98/99 w2/w3 rate results. No writes outside scope.
