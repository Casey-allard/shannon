# W3 Phase-100 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase100). Scope `runs/phase100/pod_s_spectral/w3_certificate_attack/` only. Pinned Python; no git/installs/pycache/outside writes.

## Independent exact hyperplane residual enumeration
Using full RREF/nullspace over F7 of D_B rows and exact weights U^wt/Z:
- B=n21 D7721: wt≤6 forced span rank11/d13 residual q2=48 functionals → **min outside=.09091898002647507, max zero=.909081019973525**.
- B=n24new D22755: wt≤6 span rank12/d14 q2=48 → **min outside=.09091898002647505, max zero=.909081019973525**.
- B=n30new D355543: wt≤6 span rank16/d19 q3=342 residual branch T=[] → **min outside=.09091898002647508, max zero=.9090810199735249**.
All match w1/w4 Phase100 exact values. Bmax=.0049956457777926; all residual minima >Bmax (~18.2×).

## n30 completion including weight7 gap
Weight6 forcing fails globally (30 rows, individual mass .00154378, budget allows k=3 missed), so n30 needs branch handling subsets T≤3 missed weight6 rows. **w1 Phase100 exact branch certificate completed:** forced weights0,3,4,5 span rank9; **146 branches,348,342 functionals,48 candidates after weight7 budget, min outside .09091898002647508 (T=[] alpha[0,0,1])**, matches our independent T=[]342 residual to≤1e−16; `rigorous_min_outside_gt_Bmax=True`, `rigorous_max_zero_upper_bound=.9950043542222073` (seconds4.28). Our independent enumeration confirms minimizer/residual; w1 full branch enumeration closes weight7 gap. **Complete certificate:** every nonzero β on span(D_B) has outside mass >Bmax=.004995645777793 for n21,n24new,n30new; rigorous global zero-mass upper bound **.995004354222207**; forced-compatible residual max zero **.909081019973525** (observed max). No weight7 exception remains for no-go.

## Rank≥2/3 U no-go
Gain-budget: E≥R0−delta A+cB, A=q(±t*),B=other nonzero, c=.055886067; beating gamma requires B<Bmax=.004995645778. If rank U≥2 and t*∈imU choose β on imU with β(t*)=0 and β∘U nonzero; rows outside ker(β∘U) have mass>Bmax and map outside ±t*, so A≤1−B,cost>R0−delta p*=gamma. If t*∉imU, A=0,E≥R0>gamma. Rank≥3 has rank2 quotient containing t*, same bound. Rank1 handled Phase98/99: B=n21 best .04507628644>, n30new .04507590835>; n24new w1 Phase99; exact baseline .045075458809145327895 only rounding-level below rounded target. A=n12 ideal min rate .046294699>gamma; cannot beat. No counterexample/rate<gamma.

## Files / limits
README.md,submission.md/json,scripts/01_hyperplane_check.py,outputs/01_hyperplane_check.json/log. Independent residual enumeration complete; n30 full 146-branch exact enumeration completed by w1 and cross-checked by our minimizer/residual; not re-enumerated independently branch-by-branch here. Recurrence-only; no Θ overclaim/no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
