# PHASE 31 RESULTS — Pod E: H-periodic coset-simplex at n9 best-R2 plane; all 342 pairwise mixtures have minima at vertices; R2/Rphi positive; dense simplex samples above vertex; full SLSQP uncompleted

**Program:** Shannon C7 first-principles program · **Phase:** 31 (goal round 30)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-161`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **H-periodic family for n9 best-R2 plane K** rows `(4,5,0,2,5,1,1,0,0)`,
   `(5,3,4,5,5,6,6,1,1)`, `(0,0,0,0,0,0,1,2,3)`: H=K⊥ size117649,
   quotient G/H≅F7³ size343; `p_q(x)=q(Kx)/|H|`, q∈Δ343; Fourier support
   K⊂A9 ⇒ every p_q∈P9 face. **All 343 vertices q=δ_s (uniform affine coset
   of H) are translates and give identical values: R2
   `+.006290758767102833`, R_phi `+.5164315747890063`, R_J
   `−.020822570099733`, R_full `.003175785`, E[a]=2.801243955546,
   target=1.649547815037, H−L `.882103906111`.** **Correction:** THIS K's
   Rphi is `.516431574789`; global n9 Rphi min `.429682791149` is a DIFFERENT
   n9 shear plane (flagged w3/w5; brief conflation corrected).
2. **Correct quotient evaluator (w1/w3/w4/w5):** X syndrome s~q(s); row at s
   has weights `q(s+Kd)W_d/Z0` for d∈D9={0,±1}^9 (19683 offsets; all343
   syndromes supported, offset counts39–65), `Z0=2.41597735261586` constant.
   A single trie with weights q(Kd)W_d/Z0 is only row s=0; invalid for
   general q. Correct X-averaged evaluator averages conditional collision
   sequences over X syndromes weighted q(s). w1 all343 vertices verified;
   uniform q gives R2 `6.33239469706435`, Rphi `6.65939601972818` (=9×
   uniform n1 `.703599411/.739932891`), R_J 6.332394697.
3. **w2 ALL 342 pairwise coset mixtures scanned:** q=(1−t)δ0+tδg, nonzero
   g∈G/H; 21-point t grid + Brent 1D per g = **19,494 evaluations**.
   **No R2≤0, no Rphi≤0.** Per-g minima are all at t=0 vertices
   `R2=.0062907587671`, `Rphi=.516431574789`; mixtures increase above vertex
   baseline. Max R2 `1.001204752295` at g=(3,5,6),t=.5; max Rphi
   `1.361423107694` at g=(1,0,0),t=.5. w1/w5 check g=(1,0,0),t=.5 true
   R2 `.9549758168`, Rphi `1.3614231077` (matches); w5 sampled60 mixtures
   all positive (min R2 `.255556389` g=(0,0,1),t=.9; min Rphi `.770501813`
   g=(1,0,2),t=.1).
4. **Full 343-simplex optimization PARTIAL (w4):** corrected evaluator; 10
   vertex reps baseline; uniform q baseline; **8 dense Dirichlet** samples
   (alpha .03,.1,.3,1): R2 `3.93984–6.09097`, Rphi `4.38743–6.44445`;
   **5 dense perturbations around vertex0** eps .02,.05,.1,.2,.5: R2
   `.151824509,.366517613,.726872519,1.436583713,3.378015225`; Rphi
   `.687647208,.914227379,1.262762922,1.981725117,3.869622628`. All above
   vertex baseline. **SLSQP/projected-gradient multi-start was NOT completed**
   (dense eval ~2–3s; w4 partial ~31s; earlier script error); full-simplex
   optimum unproven. w3: no concavity theorem/analytic optimum; no pairwise
   or full proof; no negative found.
5. **w3 theory:** p_q Fourier support K (W eigenproduct0 on K\{0}), constant
   mode Wp=θ^-9 1 ⇒ exact P9 u1 minimizer. Quotient trie reduction; all343
   vertices equal; uniform q=R2/Rphi9×uniform n1; pairwise mixtures appear to
   increase above vertices; no analytic obstruction to R2≤0 proved. R2
   margin tiny `.00629`; Rphi robust `.51643` at this K. R_J/R_full
   positivity already refuted; only R2/Rphi live; no negative in this family.

## 1. Audit / missing

w1 corrected quotient evaluator/vertices/uniform; w2 all342 pairwise scan;
w3 quotient theory; w4 partial dense simplex (SLSQP uncompleted); w5 PTC
**PASS 4/4** (`quotient.vertices_uniform_H`; `quotient.uniform_q`;
`quotient.sampled_pairwise_mixtures`; `audit.phase31_inventory`) docs
present; w1–w4 docs present. **Missing:** completed multi-start full-simplex
SLSQP/projected optimization and analytic proof/obstruction; no
R2/Rphi≤0 counterexample in vertices/all342 pairwise/dense samples; no
all-n proof; no unconditional Theta bound. No invalid support-E L. If uniform
R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via
Phase-7. Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
