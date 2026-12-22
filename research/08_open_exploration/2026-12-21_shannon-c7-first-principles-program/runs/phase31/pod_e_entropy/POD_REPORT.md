# POD E REPORT — Phase 31 (goal round 30): H-periodic coset simplex at n9 best-R2 plane; all342 pairwise minima vertices; R2/Rphi positive; full SLSQP uncompleted

**Program:** Shannon C7 first-principles program · **Phase:** 31 (goal round 30)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-161`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Family/quotient and vertices

K n9 best-R2 rows `(4,5,0,2,5,1,1,0,0)`, `(5,3,4,5,5,6,6,1,1)`,
`(0,0,0,0,0,0,1,2,3)`; H=K⊥ size117649, quotient G/H≅F7³ size343;
`p_q(x)=q(Kx)/|H|` H-periodic, Fourier support K⊂A9 ⇒ p_q∈P9 all q (w3).
**All343 vertices q=δ_s** uniform affine cosets translates: **R2
`+.006290758767102833`, R_phi `+.5164315747890063`, R_J
`−.020822570099733`, R_full `.003175785`, E[a]=2.801243955546, target
1.649547815037, H−L `.882103906111`.** THIS K's Rphi `.516431574789`;
global n9 Rphi min `.429682791149` is a DIFFERENT plane (corrected).

**Correct evaluator:** X syndrome s~q(s); row s weights `q(s+Kd)W_d/Z0`,
d∈D9 19683 offsets; all343 syndromes supported counts39–65;
`Z0=2.41597735261586` constant. Single-trie q(Kd)W/Z0 is only row s=0;
invalid general q. Uniform q: R2 `6.33239469706435`, Rphi
`6.65939601972818` (=9×uniform n1 `.703599411/.739932891`).

## 2. All342 pairwise mixtures: minima at vertices, no negative

w2 scanned all342 nonzero g for q=(1−t)δ0+tδg, 21-point t grid+Brent 1D =
**19,494 evals**. **`any_R2_le_0=False`, `any_Rphi_le_0=False`; per-g minima
all at t=0 vertices `.006290758767/.516431574789`; mixtures increase.**
Max R2 `1.001204752295` g=(3,5,6),t=.5; max Rphi `1.361423107694` g=(1,0,0),
t=.5. w1/w5 check g=(1,0,0),t=.5 true R2 `.9549758168`, Rphi `1.3614231077`;
w5 sampled60 positive (min R2 `.255556389`, min Rphi `.770501813`).

## 3. Full343-simplex optimization PARTIAL

w4 corrected evaluator: 10 vertices+uniform baseline; **8 dense Dirichlet**
(alpha .03,.1,.3,1): R2 `3.93984–6.09097`, Rphi `4.38743–6.44445`; **5 dense
perturbations around vertex0** eps .02,.05,.1,.2,.5: R2 `.151824509,
.366517613,.726872519,1.436583713,3.378015225`; Rphi `.687647208,
.914227379,1.262762922,1.981725117,3.869622628`. All above vertex baseline.
**SLSQP/projected-gradient multi-start NOT completed** (dense eval ~2–3s;
earlier script error); full simplex optimum unproven. w3 no concavity
theorem/analytic optimum/obstruction to R2≤0.

## 4. Audit / missing

w1 corrected quotient evaluator/vertices; w2 all342 pairwise scan; w3
quotient theory; w4 partial dense simplex; w5 PTC **PASS 4/4** docs present;
all w1–w5 docs present. Missing completed multi-start full-simplex
SLSQP/projected optimization and analytic proof/obstruction; no R2/Rphi≤0 in
vertices/all342 pairwise/dense samples; no all-n proof; no unconditional Theta
bound; no invalid support-E L. R_J/R_full already refuted; R2 tiny margin
`.00629`, Rphi robust `.51643` at this K. If uniform R2≥c n or Rphi≥c n
proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global
certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%);
p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
