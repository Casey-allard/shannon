# POD E REPORT — Phase 28 (goal round 27): n9 3D hitting-plane scan; R2/R_phi stay positive (min R2 .0168677, min Rphi .4326827); R_J/R_full negative again

**Program:** Shannon C7 first-principles program · **Phase:** 28 (goal round 27)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-152`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. n9 3D hitting-plane scan — no R2≤0 / R_phi≤0

w2 scanned **5064 hitting 3D subspaces K≤F7^9** (64 distinct direct-sum reps
+5000 greedy random column covers padded to9, rank3; sorted-column keys, not
signed-perm orbit quotient). **`any_R2_le_0=false`, `any_Rphi_le_0=false`.**
- **Min R2 `+.01686774718` at greedy_3113**, columns `[(4,1,1),(2,4,4),
  (6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)]`; Hcube39, wt
  counts `{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2}`; `E[a]=2.801243956`, Λ
  `.311249328`, target `1.649547815`; **R_J=−.000315682<0 same plane**;
  R_phi `.519132699`; R_full `.003175785`.
- **Min R_phi `+.43268273728` at greedy_430**, columns `[(5,3,1),(6,5,4),
  (3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)]`; Hcube41;
  R2 `.187077158`; R_J `.137854739`; R_full `.001273647`.
- **R_J and R_full negative:** R_full≤0 **3604/5064**, min R_full
  `−.07717714482` at greedy_1 columns `[(0,0,3),(0,0,5),(0,0,6),(5,6,2),
  (1,4,6),(3,5,5),(2,3,6),(2,5,4),(4,3,6)]` (Hcube43; R2 `.424640251`,
  R_J `.309302366`, R_phi `.680414990`). R_J≤0 on 5 planes (min
  `−.000315682` at greedy_3113). Relaxations only; H−L `.882103906`>0.
- **w4 independent random scan:** 12 distinct 3D hitting planes via
  randomized set-cover (~22s, non-exhaustive): R2 `.135556655–.529991174`
  (min rand7), R_phi `.451954401–.760472522` (min rand7), all positive;
  R_full negative 11/12, min `−.077177145` (rand4/5/10), positive rand9
  `.067908218`; not exhaustive.
- **w3 own random 120000 trials / 24 indecomposable hitting K** (D size33–47):
  min own R2 `.154401`, min Rphi `.470683`, no violations; PG(2,7) covering
  formulation: 57 points/342 vectors, hitting iff each projective point's nine
  coordinate values cover all3 classes F7*/±, iff `K∩{0,±1,±2}^9={0}`, 18
  affine hyperplanes `ℓ_i=±3` cover K\{0}.

## 2. D-trie DP verified; direct sums positive

w1 exact translation-invariant D-trie (`D=K⊥∩{0,±1}^n`, `W_d=u^{wt(d)}`,
leaf weights `W_d/Z`) reproduced n6 K/K*, n3, n9 direct sums to 1e−12:
n6 K R2 `.190253473026`, R_phi `.328820050559`, R_J `.105648766899`, H−L
`.588069270741`; K* R2 `.030747107975`, R_phi `.328194578473`, R_J
`−.020398119960`; n3 R2 `.081251211089`, R_phi `.152490662954`; n9 `K6+L3`
R2 `.271504684115`/R_phi `.481310713513`; `K*+L3` `.111998319064`/
`.480685241426`; `L3³` `.243753633266`/`.457471988861`; H−L
`6ln7−9lnθ=.882103906111`; D sizes n9 39/33/27; n6 13/11; n3 3. All positive.

## 3. Theory / missing / audit

3D hitting K≤F7^9 = 9 column forms `ℓ_i∈(F7^3)*` cover every nonzero k (some
`ℓ_i(k)∈{3,4}`); `K∩D9={0}`, `K⊂A9`; uniform `p=uniform K⊥` size
`7^6=117649` exact P9 u1 minimizer; R2/R_phi via D-trie. R2/R_phi positive on
all tested n6/n9 crystals; minima now n9 R2 `.01686774718` (below n6
`.0219554322`), n9 R_phi `.432682737` (n6 min `.296847`). w3 mechanism: R_J
Jensen-before-log inflated by high-collision/deterministic tails; R2 pointwise
log and Rphi exact φ stronger; R2 margin tiny, Rphi robust; Rfull/RJ positivity
refuted as uniform targets; R2/Rphi unrefuted.

Missing: `R2≥c n` or `R_phi≥c n` or true H−L gap; or find R2/Rphi≤0 hitting
crystal (none in 5064 n9 + n6 4228 + w3 24 indecomposable + w4 12). No invalid
support-E L used; no unconditional Theta bound. w1 D-trie; w2 5064 scan; w3
theory/PG covering/24 indecomp; w4 12 random planes; **w5 PTC report PASS 3/3**, docs present; w5 independently verified n6 K/K*/H n3 and n9 direct sums R2/Rphi, H−L `.882103906111`, audited w2 5064 and w4 12 results; no R2/Rphi≤0. If uniform
R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via
Phase-7. Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
