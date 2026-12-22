# BLOCKER (Phase 28) — n9 3D hitting-plane scan: R2/R_phi stay positive (min R2 .0168677); R_J/R_full negative again; no counterexample to live bounds

**Task:** `task-152` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. n9 3D hitting-plane scan — no R2≤0 / R_phi≤0

w2 scanned **5064 hitting 3D subspaces K≤F7^9** (64 distinct direct-sum reps
+5000 greedy random column covers padded to9, rank3; sorted-column keys, not
signed-perm orbit quotient). **`any_R2_le_0=false`, `any_Rphi_le_0=false`.**

- **Min R2 `+.01686774718` at greedy_3113**, columns `[(4,1,1),(2,4,4),
  (6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)]`; Hcube39, wt
  counts `{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2}`; `E[a]=2.801243956`, Λ
  `.311249328`, target `1.649547815`; **R_J=−.000315682<0 at same plane**;
  R_phi `.519132699`; R_full `.003175785`.
- **Min R_phi `+.43268273728` at greedy_430**, columns `[(5,3,1),(6,5,4),
  (3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)]`; Hcube41;
  R2 `.187077158`; R_J `.137854739`; R_full `.001273647`.
- **R_J and R_full can be negative:** R_full≤0 on **3604/5064**, min R_full
  `−.07717714482` at greedy_1 columns `[(0,0,3),(0,0,5),(0,0,6),(5,6,2),
  (1,4,6),(3,5,5),(2,3,6),(2,5,4),(4,3,6)]` (Hcube43; R2 `.424640251`,
  R_J `.309302366`, R_phi `.680414990`). R_J≤0 on 5 planes (min
  `−.000315682` at greedy_3113). Relaxations only; H−L `.882103906`>0.
- **w4 independent random scan:** 12 distinct 3D hitting planes via
  randomized set-cover (~22s, non-exhaustive): R2 `.135556655–.529991174`
  (min rand7), R_phi `.451954401–.760472522` (min rand7), all positive;
  R_full negative 11/12, min `−.077177145` (rand4/5/10), positive rand9
  `.067908218`. Not exhaustive.

## 2. D-trie DP verified; direct sums positive

w1 exact translation-invariant D-trie (`D=K⊥∩{0,±1}^n`, `W_d=u^{wt(d)}`,
leaf weights `W_d/Z`) reproduced n6 K/K*, n3, n9 direct sums to 1e−12:
- n6 lead K: R2 `.190253473026`, R_phi `.328820050559`, R_J `.105648766899`,
  H−L `.588069270741`; K*: R2 `.030747107975`, R_phi `.328194578473`,
  R_J `−.020398119960`, H−L same.
- n9 direct sums: `K6+L3` R2 `.271504684115`/R_phi `.481310713513`;
  `K*+L3` R2 `.111998319064`/R_phi `.480685241426`; `L3³` R2
  `.243753633266`/R_phi `.457471988861`; H−L `6ln7−9lnθ=.882103906111`;
  D sizes n9 39/33/27; n6 13/11; n3 3. All positive.

## 3. Theory / missing / audit

3D hitting K≤F7^9 = 9 column forms `ℓ_i∈(F7^3)*` covering every nonzero
vector: some `ℓ_i(k)∈{3,4}`; equivalently `K∩D9={0}`, `K⊂A9`. Uniform
`p=uniform K⊥` size `7^6=117649` is exact P9 u1 minimizer; R2/R_phi computed
by trie. R2/R_phi positive on all tested n6/n9 crystals; minima now n9 R2
`.01686774718` (below n6 `.0219554322`), n9 R_phi `.432682737` (n6 min
`.296847`). No R2/R_phi≤0 counterexample; no all-n proof. Missing: `R2≥c n`
or `R_phi≥c n` or true H−L gap; R_J/R_full positivity already refuted.

w1 exact D-trie; w2 5064-plane scan; w4 12-plane independent scan/direct sums;
w3 theory docs present; **w5 PTC report PASS 3/3**, docs present, independently verified n6/n9 direct sums and H−L `.882103906111`, audited w2/w4 results; no R2/Rphi≤0. No invalid support-E L
used; no unconditional Theta bound. If uniform R2≥c n or R_phi≥c n proved ⇒
H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification
unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
global OPEN. Corridor unchanged; EOH out of scope.
