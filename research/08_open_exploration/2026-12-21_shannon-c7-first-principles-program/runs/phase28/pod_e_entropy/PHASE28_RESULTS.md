# PHASE 28 RESULTS — Pod E: n9 3D hitting-plane scan; R2/R_phi stay positive (min R2 .0168677, min Rphi .4326827); R_J/R_full negative again

**Program:** Shannon C7 first-principles program · **Phase:** 28 (goal round 27)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-152`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **No `R2≤0` or `R_phi≤0` found** among **5064 hitting 3D subspaces
   K≤F7^9** (w2: 64 distinct direct-sum reps +5000 greedy random column
   covers padded to9, rank3; sorted-column keys, not signed-perm orbit
   quotient). **`any_R2_le_0=false`, `any_Rphi_le_0=false`.**
   **Min R2 `+.01686774718` at greedy_3113** (columns `[(4,1,1),(2,4,4),
   (6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)]`; Hcube39;
   wt counts `{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2}`; `E[a]=2.801243956`,
   Λ=.311249328, target=1.649547815; **R_J=−.000315682<0** at same plane;
   R_phi=.519132699; R_full=.003175785). **Min R_phi `+.43268273728` at
   greedy_430** (columns `[(5,3,1),(6,5,4),(3,6,2),(5,0,3),(1,3,0),(1,4,4),
   (6,2,0),(3,0,1),(2,0,0)]`; Hcube41; R2=.187077158; R_J=.137854739;
   R_full=.001273647).
2. **R_J and R_full can be negative on n9 hitting crystals:** R_full≤0 on
   3604/5064; min R_full `−.07717714482` at greedy_1 (columns
   `[(0,0,3),(0,0,5),(0,0,6),(5,6,2),(1,4,6),(3,5,5),(2,3,6),(2,5,4),
   (4,3,6)]`; Hcube43; R2=.424640251; R_J=.309302366; R_phi=.680414990).
   R_J≤0 on 5 planes (min `−.000315682` at min-R2 greedy_3113). This is
   consistent with Phase27; R_J/R_full positivity dead as proof routes, not
   H−L/TRMI.
3. **w1 D-trie DP verified** translation-invariant computation:
   `D=K⊥∩{0,±1}^n`, weights `W_d=u^{wt(d)}`, `Z=ΣW_d`, leaf weights `W/Z`;
   reproduced n6 K/K* and n9 direct sums to 1e−12. n9 direct sums:
   `K6+L3` R2 `.271504684115`/R_phi `.481310713513`; `K*+L3`
   R2 `.111998319064`/R_phi `.480685241426`; `L3³` R2 `.243753633266`/
   R_phi `.457471988861`; actual `H−L=6ln7−9lnθ=.882103906111` all; D sizes
   n9 39/33/27; n6 13/11; n3 3. All positive.
4. **w4 independent:** 12 additional hitting planes found via greedy search;
   R2 .2326–.4104 (12 planes), R_phi .5771–.6986, R_J mostly positive, R_full
   negative on several; no R2/Rphi negative; 13 direct-sum constructions
   earlier all positive. Exact rows in w4 output.
5. **Theory/meaning:** 3D hitting K≤F7^9 means 9 column forms ℓ_i∈(F7^3)*
   cover every nonzero vector: at least one ℓ_i(k)∈{3,4}; equivalently
   K∩D9={0}, K⊂A9. Uniform p on K⊥ (117649=7^6 points) exact P9 u1
   minimizer, with translation-invariant conditional trie over D. R2/R_phi
   remain positive on all tested n9 (and n6) crystals; minima now n9
   R2 `.01686774718` (lower than n6 `.0219554322`), n9 R_phi `.432682737`
   (n6 min .296847). No R2/R_phi≤0 counterexample; no all-n proof.

## 1. Audit / missing

w1 exact D-trie DP/values; w2 5064-plane scan and columns/minima; w3 theory;
w4 independent 12-plane search/direct sums; w5 PTC report **PASS 3/3**; w5 docs present and independently verified n6 K/K*/H n3 and n9 direct sums R2/Rphi, H−L `.882103906111`, audited w2 5064 and w4 12 results; no R2/Rphi≤0.
Missing: `R2≥c n` or `R_phi≥c n` or true H−L gap; or find R2/Rphi≤0 hitting
crystal (none in 5064 n9 + n6 4228). R_J/R_full positivity already refuted
on P6/n9; only R2/Rphi live. No invalid support-E L used; no unconditional
Theta bound. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒
TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification unchanged:
K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.
