# PHASE 8 RESULTS — Pod E: entropy-gap lemma H(p)>=(17/16)L_n for window global minimizers

**Program:** Shannon C7 first-principles program · **Phase:** 8 (goal round 7)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-88`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Exact/certified where marked else
lab/numeric; natural logs.

---

## 0. Bottom line

1. **No proof of the entropy-gap lemma `H(p)>=(17/16)L_n` (or `H>=(2/3)n ln7`,
   or its H2/collision sufficient form) was obtained. No certified-global
   violation was found.** All known window candidates satisfy both floors and
   the sharper H2/collision forms; outside-window crystals fail.
2. **Exact reductions verified (w1, w5 independent soon):**
   - `I_q=L_n−n Lambda_n ln(1/s) <= L_n`, so
     **`H>=(17/16)L_n` ⇒ `nDelta=H−L_n>=L_n/16>=I_q/16` ⇒ TRMI(1/16)**
     (Phase-7 integration then gives conditional `Theta<=3.3141480544`, and any
     positive uniform beta would give `Theta<theta`). Conditional only.
   - `H>=H2=L_n+ln(1/q_x)`; so a sufficient H2 floor is
     **`H2>=(17/16)L_n` ⇔ `q_x<=m_n^{1/16}` ⇔ `||p||^2<=m_n^{17/16}`**.
   - Constant-floor form: `H>=(17/16)n ln theta=1.27421575 n` implies the target
     (`L_n<=n ln theta`); `H>=(2/3)n ln7=1.29727343 n` is stronger and implies
     both target and `TRMI(beta0)` with `beta0=.0817265570919272>1/16`.
     Any `H>=L_n+c n` gives `TRMI(beta)` with `beta<=c/ln theta`; beta=1/16
     requires `c>=ln theta/16=.07495386797`.
   - u1-face H2 floor `||p||^2<=7^{-2n/3}` (equivalently `H2>=(2/3)n ln7`) from
     phase 7 is **u1 face only** and does NOT automatically extend to s>u1
     global minimizers; s>u1 is a separate missing lemma.
3. **Tightest known point is the u1 hyperplane (and direct sums H×H n=6), which
   SATURATES the stronger H/H2 floors and has the smallest H−L gap:**
   n=3 `H=H2=ln49=(2/3)*3 ln7=3.89182030`, `L_n=3ln theta=3.59778566`,
   `H−(17/16)L=+.06917303`, `H2−(17/16)L=+.06917303`,
   `||p||²=1/49=.02040816 <= m^{17/16}=.02186983` (margin `.00146167`),
   `q_x=.74525068 <= m^{1/16}=.79862674` (margin `.05337606`), Delta
   `.0980115451`, ratio `.0934110919`. Direct sum H×H n=6: gap17 `.13834606`,
   gap23 `0`, norm margin `.00006180`, qx margin `.08240609`.
4. **Proof obstructions:** KKT atom cap `p_x<=m` gives only
   `||p||²<=m`, weaker than `m^{17/16}` by `m^{-1/16}` (~6.8–12% at known
   points); support lower bound `|supp|>=1/m` does not improve the cap-filled
   extremum (which has `q_x~1` and fails). Distributional water-filling
   cap+collision `minH(m,N2)` exceeds the target at tested points (margins:
   hyperplane +.069173, H deformation +.138275, S62 +.135842, S65 +.158786,
   p* +.127566, n2 S20 +.145635), so proving a collision bound `q_x<=Q_cap(m)`
   (or H2 floor) would close it; no such bound beyond trivial `q_x<=1` exists.
   Stationarity/global minimality beyond KKT is needed, especially for s>u1
   (H deformation `p_H` at s=.6 is KKT/SOSC non-global with H=H2=ln49 equality
   of the stronger floor but target margin `.138275`).
5. **u1-face search (w2): no violations.** n=1 all 7 vertices; n=2 400 random LP
   vertices max `||p||²=.0610242`, max atom `.090852` (=m cap), max norm/qx
   ratio `.78032`, min H2 margin `+.24805`; n=3 357 points (56 affine
   hyperplane cosets + uniform + 300 random LP vertices) min H=ln49 equality,
   max `||p||²=1/49`, max atom `.0273843=m` cap attained by an LP vertex, max
   norm/qx ratio `.933165`, min margins `+.069173`; n=4 40 sampled linear
   hyperplanes +80,207 products max `||p||²=.00471125`, max atom `.00291545`,
   min H=5.419458, min margins `+.32260`/`+.26094`; n=5 5 sampled hyperplanes;
   0 violations. n=4 full-face not enumerated (dim1776, N=2401).
6. **Global search (w4): no counterexample.** All known window candidates pass;
   targeted n=3 multi-start FISTA from p1⊗p2/p_H/refined KKT/random at
   s=.5552,.556,.56,.57,.58,.59,.60 gives best energies
   `.0273917130,.0274161659,.0275362449,.0276806425,.0278496152,
   .0280413002,.0282464671,.0284379907`, all `pHtie=False`; all gap17
   `.5509→.2659`, gap23 `.4814→.1566`, beta `.2400→.1453`. At s=.5552/.556
   p1⊗p2 has strictly lower energy than p_H; **w4's earlier p_H tie is an
   artifact** (direct energies at .5552: E(p_H)=.0273934186371 vs
   E(p1⊗p2)=.0273917200142, diff +1.699e-6; at .60 diff +4.256e-4). p_H not
   global for s>u1. n=4 known products pass. Numeric search not a global
   certificate; global-min TRMI on strictly (u1,.6] remains open.

---

## 1. Known-candidate margins (w1/w4; exact rational/interval table in their outputs)

| Point | H | H2 | L_n | H−(17/16)L | H2−(17/16)L | Delta |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| u1 hyperplane n3 | 3.89182030 | 3.89182030 | 3.59778566 | **+.06917303** | **+.06917303** | .0980115451 |
| H deformation s=.6 (non-global KKT) | 3.89182030 | 3.89182030 | 3.53274779 | +.13827530 | +.13827530 | .11969069 |
| S62 | 3.96863339 | 3.904715 | 3.549597 | +.197186 | +.133268 | .139679 |
| S65 | 3.99857484 | 3.927399 | 3.548579 | +.228209 | +.157033 | .149998 |
| p* n3 s=.6 | 4.048400 | 3.908727 | 3.560029 | +.265869 | +.126196 | .162790 |
| n2 S20 s=.6 | 2.73546576 | 2.655683 | 2.372395 | +.214796 | +.135013 | .181535 |
| p1 u1 | 1.52763778 | 1.465983 | 1.199262 | +.253422 | +.191767 | .328376 |
| p2 u1 | 2.84653426 | 2.761876 | 2.398524 | +.298103 | +.213444 | .224005 |
| p1⊗p2 u1 | 4.37417205 | 4.227859 | 3.597786 | +.551525 | +.405211 | .258795 |
| p2⊗p2 n4 | 5.470932 | 5.311366 | 4.744791 | +.429591 | +.270026 | .181535 |
| outside n2 crystal s=.7 | 2.481728 | ~2.4316 | 2.340274 | **−.004812 FAIL** | fails | .070727 |
| outside s=.8 | fails H floor | — | — | fails | fails | — |
| s=1 crystal | 0 | 0 | 0 | equality but TRMI fails (I_q>0) | — | 0 |

All known WINDOW candidates pass both floors and H2/collision forms; the u1
hyperplane is tightest. Outside-window crystals fail H floor / target
(`s=.7` gap17 `−.004812`, gap23 `−.112817`, `c=.070727<.07495387`; `H=2.48173<2.54843` and `<2.59455`; `q_x=.912832>m^{1/16}=.863927`, `||p||²=.087907>m^{17/16}=.083197`);
window/global structure essential. Phase-7 products/refined KKT at
s=.56-.59 also pass (gap17 `.535647,.408984,.323710,.295694`; S62 `.197186`,
S65 `.228209`). n=4 p2⊗p2 gap17 `.429591`; n=4 S20² `.429591`.

## 2. Missing lemma / next tests

**Target (unproved):** `H(p)>=(17/16)L_n` for all global minimizers on
`[u1,3/5]`, all n; sufficient:
- H2/collision sublemma `q_x<=m_n^{1/16}` ⇔ `||p||²<=m_n^{17/16}`;
- constant floor `H>=(17/16)n ln theta=1.27421575 n`;
- any `H>=L_n+c n` with `c>=.07495387` (beta=1/16);
- stronger `H>=(2/3)n ln7=1.29727343 n` (implies target and TRMI(beta0));
- on u1 face only, sharper `||p||²<=7^{-2n/3}` (H2 floor); s>u1 separate.
Prove via stationarity/global optimality/off-diagonal energy/support/uncertainty,
or find a certified-global minimizer with `H<(17/16)L_n` (or
`||p||²>m^{17/16}`, `q_x>m^{1/16}`). No violation found; all known window
candidates pass. Global certification unchanged: K1 n=2 exact rational lower
`.092765173` gap `.000491897` (0.52746%); p*/n2 s<1/n4 global OPEN.
Corridor unchanged; no unconditional Theta claim; EOH out of scope.
