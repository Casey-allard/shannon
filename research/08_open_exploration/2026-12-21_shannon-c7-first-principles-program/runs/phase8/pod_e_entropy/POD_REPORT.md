# POD E REPORT — Phase 8 (goal round 7): entropy-gap lemma H(p)>=(17/16)L_n unproved; no violation

**Program:** Shannon C7 first-principles program · **Phase:** 8 (goal round 7)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-88`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## Outcome

1. **No proof of the entropy-gap lemma `H(p)>=(17/16)L_n` (nor the stronger
   `H>=(2/3)n ln7`, nor the H2/collision sufficient form) for all window global
   minimizers. No certified-global violation found.** All known window candidates
   pass both floors and H2/collision forms; outside-window crystals fail.
   Tightest is the u1 hyperplane (and direct sum H×H n=6), which SATURATES the
   stronger H/H2 floor and has the smallest `H−L` gap.
2. **Exact reductions verified (w1,w3,w5; w5 harness PASS 5/5, 16 candidate rows):**
   - `I_q=L_n−n Lambda ln(1/s)<=L_n`; therefore **`H>=(17/16)L_n` ⇒
     `nDelta=H−L_n>=L_n/16>=I_q/16` ⇒ TRMI(1/16)**. Phase-7 integration then gives
     conditional `Theta<=3.3141480544`; any positive uniform beta would give
     `Theta<theta` (Phase-7 reduction). **Conditional only.**
   - `H>=H2=L_n+ln(1/q_x)`; **`H2>=(17/16)L_n` ⇔ `q_x<=m_n^{1/16}` ⇔
     `||p||²<=m_n^{17/16}`**.
   - Constant floor `H>=(17/16)n ln theta=1.27421575 n` implies target;
     `H>=(2/3)n ln7=1.29727343 n` is stronger and implies target plus
     TRMI(beta0) with `beta0=.0817265570919272>1/16`. Any `H>=L_n+c n` gives
     TRMI(beta) with `beta<=c/ln theta`; beta=1/16 needs
     `c>=ln theta/16=.07495386797`.
   - u1-face H2 floor `||p||²<=7^{-2n/3}` ⇔ `H2>=(2/3)n ln7` (w3 phase 7) is
     **u1 face only**; does NOT automatically extend to s>u1 global minimizers.
3. **Tightest candidate u1 hyperplane n=3:** `H=H2=ln49=3.89182030`, `L=3ln theta
   =3.59778566`, `H−(17/16)L=H2−(17/16)L=+.06917303`, `Delta=.0980115451`,
   ratio `.0934110919`; `||p||²=1/49=.02040816 <= m^{17/16}=.02186983` (margin
   `.00146167`), `q_x=.74525068 <= m^{1/16}=.79862674` (margin `.05337606`).
   H×H n=6: gap17 `.13834606`, gap23 `0`, norm margin `.00006180`, qx margin
   `.08240609`. All other known window candidates have larger margins
   (H−17/16L, H−2/3 nln7): H deformation s=.6 non-global KKT `.138275` (H=H2=ln49
   equality, but fails TRMI(1/8) ratio `.116944948`); S62 `.197186`, `.076813`;
   S65 `.228209`, `.106755`; p* `.265869`, `.156580`; n2 S20 `.214796`,
   `.140919`; p1 `.253422`, `.230349`; p2 `.298103`, `.251988`; p1⊗p2 `.551525`,
   `.482352`; n4 p2⊗p2 `.429591`, `.281838`; n1 BranchA `.256710`, `.214391`.
   Outside n2 crystal s=.7 FAILS: `H=2.481728`, `L=2.340274`, gap17 `−.004812`,
   gap23 `−.112817`, `||p||²=.087907>m^{17/16}=.083197`, `q_x=.912832>
   m^{1/16}=.863927`; s=.8 fails; s=1 code10 `H=0`, gap17 `−.143912`, `q_x=1`.
   Window/global structure is essential.
4. **u1-face search (w2): zero violations.** n=1 all 7 vertices; n=2 400 random
   LP vertices (max `||p||²=.0610242`, max atom `.090852=m` cap, max norm/qx
   ratio `.78032`, min H2 margin `+.24805`); n=3 357 points (56 affine
   hyperplane cosets + uniform + 300 random LP vertices; min H=ln49 equality,
   max `||p||²=1/49`, max atom `.0273843=m` cap attained by an LP vertex, max
   norm/qx ratio `.933165`, min margins `+.069173`); n=4 40 sampled linear
   hyperplanes +80,207 products (max `||p||²=.00471125`, max atom `.00291545`,
   min H=5.419458, min margins `+.32260`/`+.26094`); n=5 5 sampled hyperplanes.
   n=4 full face not enumerated (dim1776,N2401). w3 n=1 exact: max norm²
   `.230851008<.273275883=7^{-2/3}`, min H=1.527637785, min margin `+.191767`.
5. **Global search (w4): no counterexample.** Targeted n=3 multi-start FISTA
   from p1⊗p2/p_H/refined KKT/random at s=.5552,.556,.56,.57,.58,.59,.60 gives
   best energies `.0273917130,.0274161659,.0275362449,.0276806425,.0278496152,
   .0280413002,.0282464671,.0284379907`, all `pHtie=False`; gap17 `.5509→.2659`,
   gap23 `.4814→.1566`, beta `.2400→.1453`. **p_H tie at .5552/.5560 was an
   artifact:** direct E(p_H)=.0273934186371 vs E(p1⊗p2)=.0273917200142 (diff
   +1.699e-6 at .5552; +4.256e-4 at .60); p_H non-global for s>u1. n=4 known
   products pass. Numeric search is not a global certificate; global-min TRMI on
   strictly (u1,.6] remains open.
6. **Proof obstructions:** KKT atom cap `p_x<=m` gives `||p||²<=m` only, weaker
   than `m^{17/16}` by `m^{-1/16}` (~6.8–12%); support `|supp|>=1/m` doesn't
   improve the cap-filled extremum (`q_x~1`, fails). Water-filling cap+collision
   minH exceeds target at tested points (hyperplane +.069173, H def +.138275,
   S62 +.135842, S65 +.158786, p* +.127566, n2 S20 +.145635), so proving
   `q_x<=Q_cap(m)`/H2 floor closes it; no bound beyond `q_x<=1`. Nonlinear u1
   face p1,p2 have non-additive Fourier support, so linear polynomial method
   can't cover; need nonlinear positivity/entropy inequality. s>u1 needs global
   optimality beyond KKT/SOSC (p_H is KKT non-global saturating H/H2 floors but
   failing TRMI(1/8)).

## Missing lemma / next tests

**Prove `H>=(17/16)L_n` for all n, s in [u1,3/5], global minimizers**, or the
sufficient H2/collision form `q_x<=m_n^{1/16}` / `||p||²<=m_n^{17/16}`; or
constant `H>=(17/16)n ln theta=1.27421575 n`; or stronger `H>=(2/3)n ln7`.
Separate: (i) nonlinear u1 face (`p in ker R_n cap Delta`) H2/H floor
`||p||²<=7^{-2n/3}`; (ii) s>u1 global minimizers need global minimality beyond
KKT/SOSC. Least falsifiers: certified-global window minimizer with
`H<(17/16)L_n` or `||p||²>m_n^{17/16}`/`q_x>m_n^{1/16}`; or nonlinear face point
with `||p||²>7^{-2n/3}`. None found. If proved, TRMI(1/16) follows (conditional
`Theta<=3.3141480544`), still conditional/unproved. Global certification
unchanged: K1 n=2 exact rational `.092765173` gap `.000491897` (.52746%); p*,
n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional Theta claim; EOH
out of scope.
