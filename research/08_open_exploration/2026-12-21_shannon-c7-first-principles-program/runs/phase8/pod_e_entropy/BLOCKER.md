# BLOCKER (Phase 8) — entropy-gap lemma H(p)>=(17/16)L_n for window global minimizers

**Task:** `task-88` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Target and exact reductions

**Entropy-gap lemma (unproved):** for all `n>=1`, all `s in [u1,3/5]`, all
global minimizers `p`:
`H(p) >= (17/16) L_n(s)`, where `L_n=-ln m_n(s)`.

- `I_q = L_n − n Lambda_n ln(1/s) <= L_n`; hence
  **`H>=(17/16)L_n` ⇒ `nDelta=H−L_n>=L_n/16>=I_q/16` ⇒ `Delta>=I_q/(16n)` ⇒
  TRMI(1/16)**. Phase-7 rigorous integration then gives conditional
  `Theta<=3.3141480544`; any positive uniform beta gives `Theta<theta`
  (Phase-7 reduction). **Conditional only; not proved.**
- **H2 sufficient form:** `H>=H2=L_n+ln(1/q_x)` (`q_x=||p||²/m_n`). Thus
  `H2>=(17/16)L_n` ⇔ `ln(1/q_x)>=L_n/16` ⇔ **`q_x<=m_n^{1/16}` ⇔
  `||p||²<=m_n^{17/16}`**. Proving either collision/norm bound closes target.
- Constant-floor forms: `H>=(17/16)n ln theta=1.27421575 n` implies target
  (`L_n<=n ln theta`). Stronger **`H>=(2/3)n ln7=1.29727343 n`** implies target
  and `TRMI(beta0)` with `beta0=.0817265570919272>1/16` (because
  `(2/3)ln7 > (17/16)ln theta=1.27421576`). Any `H>=L_n+c n` gives TRMI(beta)
  with `beta<=c/ln theta`; beta=1/16 requires `c>=ln theta/16=.07495386797`.
- **u1-face H2 floor (phase 7, w3):** `||p||²<=7^{-2n/3}` ⇔
  `H2>=(2/3)n ln7` ⇒ H floor, for `p in ker R_n cap Delta`. **u1 face only**;
  does NOT automatically extend to s>u1 global minimizers (separate missing
  lemma). Nonlinear p1,p2 not covered by linear polynomial method.

## 2. Status and tightest candidate

**No proof of target/H floor/H2 collision floor; no certified-global violation
found.** All known WINDOW candidates pass both H floors and H2/collision forms;
outside-window crystals fail, so window/global structure is essential.

**Tightest: u1 hyperplane (and direct sum H×H n=6), which SATURATES the stronger
floors:** n=3 `H=H2=ln49=3.89182030=(2/3)*3ln7`, `L_n=3ln theta=3.59778566`,
`H−(17/16)L=H2−(17/16)L=+.06917303`, `||p||²=1/49=.02040816 <=
m^{17/16}=.02186983` (margin `.00146167`), `q_x=.74525068<=m^{1/16}=.79862674`
(margin `.05337606`), `Delta=.0980115451`, ratio `.0934110919`. H×H n=6:
gap17 `.13834606`, gap23 `0`, norm margin `.00006180`, qx margin `.08240609`.

All tested window candidates pass (margins H−17/16L, H−2/3 nln7): H deformation
s=.6 (non-global KKT/SOSC) `+.138275`, `H=H2=ln49` equality of stronger floors,
but fails TRMI(1/8) ratio `.116944948`; S62 `+.197186`, `+.076813`; S65
`+.228209`, `+.106755`; p* `+.265869`, `+.156580`; n2 S20 `+.214796`, `+.140919`;
p1 `+.253422`, `+.230349`; p2 `+.298103`, `+.251988`; p1⊗p2 `+.551525`,
`+.482352`; n4 p2⊗p2 `+.429591`, `+.281838`; n1 BranchA `.256710/.214391`.
Outside n=2 crystal s=.7: `H=2.481728`, `L=2.340274`, gap17 `−.004812` FAIL,
gap23 `−.112817`, `||p||²=.087907>m^{17/16}=.083197`, `q_x=.912832>m^{1/16}=
.863927`; s=.8 fails; s=1 code10 `H=0`, gap17 `−.143912`, `q_x=1`.

## 3. Why natural proof attempts fail

- **Atom cap `p_x<=m`** gives `||p||²<=m` only, weaker than `m^{17/16}` by
  `m^{-1/16}` (≈6.8–12% at known points). **Support `|supp|>=1/m`** does not
  improve the cap-filled extremum (which has `q_x~1` and fails).
- **Distributional water-filling cap+collision `minH(m,N2)`** exceeds the target
  at tested points (margins: hyperplane +.069173, H deformation +.138275, S62
  +.135842, S65 +.158786, p* +.127566, n2 S20 +.145635). Thus a collision bound
  `q_x<=Q_cap(m)` or H2 floor would close it; no such bound beyond trivial
  `q_x<=1` is known.
- **Nonlinear u1 face:** p1 has Fourier support `{0,3,4}` non-additive
  (`3+3=6` not allowed), span `F7^n` not inside A_allowed, so linear polynomial
  dimension bound cannot cover p1,p2. Need genuinely nonlinear positivity/entropy
  inequality. Writing p=u+q with u uniform, q∈ker W_{u1}^{⊗n} (U dim5, Z dim2)
  does not tensor-factor for n≥2; Rényi-2 uncertainty route too weak.
- **s>u1 needs global optimality beyond KKT/SOSC:** p_H at s=.6 is KKT strict
  SOSC non-global with `H=H2=ln49` (equality in H and H2 floors), target margin
  `.138275`; it fails TRMI(1/8) but passes TRMI(1/16)/beta0. So weak entropy
  floors do not separate global from KKT; any s>u1 proof needs global
  minimality/coverage/outside-support energy. No quantitative global entropy
  bound obtained.
- **Searches negative:** u1 face w2 — n1 all7 vertices; n2 400 random LP vertices
  (max norm² .0610242, max atom .090852=m cap, max norm/qx ratio .78032); n3 357
  points (min H=ln49 equality, max norm² 1/49, max atom .0273843=m cap, max
  norm/qx ratio .933165); n4 40 sampled hyperplanes+80,207 products (max norm²
  .00471125, min H 5.419458); n5 hyperplanes; 0 violations; n4 full face not
  enumerated (dim1776,N2401). Global search w4 — n3 FISTA best energies at
  s=.5552.. .60 `.0273917130→.0284379907`, pHtie=False; direct p_H tie at
  .5552/.5560 was an artifact (`p1⊗p2` lower by `1.699e-6` at .5552); p_H
  non-global; no violation.

## 4. Missing lemma / least falsifiers

**Prove `H>=(17/16)L_n` (or H2/collision `q_x<=m_n^{1/16}` /
`||p||²<=m_n^{17/16}`) for all window global minimizers.** Sufficient stronger:
constant `H>=(17/16)n ln theta=1.27421575 n`, or `H>=(2/3)n ln7=1.29727343 n`.
Separate tasks: (i) nonlinear u1 face `p in ker R_n cap Delta` H2/H floor
(`||p||²<=7^{-2n/3}`); (ii) s>u1 global minimizers need global minimality beyond
KKT/SOSC (p_H is sharp counterexample to KKT-only). Least falsifiers: a
certified-global minimizer in `[u1,3/5]` with `H<(17/16)L_n`, or
`||p||²>m_n^{17/16}` / `q_x>m_n^{1/16}`; or a nonlinear u1-face point with
`||p||²>7^{-2n/3}`. None found. If proved, `TRMI(1/16)` follows (conditional
`Theta<=3.3141480544`), but this remains conditional/unproved. Global
certification unchanged: K1 n=2 exact rational lower `.092765173` gap
`.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; no
unconditional Theta claim; EOH out of scope.
