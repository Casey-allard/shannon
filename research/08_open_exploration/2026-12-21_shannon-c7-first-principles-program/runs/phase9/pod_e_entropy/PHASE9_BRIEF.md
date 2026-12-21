# Pod E — Phase 9 brief (goal round 8): new mechanisms for weak entropy/collision floor

**Program:** Shannon C7 first-principles program · **Phase:** 9 (goal round 8)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-92` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase9/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Continue the entropy-gap `H(p)>=(17/16)L_n` or collision
`||p||²<=m_n^{17/16}` (equivalently `q_x<=m_n^{1/16}`) for all global
minimizers on `[u1,3/5]`, or certify a counterexample. **Try genuinely
different proof mechanisms beyond linear relaxations.** Also seek any positive
uniform weak-TRMI without the full floor: any `H>=L_n+c n` with `c>0` gives
TRMI(beta) with beta=c/ln theta>0, hence conditional Theta<theta via Phase-7.

## Established exact reductions / status

- `I_q=L_n−n Lambda ln(1/s)<=L_n`; `H>=(17/16)L_n` ⇒ `nDelta>=L_n/16>=I_q/16`
  ⇒ TRMI(1/16) ⇒ conditional `Theta<=3.3141480544`. Any `c>0` in
  `H>=L_n+c n` gives `TRMI(c/ln theta)`; beta=1/16 needs
  `c>=ln theta/16=.07495386797`.
- `H>=H2=L_n+ln(1/q_x)`, `q_x=||p||²/m_n`; `H2>=(17/16)L_n` ⇔
  `q_x<=m_n^{1/16}` ⇔ `||p||²<=m_n^{17/16}`. Constant floor
  `H>=(17/16)n ln theta=1.27421575n` suffices; `H>=(2/3)n ln7=1.29727343n`
  is stronger and gives TRMI(beta0=.0817265570919272).
- Tightest known candidate is u1 hyperplane n=3: `H=H2=ln49=3.89182030`,
  `L=3ln theta=3.59778566`, gap17 `+.06917303`, H−2/3 nln7=0 equality,
  `||p||²=1/49=.02040816 <= m^{17/16}=.02186983` (margin `.00146167`),
  `q_x=.74525068 <= m^{1/16}=.79862674` (margin `.05337606`), Delta
  `.0980115451`, ratio `.0934110919`. H×H n=6 gap17 `.13834606`, gap23 0,
  norm margin `.00006180`. All known window candidates pass; outside-window
  n2 crystal s=.7 fails (H=2.481728, gap17 `−.004812`, H−2/3 nln7 `−.112817`,
  norm² .087907>m^{17/16}=.083197, qx .912832>m^{1/16}=.863927); s=.8, s=1 fail.
- **u1 face:** `P_n=ker R_n cap Delta`; `p in P_n` ⇔ Fourier transform
  supported in `{0} union {freq with some coord in {3,4}}` ⇔ vanishes on
  `B^n` (`B={0,±1,±2}^n`, size `5^n`) except at 0. Affine dim `7^n−5^n`
  (2,24,218), kernel dim `7^n−5^n+1` (3,25,219). All `p in P_n` are global
  minimizers at u1 with m=theta^{-n}. **Phase-8 characterization:** a vertex
  is supported on a set of size <=5^n on which the box characters
  (`B^n`-frequencies) are independent, with unique positive solution; entropy
  is concave, so its minimum over P_n is attained at a vertex. n=2 already has
  a nonlinear vertex (p2, support21, nonuniform), so the linear-code polynomial
  method is not exhaustive.
- **Linear K^perp subclass (phase 7/8):** any linear `K<=F7^n` with every
  nonzero codeword hitting `{3,4}` has dim `K<=n/3`; direct sums H/H×H attain
  `k=n/3`, `H=(2/3)nln7` equality, ratio `.0934110919`; linear subclass
  gives only ratio `>=delta0/ln theta=.0817265571` (not .093411). Minimum over
  all K not proved.
- **Obstructions from phase 8:** KKT atom cap `p_x<=m` gives only
  `||p||²<=m` (weaker than `m^{17/16}` by `m^{-1/16}` ~6.8–12%); support
  `|supp|>=1/m` no improvement (cap-filled extremum qx~1 fails); water-filling
  cap+collision minH exceeds target at tested points; nonlinear u1 vertex
  Fourier support is not additive (p1 support `{0,3,4}`), so linear polynomial
  method insufficient. s>u1 needs global minimality beyond KKT/SOSC: p_H at
  s=.6 is KKT strict-SOSC non-global with `H=H2=ln49` equality floors and fails
  TRMI(1/8) but passes TRMI(1/16)/beta0.
- **Phase-8 searches:** u1 face w2 zero violations (n1 all7 vertices; n2 400 LP
  vertices; n3 357 points min H=ln49 equality max norm/qx .933165; n4 40
  sampled hyperplanes+80,207 products; n5 hyperplanes; n4 full face not
  enumerated). n3 global FISTA search no violation; p_H tie artifact corrected
  (direct p1⊗p2 energy lower by 1.699e-6 at .5552); global-min TRMI strictly
  (u1,.6] open. w5 PTC PASS 5/5.

## New mechanisms to try (not exhaustive)

1. **Second-moment/variance of `a=#{i:x_i~y_i}`:** `q_x=Pr_q[a=0]`,
   `E_q[a]=n Lambda_n`, `Var_q(a)<=n²Lambda(1−Lambda)`; use Paley–Zygmund /
   moment bounds (a∈{0..n}) or sharper `E_q[a²]` from stationarity to bound
   `q_x` below `m_n^{1/16}`, not just `q_x<=1−Lambda`.
2. **Higher-order copositivity / outside-support energy:** global minimizer
   satisfies `(p+eps u)^TW(p+eps u)>=m` for all `u>=0`; use single/pair/triple
   support directions, atom maximum, or off-diagonal energy `m−||p||²` to force
   `||p||²<=m^{17/16}`; quantify spreading improvement if p is near a code.
3. **Vertex/entropy-concavity/support approach on u1 face:** entropy min at a
   vertex supported on `T<=5^n` points; try prove support `T>=7^{2n/3}` (would
   give `H>=log T>=(2/3)nln7`), or bound `||p||²` for vertices via box-character
   independence/Vandermonde/design; note `T` can be `<5^n` (n=3 hyperplane T=49,
   `5^3=125`), so simple rank count is not enough.
4. **Fourier/positivity beyond linear:** p≥0 with Fourier support in A; try
   exponential-moment/Fourier uncertainty, sum-of-squares certificates on the
   face, or certificates of `||p||²<=7^{-2n/3}` using the exact LP vertex
   structure; nonlinear vertices p1,p2 must be handled.
5. **Direct weak TRMI without full floor:** any `H>=L_n+c n` with `c>0` (could
   be tiny) yields `TRMI(beta=c/ln theta)>0` and conditional Theta<theta;
   search for any positive linear entropy gap rather than the sharp constant.
6. **Computational:** exact/interval enumeration of u1-face vertices n=2,3 (maybe
   n=4 structured), search for norm²>7^{-2n/3} or H<(17/16)L; global-minimizer
   search at s>u1 for entropy/collision violation; certified counterexample if
   found.

## Deliverables

Root (lead): `PHASE9_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief.
Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
No unconditional Theta claim; EOH out of scope; corridor unchanged
`3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
