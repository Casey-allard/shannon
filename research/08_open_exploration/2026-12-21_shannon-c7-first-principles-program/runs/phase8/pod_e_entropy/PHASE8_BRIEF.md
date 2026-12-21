# Pod E — Phase 8 brief (goal round 7): entropy-gap lemma for window global minimizers

**Program:** Shannon C7 first-principles program · **Phase:** 8 (goal round 7)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-88` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase8/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Target the **entropy-gap lemma** for all global minimizers on `[u1,3/5]`
(all n): prove `H(p) >= (17/16) L_n` (sufficient for TRMI(1/16)) or the
stronger `H(p) >= (2/3) n ln7`, or find a certified-global violation. Use
stationarity/global optimality/support bounds/Fourier; separately address the
u1 face `p in ker R_n cap Delta`. No finite-only Theta claim.

## Exact reductions (verify in w5/w1)

- `L_n = -ln m_n(s)`, `n Delta_n = H(p) - L_n`, `I_q = L_n - n Lambda_n ln(1/s)
  <= L_n` (since `Lambda_n>=0, ln(1/s)>=0`).
- **`H(p) >= (17/16) L_n` suffices for TRMI(1/16):**
  `Delta_n=(H-L_n)/n >= L_n/(16n) >= I_q/(16n)`. (No need for `I_q<=H`;
  `I_q<=L_n` is sharper here.) Then the Phase-7 integration gives conditional
  `Theta<=3.3141480544` for beta=1/16; by Phase-7 reduction any positive uniform
  beta gives `Theta<theta` (conditional only).
- **Equivalent H2 form:** `H>=H2=L_n+ln(1/q_x)` where `q_x=||p||^2/m_n`.
  `H2>=(17/16)L_n` ⇔ `ln(1/q_x)>=L_n/16` ⇔ `||p||^2 <= m_n^{17/16}`.
  So sufficient: collision bound `q_x <= m_n^{1/16}` or norm bound
  `||p||^2 <= m_n^{17/16}` at all window global minimizers. Sharp test:
  u1 hyperplane `||p||^2=1/49=.020408 <= (theta^{-3})^{17/16}=.02190...`
  (`q_x=.74525 <= m^{1/16}=.7986...`); margin small (~6.8% in norm) — this is
  a tight candidate.
- **`H>=(2/3)n ln7` is stronger and implies both:** since `L_n<=n ln theta`
  and `(2/3)ln7=1.29727343 > (17/16)ln theta=1.27421575`, it gives
  `H>=(17/16)L_n`; and as in Phase 7 it gives `Delta>=delta0=(2/3)ln7-ln theta
  =.0980115451`, `I_q/n<=ln theta`, hence TRMI(beta0) with
  `beta0=delta0/ln theta=.0817265570919272>1/16`.
- **H2/face floor (w3, phase 7):** for `p in ker R_n cap Delta` (u1 face),
  `||p||^2 <= 7^{-2n/3}` ⇔ `H2>=(2/3)n ln7`; implies H floor; equality at
  hyperplane n=3 (`||p||²=1/49`) and H×H n=6 (`1/2401`); H deformation p_H at
  s=.6 also has H=H2=ln49 (equality in H/H2 floors) but is NON-GLOBAL there.
  Verified on tested points; unproved. This floor applies to the **u1 face
  only** and does NOT automatically extend to s>u1 global minimizers (separate
  missing lemma). Nonlinear Fourier support p1,p2 not covered by the linear
  polynomial method.
- **Linear K^perp (phase 7, proved):** any linear `K<=F7^n` hitting `{3,4}`
  has `dim K<=n/3`; direct sums attain `k=n/3`, giving `H>=(2/3)nln7` equality
  and TRMI ratio `.0934110919`. This gives only `Delta>=delta0`, ratio
  `>=delta0/ln theta=.0817265571` (not `.093411`) for the linear subclass;
  minimum over all K not proved.

## Known candidate table (phase 7, natural logs)

| Point | H | L_n | H−(17/16)L_n | H−(2/3)nln7 | Delta |
| :--- | :--- | :--- | :--- | :--- | :--- |
| u1 hyperplane n3 | 3.89182030 | 3.59778566 | +.06917 | 0 (equality) | .0980115451 |
| H deformation s=.6 (non-global KKT) | 3.89182030 | ~3.53275 | ~+.138 | 0 (equality) | .11969069 |
| S62 n3 s=.6 | 3.96863339 | ~3.55965 | ~+.186 | +.07681 | .13967877 |
| S65 | 3.99857484 | ~3.54858 | ~+.228 | +.10675 | .14999845 |
| p* n3 s=.6 | 4.04839993 | ~3.56003 | ~+.266 | +.15658 | .16279020 |
| n2 S20 s=.6 | 2.73546576 | ~2.3724 | ~+.215 | +.14092 | .18153518 |
| p2 u1 | 2.84653426 | 2.39852378 | +.29810 | +.25199 | .22400524 |
| p1⊗p2 u1 | 4.37417205 | 3.59778566 | +.55153 | +.48235 | ~.2588 |
| p1 u1 | 1.52763778 | 1.19926189 | +.25342 | +.23035 | .32837590 |
| n4 p2⊗p2 | 5.4709315 | 4.79704755 | +.3741 | +.28184 | .18153518 |
| outside n2 crystal s=.7 | 2.48173 | ~? | FAIL | fails (2.48173<2.59455) | .070727 |
| s=1 crystal | 0 | 0 | equality 0 but TRMI fails | fails | 0 |

All known WINDOW candidates satisfy `H>=(17/16)L_n` and `H>=(2/3)nln7`;
outside-window crystals fail (window/global structure essential). Lead values
for L/margins above approximate where marked; workers should compute exact
rational/interval values.

## Phase-8 tasks

1. **Prove `H(p)>=(17/16)L_n` for all window global minimizers.** Try:
   - H2/collision route: prove `||p||^2<=m_n^{17/16}` or `q_x<=m_n^{1/16}`
     using stationarity, global optimality, off-diagonal energy, cap/atom bounds,
     support lower bounds, entropy/uncertainty;
   - weaker entropy-gap forms `H>=L_n+c n` for some `c>=ln theta/16=.07495`
     (or any c>0 gives some positive beta); water-filling/conditional entropy/
     support/atom-cap sharpenings;
   - separate s=u1 face (`p in ker R_n cap Delta`, nonlinear allowed) and
     s>u1 global minimizers (global minimality beyond KKT; p_H is KKT non-global
     at s=.6 and hits H=H2 equality but is non-global).
2. **Prove `H>=(2/3)n ln7`** or the sharper `H2` floor
   `||p||^2<=7^{-2n/3}` on u1 face; Fourier/zero-mode/polynomial/uncertainty
   methods; extend to s>u1 global minimizers separately or explain obstruction.
3. **Search for certified-global violation** of either entropy gap at
   s in [u1,3/5], n=2/3/4: targeted global minimization/structured candidates,
   exact rational certification if found. Check all known candidates/margins.
4. Record positive/negative steps; every numeric exact/certified or labelled.
   No finite-only Theta claim; EOH out of scope.

## Deliverables

Root (lead): `PHASE8_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief.
Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
