# c7-e-w1 — Phase 8: entropy-gap lemma `H(p) >= (17/16)L_n` for window global minimizers

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 8 (`task-88`) |
| Target | Prove `H(p) >= (17/16) L_n` (equiv. H2/collision form) for all window global minimizers, or find a certified-global violation; weaker `H >= L_n + c n` |
| Status | **UNPROVED**; entropy-gap holds at every known window candidate (tightest: u1 hyperplane with margin `.069173`); no certified-global violation found; reductions/obstructions and sufficient alternative floors recorded |
| Corridor | unchanged unconditional `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **no unconditional finite-only Theta claim** |

Prior reports: [README_phase7.md](README_phase7.md),
[README_phase6.md](README_phase6.md), [README_phase5.md](README_phase5.md),
[README_phase4.md](README_phase4.md), [README_phase2.md](README_phase2.md),
[README_phase1.md](README_phase1.md), [README_phase0.md](README_phase0.md).
All logs natural. `W_s=I+sA(C7)`, `m_n(s)=min_p p^T W_s^{tensor n}p`,
`q(x,y)=p_xp_yW_xy/m`, `K_xy=p_yW_xy/m`, `H(p)=-sum p ln p`,
`L_n=-ln m_n(s)`, `n Delta_n=H(p)-L_n`, `Lambda_n=E_q[a]/n`,
`I_q=2H(p)-H(q)=L_n-n Lambda_n ln(1/s)`, `H2(p)=-ln sum_x p_x^2`,
`q_x=sum_x p_x^2/m_n`.
`u1=1/(2cos(pi/7))=.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`.

---

## 0. Outcome in one screen

1. **The entropy-gap lemma is NOT proved.** No counterexample was found among all
   known window candidates; no certified-global violation was constructed. All
   computations below are exact algebraic/rational or labelled numeric.
2. **Exact sufficient reductions verified.**
   - `H >= (17/16) L_n` implies TRMI(1/16):
     `n Delta_n = H-L_n >= L_n/16 >= I_q/16` (using `I_q<=L_n`), so
     `Delta_n >= I_q/(16n)`. The Phase-7 rigorous integration then yields the
     conditional bound `Theta(C7)<=3.3141480544` (if the entropy gap holds all
     window global minimizers).
   - Since `H >= H2` always and `H2 = L_n + ln(1/q_x)` **exactly**,
     `H2 >= (17/16)L_n` is sufficient and equivalent to
     `q_x <= m_n^{1/16}` and to `||p||_2^2 <= m_n^{17/16}`.
     This is a **stronger** sufficient inequality; all known candidates pass it.
   - Constant entropy floors: `H >= (17/16)n ln vartheta = 1.27421575 n`
     implies `H >= (17/16)L_n` because `L_n<=n ln vartheta`. The stronger floor
     `H >= (2/3)n ln7 = 1.29727343 n` (Phase 7) implies both this target and
     TRMI(beta0). The target `H >= 17/16 L` is weaker than the constant floor
     `H >= 17/16 nlnθ` (since `L<=nlnθ`).
3. **Known-candidate table (exact where algebraic/rational).** All window
   candidates pass `H>=17/16 L`, `H2>=17/16 L`, `H>=17/16 nlnθ`, and
   `H>=2/3 nln7`. **Tightest global point is the u1 hyperplane H**:
   `H=H2=ln49=3.89182030`, `L=3lnθ=3.59778566`, margin
   `H-(17/16)L=.06917303`; its `H2`/norm ratio `||p||²/m^{17/16}=.93317`
   (6.68% below the collision threshold). H deformation at s=.6 is also tight
   for the `(2/3)nln7` floor (equality) but has larger target margin `.138275`.
   Outside-window crystals fail both entropy gaps and are excluded.
4. **Required `c` for beta=1/16.** If one proves the weaker entropy-gap
   `H >= L_n + c n`, then `Delta_n>=c >= I_q/(16n)` is guaranteed once
   `c >= ln vartheta/16 = .07495386797` (since `I_q<=L_n<=nlnθ`). All known
   window candidates have `c=Delta_n >= .0980115451` (hyperplane tightest);
   the n=2 crystal at s=.7 has `c=.07072686 < .07495387` and fails.
5. **Proof fragments/obstructions.** Atom cap `p_x<=m` gives only
   `||p||²<=m`, weaker than `m^{17/16}` by `m^{-1/16}` (6.8-12% at known
   points); support lower bound `|supp p|>=1/m` does not improve the cap
   extremum. The distributional cap+collision entropy lower bound
   `minH(m,||p||²)` exceeds the target at all tested points (hyperplane margin
   `.06917`; S62 `.13584`; p* `.12757`; n2 S20 `.14563`), so a **collision bound**
   `q_x<=Q_cap(m)` or the H2 floor would close it; no such collision bound is
   proved. For u1 face, `||p||²<=7^{-2n/3}` (H2 floor `(2/3)nln7`) is sharp at
   the hyperplane and is stronger than target; it remains unproved for
   nonlinear face points. For `s>u1`, global minimality beyond KKT is needed
   (H deformation is KKT/SOSC non-global and hits equality only for the
   stronger floor, not for `H>=17/16 L`).

---

## 1. Reductions and exact identities

Let `p` be a global minimizer (or any KKT point with support `S`). Universal:

- `L_n=-ln m_n(s)`, `I_q=L_n-n Lambda_n ln(1/s) <= L_n` since `Lambda_n>=0`,
  `s<=1`. Also `I_q<=n ln vartheta` and `L_n<=n ln vartheta` (DNN `m_n>=theta^{-n}`).
- `H(p)>=H2(p)=-ln sum_x p_x² := -ln N2`.
- `H2 = -ln N2 = -ln(m_n q_x) = L_n + ln(1/q_x)` (since `q_x=N2/m_n`).
- Therefore
  ```
  H2 >= (17/16)L_n  <=>  ln(1/q_x) >= L_n/16  <=>  q_x <= m_n^{1/16}
                    <=>  N2 <= m_n^{17/16}.
  ```
- If `H>=17/16 L_n` for all global minimisers on `[u1,3/5]`, then
  `Delta_n=(H-L_n)/n>=L_n/(16n)>=I_q/(16n)`, so TRMI(1/16) holds; Phase-7
  rigorous integration (beta=1/16) gives
  `Theta(C7)<=3.3141480544<vartheta` **conditional on this entropy gap**.
- Weaker `H>=L_n+c n` suffices for TRMI(β) with `β=c/lnθ` (because
  `Delta_n>=c` and `I_q/n<=lnθ`); for β=1/16 require
  `c>=lnθ/16=.07495386797`. This is a weaker requirement than
  `H>=17/16L` at points where `L/n<lnθ`.
- Constant floors: `H>=17/16 nlnθ` (`1.27421575n`) ⇒ target (since `L<=nlnθ`);
  `H>=2/3 nln7` (`1.29727343n`) ⇒ both target and Phase-7 `beta0` TRMI
  (`beta0=.0817265571`).

---

## 2. Known-candidate margins (exact/algebraic or features)

Artifacts: `outputs/entropy_gap_table.json`,
`scripts/entropy_gap_table.py`. Values: `H`, `H2=-ln||p||²`, `L=-ln m`,
`H-(17/16)L`, `H2-(17/16)L`, `H-(2/3)nln7`, `H2-(2/3)nln7`,
`c=Delta`, `N2/m^{17/16}`, `q_x/m^{1/16}`.

| point | n | s | H | H2 | L | H−17/16L | H2−17/16L | H−2/3 nln7 | c=Δ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **u1 hyperplane H** | 3 | u1 | 3.891820 | 3.891820 | 3.597786 | **+.069173** | **+.069173** | 0 | .098012 |
| H deformation | 3 | .6 | 3.891820 | 3.891820 | 3.532748 | +.138275 | +.138275 | 0 | .119691 |
| S62 | 3 | .6 | 3.968633 | 3.904715 | 3.549597 | +.197186 | +.133268 | +.076813 | .139679 |
| S65 | 3 | .6 | 3.998575 | 3.927399 | 3.548579 | +.228209 | +.157033 | +.106755 | .149998 |
| p* candidate | 3 | .6 | 4.048400 | 3.908727 | 3.560029 | +.265869 | +.126196 | +.156580 | .162790 |
| n2 S20 | 2 | .6 | 2.735466 | 2.655683 | 2.372395 | +.214796 | +.135013 | +.140919 | .181535 |
| p1 u1 | 1 | u1 | 1.527638 | 1.465983 | 1.199262 | +.253422 | +.191767 | +.230364 | .328376 |
| p2 u1 | 2 | u1 | 2.846534 | 2.761876 | 2.398524 | +.298103 | +.213444 | +.251987 | .224005 |
| p1⊗p2 u1 | 3 | u1 | 4.374172 | 4.227859 | 3.597786 | +.551525 | +.405211 | +.482352 | .258795 |
| p2⊗p2 n4 (.6) | 4 | .6 | 5.470932 | 5.311366 | 4.744791 | +.429591 | +.270026 | +.281838 | .181535 |
| uniform n3 .6 | 3 | .6 | 5.837730 | 5.837730 | 3.472358 | +2.148350 | +2.148350 | +1.945910 | .788457 |

**Tightest H gap / H2 gap / c margin:** u1 hyperplane H, margins `.069173`,
`.069173`; `c=.0980115` vs required `.0749539`, margin `.0230577`.
Norm ratio `N2/m^{17/16}` for hyperplane `.93317` (`q_x/m^{1/16}=.93317`),
next H deformation `.87086`, S62 `.87523`, p* `.88144`, S65 `.85468`, S20
`.87370`, p1 `.82550`, p2 `.80780`. All <1.

**Outside-window checks:** n2 certified-global crystal s=.7 has `H=2.481728`,
`Delta=.07072686<.07495387`, `L=2.340274`, `H-(17/16)L=-.00481` (fails target);
`H<17/16 nlnθ=2.54843` and `H<2/3 nln7=2.59455` (both constant floors fail).
s=.8 crystal similarly fails. Window/global structure is essential; s=1
crystals have `H=L=Delta=0` and fail TRMI(β>0).

---

## 3. Proof fragments and obstructions

### 3.1 Atom cap / support bounds are insufficient

KKT gives `p_x <= m_n` on support (since `m=(Wp)_x=p_x+nonnegative`), so
`N2=sum p_x² <= max p_x sum p_x <= m`. Also `|supp p|>=1/m` (since max atom
`<=m`). But maximizing `sum p_x²` over a distribution with cap `m` fills
`floor(1/m)` atoms at `m` and gives `N2≈m`, still far above `m^{17/16}`
(`m<1`, ratio `m^{1/16}<1`; at hyperplane `m=.027384`, cap gives `N2<=.027384`
vs required `.021902`, factor1.25). Support size alone does not help: for fixed
cap, spreading the remaining mass cannot reduce the maximal collision below
`~m`; the cap extremum is independent of support size. So cap/support/atom
bounds alone cannot prove the H2 floor.

### 3.2 Cap+collision distributional bound is close but needs a collision bound

For fixed atom cap `m` and collision `N2`, the minimum-entropy distribution
(water-filling on `k` atoms at cap `m`, one remainder, rest zeros) has entropy
`minH(m,N2)`. At all tested window points this lower bound exceeds the target:
(`outputs/entropy_gap_capcollision.json`, `scripts/entropy_gap_capcollision.py`)

| point | `minH(m,N2)` | target `17/16 L` | margin |
|---|---:|---:|---:|
| u1 hyperplane H | 3.891820 | 3.822647 | +.069173 |
| H deformation | 3.891820 | 3.753545 | +.138275 |
| S62 | 3.907289 | 3.771447 | +.135842 |
| S65 | 3.929152 | 3.770366 | +.158786 |
| p* | 3.910097 | 3.782531 | +.127566 |
| n2 S20 | 2.666305 | 2.520670 | +.145635 |

Thus a proof of a collision upper bound `q_x<=Q_cap(m)` below the
cap+collision threshold would close the entropy gap; equivalently the H2
bound `N2<=m^{17/16}`. No such bound is known beyond trivial `q_x<=1`; the
extremal cap-filled distribution has `q_x~1` and fails target. Distributional
constraints alone cannot give a universal bound—must use stationarity/global
minimality.

### 3.3 u1 face and s>u1

- **u1 face** `p in ker R_n cap Delta` (all are global minimizers,
  `m=theta^-n`): the sharper H2 floor `||p||² <= 7^{-2n/3}` (equiv.
  `H2>=(2/3)nln7`) is verified on known points (equality at n=3 hyperplane
  `1/49=7^{-2}`; H×H n=6 equality `1/2401`), but unproved for nonlinear face
  points. It would imply target (`(2/3)ln7 > 17/16 ln theta`). The lead's
  polynomial-method proof covers only linear `K^perp` with `dim K<=n/3`;
  nonlinear probability vectors in `ker R_n` are not covered.
- **s>u1:** global minimizers are not in `ker R_n`; the face floors do not
  apply. The H deformation `p_H` at s=.6 has equality for `H>=2/3 nln7` and
  `H2>=(2/3)nln7` (`H=H2=ln49`) but is non-global KKT/SOSC; for target
  `H>=17/16 L` it has margin .1383. Global minimality beyond KKT/SOSC is
  essential to exclude such equality points from the global candidate set.
- **Search:** no certified-global violation found at n=2/3/4; known candidate
  data all pass; outside-window crystals fail but are outside the window.
  No new exact rational violation.

---

## 4. Missing lemma / status

**Target lemma (unproved):** for all `n>=1`, all `s in [u1,3/5]`, all global
minimisers `p`: `H(p) >= (17/16)L_n`. Equivalently (sufficient H2 form)
`q_x <= m_n^{1/16}` / `||p||² <= m_n^{17/16}`. A weaker sufficient statement is
`H(p) >= L_n + c n` with `c>=lnθ/16=.07495387` (or constant floor
`H>=17/16 nlnθ=1.27421575n`); the stronger `H>=2/3 nln7=1.29727343n` is the
Phase-7 route. All remain unproved. Conditional only: if the entropy gap holds,
`Theta<=3.3141480544` by Phase-7 beta=1/16 integration. No unconditional
finite-only Theta claim; EOH out of scope.

---

## 5. Reproduction

From `runs/phase8/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-8 scripts:
- `entropy_gap_table.py` -> `outputs/entropy_gap_table.json`
- `entropy_gap_capcollision.py` -> `outputs/entropy_gap_capcollision.json`
Copied Phase-0..7 scripts/outputs remain in this directory; no pycache,
network, installs, or git; writes only this member directory.

---

## 6. Handoff to lead

- **Positive Phase-8:** exact reductions and complete known-candidate margins;
  tightest global point hyperplane (H margin `.069173`, norm ratio `.93317`);
  weaker sufficient floors `H>=17/16 nlnθ` and `H>=L+c n` with
  `c=lnθ/16=.07495387`; cap+collision lower bound exceeds target at known
  points (hyperplane `.069173` margin); clean equivalent collision/norm targets.
- **Negative:** no proof of `H>=17/16L` or H2 floor; atom cap/support and
  distributional cap+collision alone insufficient; no certified-global
  violation; nonlinear u1 face and s>u1 global minimality remain open.
- **Ledger suggestion:** entropy-gap lemma UNPROVED; known data pass; target
  `H2` floor `q_x<=m^{1/16}` is the cleanest sufficient sublemma; Phase-7
  conditional Theta bound remains conditional.
