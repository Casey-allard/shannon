# PHASE 1 RESULTS — Pod E: TRMI(1/8) and EOH(9/20,1/2) proof / global-falsification

**Program:** Shannon C7 first-principles program · **Phase:** 1
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-53`
**Lead:** `c7-pod-e` · **Roster (unchanged, 6):** `c7-pod-e`, `c7-e-w1` (TRMI),
`c7-e-w2` (verification/global bounds), `c7-e-w3` (global-minimality theory),
`c7-e-w4` (EOH), `c7-e-w5` (PTC calibration harness).
**Corridor:** unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
**No `Theta(C7)` bound is claimed.** All finite numbers are exact where marked, otherwise
lab/numeric; the conditional Theta numbers are conditional only.

---

## 0. Bottom line

1. **No all-`n` proof of TRMI(1/8) or EOH(9/20,1/2) was obtained.**
2. **No GLOBAL counterexample inside the stated windows was found at n=3 or n=4**
   (no n>=3/4 global counterexample at all). The only certified-global
   counterexamples are **outside the stated windows**, at exact n=2 crystal points
   (`s>=0.70`, Stage-30 certified global) and at s=1 crystals; these **refute every
   interval enlargement** of either statement containing `s>=0.70`.
3. **Important Phase-0 synthesis correction:** at the exact strict-local KKT points
   `S62`, `S65` (n=3,s=3/5) **EOH fails but TRMI(1/8) HOLDS** (ratios `0.127298`,
   `0.137190 > 1/8`); `TRMI(1/7)` fails there. Only EOH is refuted as a
   KKT/local-stationarity inequality. Random local-KKT scans at s=.56/.58/.60 find
   no TRMI violation among 99/60/50 points. TRMI may therefore be KKT/SOSC-accessible;
   EOH definitely needs outside-support global optimality.
4. **Sharp constants / windows** (data + exact where possible):
   - TRMI(1/8): min ratios at n=1 exact global `0.3093796` (s=u1), n=2 KKT `0.1636008`
     (s=3/5), n=3 p* `0.1452883` (s=3/5); overall recorded-candidate min `0.1452883`
     at p* (global open). Stated `beta=1/8` has margin `+0.02029`. Data support
     `beta` up to `0.1452883` if p* is global. The window upper endpoint 3/5 is
     conservative: n=3 local p*-continuation crosses 1/8 near s≈.615-0.6175,
     n=2 S16 branch crosses near s≈.6595, and certified-global failure occurs by
     s=.70. At s=1, TRMI fails (Δ=0, I_q=ln alpha_n).
   - EOH(9/20): min ratios n=1 exact `0.6800359` on [14/25,3/5] (at .56; extended
     [u1,1) min `0.4812118` at s_A=.618034), n=2 KKT `0.4688713` (s=3/5), n=3 p*
     `0.4521595` (s=3/5); overall recorded-candidate min `0.4521595` at p* (margin
     `+0.002159`, only 0.48%). n=2 local branch crosses 0.45 near s≈.612057
     (exact bracket [612/1000,613/1000]); certified-global crystal points s>=.70
     have ratios `0.3019-0.3095 << 0.45`.
   - EOH's stated lower endpoint 14/25 can be lowered empirically to u1 on n=1/n=2
     data, but its truth all-n is unproved; the safe proved-calibration interval
     remains `[14/25,3/5]`.
5. **Global certification gap quantified:** the DNN lower bound is exactly
   `vartheta^{-n}` for all n and s>=u1 (proved). At s=3/5: n=2 DNN gap
   `0.0024051` (2.579% of candidate), n=3 DNN gap `0.00105370` (3.705%); recorded
   Lasserre-2 at n=3 `0.02751686` leaves gap `0.00092113` (3.239%). Spectral PSD
   certificates fail because `W_s` has negative eigenvalue `-0.0811626` at s=.6.
   Hence no n=2 (s<1) or n=3 global certificate; p* global optimality is open.
6. **Single missing lemma unchanged** (`BLOCKER.md`): all-n global-minimizer
   entropy–overlap floor — concrete M-TRMI* / M-EOH*.

---

## 1. What was proved in Phase 1 (rigorous, all-n unless labelled)

- **Exact cap-defect KL identity** (w3): `n Delta_n(s;p) = H(p)+log m_n(s) =
  sum_x p_x log(m_n(s)/p_x)`; at any stationary/KKT point `K_xx=p_x/m_n(s)`, so
  `n Delta_n = E_p[-log K_xx]`. (K is the reversible Gibbs kernel.)
- **Universal all-n/all-p bounds** (w3):
  `q_x=Pr_q[X=Y]=Pr_q[a=0]`, `eta=1-q_x=Pr_q[a>=1] >= Lambda_n(s;p)`;
  hence `q_x <= 1-Lambda_n`, `||p||_2^2 = m_n q_x <= m_n(1-Lambda_n)`, and
  `Delta_n >= (1/n) log(1/q_x) >= -(1/n)log(1-Lambda_n) >= Lambda_n/n`.
  Variance: `(nLambda)^2 (1/eta - 1) <= Var_q(a) <= n^2 Lambda(1-Lambda)`.
  (Too weak for the targets: at p*, `Delta=.16279` vs `Lambda/n=.04321`.)
- **New all-n I_q–Lambda–m envelope** (w3): with `L1(s)=-log m_1(s)`,
  `m_n<=m_1^n` and `m_n>=m_n(u1)=vartheta^{-n}` give
  `L1(s) <= (1/n)log(1/m_n) <= log vartheta` and
  `L1(s)-Lambda_n log(1/s) <= I_q/n <= log vartheta - Lambda_n log(1/s)`.
  Hence `I_q/n >= c_I(s):=L1(s)-log(1/s) >= log(vartheta u1)=0.6103992818`,
  reaching `0.670308` at s=3/5 (improves phase-0 L0).
- **Tensorization/product stability** (w1,w4): under tensor products `Delta` and
  `Lambda` are size-weighted averages (`nDelta` additive, `E[a]` additive) and
  `I_q` additive; TRMI is additive-ratio stable, EOH stable by concavity of sqrt:
  product ratios are weighted averages of factor ratios. Product ratios at s=.6:
  `p1^2 .68927`, `p1p2 .55018`, `p2^2 .46887`, `p2 p* .45884`, `p*^2 .452159`.
  Product induction cannot start because non-product minimizers already win at
  n=2 (`m_1(3/5)^2=.09420645 > m_2=.09325707`) and n=3
  (`m_3=.02843799 < m_1 m_2=.02862346`).
- **DNN floor** (w2): `W_s^{otimes n} - vartheta^{-n} J = (W_{u1}^{otimes n} -
  vartheta^{-n}J)+(W_s^{otimes n}-W_{u1}^{otimes n})`, first PSD (recorded),
  second entrywise nonnegative for `s>=u1`; hence the DNN/copositive dual value is
  exactly `vartheta^{-n}` for all n,s>=u1. Symmetry-reduced primal/dual SDP
  numerics at n=1,2,3 agree to 1e-9. This is the exact limit of the DNN family.
- **Global-minimality structure** (w1,w3): full global optimality of p is
  equivalent to KKT + copositivity of `W_s^{otimes n}-m_n J` on `R_+^{7^n}`;
  within-support global minimality is equivalent to `K_T>=0` = local SOSC;
  all positive reweightings / within-support exchange / symmetry averaging reduce
  to this and cannot distinguish global from local. For `m<=1/2`, all 2-point
  principal copositivity cuts are automatic. Genuine global content is
  outside-support copositivity.
- **Symmetry averaging is invalid** (w1): `D7 wr S2` averaging of `p2(3/5)` raises
  the energy `.09325707 -> .09877551` (factor 1.05917), because `W_s` is indefinite
  for s>u1 (eigenvalue 1+2s cos(6pi/7)<0).
- **Non-crystallinity route closed** (w3, corrected): proving `m_n(s)<1/alpha_n`
  from the product bound `m_n<=m_k(s)^{n/k}` would need
  `m_k(s)^{1/k}<1/Theta`, i.e. an **upper** bound `Theta<1/m_k(s)^{1/k}`.
  Every feasible base satisfies `m_k(s)^{1/k}>=1/vartheta`, so known
  `Theta>=Theta_lo` cannot help; at s=3/5 `1/m1=101/31=3.2580645 < Theta_lo`.
  (The earlier draft claim with reversed inequality direction was removed.)
  Non-crystallinity on (u1,1) remains open.
- **Conditional implications (corrected, all-n algebra)**: on [u1,3/5], using
  `Delta<=F_s(Lambda)` and `Delta>=beta(L1(s)-Lambda log(1/s))` gives
  `G_s(Lambda)=F_s(Lambda)+beta Lambda log(1/s) >= beta L1(s)`; the smaller root
  `x_beta(s)>0` gives `Lambda_n>=x_beta(s)` and
  `Theta<=vartheta exp(-int_{u1}^{3/5} x_beta(s) ds/s)`.
  For TRMI beta=1/8: `x(0.6)=0.031492`, integral `0.002505121854` ⇒
  **conditional** `Theta<=3.3093664483`; beta=1/7 ⇒ `3.3078383416`.
  For EOH+noncrystallinity: exact s-dependent integral `0.000332762864` ⇒
  **conditional** `Theta<=3.3165633946` (phase-0 constant floor 3.3165802608).
  All conditional only; non-crystallinity is a separate open obligation for EOH
  (and TRMI fails at crystals).

---

## 2. Interval sharpening and certified-GLOBAL counterexamples (outside window)

### 2.1 Certified-global n=2 crystal phase (decisive for interval enlargement)

Stage-30 certified global (Parrilo-K1 copositive SDP + exhaustive KKT-MILP
receipts, cited not re-run here) at `s=0.70,0.75,0.80,0.85,0.90,0.95`:
support `S13={0,1,3,7,8,12,17,22,27,32,35,37,47}` = nine isolates plus a K4 block
`{0,1,7,8}`; exact rational KKT:
`m_2(s)=1/(9+4/(1+s)^2)`, `p_x=m` on 9 isolates, `p_x=m/(1+s)^2` on K4, positive
weights/slacks/tangent PD; `E_q[a]`, `Lambda_2` match Stage-30 receipts to <1e-10
(w4 exact; w1,w5 independently exact-recomputed ratios).

| s | m exact | TRMI ratio `Delta/(I_q/2)` | EOH ratio `Delta/sqrt(Lambda)` |
|---:|---|---:|---:|
| 7/10 | `289/3001` | 0.0614716040 | 0.3018997873 |
| 3/4 | `49/505` | 0.0616310934 | 0.3043145020 |
| 4/5 | `81/829` | 0.0616054583 | 0.3062201203 |
| 17/20 | `1369/13921` | 0.0614258907 | 0.3076857370 |
| 9/10 | `361/3649` | 0.0611186327 | 0.3087697774 |
| 19/20 | `1521/15289` | 0.0607057882 | 0.3095219625 |

**Consequence:** at certified-GLOBAL points, TRMI(1/8) and EOH(9/20,1/2) both fail
for every interval enlargement containing s>=0.70. This is an exact GLOBAL
counterexample to the *interval-enlarged* statements (not to the stated windows).
A rational-log interval certificate of `G=H+log m-(1/8)I_q<0` is in w1
`outputs/crystal_global_trmi.json`.

### 2.2 Local strict-KKT branch thresholds (not global-certified)

n=2 exact rational KKT branches (w4/w5):
- EOH ratio crosses 0.45 on the S20 branch at `s≈0.6120570476`, exact bracket
  `[612/1000: .4501191435 pass, 613/1000: .4479642059 fail]`; phase boundary
  S20→S16 at `s1*=(sqrt5-1)/2=0.61803398875` where ratio `.432884` (fail).
  S16 at s=.62 ratio .432903; s=.65 .42889; s=.67 .36899.
- TRMI ratio crosses 1/8 on S16 at `s≈0.6594985658`, exact bracket
  `[659/1000: .1253156057 pass, 660/1000: .1246784006 fail]`.
- Best-m branch switches S16→S13 near `s≈0.6671119`; beyond, ratios ~.061/.30.
These .61-.67 points are exact strict-local KKT on the Stage-30 continuation
diagram, **not** globally certified; they are not counterexamples to the stated
windows. At `s=5/8` exact KKT: TRMI `.139450` holds, EOH `.432829` fails
(EOH window essential); at `s=13/20`: TRMI `.130362`, EOH `.428895` (both fail).
At s=1 crystals: Δ=Λ=0; TRMI fails (`I_q=ln alpha_n>0`), EOH degenerate 0>=0.

### 2.3 n=1 exact global behavior (all s)

Exact phase diagram (Branch A `{0,1,2,3,5}`, `m=(1+s-s^2)/(5-s-s^2)` on
`[u1,s_A]`; Branch B `{0,1,3,5}`, `m=(1+s)/(2(2+s))` on `[s_A,1]`;
`s_A=(sqrt5-1)/2`). Ratios:
- on `[u1,3/5]`: TRMI min `0.30937956` at u1; EOH min `0.67866951` at u1;
- on `[14/25,3/5]`: TRMI min `0.30973590`, EOH min `0.68003586` at s=.56;
- extended `[u1,1)`: TRMI min `0.16646866`, EOH min `0.48121183` at s_A;
- at s=1: TRMI fails (Δ=0, I_q=ln3); EOH 0>=0 with non-crystallinity failing.

Rigorous n=1 Branch-A interval certificate (w1/w5, Fraction outward rounding +
rational log bounds) over `[277479/500000,3/5]`: `G=Delta-(1/8)I_q >=
0.1943037845 > 0`; beta=1/7 `>=0.1752811101`; certified ratio lower bounds
TRMI `0.3073986662`, EOH `0.6764046603` (same continuum-branch classification
caveat as phase 0: algebraic A-vs-B plus exhaustive rational KKT grids, no
symbolic Sturm over all supports).

---

## 3. n=3 and n=4 laboratory data (global status open)

### 3.1 n=3

- Saved `p*` at s=3/5: support 87, exact `m*=2218112/77998197`, exact residual 0,
  min off-slack `1833619/1949954925>0`, tangent eig `8.40e-3>0`; H=4.0483999361,
  Δ=0.1627902029, Λ=0.1296203690, I_q=3.3613891099, TRMI ratio **0.1452883295**,
  EOH ratio **0.4521594769**; global optimality OPEN.
- Refined numeric FISTA+active-set KKT candidates across the EOH window (w4
  `n3_refine.json`): s=.56 support105 `m=.027536245`, ratios TRMI .234327,
  EOH .566323; s=.57 supp99 `m=.027809615`, EOH .51018; s=.58 supp90
  `m=.028041300`, TRMI .164061, EOH .476452; s=.59 supp87 `m=.028246467`,
  EOH .46498; s=.60 p* `.028437991`, EOH .452159. (s=.56/.57 lower-m numeric
  records vs phase-0 p*-branch points.) Numeric/lab; no global cert.
- w1 p*-branch continuation ratios: .145288(.600), .142560(.6025),
  .139673(.605), .136603(.6075), .133315(.610), .129753(.6125), .125807(.615),
  .121128(.6175), .108224(.620): local crossing of 1/8 between .615 and .6175.

### 3.2 n=4 (s=3/5)

Products of factor minimizers are exact KKT (by factor slacks); best product
`p2⊗p2`: exact/float energy `0.00869688113625`, support 400, off-slack
`.000624`, tangent min eig `9.27e-3`, TRMI ratio `.1636008`, EOH ratio `.4688713`.
Other products: `p1⊗p3` energy `.00872849219` (TRMI `.185060`, EOH `.520499`),
`p1⊗p1⊗p2` `.00878541755` (`.235618`,`.587486`), `p1^4` `.00887485529`
(`.310747`,`.689267`). Fresh FISTA + active-set searches (w2,w4; random/sparse/
perturbed starts) found no non-product below p2⊗p2 and no violating ratio
(random best ~`.008836-.008871`, 1.6-2.0% above). All products satisfy TRMI+EOH.
No n=4 global certificate; global optimality open.

---

## 4. Proof attempts recorded (positive and negative steps)

1. **Stronger sufficient inequality** `H(p) >= (9/8)(-log m_n(s))` (implies TRMI
   because `I_q <= -log m_n`): holds all window candidates (min `Delta/(-log m/n)
   =0.1371816` at p*) but **fails at S62** `H/(-log m)=1.118052<1.125`; so cannot
   be a KKT-only lemma (w1).
2. **Conditional-entropy lower bound** `H(Y|X) >= sum_x p_x h_2(p_x/m_n)` from
   `K_xx=p_x/m_n`; sharpened water-filling using `K_xy<=s p_y/m_n` for admissible
   y!=x: sufficient at n=1,2,p* but **short at S62 by 0.00419**
   (`0.612154<0.616343`) - route cannot close at KKT level (w1).
3. **Reverse envelope `Delta<=F_s(Lambda)`** gives only an upper bound (slack
   `.2465` at p*); no lower bound follows (w1). Using it together with TRMI gives
   the conditional Lambda floor (w3).
4. **Rényi/collision route** `Delta>=-log q_x/n` too weak: at p* bound `0.1162325`
   vs EOH RHS `0.162109`; min Rényi-only ratio over all points `0.177740` (n=2
   crystal s=.95), so at best a weaker `c<=.1777` could be attacked by
   `-log q_x >= c sqrt(n E[a])`; no proof, near-code KKT delicate (w4).
5. **Cap-defect bound** gives only `.002812` at p* - far too weak (w4).
6. **Symmetry averaging** invalid (energy increases 1.0592x); **tensorization**
   only amplifies products and product induction fails at n=2,n=3 (w1,w4).
7. **Within-support reweighting / conditioning / KKT+SOSC** cannot yield global
   inequalities beyond `K_T>=0`; all 2-point copositivity cuts automatic m<=1/2;
   no quantitative entropy consequence from outside-support copositivity was
   obtained (w1,w3). **Non-crystallinity via product-vs-code** direction closed
   (needs upper bound on Theta<1/base; all bases >=1/vartheta) (w3).
8. **Local KKT TRMI robustness**: S62/S65 and random local KKT scans (n=1 all 15,
   n=2 99, n=3 60/50) find no TRMI(1/8) violation; TRMI(1/7) fails at S62/S65.
   EOH is refuted at S62/S65. Hence TRMI may be KKT/SOSC-accessible; EOH requires
   global optimality (w1,w2,w3,w5).
9. **Global bounds**: DNN = vartheta^{-n} exactly (proved); numeric gaps 2.58%
   (n=2) and 3.71% (n=3); Lasserre-2 gap 3.24% at n=3; spectral PSD impossible at
   s=.6 (negative eigenvalue); no global certification of n=2/n=3 candidates and
   no n=3/n=4 global counterexample (w2).

---

## 5. Sharpest statement of remaining gaps

- **M-TRMI***: prove `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` for all `n>=1`,
  `s in [u1,3/5]`, all global minimizers p, together with non-crystallinity
  (crystals fail TRMI; equivalently no exact uniform-code global minimizer at
  s in (u1,3/5]); smallest open tests n=3 at s<3/5 and n=4 at s=.6.
- **M-EOH***: prove `Lambda_n(s;p)>0` and `Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2}`
  for all `n>=1`, `s in [14/25,3/5]`, all global minimizers p; smallest open tests
  n=3 at s in [14/25,3/5) and n=4 at s=.6.
- **Global optimality**: m_3(3/5) candidate p* (DNN/level-2 gaps 3.7%/3.2%),
  n=2 s<1 branch equality, n>=4 all global open.
- **Exact global counterexamples** only outside stated windows: n=2 certified
  global crystal s>=0.70 (both inequalities fail), s=1 crystals (TRMI fails, EOH
  degenerate). No exact global violation inside the windows and no n>=3/4 global
  counterexample found.
- **Conditional gap numbers** (NOT bounds): TRMI(1/8) `<=3.3093664483`;
  TRMI(1/7) `<=3.3078383416`; EOH+noncrystallinity `<=3.3165633946`.

## 6. Artifacts

Root: `PHASE1_BRIEF.md`, `PHASE1_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`. Members: `members/c7-pod-e/` (lead sharp scan + README/submission),
`members/c7-e-w1/` (TRMI), `members/c7-e-w2/` (verification/global bounds),
`members/c7-e-w3/` (global-minimality lemmas), `members/c7-e-w4/` (EOH),
`members/c7-e-w5/` (PTC harness), each with README.md, submission.json, scripts/,
outputs/.
