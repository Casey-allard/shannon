# c7-e-w5 — Phase 1: deterministic PTC calibration/verification harness for TRMI(1/8) and EOH(9/20,1/2)

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-53` (phase 1).
**Status:** `partial` — verification/calibration complete and all checks PASS
(15/15); no all-n proof; no exact-global counterexample to TRMI(1/8) or
EOH(9/20,1/2) on the stated windows. EOH(9/20,1/2) is refuted as a
KKT/local statement by S62/S65; TRMI(1/8) survives them narrowly.
**Outside the stated windows both statements are refuted at certified-global
n=2 crystal points `s=0.70,...,0.95`** (Stage-30 global certification; ratios
`~0.0607–0.0616 < 1/8` for TRMI and `~0.3019–0.3095 < 9/20` for EOH).
**No finite-only statement is a `Theta(C7)` bound.**

---

## 0. Deliverables and run commands

All writes are confined to
`runs/phase1/pod_e_entropy/members/c7-e-w5/`.

| Path | Purpose |
| :--- | :--- |
| `scripts/ptc_core.py` | Exact rational KKT solver, entropy/overlap features, Fragment interval arithmetic with rational log/sqrt bounds, n=1 branch formulas |
| `scripts/ptc_harness.py` | Deterministic PTC harness: all checks, scans, thresholds, positive/negative steps |
| `outputs/ptc_report.json` | Machine-readable report (PASS, 15 checks, tables, thresholds) |
| `outputs/ptc_report.txt` | Human-readable report |
| `README.md`, `submission.json` | This note and machine-readable submission |

Run from this member directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/ptc_harness.py
```

Deterministic: fixed inputs, no RNG, no network, no installs, no pycache.
Observed: Python 3.15.0, numpy 2.5.4, scipy 1.18.1.

Labels used below:
**[EXACT]** rational/algebraic arithmetic or exact rational linear solve;
**[RIGOROUS]** exact Fraction interval arithmetic + rational log/sqrt bounds;
**[NUM]** floating logs/eigenvalues or float scans (laboratory data only);
**[OPEN]** global optimality not proved.

---

## 1. Definitions fixed in the harness

`C7` on `Z7`; `W_s = I + s A(C7)`; `W_s^{⊗n}(x,y)=s^{a(x,y)}` if every
coordinate is equal or C7-adjacent, else 0, with
`a(x,y)=#{i: x_i ~_{C7} y_i}` (adjacent only; equal gives 0);
`u1=1/(2cos(pi/7))=0.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`,
`s_A=(sqrt5-1)/2=0.6180339887498949`.

```
m_n(s)       = min_{p in Delta(V_n)} p^T W_s^{⊗n} p
q(x,y)       = p_x p_y W_s^{⊗n}(x,y) / m_n(s)
Delta_n(s;p)= (H(p) + ln m_n(s)) / n
Lambda_n(s;p)= E_q[a] / n
I_q(X;Y)     = 2H(p) - H(q) = H(p) - H(Y|X)          (natural logs)
TRMI(beta):    Delta_n(s;p) >= beta * I_q / n,  all n>=1, s in [u1,3/5], all p in Argmin_n(s)
EOH(c,1/2):    Delta_n(s;p) >= c * Lambda_n(s;p)^{1/2}, all n>=1, s in [14/25,3/5], all global minimizers with Lambda>0
```

Target constants: `beta=1/8=0.125`, `c=9/20=0.45`.

`ptc_core.py` builds the 27-neighbor sparse `W_s^{⊗n}` for n=1,2,3 and
computes `H, H(q), Delta, Lambda, E_q[a], I_q, q_x, Vh, Var_q(a), Var_q(r),
Theta, C1` from the definition. Exact KKT solves use Gaussian elimination over
`Q`; strict-local checks use tangent eigenvalues of `W_SS` (float).

---

## 2. Exact reproduction results (all checks PASS)

### 2.1 n=1 exact phase diagram — [EXACT]

Exhaustive exact rational KKT enumeration over all 127 nonempty supports at
the nine key rational `s` reproduces the two-branch diagram:

```
Branch A (support {0,1,2,3,5}):  p=(a,b,b,a,0,c,0),
   a=1/(5-s-s^2), b=(1-s)/(5-s-s^2), c=(1+s-s^2)/(5-s-s^2),  m_A=c
Branch B (support {0,1,3,5}):    p=(a,a,0,b,0,b,0),
   a=1/(2(2+s)), b=(1+s)/(2(2+s)),  m_B=b
```

Transition at `s_A=(sqrt5-1)/2`: the algebraic difference
`m_A-m_B` has numerator `(1-s)(s^2+s-1)` over a positive denominator; it is
negative (`m_A<m_B`) for `s<s_A`, positive for `s>s_A`. Verified at
`s ∈ {14/25,29/50,3/5,5/8,13/20,7/10,4/5,9/10,1}`: `m_min=min(m_A,m_B)` in
every case; 7 global symmetry copies of the winning branch for `s<1`.

- At `s=3/5`: `m_1=31/101`, the global weights on `{0,1,2,3,5}` are
  `(25,10,10,25,31)/101`, plus 7 rotations/reflections; `m_B=4/13` is larger.
- Exact KKT count: **15** interior feasible KKT supports for every rational
  `s<1` (the 15th is the uniform full 7-support, e.g. `p=(1/7,...,1/7)` with
  `m=11/35` at `s=3/5`), reconciling phase-0's "15 KKT supports". At `s=1`
  there are 8 feasible supports: 7 uniform maximum-independent-triple codes
  (the global minimizers, `m=1/3`) plus the uniform full 7-support (`m=3/7`).
- At `s=1`, the seven uniform codes on max independent triples are global
  minimizers with `Delta=0`, `Lambda=0`, `I_q=ln 3` (exact rational `m=1/3`).
  Hence TRMI(beta) fails at `s=1` for every `beta>0`; EOH is `0>=0` equality
  with `Lambda=0` (non-crystallinity clause fails).
- Exact fine rational grid `s=k/1000`, `k=555..600` (46 points): every point
  global-minimizes on Branch A; minimum ratios over the grid
  `TRMI=0.3093827289`, `EOH=0.6786810412`.

**Caveat (honest, same as phase 0):** the A-vs-B comparison is algebraic and
the enumeration is exhaustive at the listed rational grid points; no symbolic
Sturm exclusion over all other supports on the real continuum is claimed.

### 2.2 n=1 rigorous Branch-A interval certificates — [RIGOROUS]

Over `[r0, 3/5] = [277479/500000, 3/5]` (`r0=0.554958 < u1`, 150 rational
cells), using exact Fraction interval arithmetic with outward rounding and
rigorous atanh-series rational bounds for logs and sqrt:

| quantity | certified lower bound | upper bound |
| :--- | ---: | ---: |
| `G=Delta-(1/8) I_q` | **0.1943037845** | 0.1990557319 |
| `G=Delta-(1/7) I_q` | **0.1752811101** | 0.1801354096 |
| ratio `Delta/I_q` (TRMI) | **0.3073986662** | 0.3128943111 |
| ratio `Delta/sqrt(Lambda)` (EOH) | **0.6764046603** | 0.6916914503 |
| `Delta` | 0.3274625052 | — |
| `I_q` | 1.0575406628 | — |

All lower bounds are strictly positive; the certificate proves
TRMI(1/8), TRMI(1/7), EOH(9/20,1/2) and the ratio lower bounds **on Branch A
over the listed rational interval**. It includes a tiny region below `u1`.

### 2.3 n=2 exact rational KKT points — [EXACT] KKT/local; global OPEN

Independent exact rational linear solve from each recorded support reproduces
all 11 recorded rational values of `m_2(s)` (residual `0` exactly, positive
weights, positive off-support slack, strict local tangent eigenvalues >0 for
`s<1`):

| `s` | support size | exact `m_2(s)` | TRMI ratio | EOH ratio |
| ---: | ---: | :--- | ---: | ---: |
| 14/25 | 21 | `13190812676266797/144694809804295625` | 0.19764613 | 0.50363302 |
| 57/100 | 20 | `15880849165539901/173128706060368004` | 0.18488532 | 0.49163229 |
| 23/40 | 20 | `10283018594121/111771763352324` | 0.18213071 | 0.48916345 |
| 29/50 | 20 | `60526034141811/655999347571844` | 0.17910182 | 0.48628050 |
| **3/5** | 20 | **`143104/1534511`** | **0.16360081** | **0.46887129** |
| 5/8 | 16 | `3431/36376` | 0.13945009 | 0.43282881 |
| 13/20 | 16 | `123899/1300872` | 0.13036163 | 0.42889496 |
| 7/10 | 13 | `289/3001` | 0.06147160 | 0.30189979 |
| 4/5 | 13 | `81/829` | 0.06160546 | 0.30622012 |
| 9/10 | 13 | `361/3649` | 0.06111863 | 0.30876978 |
| 1 | 10 | `1/10` | 0 (Delta=0) | undefined (Lambda=0) |

At `s=3/5`, our independently computed features reproduce phase-0 values
`H=2.7354657601, Delta=0.1815351781, Lambda=0.1499043771, E=0.2998087542,
I_q=2.2192454100, q_x=0.7533031297, Theta=0.1710046653, C1=0.2606271414`
with max abs diff `8.9e-16`. Global equality at `s=14/25,3/5` remains OPEN
(prior S30 K1 bracket only; `s=1` is exact global via `alpha(C7^2)=10`).

Exact rational crossing brackets (all KKT inequalities verified exactly):
- EOH(9/20) on S20: `s=612/1000=153/250` ratio **0.4501191435 > 0.45**;
  `s=613/1000` ratio **0.4479642059 < 0.45**.
- TRMI(1/8) on S16: `s=659/1000` ratio **0.1253156057 > 0.125**;
  `s=660/1000=33/50` ratio **0.1246784006 < 0.125**.

### 2.4 n=3 saved `p*` at `s=3/5` — [EXACT] KKT/local; global OPEN

Parsed from the saved phase-0 distribution (support 87, all weights positive);
independently recomputed:

- exact `m* = 2218112/77998197 = 0.0284379906884`;
- exact on-support KKT residual `max |(W p*)_i - m*| = 0` over `Q`;
- exact min off-support slack `1833619/1949954925 = 0.000940339172 > 0`;
- sum of weights exactly 1; strict local tangent eigenvalue
  `8.40e-3 > 0`.

Features (LAB/NUM logs; reproduce phase-0 to `1.5e-15`):
`H=4.0483999361, Delta=0.1627902029, Lambda=0.1296203690, E=0.3888611069,
I_q=3.3613891099, q_x=0.7056065226, Theta=0.2763884852, C1=0.3959177196`.
Ratios: **TRMI = 0.1452883295**, **EOH = 0.4521594769**.
Global optimality of `p*` is **OPEN** (strict local KKT only; DNN/level-2 gaps
from phase 0 unchanged).

### 2.5 S62 / S65 local-KKT failure distinction — [EXACT] KKT/local

Parsed from `W6_C1.md` (`S_62` 62-vertex support, `S_65` 65-vertex support),
independently solved exactly at `n=3, s=3/5`:

| point | support | `m` (float) | `C1` | `Theta` | TRMI ratio | EOH ratio |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| S62 | 62 | 0.02873621563 | **-0.0020490398** | -0.0920115578 | **0.1272978422** | **0.3405417164** |
| S65 | 65 | 0.02876547253 | **+0.0199338770** | -0.0768085151 | **0.1371898634** | **0.3583617637** |

Both are strict local KKT minima (positive weights, positive off-support
slack, positive tangent eigenvalues). Consequences:

- **EOH(9/20,1/2) FAILS at both** (`0.34054`, `0.35836 < 0.45`): EOH is not
  a consequence of KKT / local second-order optimality. Any `c > 0.3405417`
  already fails at S62 over all KKT points.
- **TRMI(1/8) HOLDS at both** (`0.12730`, `0.13719 > 0.125`), narrowly at
  S62 (margin `0.002298` in ratio). But **TRMI(1/7) fails at both**
  (`< 1/7 = 0.142857`), so `beta=1/7` is not a KKT-universal improvement;
  only `beta <= 0.1272978...` survives these local points.
- Neither S62 nor S65 is global: `p*` is a feasible distribution with strictly
  lower `m*=0.02843799069 < 0.0287362/0.0287655`. This is unconditional (it
  does not require knowing `p*` is global).

### 2.6 CERTIFIED-GLOBAL n=2 crystal phase — interval-enlargement counterexample

Independently solved exactly from the w4 phase-1 saved crystal support
`S13={0,1,3,7,8,12,17,22,27,32,35,37,47}` = 9 isolated vertices + K4 block
`{0,1,7,8}` at the six rational points `s=7/10,3/4,4/5,17/20,9/10,19/20`.
The exact rational KKT solution has
`m_2(s)=1/(9+4/(1+s)^2)`, weights `p_x=m` on the 9 isolated vertices and
`p_x=m/(1+s)^2` on the K4 block, all weights positive, exact on-support
residual 0, positive off-support slack, positive tangent eigenvalues; the
exact values of `1/m_2` and `Lambda_2` match the Stage-30 receipts
`s30_1_receipts.json` (`d2_global_milp_certifications`, phase `9K1+K4`,
status `CERTIFIED NUMERIC`, cases `[0,2,2,2]`) to `<1e-10`. The global
optimality itself is the cited Stage-30 Parrilo-`K1` SDP + exhaustive KKT-MILP
certification (not re-run here).

| `s` | exact `m_2(s)` | TRMI ratio | EOH ratio | TRMI(1/8) | EOH(9/20) |
|---:|:---|---:|---:|:---:|:---:|
| 7/10 | `289/3001` | **0.06147160** | **0.30189979** | FAIL | FAIL |
| 3/4 | `49/505` | **0.06163109** | **0.30431450** | FAIL | FAIL |
| 4/5 | `81/829` | **0.06160546** | **0.30622012** | FAIL | FAIL |
| 17/20 | `1369/13921` | **0.06142589** | **0.30768574** | FAIL | FAIL |
| 9/10 | `361/3649` | **0.06111863** | **0.30876978** | FAIL | FAIL |
| 19/20 | `1521/15289` | **0.06070579** | **0.30952196** | FAIL | FAIL |

(Full `H, Delta, Lambda, E, I_q`, exact weights/slack/tangent eigenvalues for
each row are in `outputs/ptc_report.json`, check
`n2.crystal_global_enlargement_counterexample`; `Delta` ranges
`0.069889–0.070922`, `Lambda` `0.0509835–0.0548837`.)

**Consequence:** both TRMI(1/8) and EOH(9/20,1/2) are false for every
`s`-interval enlargement containing `s >= 0.70`, at points certified GLOBAL by
Stage 30. The stated windows `[u1,3/5]` and `[14/25,3/5]` are genuinely
internal to the liquid phase and cannot be enlarged to include the crystal
phase. (An independent check on the w1 S13 support at `.70,.80,.90` gives
identical ratios and m values.)

---

## 3. Empirical sharp constants and windows (with labels)

All numbers are from the recorded global-minimizer **candidates**; only n=1
and the n=2 product at `u1` are exact-global.

| family | status | min TRMI ratio `Delta/(I_q/n)` | min EOH ratio `Delta/sqrt(Lambda)` |
| :--- | :--- | :--- | :--- |
| n=1 exact global, `s∈[u1,3/5]` | EXACT | **0.30937956** at `s=u1` | **0.67866951** at `s=u1` |
| n=1 exact global, `s∈[14/25,3/5]` | EXACT | 0.30973590 at `s=14/25` | 0.68003586 at `s=14/25` |
| n=1 exact global extended `s∈[u1,1)` | EXACT | 0.16646866 at `s=s_A` | 0.48121183 at `s=s_A` |
| n=2 exact global product at `s=u1` | EXACT (`m_2(u1)=vartheta^{-2}`) | 0.30937956 | 0.67866951 |
| n=2 KKT candidates, `s∈[14/25,3/5]` | local KKT, global OPEN | **0.16360081** at `s=3/5` | **0.46887129** at `s=3/5` |
| n=3 saved `p*`, `s=3/5` | local KKT, global OPEN | **0.14528833** | **0.45215948** |
| n=2 certified-GLOBAL crystal, `s=.70–.95` **outside windows** | **Stage-30 GLOBAL cert** | **0.06071–0.06163 (FAIL)** | **0.30190–0.30952 (FAIL)** |

- **Empirical sharp constants (over recorded candidates):**
  `beta_emp = 0.1452883295`, `c_emp = 0.4521594769`, both at `n=3, p*, s=3/5`.
  Stated constants have margins `beta=1/8`: `+0.0202883` in ratio;
  `c=9/20`: `+0.00215948` in ratio (tight).
- **If `p*` is proved global**, then `TRMI(beta)` fails for every
  `beta > 0.1452883295` and `EOH(c,1/2)` fails for every `c > 0.4521594769`
  at `p*`. These are **conditional on p* global optimality**; no exact-global
  counterexample to `beta>1/8` or `c>9/20` exists **on the stated windows**.
  In particular `beta=1/7=0.142857` and `c=9/20=0.45` remain consistent with
  all recorded global-minimizer candidates inside the windows. **Outside the
  windows**, the Stage-30 certified-global n=2 crystal points
  `s=0.70,...,0.95` violate both (see §2.6), so no enlargement containing
  `s>=0.70` is possible.
- **n=2 at `u1` exact global:** the product `p1(u1)⊗p1(u1)` achieves
  `m_2(u1)=vartheta^{-2}` and has the same ratios as n=1 (`0.30938`,
  `0.67867`), confirming product tensorization.

---

## 4. Thresholds, finer scans and permissible intervals

### n=1 (exact branch formulas; extrema float [NUM])
- No ratio crossing on `[u1,1)`: TRMI ratio minimum `.16646866 > 1/8` at
  `s_A`; EOH positive-Λ ratio minimum `.48121183 > 9/20` at `s_A`.
- At `s=1`: TRMI fails exactly (`Delta=0, I_q=ln3`); EOH degenerates
  (`Lambda=0`, `0>=0`) and non-crystallinity fails. Therefore n=1 alone
  permits enlarging both upper windows to just below 1; it does not impose
  the `3/5` cut.

### n=2 candidates (float KKT branches; exact rational brackets)
Support validity intervals (float scan, LAB/NUM):
`S21 [u1, 0.563525]`, `S20 [0.563636, 0.617932]`,
`S16 [0.618043, 0.707051]`, `S13 [0.618043, 0.999889]`, `S10 at s=1`.
The best (lowest-m) branch switches S16→S13 near `s≈0.6671119`.

Crossing thresholds on best n=2 KKT candidates:
- **EOH(9/20,1/2)** crosses on S20 at `s≈0.6120570476`; exact rational
  bracket `[612/1000, 613/1000]` with ratios `.45011914 > .45 > .44796421`.
  So the EOH window cannot be raised above `~0.612057` without an n=2 KKT
  candidate violating EOH(9/20). The stated upper `3/5` is safe.
- **TRMI(1/8)** crosses on S16 at `s≈0.6594985658`; exact rational bracket
  `[659/1000, 660/1000]` with ratios `.12531561 > .125 > .12467840`. So the
  TRMI window cannot be raised above `~0.659499` without an n=2 candidate
  violation; the stated upper `3/5` is safe.
- Beyond the crossing / on S13 (`s>~0.667`), best candidates give ratios
  `~0.0611` (TRMI) and `~0.30–0.31` (EOH), both far below constants. At
  `s=1` code: `Delta=Lambda=0`, `I_q=ln10`, TRMI fails; EOH degenerate.
- Lowering endpoints: stated EOH lower `14/25=0.56` can be lowered empirically
  to `u1` (n=1 exact on all `[u1,1)`; n=2 exact-global product at `u1`; S21
  near `u1`; ratios `.6787/.5085`). Stated TRMI window already starts at
  `u1`; n=1/2 data pass there. Conditions at `n=3` for `s<3/5` and `n=4`
  remain untested/open, so these are empirical permissibility statements,
  not proofs.

**Enlargement/lowering verdict:** on all recorded global-minimizer candidates
the admissible windows can be only mildly enlarged beyond `3/5` on the upper
side (`EOH` to `~0.612057`, `TRMI` to `~0.659499`, limited by n=2 KKT
candidates), and in fact the certified-global n=2 crystal points at `s>=0.70`
refute **both** statements for any enlargement containing `s>=0.70`
(§2.6). The EOH lower endpoint can be lowered from `14/25` toward `u1` on
n=1 and the exact-global n=2 product at `u1`; the stated windows
`[u1,3/5]` and `[14/25,3/5]` are safely inside the empirical pass region.
Constants could numerically be raised to `beta≈0.145288` and
`c≈0.452159` only on the open-global `p*` candidate.

---

## 5. Positive and negative steps recorded

**Positive (verified):** exact n=1 phase diagram and fine rational grid;
rigorous n=1 Branch-A interval certificates for TRMI(1/8), TRMI(1/7) and
EOH(9/20,1/2); exact rational reproduction of all n=2 KKT points, residuals,
slacks, strict-local tangent eigenvalues and feature values; exact n=3 `p*`
KKT/moments reproduction; S62/S65 exact distinction; exact crossing brackets;
exact independent verification of the certified-global n=2 crystal phase at
`s=.70,.75,.80,.85,.90,.95` (ratios `0.0607–0.0616` TRMI and `0.3019–0.3095`
EOH, both below stated constants; matches Stage-30 `exact_inv_m2` and
`Lambda2` receipts); empirical sharp constants table; reconciliation of
phase-0's 15 KKT supports (the full 7-support is the 15th).

**Negative / obstructions:** no all-n proof; EOH(9/20,1/2) fails at exact
strict-local KKT S62/S65; TRMI(1/7) also fails at S62/S65 though TRMI(1/8)
survives narrowly; n=2 best KKT candidates violate EOH for `s>~0.612057` and
TRMI for `s>~0.659499`, so the stated windows cannot be extended to full
`[u1,1]`; at `s=1` TRMI fails exactly and EOH loses Λ>0; n=3 `p*` and n=2
points' global optimality remain open; no global counterexample to either
stated inequality **on the stated windows** was found. **Outside the stated
windows both are refuted at certified-global n=2 crystal points `s>=0.70`**
(Stage-30 global certification; TRMI ratios `.061<<1/8`, EOH ratios
`.302–.310<.45`). Finite data are not a proof.

---

## 6. Remaining gaps (single missing lemmas)

1. **M-TRMI\*:** for every `n>=1, s∈[u1,3/5]` and every global minimizer
   `p∈Argmin_n(s)`: `Delta_n(s;p) >= (1/8) I_q(X;Y)/n`. (Equiv.
   `H(p)+ln m_n >= (1/8)(2H(p)-H(q))`.) All finite checks pass.
2. **M-EOH\*:** for every `n>=1, s∈[14/25,3/5]` and every global minimizer
   `p∈Argmin_n(s)`: `Lambda_n(s;p)>0` and
   `Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2}`. Fails at local KKT S62/S65,
   so any proof must use global minimality; numerical margin at p* is only
   `0.002159` in ratio.
3. Global optimality of n=2 rational KKT candidates (prior S30 K1 bracket
   only) and n=3 saved `p*` (strict local only; DNN/level-2 gaps) remains
   open; n=4 and n=3 at `s<3/5` untested.
4. Thresholds `.61205705` (EOH n=2) and `.65949857` (TRMI n=2) are numeric
   roots on explicit branches, bracketed by exact rational KKT checks; no
   all-n interval theorem.

Conditional Theta values quoted in the brief (`3.3140073572` from TRMI,
`3.3165802608` from EOH) remain conditional on these unproved lemmas; no
`Theta(C7)` bound is claimed here.

---

## 7. Provenance

Read-only inputs: phase-1 `PHASE1_BRIEF.md`, campaign `PHASE0_SYNTHESIS.md`,
phase-0 `CALIBRATION.md`/`POD_REPORT.md`, phase-0 member outputs
`c7-e-w1/outputs/n2_minimizers.json`, `c7-e-w4/outputs/n2_exact.json`,
`c7-e-w4/outputs/n3_pstar_exact.json`, phase-1 member w4
`outputs/n2_crystal_exact.json`, and
`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md`
(for S62/S65 supports), plus the Stage-30 global-certification receipts
`research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/s30_1_receipts.json`
(cited for the interval-enlargement counterexample; global SDP/MILP not re-run).
All phase-0/phase-1 files of other members were treated read-only; no edits
outside this member directory, no git, no installs, no network, no pycache.
