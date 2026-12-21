# c7-e-w5 — Phase 15: support-size bound audit — FALSE at H×H n6; Sgap/Λ table and κμ inequality

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-115` (phase 15).
**Harness status:** `PASS`, **6/6 checks** (`outputs/ptc_phase15_report.json/.txt`).
**Status:** `partial` — support-count enumeration and `Sgap≥κμ` verified;
candidate Sgap/μ/Λ values match lead; **the support-size bound
`H(Y|X)≥E[L(a)]` is REFUTED at the global minimizer `H×H` n6 (u1)**:
`E[L]=2.19696479 > H(Y|X)=1.48814336`. Hence `Sgap` is not a lower bound
on `H−L`; the proposed proof route is invalid as stated. No unconditional
Θ claim; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase15_harness}.py`,
`outputs/ptc_phase15_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase15_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: `q(x,y)=p_x p_y W_xy/m`, `a=a(x,y)=#coordinates with y_i`
adjacent (nonzero ±1) to `x_i`; `L(a)=ln C(n,a)+a ln2`;
`μ=E_q[a]=nΛ_n`; `target=μ ln(1/s)`; `Sgap=E[L(a)]−target`;
`gap=H(p)−L_n=H(Y|X)−target`; `κ=ln2−ln(1/u1)=.1042845747982657`.

---

## 1. Support count and algebra [verified]

For fixed `x` and `a`, Y ranges over `N_a=C(n,a)2^a` compatible states
(choose a adjacent coordinates and ± direction). Enumerated n=1,2,3:
counts match `C(n,a)2^a` exactly (`L(0)=0`, `L(a)≥a ln2`, equality iff
`C(n,a)=1` iff `a∈{0,n}`; for n=1 all `a∈{0,1}={0,n}`).
```
Sgap = E[log C(n,a)] + μ(ln2−ln(1/s))
     ≥ E[log C(n,a)] + κ μ ≥ κ μ      (s≤u1, μ≥0).
```
Equality `Sgap=κμ` iff `a∈{0,n}` a.s. and (`s=u1` or `μ=0`):
- `a∈{0,n}` and `s=u1`: **p1 n1** (`a∈{0,1}`, Sgap `.02441439`=κ·.23411318),
  **uniform n1** (`.05485864`=κ·.52604754), **H u1** (`a∈{0,3}`,
  `.07969927`=κ·.76424796).
- `a∈{0,n}` but `s=.6>u1`: H s=.6 strictly `Sgap−κμ=.07062565>0`.
- interior `a` (even at u1): p2, p1²,p1³,p1⊗p2,uniform n2/n3,S62,S65,p*
  strictly `Sgap>κμ`.
`H s=.6` has a∈{0,3}; Sgap `.16500610` (κμ=.09438049).

---

## 2. Candidate Sgap/μ/Λ table (independently computed)

`E L=E[L(a)]`, `HY=H(Y|X)`; a-distributions in report JSON.

| candidate | μ=E[a] | Λ=μ/n | E L | target | **Sgap** | gap H−L | HY | EL≤HY? |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| p1 n1 u1 | .23411318 | .23411318 | .16227489 | .13786050 | **.02441439** | .32837590 | .46623639 | yes |
| p2 n2 u1 | .38806821 | .19403411 | .42234621 | .22851886 | .19382736 | .44801049 | .67652935 | yes |
| p1² n2 u1 | .46822636 | .23411318 | .57311818 | .27572100 | .29739719 | .65675179 | .93247279 | yes |
| p1³ n3 u1 | .70233954 | .23411318 | 1.07778206 | .41358149 | .66420057 | .98512769 | 1.39870918 | yes |
| p1⊗p2 n3 u1 | .62218139 | .20739380 | .92335336 | .36637936 | .55697400 | .77638639 | 1.14276574 | yes |
| H n3 u1 | .76424796 | .25474932 | .52973632 | .45003705 | **.07969927** | .29403464 | .74407168 | yes |
| H n3 s=.6 | .90502793 | .30167598 | .62731756 | .46231146 | .16500610 | .35907207 | .82138353 | yes |
| uniform n1 | .52604754 | .52604754 | .36462837 | .30976973 | .05485864 | .74664826 | 1.05641799 | yes |
| uniform n2 | 1.05209508 | .52604754 | 1.07488977 | .61953945 | .45535031 | 1.49329652 | 2.11283598 | yes |
| uniform n3 | 1.57814263 | .52604754 | 1.91560819 | .92930918 | .98629901 | 2.23994478 | 3.16925396 | yes |
| S62 n3 s=.6 | .50470943 | .16823648 | .60143028 | .25781851 | **.34361177** | .41903631 | .67685482 | yes |
| S65 n3 s=.6 | .52559532 | .17519844 | .62721197 | .26848756 | **.35872441** | .44999536 | .71848292 | yes |
| p* n3 s=.6 | .38886111 | **.12962037** | .58186845 | .19864022 | **.38322823** | .48837061 | .68701083 | yes |
| n2 S20 s=.6 | .29980875 | .14990438 | .34199448 | .15314999 | .18884449 | .36307036 | .51622035 | yes |
| n1 BranchA s=.6 | .22995848 | .22995848 | .15939507 | .11746868 | .04192639 | .33053080 | .44799949 | yes |
| p1⁴ n4 u1 | .93645272 | .23411318 | 1.63244866 | .55144199 | 1.08100667 | 1.31350359 | 1.86494558 | yes |
| p2² n4 u1 | .77613642 | .19403411 | 1.31123364 | .45703772 | .85419592 | .89602098 | 1.35305869 | yes |
| **H×H n6 u1** | 1.52849593 | .25474932 | **2.19696479** | .90007409 | **1.29689070** | **.58806927** | **1.48814336** | **NO (EL−HY=+.70882143)** |

- Lead values verified: p1 `.02441439` (~.02442), H u1 `.07969927` (~.0797),
  S62 `.34361177` (~.344), S65 `.35872441` (~.359), p* `.38322823` (~.383);
  p2 `.19382736` (~.1938), uniform n1 `.05485864` (~.0549).
- `Sgap≥κμ` holds on **all** rows (differences ≥−1e−15; equality rows above).
- **Minimum known Λ=`.129620369` at p* s=.6** (μ=.38886111); all Λ>0. Other
  Λ: S62 .16823648,S65 .17519844,p1 .23411318,p2 .19403411,H u1 .25474932,
  H s=.6 .30167598,uniform .52604754,n2S20 .14990438,BranchA .22995848.
  No uniform lower bound Λ≥Λ0>0 is proved.

---

## 3. REFUTATION of support-size bound H(Y|X)≥E[L(a)]

**At the global minimizer H×H n6 (u1):**
- q factorizes; a=a₁+a₂ with each H block a∈{0,3}; q a-distribution is
  `{0:.55539857, 3:.37970421, 6:.06489722}`.
- `L(0)=0`, `L(3)=ln C(6,3)+3ln2=ln160=5.07517382`,
  `L(6)=6ln2=4.15888308`.
- `E L = .37970421*5.07517382+.06489722*4.15888308 = 2.19696479`.
- Actual `H(Y|X)=2*H(Y|X)_H=2*.74407168=1.48814336`.
- Thus `E L − H(Y|X)=+.70882143 >0`: the claimed lower bound fails.
- Consequently `Sgap=1.29689070 > actual gap H−L=.58806927`; **Sgap is not a
  lower bound on the gap**.

**Why:** entropy of a distribution on at most `N_a=C(n,a)2^a` points is
**at most** `ln N_a`, not at least. `H(Y|X)=H(Y|X,a)+H(a|X)≥H(Y|X,a)` is
true, but `H(Y|X,a)≤E[L(a)]` is an upper bound; the conditional shell weights
`q(y|X=x,a)∝p_y` are generally nonuniform. For H×H total a=3, the generic
count `C(6,3)2^3=160` overcounts: product q only permits one of the two
H-blocks to be adjacent (and its directions are constrained), so actual
conditional entropy is much smaller. Correct valid statements: `H(Y|X)≥H(a|X)`
and `H(Y|X,a)≤E L(a)`; neither gives `H(Y|X)≥E L(a)`.
- p1⁴ (EL=1.63245<HY=1.86495) and p2² (.1.31123<1.35306), the pilot rows
  p1,H u1,H s=.6,S62,S65,p*,uniform, and a symmetric two-state check pass
  numerically; but the bound is false for a window global minimizer
  (H×H n6), so it cannot be used as a universal proof step.
- `Sgap≥κμ` remains a valid inequality about Sgap; it does not imply
  `H−L≥κμ` (H×H: Sgap 1.29689>κμ .15943 but gap .58807; support bound fails).

---

## 4. Audit / status

- w1–w4 phase-15 outputs inventoried at harness run; no proof of a uniform
  positive Λ lower bound or entropy gap accepted. Our H×H counterexample is
  independent of any member script and follows from verified q factorization
  (`H(Y|X)=2*.74407168`) plus exact `L(3),L(6)`.
- No uniform Λ≥Λ0>0 proved; min known p* Λ=.129620369; if such bound existed,
  Sgap≥κΛ0 n would be positive but does **not** bound gap due to §3.
- No unconditional Theta claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 5. Provenance

Read-only: phase-15 brief, PHASE14 synthesis; phase-5 w1 n2_minimizers;
phase-0 pstar/W6 supports; phase-15 w1–w4 output inventory. All outside files
read-only; writes only in this member dir.


## 7. Pod V correction (recorded)

Pod V independently found the support-size step `H(Y|X)≥E[L(a)]` INVALID: a
support of size at most N gives an **upper** entropy bound `≤ln N`, not a
lower bound; simple counterexample: X constant, a uniform on {0,1,2}, Y
deterministic. All claims that `Sgap` lower-bounds `H−L` or that the
support-size bound proves an entropy gap are retracted. `Sgap` values above
are empirical candidate diagnostics only, not bounds. Our H×H n6 finding
(EL=2.19696479>HY=1.48814336) is an explicit window-global instance.
