# c7-e-w5 — Phase 5: stationary/KKT classification verification and rational KKT certificate audit

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-72` (phase 5).
**Status:** `partial` — deterministic phase-5 PTC harness **11/11 PASS**.
Stationary classification independently verified; uniform stationary
TRMI/RENYI(3/2)/RENYI-LP proved/verified for all n; s=u1 stationary face
classification verified with samples passing; all claimed exact rational KKT
points from w3/w4 re-solved and certified independently; no rational KKT
falsifier found or claimed. Phase-4 exact results remain consistent.
**No all-n proof on the entire KKT/global class; no certified-global
counterexample inside window. EOH out of scope; no finite-only Theta claim.**

---

## 0. Deliverables and run command

All writes inside `runs/phase5/pod_e_entropy/members/c7-e-w5/`.

| Path | Purpose |
| :--- | :--- |
| `scripts/ptc_core.py` | exact rational KKT/features + Fraction interval arithmetic with rational log/sqrt bounds (reuse of phase-1 core) |
| `scripts/exact_cert.py` | exact rational-point TRMI(1/8) certificates |
| `scripts/renyi_cert.py` | rigorous RENYI(3/2) certificates with rational exp/log bounds |
| `scripts/k1_verify.py` | exact phase-4 K1 n=2 rational certificate verifier (re-used for consistency) |
| `scripts/phase5_harness.py` | deterministic phase-5 harness: stationary classification, uniform formulas, u1 face, exact all-KKT enumeration, member claim audits, phase-4 consistency |
| `outputs/ptc_phase5_report.json` / `.txt` | machine/human-readable report (PASS, 11 checks) |
| `README.md`, `submission.json` | this note and machine-readable submission |

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase5_harness.py
```

Deterministic; no RNG, no network, no installs, no pycache. Observed Python
3.15.0, numpy 2.5.4, scipy 1.18.1.

Labels: **EXACT** rational/algebraic arithmetic; **RIGOROUS** exact Fraction
interval arithmetic; **FLOAT/LAB** numeric only; **OPEN** unproved.

Definitions: `W_s=I+sA(C7)`, `W_s^{⊗n}(x,y)=s^{a(x,y)}` if all coordinates
equal or adjacent else 0; `u1=1/(2cos(pi/7))=0.5549581320873712`,
`theta=vartheta=7/(1+2u1)=3.3176672073940954`.

- **Stationary class:** full-support `W_s^{⊗n} p=m1`.
- **KKT class:** `p∈Δ`, `(W_s^{⊗n}p)_x=m` on `supp p`, `(W_s^{⊗n}p)_x≥m` off support.
- **TRMI(1/8):** `8nDelta_n≥I_q`; equivalently `G=H(p)+lnm-(1/8)I_q≥0`.
- **RENYI(3/2):** `8nDelta≥D_{3/2}`.
- **RENYI-LP:** `8nDelta≥B_LP=L_n+2lnF_n`, `L_n=-lnm`,
  `F_n=q_x+eta[(1-theta_LP)√s+theta_LP s^{n/2}]`,
  `theta_LP=(nLambda/eta-1)/(n-1)` (`n=1`: `F_1=q_x+eta√s`).

---

## 1. Stationary classification — independently verified [EXACT/RIGOROUS + numeric roots]

### 1.1 Eigenvalues and invertibility

`W_s` has eigenvalues `1+2s cos(2πk/7)`, `k=0..6`. Rational samples
`s=14/25,29/50,3/5,5/8,2/3,7/10,4/5,9/10,1`: exact rational determinants are
nonzero (`det_fraction`), numeric eigenvalues match the formula to `<1e-12`.
Roots `s=-1/(2cos(2πk/7))`: `k=0,1,6` negative; `k=2,5` give `≈2.247>1`;
`k=3,4` give `s=u1`. Thus the **only** zero eigenvalue on `[u1,1]` occurs at
`s=u1` (`k=3,4`). Therefore:
- `s∈(u1,1]`: all 7 eigenvalues nonzero; `W_s` invertible (min eigenvalue
  negative for `u1<s≤1`, other eigenvalues positive).
- `s=u1`: `W_{u1}` has kernel dim2 (eigenvalues `[2.1099163,1.6920215,
  0.7530204,0,0,0.7530204,1.6920215]` numeric).

### 1.2 Unique stationary point for s∈(u1,1] [EXACT]

`W_s 1=(1+2s)1`; tensor row sum `(1+2s)^n`. Since `W_s^{⊗n}` is invertible,
`W_s^{⊗n} p=m1` gives `p=m(W_s^{⊗n})^{-1}1`. Because `1` is an eigenvector
with eigenvalue `(1+2s)^n`, `(W^{⊗n})^{-1}1=(1+2s)^{-n}1`; hence `p=m/(1+2s)^n 1`,
and `sum p=1` forces **`p=uniform on V_n`, `m=(1+2s)^n/7^n`**.

Exact rational verification at `n=1,2,3`, `s=14/25,29/50,3/5,5/8,7/10,4/5,9/10,1`:
`p=1/7^n`, `m=(1+2s)^n/7^n`; `W^{⊗n}p-m1` max residual exactly `0`; energy
exactly `m`; row-sum identity exact. At `s=1`, uniform is stationary with
`m=(3/7)^n`, but is **not** a global minimizer (crystals have lower energy,
e.g. n=2 m2(1)=1/10<9/49), so stationarity alone does not imply global
optimality; the classification concerns all stationary points.

### 1.3 Uniform stationary TRMI / RENYI(3/2) / RENYI-LP — all n [EXACT/RIGOROUS]

Since `q=q_1^{⊗n}` with `q_1(x,y)=W_s(x,y)/(7(1+2s))`:
```
Delta_n = ln(1+2s)                                   (independent of n)
I_q/n = I_1(s)=ln(7/(1+2s)) + (2s/(1+2s)) ln s       (independent of n)
Lambda_n = 2s/(1+2s),   q_x=1/(1+2s)^n
```
Hence TRMI `8Delta_n >= I_q/n` and RENYI(3/2) ratio `8Delta_n/(D_{3/2}/n)`
are independent of n; RENYI-LP slightly decreases with n but remains huge.

At `s=3/5` (uniform, exact rational p,m):
- `Delta∈[0.78845735935,0.78845736026]`,
  `I_q/n∈[0.87882062931,0.87882063072]`;
- TRMI ratio `Delta/(I_q/n)∈[0.89717666130,0.89717666377]`, margin
  `8Delta-I_q/n∈[5.428838244,5.428838253] >0`;
- RENYI(3/2): `D∈[0.89507645417,0.89507646460]` (n=1 interval; scales by n),
  ratio `8nDelta/D∈[7.04706146,7.04706159] >1`;
- RENYI-LP: `B_LP=0.895076459–0.895076461`, ratio `≈7.0470615 >1`.
Exact rational interval certificates at n=1,2,3 and s=14/25,3/5,7/10 all pass
with huge margin. Full table for n=1,2,3 is in
`outputs/ptc_phase5_report.json#checks[].id=="stationary.uniform_TRMI_RENYI_RENYILP"`.

Over the grid `[u1,1]` (w1/w4 and our formulas):
- TRMI ratio minimum at `u1`: **0.8394096024** (`Delta=ln(1+2u1)=0.74664826`),
  i.e. `8Delta/I_1≈6.715`, far above `1/8`; at s=1 ratio 1.29660694.
- RENYI(3/2) ratio minimum at `u1`: **6.555739905**; at s=1 **10.3728555**.
- RENYI-LP ratio at u1: 6.55574 (n=1), 6.55574 (n=2), 6.48654 (n=3),
  6.38748 (n=4), 6.17361 (n=6); min over n≤6 grid is 6.17361 at n=6.
All formulas and values match lead `lead_stationary_check.json`, w1
`stationary_class.json`, w4 `stationary_class.json` to `<1e-8`.
**Conclusion:** TRMI(1/8), RENYI(3/2) and RENYI-LP hold with massive margin on
the unique stationary point for every `s∈(u1,1]`, every n≥1; no stationary
counterexample for s>u1.

### 1.4 s=u1: stationary class = Argmin_n(u1) [verified algebra + numeric PSD]

Write `R = W_{u1} - theta^{-1}J`. Numerically (double precision):
`R` symmetric PSD (min eigenvalue `>-1e-10`, in fact `≈0`), `R1=0` residual
`<1e-12`, zero eigenvalue count **3**, so `ker R = span{1} ⊕ ker W_{u1}`.
Expanding `W_{u1}^{⊗n}=theta^{-n}J_n+R_n`, `R_n=W_{u1}^{⊗n}-theta^{-n}J_n`
is PSD with `R_n1=0`; for n=1,2 we explicitly built `R_n` and verified PSD,
`R_n1=0`, and zero count `7^n-5^n+1` (n=1: 3; n=2: 25).

Stationary equation `W_{u1}^{⊗n}p=m1` gives `R_n p=(m-theta^{-n})1`.
Multiplying by `1^T` (or summing) and using `R_n1=0` gives
`0=7^n(m-theta^{-n})`, so `m=theta^{-n}` and `R_n p=0`. Conversely if
`p∈ker R_n∩Δ`, then `W_{u1}^{⊗n}p=theta^{-n}1`, so it is stationary.
Moreover `p^T W_{u1}^{⊗n}p=theta^{-n}+p^T R_n p≥theta^{-n}`, with equality iff
`p∈ker R_n`. Hence
**stationary at u1 ⟺ p∈ker R_n∩Δ ⟺ p∈Argmin_n(u1) (global minimizer)**.
This proves the classification at u1.

*Dimension nuance (correction to wording):* the linear kernel `ker R_n` has
dimension `7^n-5^n+1` = 3,25,219 (n=1,2,3), while the affine/convex face
`ker R_n∩Δ` has dimension `7^n-5^n` = 2,24,218. w1 README section1.4 writes
"face M_n of dimension 7^n-5^n+1"; its later sample sections correctly use
24/218. The correct intrinsic face dimension is `7^n-5^n`; the linear space
dimension is `7^n-5^n+1`.

*Face samples (numeric, u1 irrational; no rational falsifier possible):*
our exact products and uniform at u1:
- n1 Branch-A vertex p1: `m=theta^{-1}`, residual `<1e-16`, TRMI ratio
  `.3093795621`, RENYI(3/2) ratio `2.4411630216`, RENYI-LP ratio `2.4411630216`;
- n2 p1⊗p1: `m=theta^{-2}`, residual `<3e-17`, TRMI ratio `.3093795621`,
  RENYI ratio `2.4411630216`;
- n3 p1⊗p1⊗p1: `m=theta^{-3}`, residual `<2e-17`, TRMI ratio `.3093795621`,
  RENYI ratio `2.4411630216`, LP ratio `2.43563531`;
- uniform at u1: TRMI ratio `.8394096024`, RENYI ratio `6.555739905`.
w1 `u1_face_search.json`: n2 1200 LP vertices min TRMI `.2064559783` (p2,
support21), RENYI `1.627585227`, zero violations; n3 120 vertices min TRMI
`.2888830503` (support125), zero violations; known p1⊗p2 support105 ratio
`.240263`; `n1_face_min.json` vertex min `.3093795621`, random 3000 convex
combinations min `.381654`, uniform `.839410`. w4 `u1_face_scan.json`:
n1 81 vertices/161 rows min beta `.3093795621`; n2 81 vertices/161 rows min
beta `.2064559783`; n3 41 vertices/101 rows min beta `.3012789799`; all
TRMI/RENYI32/LP violation lists empty. (w1 vs w4 n3 sample minima differ
because sample sets differ: 120 vs 41 vertices; both zero violations.)

**No stationary counterexample at u1 found. An analytic proof of TRMI on the
entire face `M_n` is not obtained; w1 README itself says so in §1.5.**
The stationary class for s>u1 is fully solved; at u1 the classification is
proved and the face satisfies TRMI on all tested samples (not a proof all-n).

---

## 2. KKT class — exact rational audits and numeric evidence

**No member claimed a rational KKT falsifier at run time; no output file
contains counterexample/falsifier text.** All exact rational KKT points
claimed in w3/w4 were independently re-solved from their supports with exact
Fraction arithmetic and rigorously certified.

### 2.1 Exact n=1 all-KKT enumeration by us

Our harness enumerates all 127 nonempty supports at s=14/25,29/50,3/5, solves
the exact rational KKT system, and filters positivity/off-support slack:
**15 feasible KKT points** at each s (supports sizes 5,5,6,...). For every
point we compute exact rational `p,m`, exact certificate TRMI `G>0`, and
RENYI(3/2) `G_R>0`. Results: **0 violations**; min RENYI(3/2) ratios:
- s=14/25: `2.44500545262`, argmin m `779/2579`, support5;
- s=29/50: `2.45611041568`, argmin m `3109/10209`, support5;
- s=3/5: `2.31064517941`, argmin m `83/270`, support6.
Min TRMI ratios `.3097358962,.3106482165,.2915272508`; matches w1
`all_kkt_n1_renyi.json` min RENYI ratios to `<1e-9` (m/support match too).
Extended to **all 9 rational s** of w1 `n1_kkt_window_scan.json`:
`111/200,14/25,113/200,57/100,29/50,117/200,59/100,119/200,3/5`. Each has
15 feasible exact KKT points, all with rigorous TRMI `G>0` and RENYI
`G_R>0`, **0 violations**; min TRMI and RENYI ratios match w1/w2 rows to
`<2e-6` (e.g. s=3/5 min TRMI `.2915272508`, RENYI `2.3106451794`).
w2 `02_kkt_search.json` n1_exhaustive has 11 rows, all `n_KKT_strict=15`,
0 TRMI violations, `all_RENYI32_hold=True`; our exact values match its rows
for the shared 9 s.

### 2.2 Exact rational KKT stations claimed by w3/w4 — all re-solved and PASS

- **w3 `02_kkt_class.json` → `n1_exact_rational_s3over5`:** 15 claimed rational
  KKT points at s=3/5. Every row has explicit support, weights list, m string.
  We re-solved from each support exactly; all 15 match the claimed p and m
  exactly, sum p=1, positive weights, off-support slack≥0, on-residual 0,
  support set equal to our exact enumeration. m values: `31/101` (7 points),
  `83/270` (7), `11/35` (1). Every point has rigorous TRMI `G>0` and
  RENYI `G_R>0`; 0 violations.
- **w4 `n1_all_kkt.json`:** 75 rows = 15 KKT points at each of
  s=14/25,57/100,29/50,59/100,3/5. For every row we re-solved exact KKT on
  its support: positivity, sum=1, exact `m` equals row string, exact
  `off_min_slack` equals row string (None for full support7), residual 0.
  All 75 pass rigorous TRMI (`G>0`) and RENYI(3/2) (`G_R>0`); row beta and
  RENYI32_ratio match our interval midpoints (β tolerance <2e-5, RENYI
  <2e-4); all rows claim `TRMI_pass,RENYI32_pass,RENYI_LP_pass=True`.
  β range `.2915272508–.8971766629`; min at s=3/5, max at s=59/100 uniform-like.
- **w4 `exact_kkt_verify.json`:** n2 S20 at s=3/5, and n3 supports of
  size 87 (p* search), 62 (S62), 65 (new search best at S65; note this is the
  kkt_search support with beta `.135323275`, distinct from phase-4 original
  S65 ratio `.13718986`). For each we solved exact rational KKT and compared:
  `m`, `E_q[a]`, `q_x`, `off_slack` exactly equal to w4 strings; on-residual
  `0`; weights positive; exact certificates TRMI `G>0`, RENYI `G_R>0`.
  Values: n2 `m=143104/1534511`, beta `.1636008143`, RENYI `1.297701935`;
  n3 S87 `m=2218112/77998197`, beta `.1452883295`, RENYI `1.153202856`;
  S62 beta `.1272978422`, RENYI `1.004389619`; n3 support65 beta
  `.1353232755`, RENYI `1.067147015`. All exact KKT checks pass.

### 2.3 w2/w3/w4 numeric KKT searches — evidence only, no falsifier

- **w2 `02_kkt_search.json`:** n1 exhaustive 11 rows all 15 KKT, 0 TRMI
  violations, all RENYI32 hold; n2 multistart at s=14/25,57/100,29/50,59/100,3/5:
  distinct exact-KKT counts 40,40,40,39,39, 0 TRMI violations, all RENYI32
  hold, min TRMI `.197646,.184885,.179102,.172110,.163601`, min RENYI32
  `1.560264,1.462092,1.417803,1.363829,1.297702`; n3 multistart at
  s=14/25,29/50,3/5: distinct 7,11,12, 0 TRMI violations, all RENYI32 hold,
  min TRMI `.243562,.178398,.153319`; `S62_S65_continuation` shows S62/S65
  witness supports invalid at other s (negative off-slack; `valid_positive_KKT=false`),
  correctly not claimed as KKT there. Support re-solves are reported exact,
  but full weights for all multistart points are not saved → **numeric
  evidence only**; summary `total_TRMI_violations=0`; no falsifier.
- **w3 `kkt_n2_n3`:** n2 s=.6 248 distinct local KKT, min TRMI `.1521426370`,
  min RENYI15 `1.199269024`, 0 violations; n3 s=.6 70 distinct, min TRMI
  `.1484455293`, min RENYI15 `1.172293168`, 0 violations; 0 TRMI/RENYI/LP
  violations. w3 n1 numeric rows at s=u1,.56,.58,.6,.7 have zero violations; at
  s=1 reports **14 violations** (expected crystal codes at s=1, outside
  window). Weights not saved → evidence only.
- **w4 `kkt_search.json`:** 10 rows, n2 s=.56–.60 and n3 s=.56–.60 with
  best-beta values: n2 `.1636008143,.1721096564,.1791018247` at .60,.59,.58;
  n3 `.2343268017(.56),.1921297877(.57),.1640611610(.58),.1547025353(.59),
  .1452883295(p* .60),.1272978422(S62 .60),.1353232755(S65 support .60)`.
  All best_beta ≥1/8; tightest exact local KKT remains S62 `.1272978422`;
  new search exact point at S65-support `.1353232755`. Numeric search.
- **w1 `kkt_random_support_search.json`:** 8000 n2 s=.6, 4000 n3 s=.6, 2500
  n3 s=.58 random supports: 0 feasible KKT hits, 0 violations.
- **w1 `local_kkt_renyi_scan.json`:** n2 100/97/99 distinct at .56/.58/.60 min
  RENYI `.1.560264,1.417803,1.297702`, TRMI `.197646,.179101,.163601`; n3
  50 each at .56/.58/.60 min RENYI `1.758128,1.379788,1.193128`, TRMI
  `.223533,.175377,.150933`; 0 violations. Evidence only; our exact p*
  RENYI `1.153203` is below w1 n3 scan min `1.193128`, so that scan is not
  exhaustive.
- **w1 `u1_face_search.json` / w4 `u1_face_scan.json`:** all sampled face rows
  pass; n1 min `.30937956`, n2 min `.20645598` (both agree), n3 minima
  `.28888305` (w1 120 vertices) vs `.30127898` (w4 41 vertices); zero
  violations; different finite samples explain difference.

**Conclusion for KKT class:** Every exact rational KKT point claimed or
independently enumerated at n=1 (15 per s over 9 s), and exact n=2 S20/n=3
S87/S62/S65-support points has rigorously verified TRMI and RENYI(3/2);
0 violations. No rational KKT falsifier claimed or found. All n=2/n=3
local/multistart/face searches are numeric evidence, non-exhaustive, and save
no full weights for every point. The all-KKT strengthening remains open.

---

## 3. Phase-4 exact results consistency [PASS]

Re-ran phase-4 verification from disk:
- K1 rational n=2 certificate again independent exact verification:
  all 20,825 monomials, min bound exactly `92765173/1000000000` (argmin
  `(0,0,10)`), gap to candidate `143104/1534511` `.000491897` (.52746%).
- Phase-4 report `status=PASS`, 14/14 checks.
- Recomputed RENYI(3/2) at S62 (`[1.0043896016,1.0043896372]`, positive),
  p* (`[1.1532028378,1.1532028744]`, positive), crystal s=7/10
  (`[0.4908780123,0.4908780419]`, negative): match phase-4 stored intervals
  and signs `<2e-6`.
No discrepancy; phase-4 exact results remain consistent.

---

## 4. Positive / negative steps and remaining gaps

**Positive (verified):**
- Full stationary classification: eigenvalues/invertibility for s∈(u1,1];
  unique uniform stationary p,m all n; exact rational checks n=1,2,3.
- Uniform stationary TRMI/RENYI(3/2)/RENYI-LP all-n formulas and rigorous
  interval certificates; huge margins; min values at u1.
- s=u1: R PSD etc; stationary=Argmin=global face; dimension corrected;
  face samples all pass; no violation.
- Exact rational KKT certificates: w3 15 n1 points at s=3/5, w4 75 n1 over 5 s,
  w4 n2 S20/n3 S87/S62/S65-support; plus our exact n1 enumeration over 9 s
  (15 points each). All pass TRMI and RENYI(3/2) rigorously; 0 violations.
- w2/w3/w4 numeric searches/multistart/scans/face samples consistent, 0
  violations; w4 MILP tightened but time-limited (no new global cert);
  phase-4 exact consistency re-verified.

**Negative / obstructions:**
- Stationary class is special: s=1 uniform stationary is non-global; stationary
  result does not prove KKT/global class. At u1 face all-n analytic TRMI proof
  remains open (samples only); u1 irrational so no rational falsifier.
- No all-KKT proof; n=2/n=3 searches non-exhaustive numeric evidence; no
  rational KKT falsifier found. Tightest known exact local KKT S62 `.12729784`;
  RENYI(3/2) S62 `1.0043896` narrow.
- w4 tightened KKT-MILP B1a/B1b/B2 all time-limited at 20s: B1a dual bound
  `.09276517` (K1), objective `.0932570702`, gap `.00527467`; no optimality.
  No K1 n=3 progress; global optimality open at n=2 s<1, n=3, n=4.
- w3 n1 numeric row at s=1 shows 14 expected TRMI/RENYI/LP violations (crystal
  codes, outside window); all window rows pass.
- w1 README status "TRMI/RENYI proved on stationary class" is accurate for
  s∈(u1,1] (uniform unique) and at u1 classification; TRMI on the entire u1
  face all-n is explicitly not proved in w1 §1.5 (samples only). Face dimension
  wording in w1 §1.4 should be `7^n-5^n` (affine face) vs linear kernel
  `7^n-5^n+1`.
- No finite-only Theta claim; EOH out of scope.

**Remaining gaps:**
1. All-KKT / all-global TRMI(1/8) (or RENYI(3/2)) for every window point—not
   just stationary, n=1 exhaustive KKT, exact sampled n=2/n=3 KKT.
2. Analytic proof on the entire u1 stationary/global face `Argmin_n(u1)`,
   all n; classification there is proved, samples pass.
3. Global optimality certification n=2 s<1 (K1 gap .52746%), n=3 p*/continuation,
   n=4; K1 n=3/KKT-MILP incomplete.
4. No certified-global counterexample inside [u1,3/5]; certified-global
   failures only n=2 crystals s≥.70 and s=1.

---

## 5. Provenance

Read-only: phase-5 `PHASE5_BRIEF.md`, phase-4 `PHASE4_SYNTHESIS.md`; phase-0
`n3_pstar_exact.json`, `W6_C1.md` S62/S65 data; phase-2 w2 K1 certificate and
`k1_lib.py`; phase-4 w5 report; phase-5 lead `lead_stationary_check.json`;
w1 `stationary_class.json`, `u1_face_search.json`, `n1_face_min.json`,
`n1_kkt_window_scan.json`, `all_kkt_n1_renyi.json`, `local_kkt_renyi_scan.json`,
`kkt_random_support_search.json`, `README.md`; w2 `01_stationary_class.json`,
`02_kkt_search.json`; w3 `01_stationary_class.json`, `02_kkt_class.json`,
`README.md`; w4 `stationary_class.json`, `u1_face_scan.json`, `kkt_search.json`,
`exact_kkt_verify.json`, `n1_all_kkt.json`, `milp_tight_B1a/B1b/B2.json`,
`README.md`. All outside files read-only; no writes outside this member dir, no
git, no installs, no network, no pycache.
