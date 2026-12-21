# c7-e-w5 — Phase 2: TRMI(1/8) exact verification, rational-point certificates, threshold refinement and independent claim audit

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-60` (phase 2).
**Status:** `partial` — deterministic PTC harness **21/21 PASS**; exact TRMI
values and thresholds re-verified/refined; w1/w2/w3/w4 phase-2 claims
independently audited. **No all-n proof of TRMI(1/8); no certified-global
counterexample inside the stated window `[u1,3/5]`.** TRMI(1/8) remains
refuted only outside the window (certified-global n=2 crystals `s>=0.70`,
and exact n=2 strict-local branches for `s>~0.65949857`); s=1 crystals fail.
**EOH out of scope. No finite-only `Theta(C7)` claim.**

---

## 0. Deliverables and run command

All writes are inside `runs/phase2/pod_e_entropy/members/c7-e-w5/`.

| Path | Purpose |
| :--- | :--- |
| `scripts/ptc_core.py` | Exact rational KKT solver, features, Fraction interval arithmetic with rational log/sqrt bounds (reuse of our phase-1 core) |
| `scripts/exact_cert.py` | Rigorous exact-rational-point TRMI(1/8) certificates: exact `p,m,q`, outward-rounded interval `H(p),H(q),ln m`, `I_q`, `G=H+lnm-(1/8)I_q`, ratio and `H(Y|X)` |
| `scripts/phase2_harness.py` | Deterministic phase-2 PTC harness: all checks, independent n=3 continuation, threshold brackets, external claim audits |
| `outputs/ptc_phase2_report.json` / `.txt` | Machine-readable / human-readable reports (PASS, 21 checks) |
| `README.md`, `submission.json` | This note and machine-readable submission |

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase2_harness.py
```

Deterministic; no RNG, no network, no installs, no pycache. Observed Python
3.15.0, numpy 2.5.4, scipy 1.18.1.

Labels: **EXACT** rational/algebraic arithmetic; **RIGOROUS** exact Fraction
interval arithmetic with onward rounding + rational atanh-series log bounds;
**FLOAT/LAB** numeric only; **OPEN** global optimality unproved.

TRMI(1/8) recall: `Delta_n(s;p) >= (1/8) I_q(X;Y)/n`, equivalently
`G := H(p)+ln m_n(s) - (1/8) I_q = n Delta_n - I_q/8 >= 0`;
`I_q = n Lambda_n ln s - ln m_n(s)`; `H(Y|X)=H(q)-H(p)`;
`7H(p)+H(Y|X)+8 ln m_n(s)>=0`. `u1=0.5549581320873712`,
`vartheta=3.3176672073940954`, `s_A=(sqrt5-1)/2=0.6180339887498949`.

---

## 1. Exact re-verification of all TRMI values (all PASS)

Every rational point below was re-solved from the exact KKT linear system and
certified with `exact_cert.rational_point_certificate` (exact rational
`p,m,q,E_q[a]`; rigorous interval logs). The certificate also verifies the
exact identities `sum q =1`, `m = p^T W p`, `Tr K=1/m`,
`sum_x K_xx^2 = q_x/m`, `Tr M^2 = 1+chi^2`.

### 1.1 n=1 exact global

Exhaustive exact rational 127-support KKT enumeration at nine key rational `s`
reproduces Branch A/B and the global min; exhaustive grid `s=k/1000, k=555..600`
(phase 1) was rechecked in the interval certificate. Rigorous Branch-A
interval certificate over `[277479/500000, 3/5]` (100 cells):
`G_beta=1/8` lower bound **0.1936053344** (upper 0.1997951778),
certified TRMI ratio lower bound **0.3064137451 > 1/8** (upper 0.3139452684).
At `s=5/8,13/20,4/5,9/10,7/10` and `s=1` exact rational certificates:
`G>0` for `s<1` (ratios `.167554, .171342, .190916, .201429, .178440`), and
at `s=1` uniform max-code gives **G = -ln3/8 in [-0.1373265381,-0.1373265338] <0**
(TRMI fails; `Delta=0, I_q=ln3`). No ratio crossing on `[u1,1)`.

### 1.2 n=2 exact rational KKT points

All 11 phase-1 rational KKT points re-solved exactly (recorded `m` matched
exactly; residual 0; positive weights/slacks), with rigorous TRMI signs:

| s | support | exact `m_2` | G sign | TRMI ratio interval |
|---:|---:|:---|:---:|:---|
| 14/25 | 21 | `13190812676266797/144694809804295625` | + | [0.1976461277, 0.1976461324] |
| 57/100 | 20 | `15880849165539901/173128706060368004` | + | [0.1848853131, 0.1848853177] |
| 23/40 | 20 | `10283018594121/111771763352324` | + | [0.1821307105, 0.1821307151] |
| 29/50 | 20 | `60526034141811/655999347571844` | + | [0.1791018225, 0.1791018270] |
| 3/5 | 20 | `143104/1534511` | + | [0.1636008121, 0.1636008166] |
| 5/8 | 16 | `3431/36376` | + | [0.1394500904, 0.1394500946] |
| 13/20 | 16 | `123899/1300872` | + | [0.1303616236, 0.1303616277] |
| 7/10 | 13 | `289/3001` | − | [0.0614716023, 0.0614716058] |
| 4/5 | 13 | `81/829` | − | [0.0616054565, 0.0616054601] |
| 9/10 | 13 | `361/3649` | − | [0.0611186309, 0.0611186345] |
| 1 | 10 | `1/10` | − | `[-1.58e-9, 1.58e-9]` (Delta=0) |

Thus TRMI(1/8) is rigorously certified positive for `s<=13/20` and negative
for `s>=7/10` and at the `s=1` code, on these strict-local branches. Global
equality at `s<1` remains OPEN (prior K1 bracket only); `s=1` is exact global.

### 1.3 n=2 certified-GLOBAL crystal phase `s=.70...-.95`

Exact rational KKT on `S13={0,1,3,7,8,12,17,22,27,32,35,37,47}` = 9 isolates +
K4 `{0,1,7,8}` gives `m=1/(9+4/(1+s)^2)`, weights `p_x=m` on isolates and
`p_x=m/(1+s)^2` on K4, positive slack, and matches Stage-30
`s30_1_receipts.json` `exact_inv_m2` and `Lambda2` to `<1e-10` (global status
`CERTIFIED NUMERIC`, phase `9K1+K4`; global SDP/MILP cited, not re-run here).
Rigorous `G<0` intervals at all six:

| s | exact `m_2` | TRMI ratio interval | G interval |
|---:|:---|:---|:---|
| 7/10 | `289/3001` | [0.0614716023, 0.0614716058] | [-0.1461866510, -0.1461866422] |
| 3/4 | `49/505` | [0.0616310916, 0.0616310952] | [-0.1458427698, -0.1458427609] |
| 4/5 | `81/829` | [0.0616054565, 0.0616054601] | [-0.1459243881, -0.1459243791] |
| 17/20 | `1369/13921` | [0.0614258890, 0.0614258925] | [-0.1463573602, -0.1463573512] |
| 9/10 | `361/3649` | [0.0611186309, 0.0611186345] | [-0.1470797506, -0.1470797416] |
| 19/20 | `1521/15289` | [0.0607057865, 0.0607057900] | [-0.1480397014, -0.1480396924] |

Hence **TRMI(1/8) is FALSE at certified-global n=2 points for every interval
containing `s>=0.70`**; the stated window is essential.

### 1.4 n=3 saved `p*` at `s=3/5`

Support 87, exact `m*=2218112/77998197`, exact on-support residual 0, exact
min off-support slack `1833619/1949954925>0`, strict local tangent eig
`8.40e-3`. Exact certificate:
`H(p) in [4.0483999297,4.0483999355]`, `H(q) in [4.7354107549,4.7354107616]`,
`ln m in [-3.5600293269,-3.5600293214]`,
`Delta in [0.1627902009,0.1627902047]`, `I_q in [3.3613890977,3.3613891161]`,
**G in [0.0681969632, 0.0681969769] >0**,
TRMI ratio in **[0.1452883275, 0.1452883317]**,
stronger `G_strong=H-(9/8)(-ln m) in [0.0433669369,0.04336694896]>0`,
`H/(-ln m) in [1.1371816235,1.1371816269]`.
Global optimality OPEN (strict local KKT only).

### 1.5 S62/S65 exact strict-local KKT

Both re-solved exactly from W6_C1 supports; positive weights/slacks, non-global
unconditionally because feasible `p*` has strictly smaller `m`.

| point | m float | C1 | Theta | G interval (TRMI) | strong bound sign | TRMI ratio interval |
|:--- |---:|---:|---:|:---|:---:|:---|
| S62 | 0.02873621563 | −0.00204904 | −0.09201156 | **[0.0075639810, 0.0075639946] >0** | **negative** | [0.1272978402, 0.1272978443] |
| S65 | 0.02876547253 | +0.01993388 | −0.07680852 | **[0.0399838659, 0.0399838795] >0** | positive | [0.1371898614, 0.1371898656] |

So **TRMI(1/8) rigorously HOLDS at S62/S65** (narrowly at S62), while the
stronger bound `H>=(9/8)(-ln m)` rigorously **fails at S62**
(`G_strong in [-0.0246633316,-0.0246633196]<0`, `H/(-ln m)=1.118051795`).
TRMI(1/7) fails at both (ratios `<0.142857`).

---

## 2. Independent n=3 continuation and exact rational upgrade

Our own FISTA + active-set KKT polish (independent implementation from w1's
optimizer code) reproduces all nine w1 `n3_continuation` candidates at
`s=3/5, 241/400, 121/200, 243/400, 61/100, 49/80, 123/200, 247/400, 31/50`.
Each support (87 until `.615`, 57 at `.62`) was then re-solved as an **exact
rational KKT system** with exact positive weights/slack and certified by
outward-rounded interval logs. Values match w1 to `<1e-10` in `m` and `<1e-5`
in ratio; global optimality remains OPEN (strict local KKT candidates).

| s | support | exact `m` (decimal) | exact TRMI ratio interval | G sign |
|---:|---:|---:|:---|:---:|
| 3/5 | 87 | 0.028437990688 | [0.1452883275, 0.1452883317] | + |
| 0.6025 | 87 | 0.028483599346 | [0.1425603996, 0.1425604038] | + |
| 0.605 | 87 | 0.028528257640 | [0.1396732649, 0.1396732691] | + |
| 0.6075 | 87 | 0.028571944083 | [0.1366030959, 0.1366031000] | + |
| 0.61 | 87 | 0.028614636731 | [0.1333151256, 0.1333151297] | + |
| 0.6125 | 87 | 0.028656313179 | [0.1297530366, 0.1297530407] | + |
| 0.615 | 87 | 0.028696950541 | [0.1258069975, 0.1258070016] | + |
| 0.6175 | 87 | 0.028736525437 | [0.1211276938, 0.1211276979] | − |
| 0.62 | 57 | 0.028774165562 | [0.1082244602, 0.1082244641] | − |

---

## 3. Exact rational thresholds for TRMI(1/8)

### n=1 — no crossing
No ratio crossing on `[u1,1)`: exact Branch-A interval certificate lower bound
`0.3064137451>1/8` on `[r0,3/5]`; exact rational certificates positive at
`5/8,13/20,7/10,4/5,9/10`; at `s=1`, `G in [-0.1373265381,-0.1373265338] <0`
exactly killed by the uniform max-independent-triple code. Thus n=1 exact
threshold: TRMI(1/8) holds on `[u1,1)`, fails at `s=1`.

### n=2 branch — exact rational bracket to width 1e-8
Root (`TRMI ratio=1/8` on support S16 branch) `s≈0.6594985657972391`.
Finest certified bracket (both endpoints exact rational KKT with rigorous G
signs):
```
left  = 2060933/3125000   = 0.65949856,  G > 0  (ratio [0.1250000017, 0.1250000058])
right = 65949857/100000000 = 0.65949857, G < 0  (ratio [0.1249999953, 0.1249999994])
```
Width `1e-8`. Global optimality at these interior points is OPEN (exact strict
local KKT); the certified-global failure is only for `s>=0.70` crystals.

### n=3 continuation branch — exact rational bracket to width 1e-7
Root `s≈0.6154724588237206` on the independently located support 87.
Both endpoints exact rational KKT with rigorous G signs:
```
left  = 1538681/2500000 = 0.6154724, G in [3.387e-07, 3.524e-07] > 0
right = 246189/400000   = 0.6154725, G in [-2.484e-07, -2.348e-07] < 0
```
Width `1e-7`. **Exact status:** endpoints exact rational KKT + rigorous interval
signs; the fact that support87 is the global minimizer and the root value are
**FLOAT/OPEN** (global optimality of n=3 candidates unproved).

### Exact vs numeric summary
- EXACT/RIGOROUS: n=1 Branch-A interval certificate; all n=2 rational KKT
  certificates and 1e-8 crossing bracket; n=2 crystal `G<0` certificates
  (Stage-30 global status cited); n=3 `p*`, S62/S65 certificates; n=3
  continuation 9-point exact rational KKT certificates and 1e-7 crossing bracket
  endpoints.
- NUMERIC/OPEN: root float values; identification of n=3 continuation support
  and its global minimality; n=2 global equality at `s<1`; any all-n proof.

---

## 4. Independent audit of w1 phase-2 proof attempts (all PASS)

Artifact `members/c7-e-w1/outputs/proof_attempts.json`, `s62_s65_trmi_check.json`,
`crystal_global_trmi.json`, `n3_continuation.json`, `sharp_constants.json`.

- **Algebraic identity** `I_q = n Lambda ln s - ln m`: independently reproduced
  at n1 3/5, n2 3/5, p*, S62 (max abs diff `4.4e-16` vs float features; exact
  rational `E_q[a]`/Lambda); exact trace identities verified separately.
- **Stronger sufficient bound** `H(p) >= (9/8)(-ln m)` (implies TRMI since
  `I_q<=-ln m`): rigorously certified **positive** at n1 3/5, n2 3/5, p*, S65
  and **negative at S62** — confirms w1's negative step; cannot be a KKT-only
  lemma.
- **Conditional-entropy / atom-cap waterfill bound**:
  `H(Y|X) >= sum_x p_x h2(p_x/m)`, sharpened via `K_xy<=s p_y/m`. Independently
  recomputed at n1 3/5, n2 3/5, p*, S62:
  - n1: actual `.4479994874`, B_h2 `.3677461416`, B_waterfill `.4479994879`,
    required `-1.1325823064`, sufficient.
  - n2: actual `.5162203497`, B_h2 `.4026164514`, B_waterfill `.5147121441`,
    required `-.1690970724`, sufficient.
  - p*: actual `.6870108257`, B_h2 `.3997415079`, B_waterfill `.6316097331`,
    required `.1414350914`, sufficient.
  - S62: actual `.6768548168`, B_h2 `.5056546255`, B_waterfill `.6121541823`,
    required `.6163429406`, **short by `.004188758`** — route cannot close
    TRMI at KKT level.
  Bounds valid (`<= actual`); numbers match w1 to `<1e-9`.
- **Products are not global minimizers:** exact `m1(3/5)^2=961/10201 >
  m2(3/5)=143104/1534511`; `m3=2218112/77998197 < m1*m2=4436224/154985611`.
- **Symmetry averaging invalid:** `D7 wr S2` averaging of the n=2 candidate
  raises energy to `0.0987755102 > m=0.0932570702` (ratio 1.05917); `W_1(0.6)`
  has `lambda_min=-0.08116264<0` (indefinite), so convex averaging fails.
- **Entropy-slope `Delta<=F_s(Lambda)`** at p*: `F_s=0.40929699 >
  Delta=0.16279020` (slack .24650679), upper bound in the wrong direction.
- **n=4 product:** `p2(3/5)⊗p2(3/5)` has `Delta_4=Delta_2`,
  `I_q,4=2 I_q,2`, ratio identical to n=2 `[0.1636008121,0.1636008166]`;
  no n=4 window counterexample; global OPEN.

---

## 5. Independent audit of w2 / w3 / w4 phase-2 claims

### 5.1 w3 — spectral identities, Schur–Horn, S8, MTP2, local scan
Artifacts: `members/c7-e-w3/outputs/{01_spectral_probe,02_hgr_lsi_checks,03_local_kkt_scan,04_diagonal_moment_bound}.json`, `README.md`.

- **Trace identities independently verified exactly on rational p,m,q** at n1
  3/5, n2 3/5, p*, S62, S65, crystal 7/10: `Tr K=1/m`,
  `sum_x K_xx^2=q_x/m`, `Tr M^2 = sum_{x,y}p_xp_y W_xy^2/m^2 >= q_x/m`
  (exact rational differences recorded; `Tr M^2-1=chi^2>=0`); `I_q<=ln(1+chi^2)`
  holds at all tested points.
- **S8 spectral sufficient inequality** `n Delta >= (1/8) ln(1+chi^2)` (implies
  TRMI via `I_q<=ln(1+chi^2)`) independently certified with rigorous interval
  logs:
  - positive at n1 3/5, n2 3/5, p*, S65;
  - **negative at S62**: verify with exact rational `chi^2` and interval logs;
    S8 is strictly stronger than TRMI at S62 (TRMI holds, S8 fails). So S8
    cannot be a KKT/SOSC consequence; it is a valid spectral sufficient route
    only for global minimizers.
- **Schur–Horn bound** `H(pi)-L <= n Delta` verified at all tested points with
  positive slack (values consistent with w3); it is too weak to prove S8 or
  TRMI (p*: Schur–Horn ~0.264 vs nDelta=.488; required S8 .426).
- **Spectral gap / reducibility:** eigenvalue-1 multiplicities independently
  confirmed: n1 3/5 =2, n2 3/5 =3, p* =2, S62 =3, S65 =6; sub-unit largest
  eigenvalues/gaps match w3 (e.g. p* lam_max_below1≈0.998331, gap≈0.001669;
  n1 .924225/.075775; n2 .988560/.011440). Spectral gap=0 on all; no uniform
  Poincaré/LSI constant follows.
- **MTP2 negative claim:** independently enumerated all 5040 permutations of
  `W_1(0.6)`: **0 MTP2 orders**; standard FKG/HGR lattice route unavailable.
- **Local KKT scans (w3 03):** n=2 248 distinct local KKT min ratio .1521426,
  n=3 70 distinct min .1484455, 0 TRMI(1/8) violations; saved rows internally
  consistent. Evidence only (weights not saved; float search); our exact
  certificates remain authoritative.
- **w3 diagonal moment bound (04):** values independently checked for
  consistency against exact moments `T=1/m`, `S=q_x/m`; at p* numerical
  optimum `m min sum phi(d)=0.350068 < required S8 0.426229` while true
  `nDelta=0.488371` passes; supports w3's negative step (numeric, not proof).
- **Correction flagged for w3 `n2_crystal_s0.70/0.80/0.90` rows:** those rows
  use the uniform max-code distribution (`m=0.1`, `Delta=0`) at `s<1`, which is
  **not the global minimizer** at those `s` (true 9K1+K4 crystal m≈.0963-.0989
  is smaller). The verdict that crystals fail TRMI/S8 is still correct via the
  true Stage-30 crystal minimizers, which we certified (G<0) independently; the
  w3 crystal row labelling at `.70/.80/.90` should be read as "max-code
  distribution", not "global minimizer". At `s=1` the code is exact global and
  fails.

### 5.2 w4 — TRMI lemmas, local search, K1 SDP, KKT-MILP status
Artifacts: `members/c7-e-w4/outputs/{trmi_branches,trmi_lemmas,k1_n2_sdp,local_kkt_trmi_search}.json`, `README.md`.

- **`trmi_lemmas.json` arithmetic independently verified** against our exact
  certificates for p*, n2 3/5, S62, S65 and all six crystal points: Delta,
  I_q, TRMI ratios match; equivalent form
  `8H(p)+9 ln m - E_q[a] ln s >=0` has the same sign as TRMI; Rényi-2 lower
  bound `-ln q_x/n` and linear lower bound `Lambda/n` match; deficits match.
  At p*, Rényi lower `.1162325` vs required `.1400579` (deficit .0238254);
  at n2 s=.6 sufficient, at S62/S65 insufficient, at crystals insufficient.
- **Local support-swap search** (`local_kkt_trmi_search.json`): S62 3000 trials
  0 accepted (best ratio .1272978); S65 3000 trials 1 accepted best ratio
  .1353233 still >1/8; no TRMI violation. Evidence only (float); no weights
  saved for the improved support.
- **K1 copositive SDP** (`k1_n2_sdp.json`): scalar values reproduced/compared
  below in §5.3; w4 itself reports it does NOT certify global optimality at
  n=2 (remaining gaps .09–.92%). Its KKT-MILP at s=3/5 only proved case A
  infeasible; B1a/B1b/B2 logs are empty/incomplete; **no global certificate
  produced**. We agree no global claim is accepted.

### 5.3 w2 — K1 SDP scalar and rational certificate, local scan
Artifacts: `members/c7-e-w2/outputs/{01_k1_n2,03_local_kkt_scan,04_k1_n2_rational_cert}.json`.

- **Fresh K1 SDP scalar values** at s=.56,.58,.60: w2 `m_K1`
  `0.0910803631, 0.0919545961, 0.0927651729` vs w4 `m_cert`
  `0.0910803616, 0.0919546198, 0.0927651800` — mutually consistent to
  `<3e-8`; both strictly below our exact rational KKT candidate
  `m_2(s)` (`0.0911629981, 0.0922653877, 0.0932570702`) with relative gaps
  `0.091%, 0.337%, 0.527%`; both exceed the DNN bound `theta^{-2}=0.090851972`.
  At `.60` they agree with prior Stage-30 K1 `0.092765171`.
  **Certificate caveat:** neither w2 nor w4 saves the PSD matrix `S`/`H0`
  orbit vector in the available JSON, so the claimed PSD/monomial inequalities
  cannot be independently replayed by us from the artifacts. We therefore do
  **not** accept the K1 scalar as an independently verified global lower-bound
  certificate; we accept only the consistency/inequality checks above.
- **w2 rational K1 certificate** (`04_k1_n2_rational_cert.json`, s=3/5):
  claims exact `PSD_LDLT=true`, denominator `1e9`, diagonal shift `1e-9`,
  `m_K1_rational_certificate = 92765173/1000000000 = 0.092765173` (within
  `9e-11` of numeric solver `.09276517291`, arithmetic gap to candidate
  `.0052746` relative). We verified the arithmetic and that it is above DNN
  and below candidate m2; the H0 vector is again **not saved**, so the rational
  LDLT/monomial certificate itself cannot be independently replayed. It would
  only certify the K1 relaxation lower bound, not global optimality of
  `m_2(3/5)` nor any TRMI counterexample.
- **w2 local KKT scan** (`03_local_kkt_scan.json`): all reported
  `(n,s)` cases (n=2 s=.56,.58,.60; n=3 s=.56,.58,.60) have 0 TRMI violations
  and `min_ratio>=1/8`; best-candidate ratios arithmetically consistent
  (e.g. n2 s=.6 min .1636008; n3 s=.6 min .1549201). Evidence only; weights not
  saved.

**Summary of external claims:** no phase-2 artifact available at run time
contains a complete independently replayable certified-global or copositivity
certificate closing any n=2/n=3/n=4 global gap; w4 explicitly disclaims n=2
global certification; w3 provides exact all-n identities and negative
spectral/LSI/MTP2 results plus S8 (fails S62); w1/w2/w4 proof attempts all fail
or remain open at the same S62/Rényi/waterfill walls. Our exact certificates
confirm every re-checkable arithmetic/exact claim; any un-saved certificate
matrices are flagged as not independently verified.

---

## 6. Positive and negative steps recorded

**Positive (verified):**
- All exact TRMI values (n=1, n=2 11 points, n=2 crystals, n=3 p*, S62/S65)
  certified with exact rational weights and rigorous outward-rounded rational
  log intervals; all phase-1 sharp ratios confirmed.
- Independent n=3 continuation reproduced and upgraded to exact rational KKT +
  rigorous certificates at all 9 rational s; exact rational thresholds refined
  to width 1e-8 (n=2, S16) and 1e-7 (n=3 continuation support87).
- w1 proof-attempt identities/bounds independently checked: stronger bound
  fails S62; waterfill short at S62; products non-minimal; averaging invalid;
  F_s upper bound only; n4 product ratio pass.
- w3 exact trace/Schur–Horn identities verified at rational points; S8
  rigorously positive on window candidates and negative at S62; 0/5040 MTP2
  orders; reducible K/eigenvalue-1 multiplicities confirmed; exact moments feed
  w3 diagonal bound.
- w2/w4 K1 scalar values mutually consistent and strictly below exact KKT
  candidates; w4 trmi_lemmas arithmetic/equivalences/Rényi deficits verified;
  w2 local scan consistent; w4 KKT-MILP only case A infeasible (honest
  negative/incomplete).

**Negative / obstructions:**
- No all-n proof of TRMI(1/8); global optimality of n=2 s<1 points, n=3 p* and
  n=3 continuation candidates remains OPEN (K1 SDP gaps .09-.53%; w4 MILP
  incomplete; no certificate matrices saved for independent replay).
- TRMI(1/8) refuted at certified-global n=2 crystals `s=.70-.95`
  (rigorous G<0; ratios .0607-.0616); s=1 code fails; exact n=2 S16 branch
  crosses at `s≈0.65949857` (exact bracket width 1e-8); n=3 continuation
  support87 branch crosses at `s≈0.61547246` (exact bracket width 1e-7; global
  OPEN). These bound any interval enlargement; stated `[u1,3/5]` safe.
- KKT/SOSC-level: S62 ratio .1272978 is the closest observed; stronger
  `H>=(9/8)(-ln m)`, conditional-entropy waterfill bound, and S8 all fail at
  S62; Rényi-2 and linear bounds fail even at p*; spectral gap=0; no uniform
  LSI; W not MTP2 in any order; no n-uniform spectral constant.
- w3 crystal rows at `.70/.80/.90` use a max-code distribution, not the true
  global minimizer (label caveat; verdict remains via true crystals).
- No finite-only Theta claim; EOH not revived.

---

## 7. Remaining gaps (single missing lemma)

**M-TRMI\* (all-n, unchanged):** for every `n>=1`, `s in [u1,3/5]`, every
global minimizer `p in Argmin_n(s)`:
```
n Delta_n(s;p) = H(p)+ln m_n(s) >= (1/8) I_q(X;Y)
```
(equivalently `7H(p)+H(Y|X)+8 ln m_n(s)>=0`; non-crystallinity at s<1).

Supporting missing pieces:
1. Global optimality/certification of n=2 `s<1` candidates (K1 gap .53% at
   s=3/5, KKT-MILP incomplete), n=3 `p*` and continuation candidates, n=4
   products/higher n.
2. A KKT/SOSC-level proof of TRMI(1/8) would need a bound sharper than S8,
   waterfill and stronger-H at S62; no such bound found. Otherwise a proof
   must genuinely use global minimality.
3. Exact global transition between n=2 phase-3 boundary `.618034` and the
   certified-global crystal phase `>=.70` is not resolved; n=3 continuation
   threshold `.6154724588` is strict-local only.
4. Any finite data here are laboratory data, not a `Theta(C7)` bound; the
   conditional TRMI Theta improvement remains conditional on M-TRMI*.

---

## 8. Provenance and reproduction

Read-only inputs: phase-2 `PHASE2_BRIEF.md`, campaign `PHASE1_SYNTHESIS.md`,
phase-0/1 member outputs (`c7-e-w4/outputs/n3_pstar_exact.json`,
`n2_crystal_exact.json`, `n3_pstar` supports; `W6_C1.md` for S62/S65 supports;
`scripts/calibration_suite.py` conventions), Stage-30 receipt
`research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/s30_1_receipts.json`,
and phase-2 artifacts from w1 (`outputs/{proof_attempts,sharp_constants,crystal_global_trmi,n3_continuation,s62_s65_trmi_check}.json`),
w2 (`outputs/{01_k1_n2,03_local_kkt_scan,04_k1_n2_rational_cert}.json`),
w3 (`outputs/{01_spectral_probe,02_hgr_lsi_checks,03_local_kkt_scan,04_diagonal_moment_bound}.json`, `README.md`),
w4 (`outputs/{trmi_branches,trmi_lemmas,k1_n2_sdp,local_kkt_trmi_search}.json`, `README.md`, incomplete MILP logs).
All other members' files and phase-0/1 files were read-only; no writes outside
this member dir, no git, no installs, no network, no pycache. Both scripts pass
under the pinned `-B -W error` command.
