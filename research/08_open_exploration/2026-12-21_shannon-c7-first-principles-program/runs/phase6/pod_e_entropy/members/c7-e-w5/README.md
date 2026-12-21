# c7-e-w5 — Phase 6: boundary-KKT / s=u1-face audit and exact global counterexample at s=u1

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-78` (phase 6).
**Harness status:** `PASS`, **10/10 checks** (`outputs/ptc_phase6_report.json/.txt`).
**CRITICAL RESULT 1:** phase-6 harness independently **exact-verified a certified-GLOBAL
counterexample to TRMI(1/8) at `n=3`, `s=u1`** (left endpoint of the stated
window `[u1,3/5]`), p_H=uniform on H={x0+2x1+3x2=0 mod7}. This overturns the
prior "no certified-global in-window counterexample" status.
**CRITICAL RESULT 2 (further correction):** the same p_H at exact rational
`s=3/5` is a **boundary KKT point with strict SOSC** (m_H=179/6125, off-support
minimum 192/6125, slack 13/6125) and **also violates TRMI(1/8), RENYI(3/2) and
RENYI-LP** (ratios .116944948, .90317, .92065). It is not global at s=.6
(m_H=.02922449 > p* m=.02843799). Therefore the **all-KKT/SOSC strengthening is
refuted for s>u1 too**, already at s=3/5. The surviving open target is
**GLOBAL-MINIMIZER TRMI/RENYI(3/2) only on strict `(u1,3/5]`**, with the u1
endpoint excluded or beta modified. No global-minimizer counterexample at
s>u1 is yet claimed.
**EOH out of scope; no finite-only Theta claim.**

---

## 0. Deliverables and run command

All writes inside `runs/phase6/pod_e_entropy/members/c7-e-w5/`.

| Path | Purpose |
| :--- | :--- |
| `scripts/ptc_core.py` | exact rational KKT/features + Fraction interval arithmetic (phase-1 core) |
| `scripts/exact_cert.py` | exact rational-point TRMI certificates |
| `scripts/renyi_cert.py` | rigorous RENYI certificates |
| `scripts/k1_verify.py` | exact K1 rational certificate verifier (phase-4/5 consistency) |
| `scripts/phase6_harness.py` | deterministic phase-6 harness: Fourier/zero-mode, independent-pair example, face dimension, entropy-floor candidates, exact counterexample verification, phase-5 consistency |
| `outputs/ptc_phase6_report.json` / `.txt` | machine/human-readable report (PASS, 10 checks) |
| `README.md`, `submission.json` | this note and machine-readable submission |

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase6_harness.py
```

Pinned Python 3.15.0, numpy 2.5.4, scipy 1.18.1; deterministic; no RNG/network/installs/pycache.

Labels: **EXACT** rational/algebraic arithmetic; **RIGOROUS** exact Fraction
outward-rounded interval arithmetic; **FLOAT/LAB** numeric only; **OPEN** unproved.

---

## 1. CRITICAL: certified-global counterexample at n=3, s=u1

**Source:** w2 `outputs/02_rational_face_search.json` (new phase-6 artifact),
lowest row `tag="lp_random_0"`; w2 reports 14 rational face points tested,
**8 TRMI violations and 8 RENYI(3/2) violations**, min TRMI ratio
`0.0934110919470125`, min RENYI32 ratio `0.7184530841448697`.

**Counterexample object (exact rational p):**
```
n=3, s=u1=1/(2cos(pi/7))=0.5549581320873712.
p_x = 1/49   if x=(x0,x1,x2) in F7^3 satisfies x0 + 2*x1 + 3*x2 = 0 (mod 7),
p_x = 0      otherwise.
```
The 49 support indices (base-7 states) are
`[0,11,15,26,30,41,45,51,62,66,70,81,85,96,102,106,117,121,132,136,140,153,157,161,172,176,187,191,197,208,212,223,227,231,242,248,252,263,267,278,282,293,299,303,314,318,322,333,337]`;
we confirmed this is exactly the hyperplane `H={x0+2x1+3x2=0 mod7}`.
Exact weights are `7000/343000=1/49`; `sum p=1`, `p>0` on 49 states.
`m=theta^{-3}`, `theta=7/(1+2u1)=3.3176672073940954`, `m≈0.0273842934215`.

**Exact algebraic verification over Q(u1):**
`u=u1` is a root of `u^3 - 2u^2 - u + 1 = 0` (so `u^3=2u^2+u-1`);
`theta^{-3}=((1+2u)/7)^3=(-1+2u+4u^2)/49`. `W_{u1}^{⊗3}(x,y)=u^{a(x,y)}`
with `a∈{0,1,2,3}`, so every component of `W p` is a polynomial in `u` of
degree ≤3. Reducing modulo the minimal polynomial to basis `{1,u,u^2}`, for
**every one of the 343 states** the difference between LHS `(W_{u1}^{⊗3}p)_x`
and RHS `theta^{-3}` is exactly `(0,0,0)` over Q. Max coefficient difference
`[0,0,0]`; **`W_{u1}^{⊗3}p = theta^{-3}1` exactly**.

Consequences:
- p is a KKT/stationary point at `s=u1`, with `m=theta^{-3}` and off-support
  equality/slack 0.
- `W_{u1}=theta^{-1}J+R`, `R≽0`; `W_{u1}^{⊗n}=theta^{-n}J_n+R_n` with
  `R_n≽0` (Fourier/PSD characterization verified in §2). Hence for any q∈Δ,
  `q^T W^{⊗3}q = theta^{-3}+q^T R_3 q ≥ theta^{-3}`, and p attains
  `p^T W^{⊗3}p=theta^{-3}`. Therefore **p is a GLOBAL minimizer at (n=3,s=u1)**;
  no optimization/global-certificate gap remains at this singular endpoint.

**Rigorous rational interval certificate** (exact rational p; `u1` bracketed
by `[277479/500000, 55495814/100000000]`; outward-rounded interval log/sqrt;
`m` via polynomial `(-1+2u+4u^2)/49`):

| quantity | rigorous interval | numeric midpoint |
| :--- | :--- | :--- |
| `H(p)=ln49` | [3.8918202920404026, 3.891820297506420] | 3.89182029477 |
| `m=theta^{-3}` | [0.0273842760623673, 0.0273842944614089] | .02738428526 |
| `Lambda` | [0.2547491294621467, 0.2547494934217627] | .25474931144 |
| `I_q` | [3.1477480853354693, 3.147749599176875] | 3.14774884226 |
| `nDelta` | [0.2940339959616106, 0.2940346788082279] | .29403433738 |
| `Delta` | [0.0980113319872035, 0.0980115596027426] | .09801144579 |
| **TRMI `G=nDelta-Iq/8`** | **[-0.0994347039354988, -0.0994338318587058]** | −.09943427 |
| **TRMI ratio `Delta/(Iq/n)`** | **[0.0934108596307976, 0.0934111214865186]** | .09341099 |
| `D_{3/2}` | [3.274085462578750, 3.274087786780814] | 3.27408662468 |
| **RENYI32 `G_R=8nDelta-D`** | **[-0.9218158190879299, -0.9218080321129267]** | −.92181193 |
| **RENYI32 ratio** | **[0.718451098712204, 0.7184532772132075]** | .71845219 |
| `q_x` | [0.7452506506627778, 0.7452511513843487] | .74525090 |

Thus **TRMI(1/8) rigorously FAILS** (`G<0`; ratio `<0.093412 << 0.125`) and
**RENYI(3/2) rigorously FAILS** (ratio `<0.719 <1`) at this global minimizer.
w2's numeric row (TRMI `.0934110919470125`, RENYI `.7184530841448697`,
Delta `.0980115451234842`) matches our interval midpoints.

**Entropy-floor/qx candidates also fail here:**
- `Delta=0.0980114 < ln(theta)/8=0.149907735` (rigorous `Delta.hi=0.09801156 < 0.14990773`);
- `H=ln49=3.89182 < (9/8)*3*ln(theta)=4.0475088` (`H.hi=3.89182030 < 4.04750884`);
- `q_x=0.74525 > theta^{-3/8}=0.63780467` (`qx.lo=0.74525065 > 0.63780467`).
So all three sufficient entropy/collision/Delta floors are **false on the
entire u1 face at n=3**; they cannot prove TRMI there. Prior numeric LP face
samples (w1/w4) passed because they missed these rational Galois-orbit/hyperplane points.

**Scope / consequences:**
- The stated TRMI(1/8) domain includes `s=u1` (left endpoint of `[u1,3/5]`).
  Therefore **TRMI(1/8) as stated is REFUTED** at a certified-global minimizer.
  The conditional `Theta(C7) ≤ 3.3093664483` derived from TRMI(1/8) over the
  full closed window is broken at the endpoint; any rescue must restrict to
  `s>u1` (strictly, where stationary points are unique uniform and pass with
  huge margin) or weaken `beta` below `0.093411` (and recheck the conditional
  bound). No global-minimizer counterexample is claimed yet for `s>u1`;
  however the same p_H is a boundary KKT/SOSC counterexample at s=3/5 (§1b),
  so the all-KKT/SOSC strengthening is refuted for s>u1 too.
- w2 `01_u1_face.json` summary phrase "uniform is the only rational face point
  by Galois support stability" is only valid for n=1,2. At n=3, the allowed
  Fourier support contains 8 Galois orbits of size6 (48 nonzero frequencies);
  rational non-uniform face points exist, e.g. the hyperplane uniform p above.
  w2's own n=3 field was "check" and `02_rational_face_search.json` resolves it.
- This is a global minimizer/KKT point at u1, not a local-only candidate.

---

## 1b. FURTHER: p_H at s=3/5 is boundary KKT + strict SOSC, not global; all-KKT/SOSC TRMI/RENYI/LP refuted for s>u1 too

Same p_H (uniform 1/49 on H={x0+2x1+3x2=0 mod7}, 49 states) at exact rational
`s=3/5` (n=3), independently re-solved/verified:

- **Exact KKT:** `W_{3/5}^{⊗3}p_H = (179/6125)1` on **all 49 support states**
  (single on-support value `179/6125=0.0292244897959`); on every one of the other
  294 states the value is exactly `192/6125=0.0313469387755` (single off-support
  value). `off_min_slack = 192/6125 − 179/6125 = 13/6125 = 0.0021224489796 >0`.
  Weights `p>0` on H, `sum p=1`, energy `p^T W p = 179/6125 = m_H` exactly.
  Hence p_H is a valid boundary KKT point at s=3/5 (all on-support equations
  hold; off-support inequalities are strict).
- **Strict SOSC:** tangent Hessian `W_SS` restricted to the sum-zero subspace
  of support H (dim 48) has numeric eigenvalues min `.6107814491`, max
  `1.4320000000`; all positive, so strict SOSC holds. (KKT data exact rational;
  SOSC eigenvalues double precision.)
- **Not global at s=3/5:** global candidate p* has `m_3(3/5)=2218112/77998197=
  0.028437990688 < m_H=0.029224489796`. So p_H is a non-global boundary
  KKT/strict-SOSC point at s=.6 (indeed it is not stationary at s=3/5 as a
  full-support point; it is a boundary KKT local minimum).
- **Exact rigorous ratios at s=3/5 (exact rational p,m; interval arithmetic):**

| quantity | rigorous interval | numeric midpoint |
| :--- | :--- | :--- |
| `Delta` | [0.1196906876246228, 0.1196906913293731] | .11969068948 |
| `I_q` | [3.070436759744829, 3.070436777670213] | 3.07043676871 |
| **TRMI `G=nDelta−I_q/8`** | **[-0.0247325343349084, -0.0247325209799842]** | −.02473252766 |
| **TRMI ratio** | **[0.1169449459064665, 0.1169449502089600]** | .11694494806 |
| `D_{3/2}` | [3.1805391996461214, 3.1805392288954963] | 3.18053921427 |
| **RENYI32 `G_R=8nDelta−D`** | **[-0.3079627259045503, -0.3079626077411663]** | −.30796266682 |
| **RENYI32 ratio** | **[0.9031727943781733, 0.9031728306397131]** | .90317281251 |
| `RENYI-LP` | `q_x=125/179`, `eta=54/179`, `Lambda=54/179`, `theta_lp=1`; `F=0.8385303468`, `B_LP∈[3.1201493501,3.1201493547]`, `G_LP∈[-0.2475728517,-0.2475727582]<0`, ratio `[0.9206535253,0.9206535552]` | fails |

Thus at **s=3/5, n=3** p_H violates:
- TRMI(1/8): ratio `.11694495 < .125` (G rigorously negative);
- RENYI(3/2): ratio `.90317281 <1` (G_R rigorously negative);
- RENYI-LP: ratio `.9206535 <1` (G_LP rigorously negative).
Because p_H is boundary KKT with strict SOSC (and positive off-slack), the
**all-KKT/SOSC strengthening of TRMI(1/8), RENYI(3/2) and RENYI-LP is refuted
for s>u1 too**, already by exact rational data at s=.6. No SOSC filter can
rescue the KKT route. p_H is not global at s=.6, so the only surviving target
is **global-minimizer TRMI/RENYI(3/2)** on the strict range `(u1,3/5]` (u1
endpoint excluded/modified); no global-minimizer counterexample at s>u1 is
claimed. Numeric checks of the same p_H at s=.56,.58,.60,.61,.615,.62 show it
remains boundary KKT with positive tangent eigenvalue throughout (exact KKT
verified at .56,.58,.60); the rigid exact refutation needed is at s=3/5.

---

## 2. Structural facts independently verified

### 2.1 Fourier / zero-mode characterization

`W_{u1}` has Fourier eigenvalues `lambda_k = 1+2u1 cos(2πk/7)`:
`[2.1099163,1.6920215,0.7530204, 0,0, 0.7530204,1.6920215]`; zero modes
**k=3,4**. Real basis `f1(j)=cos(2π*3j/7)`, `f2(j)=sin(2π*3j/7)`:
`||W f1||,||W f2||<1e-12`, sums zero. `R=W−theta^{-1}J` Fourier eigenvalues
are 0 at k=0,3,4 and `lambda_k>0` at k=1,2,5,6; so
`ker R=span{v0,v3,v4}` (dim3), `ker W=span{v3,v4}` (dim2).
For n=2, `R_2=W^{⊗2}−theta^{-2}J_2` is Fourier-diagonal; kernel =
all-zero tensor `v0⊗v0` plus every tensor with at least one zero-mode factor
`k∈{3,4}` (other factors may take any of the 7 frequencies). Verified:
kernel functional dim **25** = `1+(7^2−5^2)`, `min ||R_2 v||` on non-kernel
Fourier tensors `0.5670`, max on kernel `<1e-10`; eigen formula error `<1e-11`.
General n: `ker R_n = span(1^{⊗n}) + {Fourier tensors with at least one
zero-mode factor}`; linear dim **`7^n−5^n+1`** (n=1,2,3: 3,25,219);
`ker W_{u1}^{⊗n}` dim **`7^n−5^n`** (2,24,218).

### 2.2 Independent-pair support-stationary failure example

n=1, S={0,2} independent pair, s=3/5: `W_SS=I_2`, `p=(1/2,1/2,0...)`,
`m=1/2`; exact residual `W_SS p−m1=(0,0)`; energy=m. `H=ln2`, `lnm=−ln2`,
`Delta=0`; `q` supported on diagonals (0,0),(2,2) with mass1/2 each:
`I_q=ln2>0`. Rigorous:
- TRMI `G∈[−0.0866433986,−0.0866433964]<0`, ratio interval around `0` (fails);
- RENYI32 `G_R∈[−0.6931471896,−0.6931471704]<0`, ratio ~0 (fails);
- RENYI-LP: `q_x=1`, `eta=0`, `F_1=1`, `B_LP=−lnm=ln2`; `8nDelta=0<B_LP` (fails).
Off-support slack exact: z=1 → `+1/10`; **z=4,5 → `Wp=0`, slack `−1/2` (minimum)**;
z=3,6 → `s/2−1/2=−1/5`. Thus KKT off-support inequalities fail; example is
support-stationary only, not KKT. Confirms off-support coverage is essential
(correction/strengthening of lead's note: min slack is −1/2 at z=4,5, with
z=3,6 also negative at −1/5).

### 2.3 Face dimension and parametrization

- Numeric ranks/nullities: n=1 kerW dim2, kerR dim3; n=2 kerW dim24, kerR dim25;
  formulas n=3 kerW 218, kerR 219.
- `ker R_n = span{1^{⊗n}} ⊕ ker W^{⊗n}` (direct sum); every p∈kerR_n∩Δ has
  `p = uniform + v`, `v∈ker W^{⊗n}`, `v` sum-zero. Thus
  `M_n = kerR_n∩Δ = (1/7^n)1 + ker W^{⊗n}` intersected with `p≥0`.
- **Affine/convex face dimension = `7^n−5^n`** (2,24,218); **linear kernel
  dimension = `7^n−5^n+1`** (3,25,219). Flag correction: w1 phase-5 README §1.4
  wrote face dimension `7^n−5^n+1`; this is the linear kernel dimension, not
  the affine face (w1 later §1.5/w4 use 24/218 correctly). Carried forward.
- Parametrization check n=1: `p=uniform+a f1+b f2`; samples with p>0 satisfy
  `Wp=theta^{-1}1` with residual `<1e-12`, sum1. n=2 tensor zero-mode samples
  satisfy `W v=0`, sum0.

---

## 3. Entropy-floor / qx candidates at the u1 face — thresholds and status

Rigorous rational interval thresholds from `u1∈[277479/500000,55495814/100000000]`:

| threshold | rigorous interval |
| :--- | :--- |
| `ln theta` | [1.19926187, 1.19926190] |
| `Delta* = ln(theta)/8` | [0.14990773, 0.14990774] |
| `H* per n = (9/8) ln(theta)` | [1.34916961, 1.34916964] |
| `theta^{-1/8}` | [0.86078738, 0.86078740] |
| `theta^{-3/8}` | 0.63780467 (interval ~[0.63780466,0.63780468]) |

Implication on the face (`m=theta^{-n}`): `I_q ≤ −ln m = n ln theta`.
- `Delta_n ≥ ln(theta)/8 ⇔ H(p) ≥ (9/8)n ln theta` suffices for TRMI(1/8);
- `q_x = theta^n Σp² ≤ theta^{-n/8}` implies `H(p) ≥ H_2(p)=−lnΣp² ≥ (9/8)n ln theta`, hence TRMI.

LP-sampled face rows (w4 n1 161/n2 161/n3 101 rows; w1 best vertices; our
p1^{⊗n} n=1,2,3) pass numerically: tightest H floor ratio `1.05492` at n2 p2
(n1 vertex `1.13228`), min Delta ratio `1.49429`, max qx ratio `0.93844`.
**However these candidate inequalities are REFUTED on the entire u1 face at
n=3 by the rational hyperplane counterexample in §1:** Delta `.09801<.14991`,
H `3.89182<4.04751`, qx `.74525>.63780`. Thus entropy/Delta/qx floors cannot
be used to prove TRMI on the face. No analytic proof of TRMI on the face is
possible because the face contains a counterexample.

---

## 4. KKT / member claim audit and phase-5 consistency

- No exact rational KKT counterexample was claimed at `s>u1` in phase-6
  artifacts at run time; w1/w2/w3/w4 outputs are phase-5 copies or numeric
  searches. w1 `kkt_structure_search.json`: S62/S65 trIMS at s=.59–.6 are
  positive-stationary but off-support slack negative for s<.6, valid KKT only
  at s=.6; random n2 20000 trials: 3256 positive-stationary, 1 KKT (TRMI ratio
  .6980); n3 4000 trials: 163 positive-stationary, 0 KKT. Numeric evidence only.
- w4 `indep_kkt_barrier.json`: an independence-number/deficit necessary-condition
  numeric screen (k_min necessary vs alpha_n); not a counterexample; tables for
  n=1..4 at u1 and .6; n=3/4 at .6 "possible" true, n=1/2 false. Numeric probe only.
- w4 `u1_face_opt_n2_rows.json` / logs: numeric n=2 face rows min beta .234936;
  no violation; w2 `01_u1_face.json` numeric n=2/n=3 LP samples all pass
  (matching phase-5 pattern), but its rational n=3 search (`02`) finds violations
  as recorded above.
- Phase-5 key exact values re-verified and consistent: S62 exact KKT at s=3/5
  `m=...`, TRMI ratio midpoint `.1272978422`, RENYI32 `1.004389619`, both
  positive; S65 phase-4 `.13718986`; p* `.14528833`; n2 S20 `.163600814`;
  n1 min `.29152725` at s=3/5 (m=83/270, support6); phase5 report PASS 11/11.
- Phase-4/5 K1 rational n=2 certificate re-verified exact: all 20,825 monomials,
  min bound `92765173/1000000000`, gap to candidate `.000491897` (.52746%).
- No new global certificate beyond the u1 counterexample; K1 n=3/KKT-MILP open.

---

## 5. Positive / negative steps, corrections, remaining gaps

**Positive (verified):**
- Exact rational global counterexample at n=3,s=u1: p=uniform on
  H={x0+2x1+3x2=0 mod7}; Wp=theta^{-3}1 exactly in Q(u1); rigorous TRMI
  G<0 (ratio .09341) and RENYI32 G_R<0 (ratio .71845); entropy/qx/Delta floors
  also fail. w2 reports 8/14 rational points violating both.
- Further exact verification of p_H at rational s=3/5: boundary KKT with
  strict SOSC and positive off-support slack: Wp=179/6125 on all 49 H states,
  off-support Wp=192/6125 (slack 13/6125), tangent eig min .61078>0; not global
  (p* m=2218112/77998197=.028437991 < .029224490=m_H); rigorous TRMI ratio
  .116944948<1/8, RENYI32 ratio .90317281<1, RENYI-LP ratio .9206535<1.
- Fourier/zero-mode characterization (n=1,2 explicit; n=3 dims), real zero-mode
  basis, kernel dims 7^n−5^n+1 vs affine 7^n−5^n.
- Independent-pair support-stationary failure example exact; off-support slack
  min −1/2 (plus −1/5 at z=3,6); TRMI/RENYI/RENYI-LP fail, KKT fails.
- Face dimension/parametrization; entropy thresholds rigorous; phase-5 exact
  values and K1 consistent.

**Negative / corrections:**
- **Prior "no certified-global in-window counterexample" is overturned.**
  TRMI(1/8) is false on the stated closed window at s=u1, n=3. Conditional
  Theta bound over full closed window cannot be asserted; must restrict s>u1
  or weaken beta.
- Entropy-floor/qx/Delta floor candidates are false on the u1 face at n=3;
  numeric LP sampling (w1/w4) missed rational subgroup points. w2 01 summary
  "uniform only rational face point" holds only n=1,2; at n=3 rational
  non-uniform face points exist (8 Galois orbits of size6).
- **All-KKT/SOSC strengthening is refuted for s>u1 too:** p_H at exact rational
  s=3/5 is boundary KKT with strict SOSC and positive off-support slack, yet
  fails TRMI(1/8), RENYI(3/2) and RENYI-LP. It is not global at s=.6, so only
  the global-minimizer class on strict (u1,3/5] survives as an open target.
  S62 remains the closest known exact local KKT (.127297842, margin .00229784,
  RENYI32 1.00439); no global-minimizer counterexample at s>u1 is yet claimed.
- Face dimension wording correction: affine 7^n−5^n vs linear kernel 7^n−5^n+1.
- No finite-only Theta claim; EOH out of scope.

**Remaining open questions:**
1. **Surviving target:** Does GLOBAL-MINIMIZER TRMI(1/8)/RENYI(3/2) hold on
   the strict range s∈(u1,3/5]? (u1 endpoint excluded or beta modified; no
   global-minimizer counterexample at s>u1 is yet claimed.) The all-KKT/SOSC
   route is dead at s=3/5 via p_H.
2. Sharp constants: the u1 global counterexample has TRMI ratio .093411, so
   any global-universal beta on the closed window is ≤.093411; the s=.6 KKT
   counterexample has ratio .116944948, bounding any KKT-universal beta on
   [u1,.6] by ≤.116944948 (the global bound .093411 is tighter if u1 included).
   Whether a smaller beta yields a valid Theta bound is a separate open question.
3. Boundary-KKT proof for s>u1 is not a valid route to TRMI(1/8); only global
   minimizers remain. Exact rational KKT counterexamples at n=2/3/4 refute
   all-KKT strengthening (p_H at s=.6 already does).
4. Global optimality certification n=2 s<1 (K1 gap .52746%), n=3, n=4 remains open.

---

## 6. Provenance

Read-only: phase-6 `PHASE6_BRIEF.md`, `PHASE5_SYNTHESIS.md`; phase-0
`n3_pstar_exact.json`, `W6_C1.md`; phase-4/5 w5 reports; phase-5 w1/w2/w3/w4
stationary/KKT/face artifacts; phase-6 lead/w2/w4 outputs.
**Critical input:** `runs/phase6/pod_e_entropy/members/c7-e-w2/outputs/02_rational_face_search.json`
(row lp_random_0; 14 points tested, 8 violations) and `01_u1_face.json`.
The exact counterexample and intervals above were computed independently from
the saved `exact_numerators`/`denominator` over Q(u1), not taken from w2 floats.
No writes outside this member dir; no git/installs/network/pycache.
