# c7-e-w5 — Phase 7: weak-TRMI(beta) route — polynomial method, conditional small-beta integration, known entropy/ratio table

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-84` (phase 7).
**Harness status:** `PASS`, **6/6 checks** (`outputs/ptc_phase7_report.json/.txt`).
**Status:** `partial` — polynomial-method linear-K bound verified exhaustively
for n=1,2,3; rigorous **conditional** small-beta integration bounds verified
for beta=1/16,1/32,.05,.005,.09,.0817 with Theta upper bound strictly below
theta for each, **conditional on unproved TRMI(beta)**. Known entropy/ratio
table verified; all known window candidates satisfy `H≥(2/3)n ln7` and
`Δ≥delta0=.0980115451`, both sharp at the u1 rational hyperplane. **No proof
of weak TRMI(beta) for any beta>0 was obtained; no new counterexample beyond
phase-6 was found.**
**No finite-only Theta claim; EOH out of scope.**

---

## 0. Deliverables and run command

| Path | Purpose |
| :--- | :--- |
| `scripts/ptc_core.py`, `scripts/exact_cert.py`, `scripts/renyi_cert.py` | verified exact rational/interval core reused from phases 1–6 |
| `scripts/phase7_harness.py` | deterministic phase-7 harness: polynomial-method exhaustive checks, rigorous conditional integration, known table, member-claim audit |
| `outputs/ptc_phase7_report.json` / `.txt` | machine/human-readable report (PASS, 6 checks) |
| `README.md`, `submission.json` | this note and machine-readable submission |

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase7_harness.py
```

Pinned Python 3.15.0, numpy 2.5.4, scipy 1.18.1; deterministic; no RNG,
network, installs, pycache. All writes inside this member dir.

Labels: **EXACT** rational/algebraic; **RIGOROUS** exact Fraction interval
arithmetic with outward rounding; **NUMERIC** double-precision evidence;
**CONDITIONAL** relies on unproved TRMI(beta); **OPEN** unproved.

Constants: `u1=1/(2cos(pi/7))=.5549581320873712`,
`theta=7/(1+2u1)=3.3176672073940954`, `ln theta=1.199261887580058`,
`ln7=1.9459101490553132`, `delta0=(2/3)ln7−ln theta=.098011545123484`,
`beta0=delta0/ln theta=.081726557092` (note: lead brief quoted .081732; the
precise value is .0817265571, difference ~5.4e-6, immaterial to the arguments).

---

## 1. Polynomial method for linear K ⊆ allowed Fourier frequencies [EXACT check + proof]

Allowed Fourier support for global minimizers at u1:
`A={k∈F7^n: k=0 or some coordinate k_i∈{3,4}}` (zero-mode frequencies
`k=3,4`). Let `K≤F7^n` linear with `K⊆A`. For coordinate functionals
`f_i(k)=k_i`, set `g_i(k)=f_i(k)^2−2`:
- over F7, `g_i(k)=0 ⇔ f_i(k)∈{3,4}` (since 3²=2, 4²=2);
- `g_i(0)=−2≠0`;
- for `k∈K\{0}`, some coordinate hits `{3,4}`, so `P(k)=∏_{i=1}^n g_i(k)=0`;
  `P(0)=(−2)^n≠0`; `deg P=2n`.
The delta function at 0 on K is
`δ0(x)=∏_{j=1}^k (1−x_j^6)` for coordinates `x_j` in a basis of K
(`x_j^6=1` if nonzero, 0 if zero), degree `6k`. Since `P/P(0)=δ0` as functions
on `F7^k` and reduced polynomials over F7 (degree ≤6 each variable) are
unique, `2n≥6k`, hence **`k=dim K≤n/3`**.

**Exhaustive small cases (our harness):**
| n | lines in F7^n | allowed lines | max dim allowed | floor(n/3) |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 0 |
| 2 | 8 | 0 | 0 | 0 |
| 3 | 57 | **8** | **1** | **1** |

- n=1,2: no allowed line; full space not allowed.
- n=3: exactly **8** allowed lines (generators
  `(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`);
  all pairs of distinct allowed lines span a vector outside A; full space
  contains non-allowed vectors. Thus k=1=floor(3/3) exists and k=2,3 impossible.
- For each of the 8 allowed n=3 lines `h`, the polynomial values
  `P(t h)=∏_i((t h_i)^2−2)` on `t=0..6` equal `[6,0,0,0,0,0,0]` mod7 and
  `P/P(0)` equals `δ0(t)=1−t^6`; degree6=6k.

**Hyperplanes and direct sums:** for each allowed line `h` (frequency support
`{0}∪line(h)`), `p_H` uniform on `H=h^⊥` (49 states, weights 1/49) satisfies
`W_{u1}^{⊗3} p_H = theta^{-3}1` **exactly in Q(u1)** (verified for all 8 lines;
polynomial difference `[0,0,0]` for every one of the 343 states, using
`u1^3−2u1^2−u1+1=0`). All 8 give `H=ln49`, `Δ=.0980115451`, TRMI ratio
`.093411091947`; RENYI32 ratio `.718453084`. Direct sums of k such 3-block
hyperplane uniforms have `n=3k`, `nΔ` and `I_q` additive, so
`ratio=(Σ nΔ_block)/(Σ I_q_block)=.093411091947`; RENYI D also additive, same
ratio. The linear-K^⊥ family attains `dim K=n/3` and cannot drive ratio→0.

---

## 2. Rigorous conditional small-beta integration [RIGOROUS intervals; CONDITIONAL on TRMI(beta)]

**Chain (Phase-1 formula, independently re-verified as interval bounds):**
Assume TRMI(beta): `Δ_n≥beta I_q/n`. Universal:
`Δ_n≤F_s(Λ)=h2(Λ)+Λ ln(2s)`, and
`I_q/n=L_n/n−Λ ln(1/s)≥L1(s)−Λ ln(1/s)` with `L1(s)=−ln m1(s)`,
`m1(s)=(1+s−s²)/(5−s²−s)` on `[u1,.6]` (Branch A; s≤.6<s_A≈.618).
Hence `G_s(Λ)=F_s(Λ)+beta Λ ln(1/s)≥beta L1(s)`.
`G_s` is concave, `G_s(0)=0<beta L1(s)`.
On `[u1,.6]`, `G_s(1)=ln(2s)+beta ln(1/s)≥beta L1(s)` (rigorously checked at
left endpoint `s=.555`; `G_s(1)` increases in s and `beta L1(s)` decreases),
and `c(s)=ln2+(1−beta)ln s<ln4`, so `G_s` is strictly increasing on
`[0,.2]`. Therefore `Λ≥x_beta(s)`, the smaller root of
`G_s(x)=beta L1(s)`.

**Root lower bound method:** grid `s∈[111/200=.555, 3/5=.6]`, 80 equal
subintervals (using rational start .555>u1; the omitted positive integral
over `[u1,.555]` means our lower bound is valid for `[u1,.6]`). On each
`[a,b]` choose rational `x_j≤.2` and verify rigorously
`h2_upper(x_j)+x_j·[ln2+(1−beta)ln b]_upper < beta·[−ln m1(b)]_lower`
(using `m1` increasing on grid and `ln` intervals). Then
`x_j<x_beta(s)` for all `s∈[a,b]`. Integrate
`∫ x_beta(s)/s ds ≥ Σ_j x_j ln(b/a)` with rational lower bounds for
`ln(b/a)` (positive terms only).

`theta` rational bracket: `u1∈[277479/500000,55495814/100000000]` ⇒
`theta∈[3.317667182510199,3.3176676227868787]` (interval width ~4.4e-7).

| beta | `I_lower` (rigorous) | `theta_hi·exp(−I_lower)` | strictly `<theta_lo`? |
|---:|---:|---:|:---:|
| 1/16=.0625 | 0.0010072709802 | **3.31432751495** | yes |
| 1/32=.03125 | 0.0004379796459 | **3.31621487006** | yes |
| .05=1/20 | 0.0007685308775 | **3.31511887230** | yes |
| .005=1/200 | 0.0000524346734 | **3.31749366653** | yes |
| .09=9/100 | 0.0015763563129 | **3.31244191636** | yes |
| .0817=817/10000 | 0.0013986646864 | **3.31303056184** | yes |

For each beta, `I_lower>0`, `theta_hi·exp(−I_lower)<theta_lo`, and the
endpoint condition `G_s(1)≥beta L1(s)` was verified rigorously. Thus:
**conditional on TRMI(beta) for any of these beta values,
`Theta(C7)≤theta·exp(−∫_{u1}^{3/5} x_beta(s) ds/s)<theta` rigorously.**
These are conditional bounds only; TRMI(beta) is unproved for every beta>0.
Our bounds are slightly weaker than w1's finer integration (see §4), and
lead's rough trapezoid estimates agree up to ~1e-4 relative (e.g. beta=.05:
our rigorous 3.3151189 vs lead's ~3.31498; beta=.005: 3.3174937 vs ~3.31748).

---

## 3. Known minimizer entropy / ratio table and candidate floors [EXACT/RIGOROUS or NUMERIC as labelled]

Floors checked on all known window candidates:
`H(p)≥(2/3)n ln7`, `Δ_n=H/n−L_n/n≥delta0=(2/3)ln7−ln theta=.098011545123`.
If both global floors held, TRMI(beta0) with `beta0=delta0/ln theta=.081726557`
would follow (since `I_q/n≤ln theta`). They are conjectural; only verified on
known points and sampled faces.

| candidate | n,s | H | H/n | Δ | TRMI ratio | H floor | Δ≥δ0 |
| :--- | :--- | ---: | ---: | ---: | ---: | :---: | :---: |
| **u1 hyperplane p_H** | 3,u1 | 3.89182030 | **1.29727343** | **.0980114458** | **.09341099–.09341112** | **=** | **=** |
| S62 | 3,3/5 | 3.96863339 | 1.32287780 | .13967877 | .12729784 | pass | pass |
| S65 | 3,3/5 | 3.99857484 | 1.33285828 | .14999845 | .13718986 | pass | pass |
| p* | 3,3/5 | 4.04839993 | 1.34946664 | .16279020 | .14528833 | pass | pass |
| n2 S20 | 2,3/5 | 2.73546576 | 1.36773288 | .18153518 | .16360081 | pass | pass |
| n1 Branch-A global | 1,3/5 | 1.51166411 | 1.51166411 | .33053080 | .31074720 | pass | pass |
| n3 p1³ | 3,u1 | 4.58291335 | 1.52763778 | .32837590 | .30937956 | pass | pass |
| n3 p1⊗p2 | 3,u1 | 4.37417205 | 1.45805735 | .25879546 | .24026269 | pass | pass |
| n2 p2 | 2,u1 | 2.84653426 | 1.42326713 | .22400524 | .20645598 | pass | pass |
| n2 p1⊗p1 | 2,u1 | 3.05527557 | 1.52763778 | .32837590 | .30937956 | pass | pass |
| n2 uniform | 2,u1 | 3.89182030 | 1.94591015 | .74664826 | .83940960 | pass | pass |
| n3 uniform | 3,u1 | 5.83773045 | 1.94591015 | .74664826 | .83940960 | pass | pass |
| n4 p2⊗p2 | 4,3/5 | 5.47093152 | 1.36773288 | .18153518 | .16360081 | pass | pass |
| *crystal n2 OUTSIDE* | 2,7/10 | 2.48172787 | 1.24086394 | .07072686 | .06147160 | **fail** | **fail** |

- Exact intervals for each row are in `outputs/ptc_phase7_report.json`
  (`known_table`); u1 rows are numeric from w1 phase-5 face data except
  hyperplane rigorous interval from phase 6; exact rational rows use
  `exact_cert`/`renyi_cert` (phase-6/7 arithmetic).
- **All known window candidates pass both floors** (with the two floor
  equalities at the u1 hyperplane); H/n min `1.29727343` = `(2/3)ln7`;
  Δ min `.09801155` = `delta0`; TRMI ratio min `.09341109` at the hyperplane.
- Outside-window n2 crystal s=.7 fails both floors (`H=2.48173<2.59455`,
  `Δ=.070727<.098012`), confirming window/global structure is essential.
- S62/p*/products have larger margins; p* ratio `.1452883`; n2 `.1636008`;
  n4 product same `.1636008`; uniform `.8394096`.

---

## 4. Phase-7 member claim audit (w1/w2/w3/w4)

- **w2 `01_linear_subgroups.json`:** n=3: 8 allowed dim1 lines, all TRMI ratio
  `.093411091947`, Δ=`.098011545123`; n=4/5 dim1 sampled 128/200 points min
  ratios `.2577708/.3627822` (higher); n=6 direct-sum points Δ=delta0, ratio
  `.093411`. Consistent with our polynomial bound and direct-sum formula; no
  lower ratio.
- **w2 `02_face_nonlinear.json`:** finite numeric sample (n1 vertices,
  n2 LP vertices 60, n3 face 58, products 3923, mixtures 80); min ratio
  `.09341109`, min Δ `.0980115451`, min H `3.89182030` all at the u1
  hyperplane; no lower ratio/Δ; summary `min_H_ratio_to_floor=1.1776` refers
  to a different normalization or a subset; raw min H equals the floor
  `n*(2/3)ln7=3.89182030` at hyperplane. Treated as evidence only; no proof.
- **w1 `u1_hyperplane_deform.json`:** grid s=u1..0.65 (11 rows): p_H is
  boundary KKT and strict SOSC at every row; min TRMI ratio `.09341109` at
  s=u1, s=.6 `.116944948` with `m=179/6125`, off slack `13/6125`, tangent
  min eig `.61078145`; RENYI32 ratio .718453 at u1, .903173 at .6; TRMI holds
  only at 2 high-s grid rows. Consistent with exact s=u1 and s=.6 checks
  (phase 6) and with all-KKT/SOSC refutation for s>u1.
- **w1 `hyperplane_exact_3over5.json`:** m=179/6125, off min slack=13/6125,
  E=162/179, Lambda=54/179, matches our exact phase-6 stats.
- **w1 `rigorous_conditional_integration.json` (N=64, theta rational bracket):**
  gives `I_lower` larger (stronger) than our N=80 bounds for every matched
  beta (e.g. 1/16: w1 .001061294 vs ours .001007271; .05: .000809756 vs
  .000768531; .005: .0000552864 vs .0000524347; .09: .001660872 vs
  .001576356), hence conditional Theta upper bounds smaller (3.314148,
  3.314982, 3.317484, 3.312162, ...). No contradiction: their intervals are
  nested/stronger; both independently prove conditional Theta<theta. Our
  harness uses a coarser N=80 grid and still certifies every listed beta.
- **w4 `conditional_integration.log`:** w4 script stopped at
  `AssertionError: G(1) endpoint check failed` and produced no JSON result.
  Our harness explicitly verifies `G_s(1)≥beta L1(s)` at the left endpoint
  and integrates successfully, so this is a w4 implementation/log issue, not
  a mathematical obstruction.
- **w1 `face_opt_search.json`:** numeric SLSQP/face samples; best ratios
  ≥.24; no proof/counterexample; evidence only.
- **w3 `01_polynomial_linear_lemma.json`:** independently enumerates n=3 and n=4: n=3 57 lines/8 allowed/0 allowed 2D; n=4 400 lines/128 allowed/2850 2D subspaces/0 allowed, max dim1=floor(4/3); n=3 hyperplane P values, n=6 direct-sum K_dim2 degreeP=12=degree delta; consistent with our n=3 exhaustive check. Lemma `H≥(n−dimK)ln7≥(2/3)nln7` is proved only for linear Fourier support K, not all global minimizers.
- **w3 `02_entropy_checks.json`:** 14 rows; all window rows pass H floor, Delta≥delta0, qx bound; hyperplane row has equality in L2/collision/H2/H floors; n6 HxH direct-sum equality H=4ln7=7.78364; outside crystal s=.7 fails. Numeric checks; consistent.
- **w4 `candidate_table.json`:** 34 rows incl outside crystals/s=1 codes; window rows all pass H/Delta floors; outside rows fail; no new lower window ratio. **w4 `structured_subgroups.json`:** n3 hyperplane & n6 direct sum beta=.093411; n4/n5 subgroups beta=.2780/.3911 higher; face-mixture beta≥.093411. **w4 `global_search.log`:** numeric s=.5552,.5560 reports p_H tied with global m, H/n=floor, beta .09353/.09392 (p_H may be global for small s>u1), no new lower ratio; numeric only.
- **No claimed proof of weak TRMI(beta) or new exact counterexample beyond
  phase-6 was present in phase-7 artifacts at run time.** Phase-6 facts remain:
  TRMI(1/8) false at u1 global hyperplane; all-KKT/SOSC false at s=.6 via p_H;
  surviving target only global minimizers on strict (u1,3/5].

---

## 5. Positive / negative steps and missing lemma

**Positive (verified):**
- Polynomial-method proof and exhaustive n=1,2,3 checks; 8 allowed lines at
  n=3; k=1 exists, k>n/3 impossible; all 8 hyperplanes exact `Wp=theta^{-3}1`;
  direct sums preserve ratio `.09341109` (no ratio→0 in linear-K family).
- Rigorous conditional small-beta integration for beta=1/16,1/32,.05,.005,
  .09,.0817: root lower bounds and endpoint checks; conditional Theta upper
  bounds strictly below theta (table §2), conditional on unproved TRMI(beta).
- Known entropy/ratio table: H≥(2/3)n ln7 and Δ≥delta0 on all known window
  candidates, sharp at u1 hyperplane; exact values for S62,S65,p*,n2 S20,n1
  BranchA,n4 product; outside crystal fails.
- Member claim audit consistent; w2/w1 new data no lower ratio; w4 log issue
  noted.

**Negative / open:**
- **No proof of TRMI(beta) for any beta>0** (or of H≥(2/3)n ln7 / Δ≥delta0 on
  all global minimizers). Conditional Theta bounds are not unconditional;
  corridor remains `3.2588407547461085 ≤ Theta(C7) ≤ theta=3.3176672074`.
- Linear-K bound does not control nonlinear supports/Galois combinations;
  w2 nonlinear samples no lower ratio, but not exhaustive. Higher-n subgroups
  and perturbation near u1 remain open.
- Phase-6 exact refutations stand: TRMI(1/8) false at u1,n=3; all-KKT/SOSC
  strengthening false at s=.6 (and numerically s>u1). Any global-minimizer
  beta must be ≤.0934110919 (u1 hyperplane); KKT-universal beta ≤.116944948.
- beta0=.081726557 (not .081732; minor correction); our conditional bounds
  are slightly weaker than w1's N=64 intervals but rigorous. Lead trapezoid
  estimates agree up to ~1e-4; w4 integration failed its own assertion.
- No new global certification; K1 n=2 gap .52746%; global optimality n=2 s<1,
  n=3, n=4 open. No finite-only Theta claim; EOH out of scope.

**Cleanest sufficient lemma for a future proof:** for every global minimizer
`p` in the window, `H(p)≥(2/3)n ln7` (equivalently, at u1 face
`H(p)≥(2/3)nln7`; at s>u1, maybe `Δ_n≥delta0`). If proved, it implies
TRMI(beta0) with `beta0=.081726557`, then conditional integration gives
`Theta≤3.312...<theta`. It is sharp at the u1 rational hyperplane, so any
stronger constant is false. This lemma is unproved.

---

## 6. Provenance

Read-only: phase-7 `PHASE7_BRIEF.md`, `PHASE6_SYNTHESIS.md`; phase-0
`n3_pstar_exact.json`, `W6_C1.md`; phase-5/6 w5 reports and data; phase-5 w1
`u1_face_search.json`; phase-7 w1 outputs (`rigorous_conditional_integration`,
`hyperplane_exact_3over5`, `u1_hyperplane_deform`, `face_opt_search`),
w2 outputs (`01_linear_subgroups`, `02_face_nonlinear`), w4
`conditional_integration.log`. All outside files read-only; no writes outside
this member dir; no git/installs/network/pycache.
