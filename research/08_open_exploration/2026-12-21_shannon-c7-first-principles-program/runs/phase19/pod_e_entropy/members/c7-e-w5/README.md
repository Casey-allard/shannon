# c7-e-w5 — Phase 19: three-step prefix multipliers `M(u)`; `V=1` contraction fails at non-H prefixes

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-126` (phase 19).
**Harness status:** `PASS`, **4/4 checks** (`outputs/ptc_phase19_report.json/.txt`).
**Status:** `partial` — independent prefix tree and exact three-step conditional
multipliers implemented for 13 candidates (n=3,4,6 products). H u1 verified:
`M_0=C_1=.5878471828`, target at `c=.027083737` is `T=.5878471828`, ratio
`1.000000000` at all 49 root prefixes. **`V=1` uniform contraction fails:**
prefix ratios `M(u)/T>1` at p1³ (max 1.640224, 7/125 prefixes), p1⊗p2
(1.358701,4/105), S62 (1.403641,8/62), S65 (1.418697,10/65), p* (1.322986,
13/87), p1⁴ (1.640224,112/2000), p2² (1.327009,168/1554). H, H s=.6, uniform,
H×H have all tested prefixes ≤1 (H and H×H saturate exactly 1). No negative
`R_full`/counterexample found; no Bellman potential constructed. No
unconditional Θ claim; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase19_harness}.py`,
`outputs/ptc_phase19_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase19_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions/conventions: prefix `π=(x,y_1..y_i)` (`i=0` is `x`), weight
`p_x∏_{j≤i}q_j`; `q_j=Pr_q(Y_j·|X=x,Y_<j)`, support ≤3; `C_j(π_{j−1})=Σ q_j²`;
`M_i(π)=E_q[∏_{j=1}^3 C_{i+j}|π_i]` over next symbols, for `i=0..n−3`;
`c=0.0270837370295510` (H margin per n); `Λ=μ/n`;
`T=exp(−3Λln(1/s)−3c)`; ratio `M(u)=M_i(π)/T`.
`B_i(π)=E[∏_{j=1}^3 q_j(Y_j)|π]=Σ_{z length i+3 child of π}(w_z/w_π)²`
(path-probability analogue; at n=3 root weighted mean = `C_full`).
`C_full=Σ_xp_xΣ_yK_x(y)²=E_q[∏_j q_j(Y_j)]`;
`E[Z]=E_q[∏_j C_j]=` n=3 root mean of `M_0`; distinct in general.

---

## 1. Verification at H u1 and prefix ratio scan

**H u1 n3:** for every x in support, `M_0(x)=C_1=.587847182779` (C2=C3=1
deterministically after first symbol). `T=exp(−3Λln(1/u1)−3c)` with
Λ=.254749321, c=.027083737: `3Λln(1/u1)=.450037047`, `3c=.081251211`;
`T=exp(−.531288258)=.5878471828`. Ratio `M_0/T=1.000000000` for all 49 x;
`min=max=mean=.5878471828`; count>1 =0. B path analogue at root also
`.5878471828 = C_full`. `R_full=−ln C_full−target=.08125121` preserved.

**All tested prefixes (A collision multipliers):**

| candidate | n | prefixes scanned | max M/T | count >1 | weight >1 | levels (max ratio) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| p1 | 1 | — (no triple) | — | — | — | n<3; w3 root analogue 1.164 |
| p2 | 2 | — (no triple) | — | — | — | n<3; w3 root analogue .9436 |
| **H u1** | 3 | 49 | **1.000000** | 0 | 0 | i0:1 |
| H s=.6 | 3 | 49 | .918173 | 0 | 0 | i0:.918173 |
| p1³ | 3 | 125 | **1.640224** | **7** | report | i0:1.640224 |
| p1⊗p2 | 3 | 105 | **1.358701** | **4** | report | i0:1.358701 |
| uniform n3 | 3 | 343 | .131395 | 0 | 0 | i0:.131395 |
| S62 s=.6 | 3 | 62 | **1.403641** | **8** | report | i0:1.403641 |
| S65 s=.6 | 3 | 65 | **1.418697** | **10** | report | i0:1.418697 |
| p* s=.6 | 3 | 87 | **1.322986** | **13** | report | i0:1.322986 |
| p1⁴ | 4 | 2000 (2 levels) | **1.640224** | 112 | report | i0:1.640224,i1:1.640224 |
| p2² | 4 | 1554 | **1.327009** | 168 | report | i0:1.261743,i1:1.327009 |
| **H×H** | 6 | all i=0..3 | **1.000000** | 0 | 0 | all windows 1 |

- `V=1` contraction `M(u)≤1 everywhere` **fails** at p1³, p1⊗p2, S62, S65,
  p*, p1⁴, p2²; worst ratio `1.640224` at p1³/p1⁴. Example (w3):
  prefix `x2=x3=x4=5` has `C=1` each, three-step product 1, ratio
  `1/.609673=1.640223`, positive probability `.02738429` at p1/p1⁴.
- H is boundary and saturates `M/T=1` at all root prefixes; H×H saturates at
  all four window positions (C-sequence `[.587847,1,1,.587847,1,1]`, any
  three consecutive product `.587847`). H s=.6 and uniform are below 1.
- Prefix ratio>1 only refutes `V=1`; it does not make `R_full` negative:
  weighted mean over root prefixes is `E_q[C1C2C3|X]` average, e.g. p1³
  `.35751384` (<T) while some individual x exceed T; R_full remains positive
  (p1³ .61499971, S62 .24157123, etc). H/H×H positive minimum `.08125121`/
  `.16250242`.

---

## 2. Path-probability analogue `q_j(Y_j)` vs `C_j` collision

- `B_i(π)=E[∏_{j=i+1}^{i+3}q_j(Y_j)|π]=Σ_{z at level i+3 child}(w_z/w_π)²`.
  At n=3 root: `B_0(x)=C_x=Σ_yK_x(y)²`; weighted mean over x is `C_full`.
- `A_0` weighted mean at n=3 is `E_q[∏C_j]=E[Z]` (actual phase-16 `EZ`).
- They **coincide** at H u1 (`.5878471828` both) and uniform/p1³/p1⁴/H×H
  (deterministic/product cases), but differ at:
  p1⊗p2 `E Z=.438262418` vs `C_full=.435050164` (diff .003212254);
  S62 `.612103164` vs `.606900915` (diff .005202248);
  S65 `.594519690` vs `.589799541` (diff .004720148);
  p* `.652551313` vs `.645978919` (diff .006572394);
  p2 n2 `.617499500` vs `.612973525` (diff .004525975).
  `C_full=E_q[∏_j q_j(Y_j)]` (path probability product) exactly; `E Z` uses
  collision product `∏C_j`. Tower over disjoint triples of `C_j` bounds
  `E Z`/R_rep route; bounding `C_full` requires the B/path-prob multipliers.
- B prefix ratios are recorded in report JSON (`B_pathprob_multiplier`);
  at n=3 root e.g. p1³ B mean=C_full .357514, S62 .606901, p* .645979.
  Same V=1 issue: H saturated; non-H candidates can exceed T at prefixes.

---

## 3. Phase-19 member claim audit

- **w1 `prefix_bellman.json`:** 11 candidate rows; prefix weights sum1;
  max_ratioM >1 at non-H rows (its normalization e.g. p1 1.179); H saturated
  at1; qualitative conclusion V=1 fails consistent with ours (our target
  convention `T=exp(−3Λln−3c)` gives max 1.640224 at p1³/p1⁴). No negative
  R_full claim. (Target normalization differs per row in w1; our convention
  follows lead clarification uniformly.)
- **w2 `01_bellman.json`:** 11 points; `max_M_ratio_overall=1.640223813`;
  `V1_C_expect_fail_points` includes p1³,p1⊗p2,p2,p*,S62,S65,n2S20; H u1
  not in fail (saturates 1); no negative R_full/counterexample. Consistent.
- **w3 `01_bellman_multipliers.json`:** p1 product failure prefix
  x2=x3=x4=5, max three-step multiplier 1, ratio1.640222827, probability
  .02738429; H×H all windows A and B multiplier .587847183, ratio1; theory:
  canonical `W_A(π)=E[∏_{j>i}C_j|π]`/`W_B(π)=E[∏q_j|π]` are eigenfunctions
  `T W=W`; scaled by ρ^{n−i} gives `T V=ρ³V` exactly. Thus Bellman LP with
  arbitrary V is not an independent shortcut: root super-solution ≤1 is
  equivalent to desired bound; H saturation/V1 failure confirms obstacle.
- **w4:** `prefix_multipliers.log` present at run; no JSON to audit.
- **No negative `R_full` or entropy-floor counterexample** found; no Bellman
  V/ρ potential constructed; V=1 route fails at positive-prob prefixes;
  path-probability B distinct from A; Phase18 abstract joint witness was
  unnormalized/retracted but R_full validity on H−L (Phase17/18) stands.
- No unconditional Θ claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 4. Provenance

Read-only: phase-19 brief incl lead clarification, PHASE18 synthesis; phase-5
w1 n2_minimizers; phase-0 pstar/W6; phase-19 w1 `prefix_bellman`, w2
`01_bellman`, w3 `01_bellman_multipliers`, w4 log. Writes only in this member dir.
