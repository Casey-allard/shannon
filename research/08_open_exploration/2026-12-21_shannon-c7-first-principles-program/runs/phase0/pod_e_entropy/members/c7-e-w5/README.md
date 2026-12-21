# c7-e-w5 — Pod E calibration harness + Vrana convex-corner / entropy-functor obstruction analysis

**Member:** `c7-e-w5` (direct worker, Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared brief task `task-49`.
**Status:** Task A **complete / PASS** (26/26 checks, exact where possible);
Task B **obstruction for the natural VP/TH corner families**, **no strict-gap
candidate appears**; one missing functor construction is isolated (see §4).
Status code for `submission.json`: `obstruction`.

All finite numerics below are laboratory data only, never a `Theta(C7)` bound.

---

## 0. Deliverables

| Path | Purpose |
| :--- | :--- |
| `scripts/calibration_harness.py` | Standalone exact/verified Task A harness (stdlib + numpy/scipy/cvxpy; pinned interpreter; no pycache) |
| `scripts/corner_obstruction.py` | Task B convex-corner / entropy computations, parametric families, axiom diagnostics |
| `outputs/calibration_report.json` | Machine-readable Task A report (PASS, 26 checks, values, witnesses) |
| `outputs/calibration_report.txt` | Human-readable Task A report |
| `outputs/corner_obstruction.json` | Machine-readable Task B report (PASS, 15 checks, tables, families) |
| `outputs/corner_obstruction.txt` | Human-readable Task B report |

Run from this member directory (both must exit 0 under `-W error`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/calibration_harness.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/corner_obstruction.py
```

Observed interpreter/package versions: Python 3.15.0, numpy 2.5.4, scipy 1.18.1,
cvxpy 1.9.4 (CLARABEL, HIGHS available).

---

## 1. Task A — exact small-calibration & adversarial verification harness

`outputs/calibration_report.txt` lists all 26 checks with witnesses. Summary:

### 1.1 C5

| Constant | Verified value / identity | How |
| :--- | :--- | :--- |
| `theta(C5)` | `5 cos(pi/5)/(1+cos(pi/5)) = sqrt(5)` | exact arithmetic in `Q(sqrt5)` (`cos(pi/5)=(1+sqrt5)/4`), numeric `2.23606797749979`, SDP `2.2360679774999742` |
| `alpha(C5)` | `2` | exact branch-and-bound, MILP, brute force (5 maximum independent sets) |
| `alpha(C5^2)` | `5` | exact B&B on 25 vertices + HiGHS MILP; diagonal code `{(i,2i mod 5)}` has 0 conflicts; 10 maximum independent sets |
| `lambda(C5,U)` | `log sqrt(5) = 0.8047189562169679` | `-log(theta(C5)/5)` at the symmetric theta-body point; equals `(1/2)log 5` to `1e-15` |

### 1.2 Weighted pentagon `C5[q]`, `q=(359,19,8,8,348)`, `|q|=742`

| Constant | Verified value | How |
| :--- | :--- | :--- |
| `alpha_w` | **367** | exact subset enumeration; witness `{0,2}` (weight `359+8`) |
| `alpha_w^2` | **134753** | exact weighted MIS on the 25-vertex weighted graph `C5^2`, two independent exact solvers (weighted colour-branch-and-bound and HiGHS MILP); diagonal code weight `sum_i q_i q_{2i}=134753`; MILP status optimal |
| `theta_w` | **367.5885577388696** (record `367.5885577389`; error `3.0e-11`) | 5×5 weighted-theta SDP `max (sqrt q)^T X (sqrt q)`, `X psd`, `tr X=1`, `X_ij=0` on edges; residuals `min eig=-2.4e-15`, `|tr-1|=2.2e-16`, `max edge=4.0e-17`; inside record rational bracket `[367.588537328,367.589300180]` |
| `p*` | SDP `(0.70090332906, 0.01318372505, 0.01022755482, 0.00845037615, 0.26723501492)`, max abs diff `9.5e-9` vs record p* (record `0.700903338513,0.013183724033,0.010227557945,0.008450370847,0.267235008662`) | `p_i = sqrt(q_i)(X sqrt(q))_i/theta_w` |
| `lambda(C5,p*)` | **0.14175224707** using the recorded `p*` (`lambda=log theta_w - sum p_i log q_i`), vs record `0.141752247105` (diff `3.4e-11`); raw SDP `p*` gives `0.14175225856` (diff `1.1e-8` = solver precision) | identity from weighted-theta optimality |
| identity | `exp(lambda + sum p_i log q_i) = theta_w` holds to `1.1e-13` | checked directly |
| `H(p*)` | `0.7460183252` | SDP p* |
| G1 ratio | `alpha_w=367 < theta_w=367.5886 < 371` | theta_w/alpha_w = 1.001603 |

`alpha_w^3=49475407` is recorded in the W-01 README but was **not recomputed**
here (recorded value carried in the JSON).

### 1.3 G27 positive control — clean verified statement

**Definition used (same as `scripts/calibration_suite.py` L47–L85 and
`ROUND4_FOLLOWUP.md`):** `G27` is the collinearity graph of the 27 lines on a
cubic surface (the 27-line construction with 6 `a`, 6 `b`, 15 `c` vertices;
adjacent iff the lines intersect). It is **`SRG(27,10,1,5)`**, i.e. the
complement of the Schläfli graph, spectrum `10^1, 1^20, (-5)^6`. The SRG
identities and the integer relation `A^2 = 5I - 4A + 5J` are verified exactly.

* **`alpha(G27) = 6`** (exact B&B + MILP, both give 6; exactly **72** maximum
  independent sets). **Correction to the worker prompt:** the prompt text says
  `alpha(G27)=7`; that is a typo. `ROUND4_FOLLOWUP.md` line 26 also records
  `α(G27)=6 (...) exactly 72 maximum independent sets`, and our exact
  enumeration confirms 6. (The bound `Theta(G27) ≤ 7` is unaffected.)
* **`vartheta(G27) = 9` exactly** via an explicit rational primal/dual pair:
  primal `X=(I+J-A)/54` has `tr X=1`, edge entries `0`, `sum X=9`, eigenvalues
  `1/3` (mult 1), `1/9` (mult 6), `0` (mult 20); dual
  `M=9I+(9/5)A-J` has eigenvalues `0` (mult 7) and `54/5` (mult 20). Both PSD
  by exact SRG spectrum arithmetic; CLARABEL SDP also returns `9.000000000009`.
* **Haemers bound:** `I-A` has diagonal 1 and is `0` on every distinct
  nonadjacent pair, so `H(G27) ≤ rank(I-A) = 1+6 = 7` (kernel dimension 20;
  eigenvalues `-9^1, 0^20, 6^6`). Hence `Theta(G27) ≤ 7 < 9 = vartheta(G27)`
  and, with `alpha=6`, the exact bracket is **`6 ≤ Theta(G27) ≤ 7`**.
* `vartheta(G27bar)=3` (SDP), `omega(G27)=3` (exact B&B), hence the
  fractional-clique-cover point `chi_bar_f(G27)=27/3=9`.

### 1.4 C7 small constants

| Constant | Verified value |
| :--- | :--- |
| `vartheta(C7)` | high-precision `3.3176672073940953927332082980723813714619310219967...`; the brief's `3.3176672073940954` is this rounded to 16 digits. `7 cos(pi/7)/(1+cos(pi/7)) = 7s/(s+2)`; `s=2cos(pi/7)` root of `s^3-s^2-2s+1=0` (Decimal residual `2e-69`). SDP `3.3176672073943982`. |
| `u1` | `1/(2cos(pi/7)) = 0.554958132087371191...` |
| `m_1(u1)` | `1/vartheta = 0.3014166091678203`; `W=I+u1 A(C7)` is PSD with eigenvalues `{0, 0.75302, 0.75302, 1.69202, 1.69202, 2.109916}`; at uniform `p=(1,...,1)/7`, `p^T W p = (1+2u1)/7 = 1/vartheta` exactly; 25-start SLSQP confirms the minimum `0.30141660916782026`. |
| `alpha(C7)` | `3` (exact B&B + MILP; 7 maximum independent sets) |
| `alpha(C7^2)` | **10** (49-vertex exact B&B + independent HiGHS MILP; 980 maximum independent sets; explicit size-10 witness `[(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4),(6,6)]` with 0 conflicts). Consequence: every spectral point `f(C7) ≥ sqrt(10) = 3.1622776601683795`. |
| `vartheta(C7bar)` | `7/vartheta(C7) = 2.1099162641747424`; SDP `2.1099162641750837`; product `vartheta(C7)*vartheta(C7bar)=7` checked |
| W32.3 window | `(7/vartheta(C7), sqrt(5)] = (2.109916264174742, 2.23606797749979]`; derivation: `f(C7)f(C7bar)≥7` (from `C7 ⊠ C7bar ⊇ K7`) and `f(C7bar)≤f(C5)=sqrt(5)` using the explicit homomorphism `C5→C7bar`, `i→(0,2,4,6,3)[i]` and monotonicity of spectral points under homomorphisms. |

No `Theta(C7)` bound is produced by the harness; it only verifies calibration
constants and exact small graph invariants.

---

## 2. Task B — Vrana convex-corner / entropy-functor analysis

### 2.1 Formal conventions (fixed here)

* For a finite graph `G` and a convex corner `A ⊆ R_+^{V(G)}` (compact,
  convex, nonempty interior, downward closed), the **CKLMS entropy** is
  ```
  H_A(P) = min_{a in A} - sum_v P_v log a_v ,     P in Delta(V(G)),
  ```
  with natural logarithm.
* By Vrana (arXiv:1903.01857, Thm 5.10), a logarithmic spectral point `f`
  corresponds to a functor `G ↦ C_f(G)` satisfying (C1)–(C4) and
  ```
  log f(G,P) = H_{C_f(G)}(P),       f(G) = max_{P in Delta} exp H_{C_f(G)}(P).
  ```
* **Radius lemma (Sion minimax, exact):** for every convex corner `C` on `V(G)`,
  ```
  f_C(G) := max_P exp H_C(P) = 1 / m(C),      m(C) := max_{a in C} min_{v in V} a_v .
  ```
  Proof: `H_C(P) = min_a <P, lambda(a)>` is concave in `P`, convex in `a`
  (`-log a_v` convex); Sion gives
  `max_P min_a = min_a max_P`, and `max_P (-sum P_v log a_v) = -log min_v a_v`.
  If `C` is `Aut(G)`-invariant and `G` is vertex-transitive, averaging over
  `Aut(G)` shows the optimizers can be taken diagonal, so
  `m(C) = max{t : t·1 in C}` and `H_C(U) = -log m(C)`, `f_C(G)=exp(H_C(U))`.
  Every known point below is of this type.
* **Spectral-point range (used as calibration):** every spectral point satisfies
  `alpha(G) ≤ Theta(G) ≤ f(G) ≤ chi_bar_f(G)` (the maximum spectral point is
  the fractional clique cover, which in our corner notation is `VP(Gbar)`).
  Also `f(G⊠H)=f(G)f(H)` (so `f(C7^2)=f(C7)^2 ≥ alpha(C7^2)=10`) and `f` is
  monotone decreasing under graph homomorphisms.
* **Two theta bodies must be distinguished:**
  * `TH(G)` = standard theta body with orthogonality on edges of `G`, containing
    `VP(G)`; `max_{a in TH(G)} sum a = theta(G)`. Its entropy is **not** the
    Lovász spectral point: `f_TH(G)=n/theta(G)` on vertex-transitive `G`.
    On C7 this is `7/theta7 = 2.109916264... < alpha(C7)=3`.
  * `C_theta(G) := TH(Gbar)` (equivalently the theta body with orthogonality on
    non-edges of `G`). It has `max sum = theta(Gbar)`, radius
    `m(C_theta)=theta(Gbar)/n`, and on vertex-transitive `G`
    `f_{C_theta}(G)=n/theta(Gbar)=theta(G)`. This is the corner of the Lovász
    point (Marton's `log vartheta(G,P)=H_{C_theta(G)}(P)`).
  * The antiblocker relation `TH(G)^* = TH(Gbar)` is reflected in
    `m(TH(G))·m(C_theta(G))=1/n` (checked numerically).

### 2.2 Exact obstruction 1 — the VP ceiling and the literal `VP ⊆ C ⊆ TH` sandwich

Because `VP(C7)=conv{1_I}` has `max sum = alpha(C7)=3`, `t·1 in VP(C7)` forces
`7t ≤ 3`, and average of maximum independent sets is `(3/7)·1 in VP(C7)`.
Hence `m(VP(C7))=alpha(C7)/7=3/7`.

For any corner `C` with `VP(C7) ⊆ C(C7) ⊆ TH(C7)`,
`m_VP ≤ m(C) ≤ m_TH`, where `m_TH=theta7/7=0.473952458199...`. Therefore
```
f_C(C7) = 1/m(C)  ∈  [ 7/theta7 , 7/3 ]  =  [2.109916264..., 2.333333333...] .
```
This entire interval is strictly below `alpha(C7)=3`, and a fortiori below
`sqrt(alpha(C7^2))=sqrt(10)=3.16227766...`. So:

> **Obstruction (exact).** No corner containing `VP(C7)` — in particular no
> corner in the literal sandwich `VP(C7) ⊆ C(C7) ⊆ TH(C7)` — can be the corner
> of a spectral point. `f(C7)≤7/3` already contradicts `alpha(C7)=3` and
> `f(C7^2)=f(C7)^2≥10`.

Moreover `VP(C7) ⊄ C_theta(C7)`: every `a in C_theta(C7)=TH(C7bar)` has
`sum a ≤ theta(C7bar)=2.109916...`, while an independent-set indicator of a
maximum independent triple has sum `3`. Hence the sandwich
`VP(C7)⊆C(C7)⊆C_theta(C7)` (with the actual Lovász corner) is **empty**.
A new corner would have to be *outside* `C_theta(C7)` in diagonal radius
(`m(C7)>1/theta7`) while not containing `VP(C7)`.

### 2.3 Obstruction 2 — restricting the theta corner can never beat theta

For any `C(C7) ⊆ C_theta(C7)`, `m(C7) ≤ m(C_theta(C7))=1/theta7`, hence
`f_C(C7) ≥ theta7`. Therefore any construction obtained by taking the theta
body and adding constraints/caps/schrinking it (type constraints, edge
constraints, vertex caps, ...) is **monotone-wrong**: it can only increase
`f(C7)` above `theta7`. On C7 the Lovász point is already the minimum over all
corners contained in `C_theta(C7)`.

### 2.4 Known corners: exact `f_C(G)=exp(H_C(U))` table

For vertex-transitive `G`, every corner below is Aut-invariant, so
`f_C(G)=1/m(C)=exp(H_C(U))`. Verified numerically in
`outputs/corner_obstruction.txt` (`corner_table.definition_identities`,
`known_points.calibration`, `trap.*`).

| corner `C(G)` | `f(C5)` | `f(C7)` | `f(G27)` | spectral? / failure |
| :--- | ---: | ---: | ---: | :--- |
| `VP(G)` (vertex packing) | `5/2 = 2.5` | `7/3 = 2.3333` | `27/6 = 4.5` | fails `f(C7)≥alpha=3`; also fails C2 upper and C3 |
| `QSTAB(G)` (clique polytope) | `2` | `2` | `3` | C7=FRAC, gives uniform entropy `log2`, `f=2<alpha=3`; fails C3 |
| `FRAC(G)` (edge constraints) | `2` | `2` | `2` | not compact at `K1` (`FRAC(K1)=R_+`) → fails C1 |
| `VP(Gbar)` = fractional-clique-cover corner | `5/2` | `7/2 = 3.5` | `27/3=9` | genuine spectral point `chi_bar_f`; fails G1-tight (`C5≠sqrt5`) |
| `TH(G)` (standard theta body) | `sqrt5 = 2.2361` | `7/theta7 = 2.109916` | `27/9 = 3` | `f(C7)=2.1099 < alpha(C7)=3`; fails to be a spectral point; fails C3 |
| `C_theta(G)=TH(Gbar)` (Lovász point) | `sqrt5` | `theta7 = 3.317667` | `9` | genuine point `theta`; `C7` not `<theta7`, `G27=9>7`; literal C4 fails (see §2.6) |

The two trap corners `FRAC`/`QSTAB` on C7 both have uniform entropy `log 2` and
`f(C7)=2`, confirmed by direct SLSQP optimization of
`H_QSTAB(C7)(P)=min_{a≥0,a_i+a_{i+1}≤1} -ΣP_i log a_i`: max at `P=U` equals
`log2=0.69314718056` (30 random Dirichlet perturbations all ≤ `log2`).
Similarly `H_VP(C7)(U)=log(7/3)=0.84729786039` (15 random perturbations all
below; `f=7/3`), directly confirming the `max_P` values.

### 2.5 Explicit parametric corner families tried

All formulas below are exact consequences of `f_C(G)=1/m(C)`; the script
evaluates the thresholds and asserts the conflicts.

**F1 — Minkowski blend between the theta corner and the standard theta body:**
```
C_lambda(G) = (1-lambda) C_theta(G) + lambda TH(G),   0 <= lambda <= 1 .
```
* C5: `C_theta(C5)=TH(C5)` (C5 is self-complementary), so
  `m=1/sqrt5` and **`f(C5)=sqrt5` for every lambda** (G1-tight automatically).
* C7: `m_lambda = (1-lambda)/theta7 + lambda·theta7/7`,
  `f(C7)=1/m_lambda`.
  `f(C7)<theta7` iff `lambda>0`; `f(C7)≥Theta_lo=3.2588407547` iff
  `lambda ≤ lambda_* = 0.0315353282560...`; using only
  `f(C7)≥sqrt(10)` allows `lambda ≤ 0.0858439387...`.
* G27: `m_lambda=(1+2lambda)/9`, `f=9/(1+2lambda)`; `f≤7` iff **`lambda≥1/7=0.142857...`**.
* **Conflict:** window requires `lambda ∈ (0, 0.0315353]`; G27 control requires
  `lambda ≥ 0.142857`. Disjoint. At `lambda=1/7`,
  `f(C7)=3.0668770484 < Theta_lo=3.2588407547` (violates the certified floor).
* Axioms: C1 holds; **C3 fails for every `lambda>0`** at `E2=K1⊔K1`
  (`C_lambda(E2)` contains `((1+lambda)/2, (1+lambda)/2)` with sum `1+lambda>1`,
  while `C_lambda(K1)⊕C_lambda(K1)` is the simplex `x+y≤1`). Literal C4 also
  fails for `0≤lambda<0.8450243074` (threshold from forcing
  `m(C_lambda,C7)≥1/sqrt5`), via the witness below.
* **Verdict:** no `lambda` satisfies calibration and C1–C4.

**F2 — total-mass cap on the standard theta body:**
```
C_beta(G) = TH(G) ∩ { x : sum_v x_v <= beta } ;   m(C_beta,G)=min(theta(G),beta)/n .
```
* C5: `f(C5)=5/min(sqrt5,beta)`; for `beta` in the C7 window this is
  `5/beta ∈ [2.328, 2.370] > sqrt5`, failing G1-tight (though still `≤5/2`).
* C7 window: `beta ∈ (7/theta7, 7/Theta_lo] = (2.109916264, 2.148003087]`
  (or `≤ 2.213594362` using `sqrt10`).
* G27: `f(G27)≤7` requires `min(9,beta)≥27/7`, i.e. `beta ≥ 3.857142857`.
* **Conflict:** the two `beta` intervals are disjoint. Axiom-wise `TH` already
  fails C3 at E2, and the cap does not repair it (`C_beta(E2)=[0,1]^2` for
  `beta≥2`, not the simplex). **Verdict: dead.**

**F3 — vertex cap on the theta corner:**
```
C_beta(G) = C_theta(G) ∩ { x_v <= beta for all v } ;   m = min(m(C_theta), beta) .
```
On C7 `m(C_beta)=min(1/theta7,beta) ≤ 1/theta7`, so `f(C7)≥theta7` for every
`beta` (restricting `C_theta` cannot beat theta). For `beta<1/theta7` it is
strictly worse; for `beta≥1/9`, G27 gives `f=9>7` anyway.
**Verdict: dead** (monotonicity obstruction §2.3).

**F4 — blend of the theta corner with QSTAB/FRAC:**
```
C_s(G) = (1-s) C_theta(G) + s QSTAB(G),   s∈[0,1] .
```
On C5, `m_s=(1-s)/sqrt5+s/2 > 1/sqrt5` for every `s>0`, so
`f(C5)<sqrt5=Theta(C5)` — violates the exact `C5` value (pins `s=0`). QSTAB
also fails C3 at E2 (`QSTAB(E2)=[0,1]^2` cube vs simplex), and FRAC fails C1
at K1. **Verdict: no `s>0` survives C5.**

**Verdict of Task B:** none of the natural corner families gives a strict-gap
candidate; the two exact obstructions (§2.2, §2.3) kill the entire
`VP⊆C⊆TH` sandwich and all restrictions of `C_theta`. The remaining
possibility is a genuinely new corner functor **larger than the theta corner
in diagonal radius on C7** while staying pinned to `m(C5)=1/√5` and
`m(G27)≥1/7`.

### 2.6 Literal axiom diagnostics (exact finite witnesses)

The script records these with exact/small-graph witnesses
(`axiom.*` entries in `outputs/corner_obstruction.txt`):

* **VP(G) fails (C2) upper inclusion** at `G=H=C5`:
  `VP(G⊠H) ⊆ (VP(G)^* ⊗ VP(H)^*)^*`. Take
  `a=(1/2,...,1/2) ∈ QSTAB(C5)=VP(C5)^*` and the independent set
  `I={(i,2i mod 5)}` of size 5 in `C5⊠C5`; then
  `⟨χ_I, a⊗a⟩ = 5/4 > 1`, so `χ_I ∈ VP(C5^2)` is not in the RHS. Exact.
* **C3 (direct sum) fails** at `E2=K1⊔K1` for `VP`, `TH`, and `QSTAB`:
  each gives `[0,1]^2` (the cube) on `E2`, while the direct sum of `[0,1]`
  with itself is the simplex `{x+y≤1}`; `(1,1)` is the exact witness.
  `C_lambda` (F1) fails C3 for every `lambda>0` for the same reason.
  `C_theta(E2)=TH(K2)=simplex` passes this test.
* **C4 literal failure for the theta corner:** under the literal reading of
  the brief, "(C4) `φ:H→G` homomorphism ⇒ `φ^*(C_f(G))⊆C_f(H)`" with plain
  homomorphisms, even `C_theta` fails: take `φ:C7→C5` folding `i mod 5`,
  `b=(1/√5)·1 ∈ C_theta(C5)=TH(C5)` (verified by the explicit C5 theta
  representation `c=(0,0,1)`, `u_i=(r cos(4πi/5), r sin(4πi/5), z)` with
  `z²=cos36/(1+cos36)=1/√5`, edge orthogonality residual `<1e-12`), pullback
  `x=b∘φ=(1/√5)·1`. Then `x∈φ^*(C_theta(C5))`, but
  `sum x = 7/√5 = 3.130495... > theta(C7bar)=2.109916... = max_{a∈C_theta(C7)} sum a`,
  so `x∉C_theta(C7)`. This is a **convention warning**: the extracted Vrana
  text loses complement overlines; the literal brief wording of C4 should be
  read with complements/reversed direction (consistent with the spectral-point
  monotonicity under homomorphisms), otherwise no known point including theta
  satisfies it. The VP-sandwich obstruction in §2.2 does not use C4 at all.
* **`FRAC(K1)=R_+`** is unbounded, so the edge-constrained FRAC functor fails
  (C1) at `K1`; `QSTAB(K1)=[0,1]` is fine but `QSTAB(C7)=FRAC(C7)` gives
  `f(C7)=2<alpha(C7)=3`, so it cannot be a spectral point.
* **G27 positive-control mismatch in the prompt:** `alpha(G27)=6`, not 7
  (verified by two exact solvers and matching `ROUND4_FOLLOWUP.md`). The
  recorded positive control `Theta(G27)≤7<9=vartheta(G27)` stands; exact
  bracket `6≤Theta(G27)≤7`.

---

## 3. What the lead should put in OBJECT / CALIBRATION / BLOCKER / LEDGER

* **OBJECT (Task B candidate status):** no new spectral point candidate; the
  new object would be a convex-corner functor `C_f` satisfying (C1)–(C4) with
  proved radii
  ```
  m(C_f(C5)) = 1/sqrt5 = 0.4472135955,
  m(C_f(C7)) ∈ (1/theta7, 1/sqrt10] = (0.3014166092, 0.3162277660]
        (or tighter using Theta_lo: (0.3014166092, 0.3068575838]),
  m(C_f(G27)) ∈ [1/7, 1/6],
  ```
  and multiplicativity `f(G⊠H)=f(G)f(H)` / additivity on disjoint unions.
  Equivalently: a new spectral point in the W32.3 window.
* **CALIBRATION:** use `scripts/calibration_harness.py` (26 checks) as the
  Pod-E exact calibration harness; key numbers: C5 `theta=sqrt5`, `alpha` ladder
  `2,5`; weighted `C5[359,19,8,8,348]`: `alpha_w=367`, `alpha_w^2=134753`,
  `theta_w=367.5885577389`, `lambda=0.1417522471`; G27 `alpha=6`, 72 max
  sets, `vartheta=9`, `Theta≤7` (Haemers rank 7); C7 `vartheta=3.3176672073940954`,
  `u1=1/(2cos(pi/7))`, `m_1(u1)=1/vartheta`, `alpha(C7)=3`, `alpha(C7^2)=10`,
  W32.3 window `(2.109916264174742, 2.23606797749979]`.
* **BLOCKER / missing all-n lemma:** *construct one admissible corner functor
  `C_f` with the above radii (or prove none exists).* Equivalently: exhibit a
  spectral point `f` with `f(C5)=sqrt5`, `f(C7)<vartheta(C7)` in the window,
  `f(G27)≤7`, or prove the window is empty (which forces `Theta(C7)=vartheta(C7)`).
  The local/finite obstructions proven here are only for `VP⊆C⊆TH`,
  restrictions of `C_theta`, and the four parametric families F1–F4; they do
  not rule out an arbitrary new functor.
* **Honest status of candidate:** no strict-gap candidate appears; status
  `obstruction` for natural corner families, `partial` only if one counts the
  calibration harness and extracted functor conditions.

---

## 4. Sources inspected

* `POD_BRIEF.md` (this pod), `scripts/calibration_suite.py` (G27 definition,
  selftest), `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md`
  (S1/S4, FRAC/QSTAB trap), its `refs/1903.01857.txt` (Vrana convex corners,
  CKLMS entropy, Theorem 5.10), `research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md`
  and `checks/01_constants.py` (weighted C5 constants), `CYCLE21_UR1PP_REPORT.md`
  (mixed-LM context), `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/spectral_architect/ROUND4_FOLLOWUP.md`
  (G27 alpha=6, Theta≤7 control), and read-only
  `memory/ARCHIVE_INDEX.sqlite` queries for G27 / weighted-pentagon sources.
  `scripts/archive_search.py` is known broken on this macOS copy; direct
  read-only `sqlite3`/Python `sqlite3` queries were used instead.

---

## 5. Reproducibility notes

Both scripts are deterministic (fixed RNG seed `20261221`/`4242`), write only
inside `members/c7-e-w5/outputs/`, use no network, no installs, no pycache
(`-B`, `PYTHONDONTWRITEBYTECODE=1`), and pass under `-W error`. `CLARABEL`
SDP tolerance is `1e-12`; all SDP-dependent claims are stated as numerics
(laboratory data) with residuals recorded. Exact graph invariants
(`alpha`, `alpha_w`, SRG identities, rational theta certificates) are
independent of floating-point solvers and use exact integer/rational
arithmetic or two independent exact solvers.
