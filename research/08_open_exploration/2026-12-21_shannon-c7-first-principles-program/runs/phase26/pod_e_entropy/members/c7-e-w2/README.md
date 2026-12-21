# c7-e-w2 — Phase 26: universal X-slice superadditivity REFUTED; arbitrary n2 R_J negative

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-146`) |
| Target | targeted search for violations of `R_J(p)≥Σ_a w_a R_J(p_a)` over arbitrary n2/n3 distributions; n1 `R_J≥0`; equality families |
| Status | **REFUTATION** — arbitrary n2: min `Δ=R_J(p)−Σw_aR_J(p_a)=−.1209107858` (361/4000 negative), min `R_J=−.0074102722` (83/4000 negative); n3 random min `Δ=−.0954187925` (45/740 negative); n1 min `R_J≈0` (within float). Equality family: single-first-coordinate-slice distributions `p=δ_a⊗q`. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_delta_search.py`, `scripts/02_n2_negative_check.py`, `outputs/02_n2_negative_check.json`, `outputs/03_summary.json` |

---

## 0. Definitions / evaluator

For arbitrary `p∈Δ(V_n)`: `m=p^TW^{⊗n}p`, `K_x(y)=p_yW_xy/m`, sequential
`q_i`, `C_i=Σq_i²`, `E C_i`; `R_J(p)=Σ_i−ln(E C_i)−nΛln(1/u1)`,
`Λ=E_q[a]/n`. Slices fix first coordinate: `w_a=Σ_z p(a,z)`,
`p_a(z)=p(a,z)/w_a`; `Δ(p)=R_J(p)−Σ_a w_a R_J(p_a)`.
Exact prefix recursion; float64.

## 1. Results — counterexamples

### n=2 targeted 4,000 distributions (`02_n2_negative_check.py`)
- **`min Δ = −0.1209107858175`**: support6, `R_J=.2084798941`,
  weighted slice `.3293906799`, `E C=[1.0,.6484392364]`.
- **`min R_J = −0.0074102721773`**: support6, `E C=[.9432742311,1.0]`,
  `Λ=.0558776386`, `Δ=−.0074102721773`.
- **361/4,000** distributions have `Δ<0`; **83/4,000** have `R_J<0`;
  538 equality (`|Δ|<1e−10`, includes single-slice/atomic/near-δ).
- Families: Dirichlet with α∈{.1,.3,.7,1,3,10}, sparse support k=2..11 and
  targeted k=6, near-δ (`ε=10^−[0,7]`), atomic mixtures.
- Hence **both** universal X-slice superadditivity and universal arbitrary-p
  `R_J≥0` are **FALSE**; these are arbitrary non-face distributions, not
  counterexamples to face-only positivity.

### n=3 random 740 (`01_delta_search.py`, partial before n3 optimization)
- **`min Δ=−0.0954187925`**: support6, `R_J=.1273466024`, weighted
  `.2227653949`, `E C=[1,1,.7439488127]`, `Λ=.0953456390`.
- 45/740 `Δ<0`; 145 equality; includes Dirichlet/sparse/near-δ/atomic.
- Thus universal superadditivity fails at n3 too; not just n2.

### n=1
- 2,000 random distributions (Dirichlet, sparse, near-δ, near-uniform):
  `min R_J=−2.22e−16` (float rounding), only 2 tiny-negative; empirical
  `R_J≥0`, min at point masses where `R_J=0` exactly.

## 2. Equality family

If `p` is supported in a single first-coordinate slice, `p=δ_a⊗q` (arbitrary
q on V_{n−1}), then only one slice has weight1 (`p_a=q`) and product
additivity with δ gives `R_J(p)=R_J(δ_a)+R_J(q)=R_J(q)`; hence `Δ=0` exactly.
Point masses are the special case q=δ. Near-δ distributions approach equality.
Not every equality found was classified; single-slice/atomic supports account
for the equality counts.

## 3. Consequences / files

- Universal X-slice superadditivity is dead; iterative slicing to 1D leaves
  cannot prove `R_J≥0` for arbitrary distributions. It also cannot prove
  face-only `P_n` positivity without using the face/global-minimality
  constraints. No counterexample to face-only `R_J>0` on P2/P3 is asserted;
  the negative points are non-face arbitrary distributions.
- No exact proof/certificate; random search nonexhaustive; no unconditional
  Theta claim; EOH out of scope; corridor unchanged.

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase26/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_n2_negative_check.py
```

| file | content |
| :--- | :--- |
| `scripts/01_delta_search.py` | generic n1/n2/n3 Delta evaluator + random families + optimization (n3 optimization interrupted; random partial results used) |
| `scripts/02_n2_negative_check.py` → `outputs/02_n2_negative_check.json` | targeted 4000-point n2 search: min R_J, min Delta, negative counts |
| `outputs/03_summary.json` | consolidated n1/n2/n3 results and equality family |

## 4. Handoff

- **Universal X-slice superadditivity FALSE:** n2 `min Δ=−.1209107858`
  (361/4000 negative), n3 random `min Δ=−.0954187925` (45/740 negative).
- **Arbitrary n2 `R_J<0` confirmed:** `min R_J=−.0074102722` (83/4000
  negative); these points are non-face, so face-only P2 positivity not refuted.
- **n1 `R_J≥0` empirically:** 2,000 samples min `−2.2e−16` (rounding; point
  masses exact0).
- **Equality family:** distributions supported in a single first-coordinate
  slice `p=δ_a⊗q` give `Δ=0`; point masses included.
- No proof/certificate; nonexhaustive; no unconditional Theta claim; EOH out
  of scope; corridor unchanged.
