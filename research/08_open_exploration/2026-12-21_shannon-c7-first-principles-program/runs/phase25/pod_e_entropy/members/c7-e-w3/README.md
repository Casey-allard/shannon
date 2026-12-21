# c7-e-w3 — Phase 25: slicing/conditional-face induction attempt for `R_J`/`R2`/`R_phi`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-144`) |
| Phase-25 target | test whether slices of u1 global minimizers are face points; analyze non-face slice control; attempt all-n induction/amortized potential for `R_J/R2/R_phi≥c n` |
| Status | `partial` — **slices are generally NOT face points** and the naive slab induction fails. Results: p1^k/p1⊗p2 first slices and uniform slices are face; p2 all 7/7 slices nonface (some with `R_J=R2=0`), H all first/last slices are nonface uniform-line **crystals** (`R_J=R2=0`, energy `1/7=.142857` vs face `θ^{-2}=.090852`), S62/S65/p* all nonface first and last; H×H first slices are line⊗H nonface with `R_J=.081251` (< per-coordinate budget of n5). No slicing identity; weighted slice means are below parent (`R_J` mixing surplus positive on tested points) but no proof; at H the linear `B₁` mixing term is **negative** (`B₁=−.037884` while all slices have `B₁=0`). Exact obstruction: X-slices do not equal the conditional suffix laws in the entropy chain; non-face/crystalline/zero-gap slices and H×H per-n deficit require a new amortized mixing/potential theorem. No proof; no counterexample. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Slice definitions and face test

At u1, `p∈P_n` satisfies `W_n p=θ^{-n}1` (with `W_n=W_1^{⊗n}`; equivalently `p^TW_np=m_n=θ^{-n}`). For first coordinate `a`, slice mass `w_a=Σ_z p(a,z)`, normalized `p_a=p(a,·)/w_a`. Test `p_a∈P_{n−1}`: `max|W_{n−1}p_a−θ^{-(n−1)}1|≈0` and `p_a^TW_{n−1}p_a=θ^{-(n−1)}`. Last-coordinate slices are defined analogously from the other end.

Results (`scripts/01_slice_analysis.py` → `outputs/01_slices.json`):

| point | n | first slices | last slices | full `R_J` | weighted mean slice `R_J` | parent−mean |
|---|---:|---|---|---:|---:|---:|
| p1 n1 |1|trivial P0 |—|.20499990|0 (slices P0 R_J=0)|+.20499990|
| p2 n2 |2|**7/7 nonface**, support2–4|**7/7 nonface**|.23469653|.120482|+.11421451|
| p1² n2 |2|5/5 face P1|5/5 face|.40999981|.20499990|+.20499990|
| p1³ n3 |3|5/5 face P2|5/5 face|.61499971|.40999981|+.20499990|
| p1⊗p2 n3 |3|5/5 face P2 (R_J=.234697)|**7/7 nonface**|.43969643|.234697 first; .325482 last|+.205000 / +.114215|
| H n3 |3|**7/7 nonface**|**7/7 nonface**|**.08125121**|**0**|**+.08125121**|
| uniform n3 |3|7/7 face uniform n2|7/7 face|2.11079823|1.40719882|+.70359941|
| S62 n3 .6 |3|**7/7 nonface**|**7/7 nonface**|.21074461|.134870|+.07587418|
| S65 n3 .6 |3|**7/7 nonface**|**7/7 nonface**|.23244166|.146831|+.08561139|
| p* n3 .6 |3|**7/7 nonface**|**7/7 nonface**|.25273391|.167577|+.08515684|

**H exact slices:** H support is the 49-point hyperplane `x0+2x1+3x2=0`; fixing any one coordinate leaves a uniform distribution on an affine line of 7 points in F7². Density 1/49, mass `1/7` each. These line uniforms are **crystals**: no two distinct line points differ by ±1 in both coordinates, so `q` is diagonal, all sequential `C_i=1`, `E[a]=0`, and **`R_J=R2=R_phi=0`**. Their energy is `1/7=.142857`, strictly above `θ^{-2}=.090852`; face residual `.05201`. Both first and last slices are such nonface crystal lines.

**p2 slices:** all 7 first (and same last) slices nonface; supports 2–4 with energies `.448–.680` vs face `θ^{-1}=.301417`; slice `R_J` values by a: `[.185725,0,.041478,.041478,0,.185725,.399924]`; two positive-mass slices (a=1,4, mass .122 each) have `R_J=R2=0` crystals. Thus even n2 slices are not face points and can have zero gap.

**S62/S65/p***: all first and last slices nonface; max face residual `.206/.183/.237`; weighted slice `R_J` below parent by `.0759–.0856`; slice support sizes varied. **Non-product n6:** H×H first slices are `line ⊗ H` on n5 (mass1/7), nonface, with `R_J=R2=.08125121` (line R_J0 + H R_J by tensor additivity), `R_phi=.15249066`; `H^{⊗m}` first slice `line⊗H^{⊗(m−1)}` has `R_J=(m−1)·.08125121`, nonface. H×H parent `R_J=.16250242`, slice mean `.08125121`, mixing gap `.08125121`.

**Conclusion:** "slices of global minimizers are face points" is false for p2, H, S62, S65, p*, H×H, and last slices of p1⊗p2.

---

## 2. Slicing identities vs empirical mixing

The entropy chain is exact:
`H(Y|X)=H(Y1|X)+E_{X,Y1}[H(Y_{>1}|X,Y1)]`.
But the conditional suffix law given `X=x,Y1=y` is
`Pr(Y_{>1}=z|X=x,Y1=y) ∝ p_{y,z} W_{n−1}(x_{>1},z)` (row-weighted **Y-slice** `p_{y,·}`), not the normalized X-slice `p^{(x1)}` of the first coordinate. First-level `q1` also mixes slices through `p_{y,z}`. Therefore there is **no exact decomposition** `R_J(p)=Σ_a w_a R_J(p_a)+first-level term`; the empirical differences in the table are mixing terms, not a proven identity.

Empirical decomposition `full R_J − Σ_a w_a R_J(p_a)`:
- H n3: `+.08125121` (all slice R_J0; all parent gap is mixing/first-level);
- p2: `+.11421451`; S62 `+.07587418`; S65 `+.08561139`; p* `+.08515684`; uniform n3 `+.70359941`; p1^k `+.205`; p1⊗p2 first `+.205`.
- For `R2`, weighted slice means similarly below parent (H `0→.081251`; p2 `.134231→.311469`; S62 `.178007→.287901`); for `R_phi` H slice `0`, full `.15249066` (additivity line⊗H gives slice `.15249066` at H×H).
- **B₁ fails the analogous mixing inequality at H:** full `B₁=−.037884` (linear bound negative) while every slice has `B1=R_J=0`; mixing term `B1(parent)−ΣwB1(slice)=−.037884<0`. The quadratic `B₂` has mixing term `+.047051` at H; hence induction must use the nonlinear `B₂/R_J`, never the linear `B₁`.

No proof that `R_J(p)≥Σw_a R_J(p_a)` generally; it holds at tested points, but even if proved it does not yield induction because slice values can be zero and `H×H` slice per-n is small.

---

## 3. Why the naive induction/amortized potential fails; exact obstruction

1. **Slice nonface & zero-gap:** X-slices leave the face (`residual .05–.42`), have higher energy than face points, can be crystals with `R_J=R2=R_phi=0` (H lines; p2 slices a=1,4), yet parent `R_J>0`. Induction `R_J(p)≥min_a R_J(p_a)+δ` or sum of slice gaps cannot prove positivity; the entire H gap (`.08125`) and H×H gap arise from mixing, not from slice gaps.
2. **No additive slice identity:** conditional suffix laws are Y-row-weighted, not X-slices; first-level term and conditional entropy cannot be replaced by weighted slice functionals. A valid induction needs a new **mixing/conditional entropy inequality** on the joint family, not just on `P_{n−1}` slices.
3. **Per-coordinate budget fails at tight structures:** H slice `R_J=0`; H×H slice `R_J=.081251` (n5) vs per-n budget `5·.02708=.1354`; `H^{⊗m}` slice `(m−1)·.081251` (n=3m−2) has deficit vs `c_H(3m−2)` equal `2c_H=.05417` for all m. A uniform induction must include a bounded **block/amortized correction** (e.g. mixing term `.081251` per H block) and handle arbitrary n not multiple3; no such potential derived.
4. **KKT/energy slack insufficient:** nonface slices have positive energy excess (H line `1/7−θ^{-2}=.0520`; p2 slices excess `.147–.379`), and KKT `Wp≥m1` is about global p, not normalized slices; how to convert slice energy excess/KKT slack into a lower bound on the parent mixing gap is missing. Ordinary Hessian/tangent at H unavailable (boundary deterministic rows).
5. **Tensor additivity not an induction:** it gives `R_J` additivity on products (verified: p1^k, p1⊗p2, H×H, uniform), but H/H×H slices are nonface and non-product minimizers S62/S65/p*/p_outer all have nonface slices; product induction covers only tensor subsets.

**Exact missing theorem/potential:** a global **amortized mixing inequality** of the form
`R_J(p) ≥ Σ_a w_a R_J^{mod}(p_a) + M(p) + c n`
or a conditional/Y-prefix potential `Φ` such that along the entropy chain the expected drift (including first-level `q1` and Y-row-weighted suffix terms) is `≥c` per coordinate, with `R_J^{mod}` defined on nonface slices (or an energy/KKT slack term controlling them). No such inequality or potential was proved; no counterexample to the true R_J/R2/Rphi bounds was found.

No invalid support-`E L` route is used; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase25/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_slice_analysis.py` → `outputs/01_slices.json`, `outputs/01_run.log` | first/last slices for p1,p2,p1²,p1³,p1⊗p2,H,uniform,S62,S65,p*; support, mass, face residual, energy, slice R_J/R2/B1/B2; H×H analytic note in README |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase-0 w1 `n2_minimizers.json`, phase-23/24 outputs, exact c1 checker. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Slice-face claim FALSE: H all line-uniform crystals (R_J=R2=Rphi=0, energy1/7>θ^-2, residual .052); p2 7/7 nonface; S62/S65/p* all nonface; H×H slices line⊗H nonface R_J=.081251; products/uniform first slices face | numeric exact | `01_slices.json`; §1 |
| H×H/H^m slice R_J: H×H line⊗H R_J=.081251(n5); H^m (m−1)*.081251; parent m*.081251; slice per-n deficit; tensor additivity | analytic/numeric | §1 |
| Weighted slice mixing: R_J full−weighted slice positive tested (H .081251, p2 .114215, S62 .075874, S65 .085611, p* .085157, uniform .703599); B1 mixing negative at H (−.037884), B2 mixing +.047051; no exact X-slice identity; Y-row-weighted suffix | numeric/analytic obstruction | §2 |
| KKT/energy slack of nonface slices; no amortized mixing/conditional potential or induction theorem; H boundary; tensor covers products only | obstruction | §3 |
| All-n proof R_J/R2/Rphi≥c n via slicing/KKT/potential; counterexample | **OPEN**, no counterexample | §3 |
| Any Θ(C7) corridor movement | none | — |
