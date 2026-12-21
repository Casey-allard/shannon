# c7-e-w4 — Phase 18: direct search for R_J≤0 / R_full≤0, n=4/6 products and mixtures

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 18; same roster) |
| Target | evaluate/search `R_J=Σ−ln(E C_i)−target` and `R_full=−ln C_full−target` with `C_full=Σ_x p_x C_x=m^{-2}Σp_xp_y²W²`; products/additivity; n2/n3 face LP and mixtures; n4/n6 products and non-product mixtures; seek below H/H×H or ≤0 |
| Status | **No negative or below-H value found.** Minimum both R_J and R_full remains **+.081251211 at H n3 u1**; H×H `.16250242`=2×. New n2/n3 LP vertices/mixtures and n4/n6 mixtures all above; no R_J≤0 or R_full≤0. EOH out of scope; corridor unchanged. |

## 1. Definitions / known values

`target=nΛln(1/s)=E_q[a]ln(1/s)`; `R_J=Σ_i−ln(E C_i)−target≤R2`;
`C_full=Σ_x p_x C_x`, `C_x=Σ_yK_x(y)²`, `C_full=m^{-2}Σp_xp_y²W_xy²`;
`R_full=−ln C_full−target` is a valid lower bound on `H−L` (full-row
conditional Rényi-2 + Jensen), not ordered with R2 in general. Both are
tensor-additive (`C_full` multiplicative, `E C_i` sequence concatenates):
H×H=2H, p2²=2 p2, p1⊗p2=p1+p2, etc. Known values verified in Phase 16/17:
R_J: p1 .20499990, p2 .23469653, p1⊗p2 .43969643, H .08125121, Hdef s=.6
.16662106, uniform n1/2/3 .70359941/1.40719882/2.11079823, S62 .21074461,
S65-orig .23244166, p* .25273391, S20 .19338871, S65-search .22620079,
BranchA .20850467, H×H .16250242.
R_full: p1 .20499990, p2 .26091468, p1⊗p2 .46591458, p2² .52182935,
H .08125121, Hdef .16662106, uniform same as R_J, S62 .24157123,
S65 .25948500, p* .23834819, S20 .21028498, H×H .16250242. All positive;
minimum both at H `.081251211`.

## 2. New searches (`scripts/01_search_rj_rfull.py`, `outputs/search_rj_rfull.json`)

All evaluations use the exact sequential conditional chain for R_J (per-level
`E C_i`) and the tensor-operator formula for R_full
(`C_full=p·W_{s²}^{⊗n}(p²)/m²`, `W_{s²}=I+s²A`), which was cross-checked
against the direct pair sum on known points (e.g. p2 candidate
`.6129735246`, H `.5878471828`).

* **n=2 u1 face:** 60 distinct random-objective LP vertices; min R_J
  **.29334439** at `n2 LPvertex43` (R_full .26174244); 80 random convex
  mixtures min R_J .60897384. No point below H `.08125121`; no negative.
  (Consistent with known n2 candidates p2 .234697, p1² .4099998.)
* **n=3 u1 face:** 25 random LP vertices min R_J **.48759280** (R_full
  .45416616); random LP vertices are higher-entropy than H. Mixtures
  `(1−t)H+t q` for q=uniform, p1³, p1⊗p2 at t=0,.01,.05,.1,.25,.5,.75,1:
  minimum at t=0 (H). At t=.01, R_J=.100447 (p1⊗p2), .101608 (p1³),
  .103200 (uniform) and R_full=.093247,.093253,.093238 — all above H
  .081251; at t=.05 R_J .174867/.180545/.191763 and R_full .143811/.143977/
  .143714; monotone increasing beyond H. No below-H or negative.
* **n=4 products:** p2² R_J=.46939306, R_full=.52182935 (2×p2 R_full
  .26091468); p1⁴ R_J=R_full=.81999961; p1²⊗p2 R_J=.64469634, R_full=.67091448; p1⁵ R_J=R_full=1.02499952; S20² R_J=.38677742, R_full=.42056996. All above H/H×H.
* **n=6 non-product R_full mixtures around H×H:** via tensor operator,
  H×H base R_full=.1625024227. Mixing with shifted hyperplane coset Hc
  (`x0+2x1+3x2=1`): t=.001 .16388806, .01 .17651492, .05 .23591517,
  .25 .58611732, .5 .86521858, 1.0 .16250242 (coset equivalent, returns
  base); mixing with uniform: t=.001 .16322234, .01 .16989428, .05 .20383045,
  .25 .48912604, .5 1.19252129, 1.0 4.22159648. All ≥ H×H; no below.
  (R_J not computed for these dense n6 mixtures; R_full-only via fast tensor
  operator; Phase-17 Pod S Rphi/R2 n6 search found no lower point.)
* **s=.6 candidates** carried values all positive: S62 R_J .21074461,
  R_full .24157123; S65-orig .23244166/.25948500; p* .25273391/.23834819;
  S20 .19338871/.21028498; Hdef .16662106/.16662106; no negative/below H.
* **Tensor additivity:** R_J/R_full additive under products:
  H×H=.16250242=2×.08125121; p2²=.52182935=2×.26091468; p1⊗p2
  R_full=.46591458=.20499990+.26091468; p1² R_J=.40999981=2×.20499990;
  p1⁵ R_J=5×.20499990=1.02499952. Verified.

**Minimum R_J and R_full across all new rows remains H n3 u1 `.081251211`**
(equivalently H×H per-block `.081251211`); no row has R_J≤0 or R_full≤0; no
new non-product candidate lies below the H/H×H product line.

## 3. Missing proof / status

No uniform proof of `R_J≥c n` or `R_full≥c n` was obtained. No negative
counterexample; H appears to be the minimum among tested face/global points
(and H^⊗m scales linearly), but H is a boundary point with deterministic
trailing C_i, so no local Hessian argument; non-product n6 optimization is
incomplete (R_full searched, R_J not dense-evaluated). No unconditional Θ
claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_search_rj_rfull.py` → `outputs/search_rj_rfull.json`, `.log`
Read-only inputs: phase-6 u1 product arrays, phase-16/17 tables/results, prior
briefs/syntheses. Only this member dir written; no pycache; no git.
