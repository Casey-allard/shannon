# c7-e-w1 — Phase 18: fast evaluators and direct optimization of `R_J`, `R_full`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 18 (`task-123`) |
| Target | Fast exact evaluators for `R_J=Σ−ln(E C_i)−target` and `R_full=−ln C_full−target`; SLSQP/multistart/random search on `P1`, `P2`, sample `P3`; seek `≤0` or below-H `.08125121` |
| Status | **No negative and no point below H `.08125121` found.** n1 optimization confirms p1 `.20499990`; n2 optimization confirms p2 minimum known `R_J=.23469653`, `R_full=.26091468`; n3 sampling around H/LP-free directions keeps H `.08125121`. No uniform proof; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior reports: [README_phase17.md](README_phase17.md),
[README_phase16.md](README_phase16.md), [README_phase14.md](README_phase14.md).
`C_i` sequential conditional collisions; `target=nΛln(1/s)`;
`R_J=Σ_i−ln(E C_i)−target` (valid); `C_full=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²`;
`R_full=−ln C_full−target` (valid lower bound on `H−L` per Phase-17 synthesis;
not ordered against R2 in general, though all tested points have `R_full≤R2`).
`R_rep,R2,Rphi,R_J,R_full` are all tensor-additive and positive on known points.

---

## 0. Outcome in one screen

1. **Fast vectorized exact evaluator implemented (`scripts/fast_rj.py`).**
   From `K=(p[None,:]*W)/m` reshaped `(N,7,...,7)`, each level's conditional
   counts are suffix sums; `E C_i=Σ_x p_x Σ_prefix (Σ_z counts²)/den`.
   `C_full=Σ_x p_x Σ_yK_xy²`; `target=(Σ p_xΣ_yK_xy a)ln(1/s)`.
   Validated against Phase-17 exact sequential values at p1,p2,H u1,H s=.6,
   uniform n1–3,p1²,p1³,p1⊗p2,p2² to `≤1e-13`.
2. **n=1 face `P1` (dim2):** SLSQP multistart (12 starts, both objectives)
   converges to the vertex p1 with
   **`R_J=R_full=.2049999034`**; no lower point, no negative. Uniform gives
   `.70359941`. This is the exact n1 minimum among tested basin; p1 is a face
   vertex; `R_J=R_rep=R2` for n1 (C_1 deterministic given x? equality observed).
3. **n=2 face `P2` (dim24):** SLSQP multistart (13 starts) plus known
   vertices p2,p1²,uniform:
   - **`R_J` minimum found `.2346965315` at p2** (p1² `.4099998068`;
     uniform `.48956884`; random feasible starts remained ≥.34).
   - **`R_full` minimum found `.2609146756` at p2** (p1² `.40999981`;
     uniform `.30925099` from SLSQP; random starts ≥.35). Note `R_full` can
     exceed `R_J` at p2 (`.260915>.234697`), and p2 is below the uniform
     starting point.
   - No negative; no point below p2 for either objective found. Several SLSQP
     runs at boundary vertices did not improve; minima at boundary vertices
     with zero components, consistent with non-smooth boundary.
4. **n=3 face `P3` (dim218):** known points: H u1 `R_J=R_full=.08125121`
   (minimum), p1³ `.61499971`/`.61499971`, p1⊗p2 `.43969643`/`.46591458`,
   uniform `2.11079823`. Sampling: 500 random convex mixtures of
   {H,p1³,p1⊗p2,uniform}; 101-point lines H→each; 100 random kernel directions
   from H at fractions .01,.1,.5,.9 of the nonnegativity limit. **Minimum remains
   H `.08125121`; no point below H and no negative found.** No full
   218-dimensional SLSQP global run; this is multistart/sampling evidence, not
   a proof.
5. **All known s=.6/window candidates and products remain positive** (Phase-17
   values): S62 `R_J=.21074461,R_full=.24157123`; S65
   `.23244166/.25948500`; p* `.25273391/.23834819`; n2 S20
   `.19338871/.21028498`; H s=.6 `.16662106/.16662106`; H×H n6
   `.16250242/.16250242`; p1⁵ `1.02499952/1.02499952`; p2³
   `.70408959/.78274403`; p1²⊗p2² `.87939287`; all positive linear. No
   non-product n6 mixture was newly found below H×H.
6. **No uniform proof and no counterexample.** H remains the minimum for both
   bounds (`.08125121`); products give exact multiples. `R_full` is a valid
   lower bound on `H−L` but not ordered with `R_J`/R2; search stayed positive.

---

## 1. Fast evaluator formulas and validation

For `K_x(y)=p_yW_xy/m`, reshape `K` to `(N,7,...,7)` with axes `(x,y_0,...,y_{n-1})`.
For level `i`, sum over suffix axes `y_{i+1},...,y_{n-1}`:
```
num_i(x,y_<i,z)=Σ_{y_{>i}} K_x(y_<i,z,y_{>i}),
den_i(x,y_<i)=Σ_z num_i(...),
E C_i=Σ_x p_x Σ_{y_<i} Σ_z num_i²/den_i.
```
Then `R_J=Σ_i−ln(E C_i)−target`.
`C_full=Σ_x p_x Σ_y K_x(y)²`; `R_full=−ln C_full−target`;
`E[a]=Σ_{x,y}p_xK_x(y)a(x,y)`, `target=E[a]ln(1/s)`.
Validation (`scripts/verify_fast.py`, `outputs/optimize_rj.json`) e.g.:
p1 `R_J=R_full=.2049999034`, p2 `.2346965315/.2609146756`,
H u1 `.0812512111/.0812512111`, H s=.6 `.1666210574`,
uniform n3 `2.1107982324`, p1⊗p2 `.4396964349/.4659145790`,
p2² `.4693930629/.5218293512`; all match Phase-17 sequential output to
`≤1e-13`.

---

## 2. Optimization results

Artifact: `outputs/optimize_rj.json`, script `scripts/optimize_rj.py`.

### n=1 `P1` (affine dim2; 12 starts)
- Parameterization `p=p0+B y`, `p0=uniform`, `B` orthonormal basis of
  `ker R1⊥1`; constraints `p≥0`.
- SLSQP (250 iter, ftol 1e-11) from uniform,p1 vertex,10 random feasible:
  both RJ and Rfull converge to **p1 vertex** value
  `.2049999033999`; all starts equal or higher. No lower/negative.

### n=2 `P2` (dim24; 13 starts)
- `p0=uniform`, `B` basis kerR2; starts uniform,p2,p1²,10 random feasible.
- **RJ best `.23469653146` at p2** (start p2; no SLSQP improvement).
  Other starts: uniform `.48956884`, p1² `.40999981`, random feasible best
  `.34466124`; all ≥ p2.
- **Rfull best `.26091467561` at p2** (p2 start; no SLSQP improvement).
  uniform `.30925099`, p1² `.40999981`, random feasible best `.35270468`;
  all ≥ p2.
- SLSQP reported boundary nonsmoothness (`success=False` from many starts);
  initial values included in best comparison. No point ≤0 or below p2.

### n=3 `P3` (dim218; sampling)
- Known: H `.0812512111/.0812512111`; p1³ `.61499971/.61499971`;
  p1⊗p2 `.4396964349/.4659145790`; uniform `2.1107982324`.
- 500 Dirichlet(.5) convex mixtures of {H,p1³,p1⊗p2,uniform}; 101-point
  lines H→each; 100 random kernel directions `p=H+ε B y` at fractions
  .01,.1,.5,.9 of the nonnegativity boundary. Minimum for both objectives
  remains H `.0812512111` (line t=0; no direction lowers). No negative.
- No full-dim SLSQP was attempted; this is direct sampling evidence around the
  known minimum, not an exhaustive proof.

### Known candidates / products / s=.6
Values from Phase 17 (`outputs/rj_bound.json`, `outputs/rfull_bound.json`):
R_J min `.08125121` H u1; R_full min `.08125121` H u1; H×H `.16250242`;
R_J p2³ `.70408959`, R_full p2³ `.78274403`; s=.6 S62/S65/p*/S20 all
positive. H×H is the best known n6 product; no non-product n6 candidate was
newly found below it.

---

## 3. Status / missing lemma

- **No counterexample:** no `R_J≤0` or `R_full≤0`, no point below H
  `.08125121` found on P1/P2 optimization or P3 sampling.
- **R_full status:** valid lower bound on `H−L` (Phase-17 synthesis); not
  ordered against R2/R_J in general, though all tested points have
  `R_full≤R2`; p2 shows `R_full=.26091468 > R_J=.23469653`.
- **Missing proof:** uniform `R_J≥c n>0` or `R_full≥c n>0` for all window
  global minimizers. H/H^m attain minimum known value; H has deterministic
  later coordinates and non-smooth boundary, ordinary Hessian/convexity not
  usable. If either uniform bound proved, `H−L≥c n`, TRMI(`c/lnθ`), conditional
  `Theta<θ` via Phase-7. No unconditional Theta claim; EOH out of scope.

---

## 4. Reproduction

From `runs/phase18/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-18 scripts:
- `fast_rj.py` (vectorized exact R_J/R_full)
- `verify_fast.py` (validation vs Phase-17)
- `optimize_rj.py` -> `outputs/optimize_rj.json`
Copied Phase-0..17 scripts/outputs remain; no pycache/network/installs/git;
writes only this member directory.

---

## 5. Handoff to lead

- Fast exact evaluator validated to ≤1e-13 against all known values.
- n1 SLSQP: p1 `.2049999034` min for RJ/Rfull; no lower.
- n2 SLSQP multistart: RJ min p2 `.2346965315`; Rfull min p2 `.2609146756`;
  no below/negative.
- n3 sampling (500 mixtures, lines, 100 kernel directions from H): H
  `.0812512111` remains min; no below/negative.
- All s=.6/products known positive; H×H `.16250242`; no negative.
- Missing uniform proof of RJ/Rfull positivity; R_full valid lower bound on
  H−L; no unconditional Theta claim.
