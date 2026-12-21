# c7-e-w3 — Phase 18: `R_J` / `R_full` investigation, correction of `R_full` status, and face-mixture tests

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-123`) |
| Phase-18 target | analytic/search of `R_J=Σ−ln(E C_i)−target` and `R_full=−ln E_q[C_full]−target` on u1 face; H/H^⊗m minimizer; tensorization n3→n6; correct `R_full` status |
| Status | `partial` — **both bounds are valid lower bounds on `H−L`**: `R_J≤H−L` (per-level Rényi-2 + Jensen) and **`R_full≤H−L`** (full-row conditional Rényi-2 + Jensen; status corrected). `R_full` and `R₂` are **not ordered in general**; my phase-17 explicit `q1=(.9,.05,.05), c2=(.9,.5,.5)` "counterexample to R_full≤R2" was a **sign error** and is retracted (it has `R₂=.3687>R_full=.3127`, so `R_full≤R₂` holds there). All tested q candidates have `R_full≤R₂`. H is minimum of both `R_J` and `R_full` among known face points (`+.08125121`), H×H doubles (`.16250242`), tensor additivity verified. Mixture rays from H to uniform/p1³/p1⊗p2 increase both quantities at small t; H is a boundary local minimum along tested rays. No uniform proof, no counterexample; H global minimizer of `R_J`/`R_full` on the full face remains open. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 1. Valid status of `R_full` (correction)

Let `C_x=Σ_yK_x(y)²` and `C_full=E_q[C_full(X)]=Σ_x p_x C_x=m^{-2}Σ_{x,y}p_xp_y²W_xy²`. Then
```
H(Y|X)=Σ_x p_x H(K_x) ≥ Σ_x p_x (−ln C_x) ≥ −ln(Σ_x p_x C_x) = −ln C_full
```
(the first is conditional Rényi-2, `H(K_x)≥H₂(K_x)=−ln C_x`; the second is Jensen for convex `−ln`). Hence
`R_full:=−ln C_full−target ≤ H(Y|X)−target = H(p)−L_n`.
So **`R_full` is a valid lower bound on `H−L`**, independent of any relation to `R₂`.

`R_full` vs `R₂` (`=E_q[−ln Z]−target`, `Z=∏C_i`): no fixed order. Our phase-17 explicit joint `q1=(.9,.05,.05)`, `c2=(.9,.5,.5)` gave `C1=.815`, `E ln Z=−.368706`, `ln C(P)=−.312658`; since `E[−ln Z]=.368706 > .312658=−ln C(P)`, it satisfies `R_full=+.312658 ≤ R₂=.368706`, **not** a counterexample. Its earlier labeling was a sign error and is retracted. Arbitrary-joint examples where `E ln Z>ln C(P)` do exist (random joint P search in phase 17 found such profiles; in that case `R_full>R₂` possible), consistent with “not ordered in general”. For all tested structured `q(x,y)=p_xK_x(y)` candidates, `R_full≤R₂` holds (gaps `.046–.177` or 0), but that is an empirical regularity, not proved.

`R_J=Σ_i−ln(E C_i)−target≤R₂≤H−L` is valid by levelwise Jensen; `R_rep=−ln E_q[∏C_i]−target≤R₂≤H−L` valid; `R_full` is not comparable with `R_rep` either (p2 `R_full=.260915>R_rep=.253558`; p* `R_full=.238348>R_rep=.228225`; H/uniform equal).

---

## 2. Known values (verified; phase 17 + 18 script)

`R_J`: H n3 **`.08125121`** (min), c_J `.02708374`; H .6 `.16662106`; H×H `.16250242`; p1 .20499990; p2 .23469653; p1² .40999981; p1³ .61499971; p1⊗p2 .43969643; uniform n1/n2/n3 .70359941/1.40719882/2.11079823; S62 .21074461; S65 .23244166; p* .25273391; S20 .19338871; BranchA .20850467; p2²/R_full .52182935 (R_J p2² by additivity 2*.23469653=.46939306).

`R_full`: H n3 **`.08125121`** (min), c_full `.02708374`; H .6 `.16662106`; H×H `.16250242`; p1 .20499990; p2 .26091468; p1² .40999981; p1³ .61499971; p1⊗p2 .46591458; uniform n .70359941n; S62 .24157123; S65 .25948500; p* .23834819; S20 .21028498; p2² .52182935.

All tested values positive; minima of both at H n3 `.08125121` (`n=3`), H×H `.16250242` (`n=6`, per-coordinate `.02708374` unchanged). No negative `R_J`/`R_full` found.

---

## 3. Face-mixture rays from H (`01_face_mixture_RJ_Rfull.py` → `outputs/01_face_mixture_RJ_Rfull.json`)

At u1, convex combinations of face points lie in the face (affine `P_n`). Evaluate `(1−t)H+tV` for `V∈{uniform, p1³, p1⊗p2}` at t=0,.001,.01,.05,.1,.25,.5,1:

- H: `R_J=R_full=.08125121`.
- H→uniform n3: t=.001 `(.083443,.082439)`; t=.01 `(.103200,.093238)`; t=.05 `(.191763,.143714)`; t=.1 `(.304255,.212640)`; t=.25 `(.653643,.460610)`; t=.5 `(1.262184,1.021583)`; t=1 `(2.110798,2.110798)`.
- H→p1³: t=.001 `(.083299,.082439)`; t=.01 `(.101608,.093253)`; t=.1 `(.273893,.213107)`; t=.5 `(.768293,.809417)`; t=1 `(.61499971,.61499971)`.
- H→p1⊗p2: t=.001 `(.083182,.082439)`; t=.01 `(.100447,.093247)`; t=.1 `(.262730,.212292)`; t=.5 `(.705385,.748202)`; t=1 `(.43969643,.46591458)`.

Both `R_J` and `R_full` increase from H at small t along every tested ray (initial slopes R_J≈2.19, R_full≈1.19 from t=.001); H is a **local minimum** along tested convex rays. R_full is nonmonotone along H→p1³ (rises to .809 at t=.5 then falls to .615) but stays >H; R_J similarly rises then falls for p1³. No point below `.08125121` and no nonpositive value found. H lies on the boundary with deterministic levels C=[.5878,1,1]; ordinary Hessian cannot be formed (phase 17). Global minimizer status of H over the full face is open.

Tensor checks from values: p1³ `R_J=3·R_J(p1)` residual `1.2e−15`; R_full residual `8.9e−16`; p1⊗p2 `R_J=.20500+.234696=.439696` residual `5e−16`; R_full residual `−5.6e−17`; uniform n3 `=3·.703599` residual `1.5e−14`. H×H expected `2·.08125121=.16250242`.

---

## 4. Tensorization n3→n6 and H×H status

For a product `p⊗r`, `q_{p⊗r}=q_p⊗q_r`; sequential `C_i` sequences concatenate; `E C_i` block quantities; hence `R_J(p⊗r)=R_J(p)+R_J(r)`. Similarly `C_full(p⊗r)=C_full(p)·C_full(r)` (K product) so expectation multiplies and `R_full` is additive. Therefore:
- H×H has `R_J=R_full=2·.08125121=.16250242`, per-coordinate `.02708374`.
- If H is a minimizer of `R_J` or `R_full` on `P_3`, then H×H minimizes among **tensor-product** points in `P_6`; any `p⊗r` with `p,r∈P_3` has additive value.
- This does **not** prove H×H minimizes over all `P_6`: non-product points are not covered by tensor additivity. Phase-17 Pod S searched n6 non-product hyperplane/mixtures and found none below H×H (mixture slope positive; hyperplane point much larger). Complete P6 optimization remains open. No reduction `P6→P3` is known.

---

## 5. Analytic proof attempt and exact obstruction

- **No per-coordinate proof:** at H n3 u1 sequential level margins `δ_i=−ln(E C_i)−p_i ln1/s` are `(+.381276,−.150012,−.150012)` (i=1,2 deterministic `C_i=1`, `E C_i=1`, yet `p_i=.254749`). S62/S65 level3 also negative. `R_full` has no per-level decomposition at all; it is a single full-row bound. So both require global/cross-coordinate control.
- **Conditional collision bounds:** `q_i` support ≤3; `C_i∈[1/3,1]`, `C_i=1` attained at H i=1,2. For fixed prefix adjacent mass `p`, `(1−p)²+p²/2≤C_i≤(1−p)²+p²≤1`. Only upper bounds on `−ln E C_i` follow; no lower from `p_i` alone. `R_J` uses mean collisions; Jensen gap `R₂−R_J` is large at p2 `.07677`, S62 `.07716`, S65 `.08320`, p* `.09107`, zero at H/uniform; H is the worst point for both R_J and R_full and has C deterministic.
- **H minimizer test:** H is the boundary point C=[.5878,1,1]; mixture rays from H increase both R_J and R_full; no local descent direction found among tested convex rays. But no analytic Hessian/directional convexity (boundary/kink) and no proof for all non-product directions.
- **R_full vs R2:** not ordered; all structured q tested have `R_full≤R₂` (gap positive or 0), but arbitrary joint distributions can have opposite ordering. Valid lower bound on `H−L` is unconditional.
- **No KKT/q_x/PZ link:** KKT `Wp≥m1`/coverage gives no bound on `C_full` or `∏E C_i`; PZ controls `q_x`, not row collisions. No uniform lower bound on `Λ` is known. Hence no uniform proof of `R_J≥c n` or `R_full≥c n`; no counterexample.

**Best possible constants if proved:** H/H×H give `c≤.02708374` for both `R_J` and `R_full`. Any positive `c` would give `H−L≥c n`, `TRMI(c/lnθ)>0`, conditional `Θ<θ` by Phase 7.

**Exact missing lemma:** prove for all u1-face points (or all window global minimizers) `R_J≥c n` or `R_full≥c n`; equivalently a global lower bound on `∏_i E C_i` or an upper bound on `E_q[C_full]=E_xΣ_yK_x(y)²`; or show H/H×H is a global minimizer of these functionals on the face (including non-product n6 directions).

---

## 6. Artifacts

Under `runs/phase18/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_face_mixture_RJ_Rfull.py` → `outputs/01_face_mixture_RJ_Rfull.json`, `outputs/01_run.log` | exact evaluator for R_J/R_full on u1 face; values at H, uniform, p1³, p1⊗p2; mixture rays from H; tensor additivity residuals |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter used; read-only prior phase inputs (phase-0 w1 n2_minimizers; phase-17 outputs). No pycache, no network, no writes outside this dir. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 7. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| `R_full=−ln E_q[C_full]−target≤H−L` valid via full-row conditional Rényi-2 + Jensen; `R_J≤R₂≤H−L` valid | proof | §1 |
| Phase-17 explicit q1 "counterexample to R_full≤R2" retracted (sign error); `R_full` vs `R₂` not ordered in general; all tested structured q have `R_full≤R₂` (empirical) | correction | §1 |
| All tested R_J/R_full positive; minima H n3 `.08125121` for both, c=.02708374; H×H `.16250242`; tensor additivity verified to ≤1.5e−14 | numeric exact-data | §2–4; `01_face_mixture_RJ_Rfull.json` |
| Mixture rays from H to uniform/p1³/p1⊗p2 increase R_J and R_full at small t; H boundary local min along tested rays; no nonpositive or below-H candidate found | numeric | §3 |
| Tensorization n3→n6 for products; H×H minimizes product subset if H minimizes P3; non-product P6 not covered, phase17 no lower found | proof fragment/open | §4 |
| Analytic per-coordinate proof impossible (δ negative at H/S62/S65; C_i=1 deterministic); no KKT/PZ link | obstruction | §5 |
| Uniform proof R_J≥c n or R_full≥c n; H global minimizer over full face | **OPEN** | §5; blocker |
| Any Θ(C7) corridor movement | none | — |
