# c7-e-w3 — Phase 19: three-step Bellman multipliers, `A` (`C_j`) vs `B` (`q_j(Y_j)`), and `V=1` failure at intermediate prefixes

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-126`) |
| Phase-19 target | formalize `T_3 V(u)=E[∏_{j=1}^3 C_{i+j}V(π_{i+3})|u]`; test `V=1`, `Csuf`, `V=remaining product`; target `ρ³=e^{−3Λln1/s−3c}`; distinguish `C_j` (R_rep/E[Z]) vs path-probability `q_j(Y_j)` (C_full/R_full); cycles/paths; obstruction |
| Status | `partial` — formalization and exact multiplier checks done. **`V=1` root works at all n=3 candidates (A and B ratios ≤1; H saturates =1) and at all prefixes of H/H×H, but fails at intermediate prefixes of `p1^4`/`p1^6`**: with future `x_i=5` (positive probability `θ^{-3}=.0273843` for a triple), `C=1` each and `M_A=M_B=1>ρ³=.609673` (ratio `1.64022`). Thus no uniform pointwise `V=1` contraction; an adaptive potential is required. Canonical potentials `W_A=remaining product` and `W_B=Csuf=remaining path-collision` satisfy `T_A W_A=W_A`, `T_B W_B=W_B` (eigenvalue1) and after scaling by `ρ^{remaining}` satisfy contraction **with equality**; root values are exactly `E[Z]` and `C_full`. Hence a normalized Bellman super-solution with terminal≥1 and root≤1 is equivalent to the desired bound; Bellman LP/SOS is not an independent shortcut. No counterexample to `R_rep`/`R_full`; no proof; `R_full` remains a valid lower bound on `H−L`. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 1. Conventions: two distinct multipliers

Fix a candidate `p` at `s=u1` unless noted; `q_i(y_i|π)=Pr_q(Y_i=y_i|X=x,Y_{<i}=prefix)`, `C_i(π)=Σ_{y_i}q_i(y_i|π)²`. Prefix state `π` at length `i` includes `x` and `y_1..y_i`.

- **A-operator (lead's `C_j`):** `T_A V(π)=E_q[ C_{i+1} C_{i+2} C_{i+3} V(π_{i+3}) | π ]`. With `V=1`, `M_A(π)=E[∏_{j=1}^3 C_{i+j}|π]`. Iterating over disjoint 3-blocks gives `E_q[∏_{j=1}^n C_j]=E_q[Z]`; a bound `≤ρ^n` implies `R_rep=−ln E[Z]−nΛln(1/s) ≥ c n` (since `ρ³=exp(−3Λln1/s−3c)`). It does **not** directly bound full-row collision `C_full`.
- **B-operator (path probabilities):** `T_B V(π)=E_q[ q_{i+1}(Y_{i+1}|π) q_{i+2}(Y_{i+2}) q_{i+3}(Y_{i+3}) V(π_{i+3}) | π ]`. Because `∏_{j=1}^n q_j(Y_j|prefix)=K_x(Y)` pathwise, at root `E_q[∏_{j=1}^n q_j(Y_j)]=Σ_x p_x Σ_y K_x(y)²=C_full`. Hence iterating B with `ρ^n` gives `C_full≤ρ^n`, i.e. `R_full=−ln C_full−target ≥ c n`, the valid lower bound on `H−L`.
- Target block `ρ³=exp(−3Λln(1/s)−3c)`, `c=.02708373702955269` (H margin), or any `c>0`. At H n3 `ρ³=.587847182779=M_A(root)=M_B(root)` (saturates).
- For n=3 the only 3-step prefix is the root, so `M_A(root)=E[Z]` and `M_B(root)=C_full`; they differ at p2/p1⊗p2/S62/S65/p*/S20 (e.g. p2 `E[Z]=.6174995 > C_full=.6129735`), and coincide at H/uniform/p1^k/H×H.

---

## 2. Root multipliers and ratios (`01_bellman_multipliers.py` → `outputs/01_bellman_multipliers.json`)

At root (n=3 points; for n=1/n=2 the 3-step block target is not applicable and rows are diagnostics only):

| point | ρ³ | `M_A=E[Z]` | ratio A | `M_B=C_full` | ratio B |
|---|---:|---:|---:|---:|---:|
| H n3 u1 |.58784718|.58784718|**1.000000**|.58784718|**1.000000**|
| H n3 .6 |.58067581|.53316064|.918173|.53316064|.918173|
| p1³ n3 |.60967289|.35751384|.586403|.35751384|.586403|
| p1⊗p2 n3 |.63914076|.43826242|.685706|.43505016|.680680|
| uniform n3 |.36401493|.04782975|.131395|.04782975|.131395|
| S62 n3 .6 |.71243278|.61210316|.859173|.60690092|.851871|
| S65 n3 .6 |.70487220|.59451969|.843443|.58979954|.836747|
| p* n3 .6 |.75586580|.65255131|.863316|.64597892|.854621|

All root ratios ≤1; H saturates both A and B exactly. Check p2 n2 (2 coordinates; diagnostic ratio to 3-block target): A `.943605`, B `.936689`. Uniform n1 `.997195`; H×H n6 block root: `M_A(root block)=M_B(root block)=.58784718`, ratio `1.000000`; whole E[Z_H×H]/ρ³ is not the block root multiplier (it is `.345564/ .587847=.587847`, see JSON note).

---

## 3. `V=1` fails at intermediate prefixes: p1⁴ / p1⁶

For the product `p1^{⊗m}`, `q_i(Y_i|π)=K_{x_i}(Y_i)` depends only on `x_i`; the three-step A and B multipliers at a prefix with future `x_i` fixed both equal `C(x_{i+1})C(x_{i+2})C(x_{i+3})`, where `C(x)=Σ_yK_x(y)²`. Per-x values for p1 n=1:

`x=0: p=.241717, C=.68233279`; `x=1,2: p=.107574, C=.36466559`; `x=3: .241717,.68233279`; `x=5: p=.301417, C=1.0`; x=4,6 zero.

- `E C1=.70973728`, `Λ1=.23411284`, `ρ³(p1)=.60967326`; root `p1³ M=EC1³=.35751384`, ratio `.586403` (passes).
- At `p1^4`, prefix length `i=1`: for the positive-probability event `x_2=x_3=x_4=5` (probability `p1[5]^3=.02738429=θ^{-3}>0`), `C=1` at all three future coordinates, so
  **`M_A(π)=M_B(π)=1 > ρ³=.609673`, ratio `1.640223`**. The same happens at `p1^6` prefix `i=3` (future triple `x4=x5=x6=5`).
- Therefore **no pointwise Bellman contraction with `V≡1` holds for all prefixes/positive-probability states**, even though the root averaged products satisfy the target at p1³ (and R_rep/R_full are positive at p1^m). A state-dependent potential is necessary. This is a path/periodic-state obstruction: the repeat `x=5` has `C=1` every coordinate (geometric mean multiplier `1>ρ³`), but probability `p1[5]^m` decays; it is a valid path obstruction to the V=1 contraction, not a counterexample to R_rep/R_full.
- H/H×H are the opposite extremal case: H has C-sequence `[.58784718,1,1]`; H×H has `[.58784718,1,1,.58784718,1,1]`; every three consecutive coordinates have product `.58784718=ρ³`, so `V=1` satisfies the contraction with equality at **all** prefixes i=0,1,2,3.

---

## 4. Natural potentials and the Bellman LP circularity

- **`V=Csuf`:** define `Csuf(π)=Σ_{suffix}K(suffix|π)²=E_{Y_{>i}∼K(·|π)}[∏_{j>i}q_j(Y_j)]`. This is exactly the harmonic potential for B: `T_B Csuf(π)=E[∏_{j=i+1}^{i+3}q_j(Y_j) Csuf(π_{i+3})|π]=E[∏_{j>i}q_j|π]=Csuf(π)` (eigenvalue1). Scaling `V_ρ(π)=Csuf(π)/ρ^{n−i}` gives `T_B V_ρ=ρ³ V_ρ` **exactly** for every ρ. At root `Csuf(π_0|x)=C_x`; averaging gives `E Csuf(root)=C_full`. Thus `V=Csuf` is not an independent contraction (unscaled ρ=1), and normalized `V_ρ(root)≤1` is precisely `C_full≤ρ^n` (the R_full target).
- **`V=remaining product`:** `W_A(π)=E[∏_{j>i}C_j|π]` satisfies `T_A W_A=W_A`; scaled `W_A/ρ^{n−i}` is an exact solution with root `E[Z]/ρ^n`. Root≤1 is exactly `E[Z]≤ρ^n` (R_rep target).
- **General potential:** if nonnegative `V` satisfies `T_A V≤ρ³V` (or `T_B V≤ρ³V`) for all reachable prefixes and `V(terminal)≥1`, then iterating gives `E[Z]≤ρ^n V(root)` (or `C_full≤ρ^n V(root)`). To conclude target one needs `V(root)≤1`. Existence of such a normalized super-solution is **equivalent** to the desired bound; Bellman LP/SOS with arbitrary `V` cannot prove the bound without already encoding the root normalization/terminal inequality. The canonical equality solutions above show the constraint set is nonempty for every ρ, with root value determined by E[Z]/ρ^n or C_full/ρ^n.
- **H boundary:** H n3 is a boundary point with deterministic rows C2=C3=1 and V=1 equality; ordinary Hessian/convexity unusable. No small explicit polynomial V was found that gives a strict contraction with root≤1; the natural candidates either fail pointwise (V=1 at p1⁴/p1⁶) or are harmonic/scaled exact solutions whose root inequality is the theorem.

---

## 5. Distinction / correct status summary

- **A bounds R_rep, not C_full:** `E_q[∏C_j]=E[Z]`; C_full `=E_q[∏q_j(Y_j)]`. At H/uniform/p1^k they coincide (Z deterministic/constant); at p2/p1⊗p2/S62/S65/p*/S20 they differ (e.g. p2 `E Z=.6174995`, `C_full=.6129735`), so A-contraction with `E Z` cannot be quoted as a C_full/R_full proof. B-operator with path probabilities `q_j(Y_j)` is the correct operator for C_full.
- **R_full validity:** `H(Y|X)=E_x H(K_x) ≥ E_x[−ln C_x] ≥ −ln E_x C_x=−ln C_full`, hence `R_full=−ln C_full−target≤H−L`; unconditional. R_full vs R2 not ordered in general; earlier phase-17 sign issue retracted.
- **V=1 status:** root ratios A/B ≤1 at all n=3 candidates; H/H×H saturate all prefixes; p1⁴/p1⁶ have positive-probability prefixes with multiplier1>ρ³. No uniform pointwise V=1 contraction.
- **No proof of uniform contraction with an admissible potential; no counterexample to R_rep/R_full.** A positive-probability cycle/path from the p1⁴/p1⁶ repeated `x=5` state refutes only V=1; averaging/root still positive. The missing lemma is a normalized potential `V(root)≤1` (or direct bound on `E[Z]`/`C_full`), equivalent to the original uniform entropy/collision bound.
- No unconditional Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 6. Artifacts and reproduction

Under `runs/phase19/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_bellman_multipliers.py` → `outputs/01_bellman_multipliers.json`, `outputs/01_run.log` | root M_A/M_B ratios for phase16 candidates; p1 per-x C and p1⁴/p1⁶ V=1 failure at positive-probability prefix; H×H all-prefix saturation; operator/potential theory notes |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase16 `01_replica_collision.json`, phase14/17/18 outputs. No pycache, no network, no writes outside this member dir. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 7. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| A-operator (C_j) bounds E[Z]/R_rep; B-operator (q_j(Y_j) path probs) bounds C_full/R_full; at root n3 A=E[Z],B=C_full; differ at p2 etc | exact/definitions | §1; `01_bellman_multipliers.json` |
| Root A/B ratios ≤1 for all n3 candidates; H saturates both =1 at ρ³=.58784718; H×H block root ratio1, all prefixes equality | numeric exact-data | §2–3; JSON |
| V=1 fails at intermediate prefixes: p1⁴ i=1 and p1⁶ i=3 future x=5 triple has C=1 each, M_A=M_B=1>ρ³=.609673 (ratio1.64022), probability θ^{-3}=.0273843>0; root p1³ .357514 ratio .5864 passes | exact/numeric obstruction | §3; JSON |
| Csuf=W_B harmonic for B (T_B Csuf=Csuf); W_A remaining product harmonic for A; scaled by ρ gives exact contraction with root E[Z]/ρ^n or C_full/ρ^n; normalized super-solution existence equivalent to target | proof | §4 |
| R_full valid lower bound on H−L; R_full vs R2 not ordered; prior sign issue retracted | proof/correction | §5 |
| Uniform contraction with admissible V(root)≤1, or uniform R_rep/R_full/R_J/R2≥c n | **OPEN** | §4–5; blocker |
| Any Θ(C7) corridor movement | none | — |
