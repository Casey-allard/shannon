# c7-e-w3 — Phase 20 (CORRECTED): finite-DAG Bellman equivalence at `c_H`; retraction of mixture cap

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-129`) |
| Phase-20 target | finite-DAG Bellman potential equivalence; nonconstant vs low-degree V; H×H saturation; target cap; A/B operators |
| **URGENT CORRECTION** | **The earlier phase-20 mixture values were wrong (double-counted `p_y`) and are RETRACTED.** Corrected Pod V audit: `C_full=.199885639488`, `target=1.206808258269`, **`R_full=.403201620267`**, `R_full/6=.0672002700445 > c_H=.027083737`. Thus `c_cap=.01914983` is retracted, the mixture root at `c_H` is `exp(−.40320162+6·.027083737)=.786078<1` (not `1.04875>1`), and the mixture is **not** an obstruction. Earlier claims of mixture `V=1` failure at a cap and all cap root entries are retracted (they used invalid double-counted data). **Use `c_H=.02708374`; H/H×H saturate at `c_H`; H remains the tightest known per-coordinate point.** |
| Status | `partial` — finite-DAG equivalence remains valid at `c_H`; H n3/H×H root=1 saturation; all other checked points root<1; corrected mixture root `.786078<1`. No uniform proof and no counterexample; R_full valid `H−L` lower bound. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 1. Finite-DAG Bellman equivalence (unchanged, valid at `c_H`)

For a candidate `p`, horizon `n=3m`, and operator:
- **A (R_rep):** `T_A V(π)=E[∏_{j=1}^3 C_{i+j} V(π_{i+3})|π]`, `C_j=Σq_j²`.
- **B (R_full):** `T_B V(π)=E[∏_{j=1}^3 q_{i+j}(Y_{i+j}|·) V(π_{i+3})|π]`, path conditional probabilities.

Let `W(π)=E[∏_{j>i} f_j|π]` (A: `f_j=C_j`; B: `f_j=q_j(Y_j)`). Then `W(terminal)=1`, `T W=W` (tower). For `ρ>0`, set `V_ρ(π)=ρ^{-(n-i)}W(π)`; then
`T V_ρ=ρ³V_ρ`, `V_ρ(terminal)=1`, and `V_ρ(root)=W(root)/ρ^n`, which is `E[Z]/ρ^n` (A) or `C_full/ρ^n` (B).

Conversely, any nonnegative `V` with `T V≤ρ³V` and `V(terminal)≥1` gives `Eproduct·V(terminal)≤ρ^n V(root)`; if `V(root)≤1` then `E[Z]≤ρ^n` or `C_full≤ρ^n`. Hence a normalized certificate exists iff the averaged bound holds; the minimum possible root is exactly `W(root)/ρ^n=exp(−R+cn)` (A: `R_rep`; B: `R_full`). Bellman LP with arbitrary `V` is circular; it cannot prove the target without bounding `W(root)` independently.

---

## 2. Corrected values at `c_H=.02708373702955269`

`root=exp(−R+n c_H)`:

| point | n | `R_rep` | `R_full` | root A at c_H | root B at c_H |
|---|---:|---:|---:|---:|---:|
| H u1 |3|.08125121|.08125121|**1.000000**|**1.000000**|
| H s=.6 |3|.16662106|.16662106|.918173|.918173|
| p1³ |3|.61499971|.61499971|.586403|.586403|
| p1⊗p2 |3|.45855807|.46591458|.685706|.680680|
| uniform n3 |3|2.11079823|2.11079823|.131395|.131395|
| S62 |3|.23303594|.24157123|.859173|.851871|
| S65 |3|.25151389|.25948500|.843443|.836747|
| p* |3|.22822529|.23834819|.863316|.854621|
| H×H |6|.16250242|.16250242|**1.000000**|**1.000000**|
| corrected nonproduct mixture |6|not computed|**.40320162**|—|**.786078**|

Corrected mixture `0.8H×H+0.2H2×H2` (`H2=ker((1,2,4)·x)`): `C_full=.199885639488`, `target=1.206808258269`, `R_full=.403201620267`, `R_full/6=.0672002700445`. This is **above** `c_H`; its root at `c_H` is `.786078<1`, so it is not an obstruction and does not lower the cap. Its `R_rep` was not computed here.

**H/H×H saturation:** H n3 has `R_full/.08125121`, `c_H=.02708374`, root1; H×H `R_full=.16250242`, n6, same per-coordinate and root1. C-sequence H `[.58784718,1,1]`, H×H `[.58784718,1,1,.58784718,1,1]`; every three-window product `.58784718=ρ³(c_H)`. H remains the tightest known per-coordinate point for `R_full`; H absolute minimum `.08125121`; mixture per-n `.06720>c_H`.

---

## 3. Low-degree potentials and obstruction (corrected)

- **Full indicator basis:** contains the exact backward `V_ρ`; no “no linear-indicator potential” theorem. Full-state LP is exact with root `Eproduct/ρ^n`; only low-dimensional feature restrictions are meaningful.
- **`V=1`:** passes/saturates at H/H×H at `c_H`; fails at p1⁴/p1⁶ positive-probability intermediate prefixes (future `x=5` triple has `C=1`, A/B multipliers `1>ρ³(p1)=.609673`, ratio `1.64022`). Earlier claim that `V=1` fails at the mixture at a cap is **retracted** (invalid double-counted data); no corrected mixture `V=1` claim is made.
- **`Csuf=W_B`:** B-harmonic (eigenvalue1); scaled `Csuf/ρ^{n-i}` is the exact equality potential with root `C_full/ρ^n`. No p-independent low-degree `V` with root≤1 was found; exact `V_ρ` depends on p, c, horizon.
- **No obstruction at `c_H`:** all corrected roots ≤1 (H/H×H=1; mixture=.786); no cap update. Missing lemma remains a direct bound `C_full≤e^{−target−c_H n}` (or `E[Z]` for A) independent of backward potential, or a genuine p-independent normalized super-solution. A/B distinction preserved; `R_full` is a valid `H−L` lower bound, not ordered with `R₂` in general.
- No uniform proof of `R_full≥c_H n` or `R_rep≥c_H n`; no counterexample. Any positive uniform c would give `H−L≥c n`, `TRMI(c/lnθ)>0`, conditional `Θ<θ` via Phase 7. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase20/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_potential_equivalence.py` → `outputs/01_potential_equivalence.json`, `outputs/01_run.log` | corrected finite-DAG equivalence, root table at c_H, corrected mixture values; retraction markers |
| `README.md`, `submission.json` | corrected report and submission |

Read-only inputs: Phase-16 `01_replica_collision.json`; Pod V corrected mixture values. Pinned interpreter used; no pycache/network/writes outside member dir.

---

## 5. Status ledger (corrected)

| Claim | Status | Evidence |
|---|---|---|
| Finite-DAG backward potential equivalence at `c_H`; root=`exp(−R+n c_H)`; normalized certificate iff target | proof | §1 |
| Corrected mixture `C_full=.199885639488,target=1.206808258269,R_full=.403201620267,R_full/6=.06720027>c_H`, root at c_H `.786078<1`; earlier c_cap `.01914983`/root `1.04875` RETRACTED | correction | §2; `01_potential_equivalence.json` |
| H/H×H root1 saturation at c_H; H tightest known per-coordinate; other checked points root<1 | numeric | §2 |
| Full indicator basis no no-linear theorem; V=1 fails p1⁴/p1⁶; Csuf harmonic; no p-independent low-degree V found; no obstruction at c_H | proof/obstruction | §3 |
| Uniform proof R_full≥c_H n / R_rep≥c_H n; no counterexample | **OPEN** | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
