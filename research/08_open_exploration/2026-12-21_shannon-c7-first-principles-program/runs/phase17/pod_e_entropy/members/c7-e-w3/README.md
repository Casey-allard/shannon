# c7-e-w3 — Phase 17: coordinate-chain / potential proof attempt for `R_J` and `R₂`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-120`) |
| Phase-17 target | inductive/coordinate-chain proof of `R_J=Σ_i −ln(E C_i)−target≥c n` or `R₂/R_φ≥c n`; exact missing inequality/obstruction; avoid retracted support-`E L` route |
| Status | `partial` — `R_J` is a valid Jensen lower bound (`R_J≤R₂`), positive on all checked candidates (min `+.08125121` at H n3; per-coordinate `c_J=.02708374` for H/H×H); no negative found. **No proof.** Exact coordinate-chain obstructions: per-level margins `δ_i=−ln(E C_i)−p_i ln(1/s)` are negative at deterministic H levels i=1,2 (`−.150012`) and at S62/S65 level i=2 (`−.00838/−.01279`); coordinatewise/single-step positivity fails. Slicing induction and a prefix potential are formulated; cumulative prefix surplus is positive on tested candidates but unproved; no KKT/global potential found. `R_J` is not comparable to `R_rep` (orders flip: p2 `.234697<.253558`, p* `.252734>.228225`). |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 1. Definitions and validity

`q_i(·)=Pr_q(Y_i=·|X=x,Y_{<i}=y_{<i})`, `C_i=Σq_i²`; `p_i:=E_q[1_{Y_i~X_i}]=E[E_adj at level i]`, `Σ_i p_i=μ=nΛ_n`; target `=μln(1/s)=Σ_i p_i ln(1/s)`.
`R₂=Σ_i E[−ln C_i]−target`, `R_J=Σ_i −ln(E C_i)−target`, `R_φ=Σ_i Eφ(C_i)−target`. Since `−ln` is convex, Jensen per level gives `−ln(E C_i)≤E[−ln C_i]`, so **`R_J≤R₂≤R_φ≤H−L`** (valid; `R_J` uses only mean conditional collisions). `R_rep=−ln E_q[∏C_i]−target≤R₂`; `R_J` vs `R_rep` has no fixed order.

Per-level margin `δ_i:=−ln(E C_i)−p_i ln(1/s)`, so `R_J=Σ_i δ_i`. This is the natural coordinate-chain decomposition.

---

## 2. Verified `R_J` values (`01_RJ_analysis.py` → `outputs/01_RJ_analysis.json`)

| point | n | `R_J` | `c_J=R_J/n` | `R₂` | `R₂−R_J` | `R_rep` | per-level `δ_i` |
|---|---:|---:|---:|---:|---:|---:|---|
| p1 n1 |1|+.20499990|+.20499990|+.26396303|.05896312|+.20499990|+.20500|
| p2 n2 |2|+.23469653|+.11734827|+.31146875|.07677221|+.25355816|+.18722,+.04748|
| p1² n2 |2|+.40999981|+.20499990|+.52792605|.11792625|+.40999981|+.20500,+.20500|
| p1³ n3 |3|+.61499971|+.20499990|+.79188908|.17688937|+.61499971|+.20500×3|
| p1⊗p2 n3 |3|+.43969643|+.14656548|+.57543177|.13573534|+.45855807|+.20500,+.18722,+.04748|
| H n3 u1 |3|**+.08125121**|**+.02708374**|+.08125121|0|+.08125121|**.38128,−.15001,−.15001**|
| H n3 .6 |3|+.16662106|+.05554035|+.16662106|0|—|+.47483,−.15410,−.15410|
| uniform n1 |1|+.70359941|+.70359941|+.70359941|0|+.70359941|+.70360|
| uniform n2 |2|+1.40719882|+.70359941|+1.40719882|0|+1.40719882|2×+.70360|
| uniform n3 |3|+2.11079823|+.70359941|+2.11079823|0|+2.11079823|3×+.70360|
| S62 n3 .6 |3|+.21074461|+.07024820|+.28790137|.07715677|+.23303594|+.17993,+.03920,**−.00838**|
| S65 n3 .6 |3|+.23244166|+.07748055|+.31564481|.08320315|+.25151389|+.18942,+.05580,**−.01279**|
| p* n3 .6 |3|+.25273391|+.08424464|+.34380106|.09106715|+.22822529|+.11786,+.08566,+.04921|
| S20 n2 .6 |2|+.19338871|+.09669435|+.26209752|.06870881|+.20374654|+.14278,+.05061|

Pilot values match lead (`p2 .234697`, H `.081251`, S62 `.210745`, S65 `.232442`, p* `.252734`). All `R_J>0`; min `.08125121` at H n3; `R_J≤R₂` everywhere (residual `≥−1e−12`). H×H/direct sums: `R_J(H^{⊗m})=m·.08125121`, `c_J=.02708374` unchanged; uniform `n·.70359941`; p1^n `n·.20499990`; p1⊗p2 additive `.20499990+.23469653=.43969643`.

---

## 3. Coordinate-chain proof attempt

### 3.1 Coordinatewise δ_i positivity is false

- H n3 u1: δ=(+.381276,−.150012,−.150012); levels i=1,2 are deterministic (`C_i=1`, `−ln E C_i=0`) but have `p_i=.254749` adjacent mass, so their energy charge `p_i ln1/s=.150012` is negative drift. The positive i=0 term `.531288−.150012=.381276` pays for both; total `.081251`.
- S62: δ=(+.17993,+.03920,−.00838); S65=(+.18942,+.05580,−.01279). Even non-deterministic level 3 can have negative δ.
- p* has all δ positive; uniform/p1/p2 all positive.
Thus no inequality `−ln(E C_i)≥p_i ln1/s+c` holds per coordinate/prefix; deterministic rows (`C_i=1`) are actually attained (H i=1,2). Any proof must allocate target globally (or use KKT/global constraints excluding bad drift sequences).

### 3.2 Bounds on E C_i and the needed direction

`q_i` is supported on at most3 symbols (diag `x_i` and two neighbors), so `C_i∈[1/3,1]`. For a fixed prefix with adjacent mass `p(prefix)`, collision ranges `(1−p)²+p²/2 ≤ C_i ≤ (1−p)²+p² ≤1`; hence `C_i=1` is possible (deterministic), and `−ln(E C_i)` can be0 even when `p_i>0`. The only unconditional bounds are `E C_i≥1/3` (giving `−ln E C_i≤ln3`, an **upper** bound, wrong direction for R_J) and `E C_i≤1` (giving `−ln≥0`, no target). No lower bound on `−ln E C_i` from `p_i` alone exists; one needs control of the distribution of `p(prefix)` / variance.

### 3.3 Slicing / induction and prefix potential

Slicing: the first L levels of the chain are the sequential conditionals of the marginal joint `q^{(L)}` on the first L coordinates. An induction on n would need a lower bound for `R_J^{(L)}` of that marginal; however `q^{(L)}` is not known to come from a global minimizer in dimension L (marginal of a global minimizer may not minimize the smaller energy), and the last-level drift `δ_n` can be negative (H, S62/S65). So plain induction `R_J(n)≥R_J(n−1)+c` fails.
Potential attempt: define cumulative surplus `S_L=Σ_{i≤L}δ_i`. On candidates with negative final deltas, partial sums stay positive: H `S=(.38128,.23126,.08125)`, S62 `(.17993,.21913,.21074)`, S65 `(.18942,.24522,.23244)`; p2/p*/uniform/p1 all positive. A viable lemma would be `S_L≥φ(L)` for a positive potential / sub-martingale; no such potential or KKT/global drift inequality was derived. In particular, a single-step inequality is impossible, so `φ` must depend on the conditional row structure (e.g. prefix collision/mean adjacency) and be paid by earlier branching; how to prove its expected drift from `W^{⊗n}p≥m1` is missing.

### 3.4 Product of means vs mean of product

`R_J=−ln∏_i E C_i−target`, `R_rep=−ln E_q[∏ C_i]−target`; difference `R_rep−R_J=ln(∏ E C_i/E Z)`. Sign is not fixed: p2 `R_J=.234697<R_rep=.253558` (∏E C>E Z), while p* `R_J=.252734>R_rep=.228225` (∏E C<E Z); S62/S65 also `R_J<R_rep`, p1/uniform/H equal (Z deterministic). Thus `R_J` is neither weaker nor stronger than `R_rep` globally; it is only ≤R₂. Any proof for R_rep does not automatically give R_J and vice versa.
Jensen gap `R₂−R_J` is large at p* `.09107`, S62 `.07716`, S65 `.08320`, p2 `.07677`; zero at H/uniform. `R_J` discards variance of conditional collision, which is exactly what is large at those points.

### 3.5 KKT/global and q_x/PZ

KKT `Wp≥m1` gives coverage/atom cap/support constraints but no relation to the sequence of mean conditional collisions `E C_i`; q_x/PZ controls collision of X,Y marginals, not `C_i`. No valid lower bound on ∏ E C_i or potential drift was obtained. Candidate `R_J` remains a weaker relaxation with positive empirical margins; no proof, no negative candidate.

---

## 4. Missing inequality / obstruction and best constants

**Exact missing lemma:** prove for all window global minimizers either
- `R_J=−ln∏_i E C_i−target≥c n` (equiv. `∏_i E C_i≤e^{-target-cn}`), or
- `R₂=Σ_i E[−ln C_i]−target≥c n`, or `R_φ≥c n`, by a global cross-coordinate/potential/slicing argument that pays for deterministic rows (`C_i=1`) using earlier branching.
Equivalently a prefix potential `S_L≥α L+β` or a KKT-drift inequality; no such potential known. Pointwise `δ_i≥0` is false (H, S62/S65), so any proof must be global.

**Best uniform constants (if proved):** `R_J/n` minimum known `.02708374` at H/H×H/direct sums; hence any uniform `c_J≤.02708374`. For `R₂/R_rep` min per-coordinate `.02708374`; for `R_φ` `.05083022`. All are conditional; `R_J` proof would give `R₂≥c n`, hence `H−L≥c n`, `TRMI(c/lnθ)>0`, conditional `Θ<θ` via Phase 7. No counterexample to R_J/R2/Rphi/Rrep found; no Θ claim.

---

## 5. Artifacts and reproduction

Under `runs/phase17/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_RJ_analysis.py` → `outputs/01_RJ_analysis.json`, `outputs/01_run.log` | R_J/R2/Rrep/per-level δ_i for all phase-14/16 candidates; min values; order comparisons; theory notes |
| `scripts/02_Rfull_check.py` → `outputs/02_Rfull_check.json` | R_full values vs R2; per-x Jensen failure counts; explicit arbitrary-joint counterexample; random-q tests |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase-14 `01_sequential_phi.json`, phase-16 `01_replica_collision.json`. No pycache, no network, no writes outside this member dir. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

---

## 7. Addendum: `R_full=-ln E_q[C_full(X)]-target` check

`C_full(X)=Σ_yK_X(y)²`; `E_q[C_full]=m^{-2}Σ_{x,y}p_xp_y²W_xy²` (old candidate; not E[Z]). `R_full=-ln E_q[C_full]-target`. Values (`02_Rfull_check.py` → `outputs/02_Rfull_check.json`):

| point | `E_q[C_full]` | `R_full` | `R₂` | `R₂−R_full` | R_full≤R2? |
|---|---:|---:|---:|---:|:---:|
| p1 n1 |.709737283|+.20499990|+.26396303|.05896312|yes|
| p2 n2 |.612973525|+.26091468|+.31146875|.05055407|yes|
| p1² |.503727011|+.40999981|+.52792605|.11792625|yes|
| p1³ |.357513840|+.61499971|+.79188908|.17688937|yes|
| p1⊗p2 |.435050164|+.46591458|+.57543177|.10951719|yes|
| H u1 |.587847183|+.08125121|+.08125121|0|yes|
| H .6 |.533160638|+.16662106|+.16662106|0|yes|
| uniform n |—|`n·.70359941`|same|0|yes|
| S62 |.606900915|+.24157123|+.28790137|.04633014|yes|
| S65 |.589799541|+.25948500|+.31564481|.05615981|yes|
| p* |.645978919|+.23834819|+.34380106|.10545287|yes|
| S20 |.695283936|+.21028498|+.26209752|.05181254|yes|
| H×H |.345564310|+.16250242|+.16250242|0|yes|

**Per-x Jensen fails:** for p2 n2, 11 of 21 x rows have `E_{K_x}[-ln Z_x] < -ln C_full(x)`; aggregate `E_q[-ln Z]=.5399876 > -ln E_q[C_full]=.4894335`, difference `.0505541`. S20: 6 of 20 x rows fail; aggregate diff `.0617962`. So the aggregate inequality `R_full≤R2` is **not** a consequence of row-wise Jensen.

**Is `R_full≤R2` universal?** Not for arbitrary joint distributions `P(y1,y2)`: explicit 4-state counterexample `q1=(.9,.05,.05)`, `c2=(.9,.5,.5)`: `C1=.815`, `E ln Z=-.368706`, `ln C(P)=-.312658`, difference `-.056048` (fails). For our structured `q(x,y)=p_xp_yW_xy/m` it held on every tested candidate and on 3000 random `p` on V2 (worst margin `≥5.4e-12`, none negative), but **no theorem** was found; it remains a candidate, not a proved entropy inequality. It is also not comparable to `R_rep`: p2 R_full `.260915 > R_rep .253558`; p* R_full `.238348 > R_rep .228225`; H/uniform equal; all ≤R2. No proof; a proof would need structure of the `q` family beyond arbitrary couplings.

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| R_J=Σ−ln(E C_i)−target≤R2 valid by Jensen; all tested positive; min +.08125121 at H n3, c_J=.02708374; H×H direct sums same c_J | numeric verification | `01_RJ_analysis.json` |
| Per-level δ_i negative at H i=1,2 (−.150012) and S62/S65 level3 (−.00838/−.01279); coordinatewise positivity false | numeric exact | `01_RJ_analysis.json` |
| R_J not comparable to R_rep (order flips p2 vs p*); Jensen gap R2−RJ large .0768–.0911 at p2/p*/S62/S65; zero at H/uniform | numeric + identity | §2/3.4 |
| Slicing induction fails (last δ negative; marginal not necessarily global minimizer); cumulative prefix surplus positive on candidates but no potential/KKT drift proof | obstruction | §3.3 |
| C_i∈[1/3,1] support≤3; only upper bounds on −ln E C_i; no lower from p_i alone | exact | §3.2 |
| Uniform proof R_J/R2/Rphi/Rrep≥c n | **OPEN** | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
