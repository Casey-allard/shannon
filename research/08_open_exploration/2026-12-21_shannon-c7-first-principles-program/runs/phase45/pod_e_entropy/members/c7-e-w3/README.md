# c7-e-w3 — Phase 45: coordinate-permutation action on n12 witness; D invariance, order-dependent collisions, deterministic tail and separating prefix

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-203`) |
| Phase-45 target | theory coordinate permutation action/D invariant/order-dependent sequential collisions; rearrangement/optimal-order/averaging arguments/lower bounds; relation to n12 non-product witness/semigroup; no overclaim |
| Status | `partial` — theory + invariant/structural checks completed on n12 witness. Verified `K12` rank4, `D=149`, `Z=3.24183180346`, weight hist `{0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2}`, witness `R2=.040428933614825<R2 literal 2a=.04391086445084` by7.93%, `Rphi=.661998980405`, `R_J=−.003234735524`, `R_full=−.065035952278`, `E[a]=3.843092806`, target `2.263053644`. Under any column permutation `π`: `|D|, Z, weight histogram,E[a],target,C_full,R_full,H−L`, rank, hitting are invariant; **R2/Rphi/RJ are order-dependent**. Conditional collisions `C_i` are nonincreasing in order index, `−lnC_i` nondecreasing; no rearrangement inequality gives optimal order. Averaging over random π gives a benchmark but no sharp lower bound beyond trivial `R2≥R_J≥−target`; `H−L` upper; no order-independent bound near n9. **Key structural discovery:** witness `EC_8..EC_12=1` (trailing5 deterministic), so its first7 coordinates separate `D` (149 distinct prefixes). Exhaustive subsets: **no size4 or5 prefix separates D; minimum separating prefix is6 (144 six-subsets, e.g. `[0,1,2,3,7,9]`)**, so an ordering with a 6-coordinate separating prefix can have 6 trailing deterministic levels and potentially save level7 cost—concrete candidate mechanism to lower R2 below witness. No permutation search/evaluation in this theory member (w1/w2/w4); no claimed drop/negative; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Witness invariants and permutation action (`scripts/01_order_theory.py` → `outputs/01_order_theory.json`)

Loaded `K12` (4×12 rows) from Phase44 Pod S `02_verify_witness.json`. Re-verified: rank4; `D=K⊥∩{0,±1}^12` size **149**; `Z=3.2418318034649185`; weight histogram `{0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2}`; witness stats `E[a]=3.843092805525,target=2.263053643645,C_full=.111023022267,R_full=−.065035952278,R_J=−.003234735524,R2=.040428933614825,R_phi=.661998980405`; `R2 < 2a=.04391086445084` (drop7.93%). This refutes semigroup as a lower bound but remains far above n9 `b=.006290758767`, and Rphi is above prior n12 best `.573899`.

Let `π` permute coordinates: `K_π=K P_π`, `K_π⊥=P_π^T K⊥`, `D_π=P_π^T D`. Box `{0,±1}^12` and weights `W_d=u1^wt(d)` are permutation invariant ⇒ `|D|`, `Z`, weight multiset, `E[a]`, `target`, `C_full`, `R_full`, `H−L`, rank, hitting (all2400 nonzero words) are **invariant**. This does not imply sequential quantities are invariant.

---

## 2. Order-dependence of sequential collisions

`R2=Σ_i E[−ln C_i]−target`, `Rphi=Σ_iEφ(C_i)−target`, `R_J=Σ_i−ln(E C_i)−target`, `R_full=−lnC_full−target`. Only full-row `C_full/R_full`, weight enumerator and `H,H−L` are order-invariant; **R2/Rphi/RJ depend on prefix order** because `C_i` is the collision of `Y_i` conditional on the first `i−1` coordinates.

- For a fixed order, `C_i` is nonincreasing in `i`: refining the conditioning partition cannot increase expected collision (`E[C(Y|prefix,Z)|prefix]≤C(Y|prefix)`). Hence `−ln C_i` and `E[−ln C_i]` are nondecreasing in order index; `R2` is a sum of a nondecreasing collision-information sequence. Minimizing R2 favors delaying the decay of conditional collisions (keeping prefixes concentrated) while target is fixed.
- `Rphi` uses concave `φ(C)` of collision; its preferred order can differ from R2's. `R_J` applies Jensen-before-log of order-dependent `E C_i`; order-dependent as well. No rearrangement inequality or pairwise-swap exchange argument is known for these nonlinear conditional collisions; optimal order is combinatorial (`12!`), requiring search (w1/w2/w4).
- Averaging over a uniform random permutation π: `E_π R2=Σ_i average_{|S|=i} E[−lnC(S)]−target`; average over unordered/ordered prefix subsets. `min_π≤E_π≤max_π`; this gives a benchmark, not a proof of absence of a lower order; computing it needs averaging over many orders. Universal bounds: `C_i≤1⇒R2≥−target`; `E C_i≤1⇒R_J≥−target`; known `R_J≤R2≤Rphi`; `R2≤H−L` (n12 `H−L=8ln7−12lnθ=1.176138541`); `Rfull=−.065` is not a lower bound on R2. No sharp order-independent lower bound near n9 found.

---

## 3. Deterministic tail / separating prefix (concrete lowering mechanism)

Witness conditional collision list: `EC=[.62379265,.76023805,.57076278,.82881184,.91733123,.82112950,.61763776,1,1,1,1,1]`; levels8–12 have `C_i=1`, `EH=0`, so the first7 coordinates **determine** every offset `d∈D` (their projection on `D` is injective). Those five trailing levels contribute zero to `ΣE[−lnC_i]` and `ΣEφ(C_i)`; all order dependence sits in prefix levels until the ordering separates D.

Exhaustive subset check on `D` (149 vectors):
- no 4-coordinate subset separates D (max`3^4=81<149`);
- no 5-coordinate subset separates D (not injective despite `3^5=243≥149`; structure prevents it);
- **6-coordinate subsets: 144 injective** (examples `[0,1,2,3,7,9]`, `[0,1,2,3,7,10]`, ...);
- 7-coordinate subsets:344 injective (witness order's first7 is one).

Thus the minimum possible separating-prefix size is **6**, so an order with a 6-subset first can have **6 trailing deterministic levels** (levels7–12) instead of witness's5 (levels8–12), eliminating the witness level7 contribution (`−ln .61763776` conditional term). The first6 conditional collisions also change, so R2 may go up or down; this is a concrete order-optimization target/candidate, not a claimed improvement. Rphi's deterministic tail (zero `φ(1)`) similarly benefits; R_J's `−ln(E C_i)` has zeros at deterministic levels, and Rfull is invariant.

---

## 4. Relation to n12 witness/semigroup and no-overclaim

- The n12 witness is **non-product** (K9_bestgap shear plus line-tail rows with `φ=[[4,0,0],[2,0,0],[2,0,0]]`-type columns), so literal tensor-product additivity/semigroup does not apply; its D149/non-block structure and deterministic tail produce `R2=.0404289<2a`. Semigroup remains valid for literal products only (Phase44), not a global lower bound.
- Order optimization cannot change D/Z/E[a]/target/Rfull/H−L; it can only lower the sequential-sum part by choosing prefixes that delay collisions/exploit deterministic tail. No proof it can reach n9 `.006290758767/.429682791` or ≤0; no obstruction to further drop either; search is w1/w2/w4. Trivial lower bound `R2≥−target≈−2.263`, far below; no strong invariant lower bound known.
- No permutation evaluation/search performed in this theory member; no new best claimed; no negative; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase45/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_order_theory.py` → `outputs/01_order_theory.json`, `outputs/01_run.log` | K12 rank/D149/Z/weight hist verify, witness stats, permutation invariants/order-dependence/averaging/lower-bound theory, exhaustive separating-prefix subsets k=4,5,6,7 and deterministic-tail mechanism |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase44 Pod S `02_verify_witness.json`, Phase44 synthesis, phase45 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| K12 rank4,D149,Z3.24183180346, weight hist as listed; witness stats verified; R2=.0404289336<2a by7.93%, Rphi .661999,RJ−.003235,Rfull−.065036 | exact enumeration/JSON stats | §1; `01_order_theory.json` |
| Under coordinate permutation: D size/Z/weight hist/Ea/target/Cfull/Rfull/H−L/rank/hitting invariant; R2/Rphi/RJ order-dependent; C_i nonincreasing, −lnC_i nondecreasing | theory+invariants | §1–2 |
| No rearrangement/optimal-order exchange inequality; averaging gives benchmark but not sharp lower bound; trivial R2≥R_J≥−target; H−L upper; no sharp order-independent bound near n9 | theory | §2–3 |
| Witness first7 separates D (trailing5 deterministic); no size4/5 prefix separates D; min separating prefix size6 (144 six-subsets), enabling 6 trailing deterministic levels → candidate order drop; not evaluated | exhaustive subset check + theory | §3; JSON |
| Permutation-search minima/negative; proof order cannot reach n9 | **OPEN**, w1/w2/w4 | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
