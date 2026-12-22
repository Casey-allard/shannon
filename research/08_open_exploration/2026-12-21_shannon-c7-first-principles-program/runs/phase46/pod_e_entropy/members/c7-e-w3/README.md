# c7-e-w3 — Phase 46: D171 n12 witness invariants, single-entry edit action, separating prefix and order/lower-bound theory

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-206`) |
| Phase-46 target | theory permutation/D invariance, single-entry edit effects on K/D/hitting/rank, D171 vs D149/D39, lower bounds/order arguments, possible drop toward n9; no overclaim |
| Status | `partial` — theory + invariant classification on D171 witness. Verified `K12` rank4, **2400/2400 nonzero codewords hit (0 bad)**, **D=171**, weight hist `{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}`; re-enumerated `Z=3.241831803465` (same as D149; larger D with equal Z—weight distribution differs). Values from Phase45 synthesis: `R2=.0132830642853` (2.11× n9 `.006290758767`; `R2<2a=.04391<n6 a=.021955` but **`R2>.012581517534=2b`** n18 minimum—brief headline "below n18" is false; record actual), `Rphi=.638258822395` (>prior n12 `.573899`), `RJ=−.059821711058`, `Rfull=−.200704186987`, `H−L=1.176138541482`. **Single-entry edits:** all288 (4×12×6) tested for rank and hitting from D171 witness: **0 rank drops; 206/288 hit failures; 82 rank4 hitting candidates** (must further D-trie evaluate). No D-size monotonicity: D171 beats D149 (`.01328<.04043`) but n9 D39 beats D171 (`.00629<.01328`). Permutation invariants unchanged; R2/Rphi/RJ order-dependent. D171 minimum separating prefix is **6** (57 six-subsets; no size4/5), allowing up to6 trailing deterministic levels. No edit/order search/evaluation in this theory member (w1/w2/w4); no new best/negative; no obstruction proof; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. D171 witness verified (`scripts/01_D171_theory.py` → `outputs/01_D171_theory.json`)

`K12` rows as in Phase45 synthesis:
```
[4,5,0,5,2,1,1,3,4,4,0,0]
[5,3,4,5,5,6,5,3,1,2,0,0]
[0,0,0,0,0,0,1,2,3,2,0,0]
[0,0,0,0,0,0,5,0,0,1,2,3]
```
Rank over F7 =4; all2400 nonzero codewords hit `{3,4}` (**0 bad**). `D=K⊥∩{0,±1}^12` size171; weight histogram `{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}`; `Z=ΣW_d=3.241831803465`. This equals the D149 witness Z to float precision although D is larger and weight distribution differs; hence Z alone is not a monotone structural metric. Phase45 values: `R2=.0132830642853,Rphi=.638258822395,RJ=−.059821711058,Rfull=−.200704186987,H−L=1.176138541482`, `E[a]`/target from weights.

**Numeric correction:** `.0132830642853 > .012581517534=2b` (n18 minimum), so the brief/synthesis phrase "below n18's 2b" is wrong; it is below n6 `a=.021955` and below n12 literal `2a=.043911`, but remains above n18 `2b` and 2.11× above n9 `b=.006290758767`. Rphi `.63826` is above prior n12 Rphi best `.573899143626`, so n12 Rphi record unchanged.

---

## 2. Permutation/D invariance and order action

As Phase45: `K_π=K P_π`, `K_π⊥=P_π^T K⊥`, `D_π=P_π^T D`; box and weights invariant ⇒ `|D|=171,Z,weight hist,E[a],target,C_full,R_full,H−L`, rank, hitting are invariant under coordinate permutations. **R2/Rphi/RJ are order-dependent** (only full-row C_full/R_full, H and H−L order-invariant). `C_i` nonincreasing in order index; `−lnC_i` nondecreasing; no rearrangement/optimal-order inequality; random-π average is a benchmark; trivial `R2≥RJ≥−target`, known `RJ≤R2≤Rphi`, `R2≤H−L`; no sharp order-independent lower bound near n9.

**D171 separating prefix:** exhaustive subsets of coordinates on the171 offsets: no size4 or size5 subset is injective; **size6:57 injective subsets** (examples `[0,1,2,5,7,10]`, `[0,1,3,4,6,11]`); size7:266; size8:320. Minimum separating prefix=6, so an appropriate order can have six trailing deterministic levels (`C_i=1` for last6) and eliminate their sequential contribution; early-prefix collisions change too. This is a concrete order candidate/mechanism, not an evaluated drop.

---

## 3. D171 vs D149/D39: D size is not a lower bound

| crystal | D | R2 | Rphi | note |
|---|---:|---:|---:|---|
| n9best |39|.006290758767|.516431574789|smallest D and lowest R2 |
| n12 D149 |149|.040428933615|.661998980405|Phase44 nonproduct |
| n12 D171 |171|.0132830642853|.638258822395|Phase45 record, larger D but much lower R2 |
| n12 swapped D149 |149|.019390791170|.647015195134|order swap before edit |

D171 (larger D) has 3.04× lower R2 than D149; D39 (much smaller) has 2.11× lower R2 than D171. Hence **no monotonicity of R2 in |D|**; conditional collision distribution, deterministic tails, weight distribution and order matter. Any argument that larger/smaller D alone forces a lower bound is invalid. `D=39` remains consistent with n9 best; D149/D171 both far above n9.

---

## 4. Single-entry edit effects on K/D/hitting/rank

All `4×12×6=288` single-entry edits `K[i,j]→K[i,j]+δ` (δ=1..6) from D171 witness were classified:
- **rank drops:0/288** (all edits keep rank4; rank would need check for arbitrary edits/multi-edits);
- **hitting failures:206/288** (a new K contains some nonzero codeword with no coordinate in `{3,4}`; all2400 codewords tested);
- **rank4 hitting edits:82/288** — only these are feasible P12 crystals; each has different D/hist/R2 (to be evaluated exactly by w1/w2/w4; D can grow/shrink; Phase45 D149→D171 via edit row4 col6 0→5 after swap is one example).

Mechanism: edit replaces one row by `row+δ e_j`, changing the subspace globally; hitting is fragile (most edits break it even though rank stays4), D=K⊥∩box changes nonlocally, and a feasible edit can lower R2 (D149→D171 edit contributed after order swap). No monotonicity; no edit-locality theorem. Separate coordinate permutations preserve rank/hitting/D/Z etc but alter sequential values.

---

## 5. Lower bounds / possible drop; no overclaim

- Permutation-only invariants give no sharp lower bound; trivial `R2≥RJ≥−target` and `R2≤H−L` are far from n9. Single-entry edits change D/Z/Ea/target/C_full too, so order-only invariants do not constrain edited crystals.
- Reaching n9 `.006290758767` / Rphi `.429682791149` would require a large further drop from `.01328`/`.63826`; no proof edits/orders cannot, no obstruction theorem, and no evidence yet in this theory member. n12 Rphi `.63826` remains above n9 `.42968`; R2 remains2.11× n9.
- No new edit/order evaluation or best candidate in this theory member; w1/w2/w4 run 288-candidate /66-swap / iterative search. No negative/counterexample; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 6. Artifacts

Under `runs/phase46/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_D171_theory.py` → `outputs/01_D171_theory.json`, `outputs/01_run.log` | K12 rank/hitting/D171/Z/weight hist verification; separating prefix subset counts k4–8; all288 single-entry edit rank/hitting classification; invariance/D-size/edit/lower-bound theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase45 synthesis, brief K12 rows. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 7. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| K12 rank4, hitting0/2400 bad, D171, Z3.241831803465, weight hist as listed | exact enumeration | §1; `01_D171_theory.json` |
| Numeric correction `.0132830642853 > 2b=.012581517534`; n12 Rphi .63826 > prior .573899; above n9 2.11× R2 | arithmetic | §1 |
| Permutation invariants D/Z/hist/Ea/target/Cfull/Rfull/H−L/rank/hitting; R2/Rphi/RJ order-dependent; C_i nonincreasing; no rearrangement inequality/sharp lower bound | theory | §2 |
| D171 separating prefix counts k4:0,k5:0,k6:57,k7:266,k8:320; min6; D size not monotone with R2 (D39<D171<D149 by R2, D171>D149) | exhaustive subsets + table | §2–3; JSON |
| 288 single edits from D171: 0 rank drops,206 hit failures,82 feasible rank4 hitting candidates | exact classification | §4; JSON |
| Edit/order search minima, possible drop to n9, obstruction proof | **OPEN**, w1/w2/w4 | §5; blocker |
| Any Θ(C7) corridor movement | none | — |
