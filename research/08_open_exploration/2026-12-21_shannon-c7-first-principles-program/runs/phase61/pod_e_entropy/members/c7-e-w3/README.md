# c7-e-w3 — Phase 61: D153 n12 record invariance under swaps/single-entry edits; order/Rphi landscape and permutation-search guidance

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-242`) |
| Phase-61 target | theory D153 invariance under swaps/single-entry edits, order/Rphi landscape/permutation search guidance; no overclaim |
| Status | `partial` — **theory + exact baseline/edit classification**; no Rphi values for swaps/edits/hillclimb in this member (w1/w2/w4 evaluate). D153 RREF baseline verified: **rank4, bad0/2400, D=153**, weight hist `{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}`, `Z=3.241831803465`; values from Phase60 synthesis `Rphi=.565016543052–.565016543059`, R2 `.343297148991`, RJ `.257369186786`, Rfull `−.147573449896`; beats old D141 `.569253308209` by `.004236765`, still positive and above n9 `.429682791149`. Coordinate swaps: hitting/rank invariant, D relabeled/multiset invariant, Z/weights/Ea/target/Cfull/Rfull/H−L invariant, **sequential R2/Rphi/RJ order-dependent**; 66 swaps always hitting-safe, exact Rphi must be evaluated. All **288** single-entry edits from D153 classified for rank/hitting (raw, no dedup): **0 rank drops; 183 hitting failures; 105 rank4 hitting candidates**; D profile/weights and Rphi change nonlocally; feasible candidates need exact D-trie. **D153 minimum separating prefix=6** (55 six-subsets incl `[0,1,2,3,4,5]`; no size4/5; size7=199,size8=248), enabling up to6 trailing deterministic levels, an order-search target. D size not monotone with Rphi: D153 `.565017`, D141 `.569253` (old), D149 negative-R2 `.658238`, D171 `.631184`. Only general bounds; permutation landscape nonconvex with ties/stabilizers; greedy/SA/multi-restart/insertion/reversal needed; no global proof/new best/negative/Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Baseline verified and D/weight structure (`scripts/01_D153_theory.py` → `outputs/01_D153_theory.json`)

D153 RREF K (Phase60 synthesis) rows:
```
[1,0,0,0,4,0,3,2,3,0,0,1]
[0,1,0,0,2,0,3,1,6,2,0,4]
[0,0,1,0,0,2,0,2,0,0,3,0]
[0,0,0,1,0,0,5,0,3,0,0,0]
```
Re-verified: rank **4**; all **2400/2400** nonzero codewords hit `{3,4}` (0 bad); `D=K⊥∩{0,±1}^12` size **153**; weight histogram `{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}`; `Z=Σu^wt=3.241831803465` (same constant as other n12 planes). Values from Phase60 synthesis: `Rphi=.565016543052–.565016543059`, R2 `.343297148991`, RJ `.257369186786`, Rfull `−.147573449896`. Rphi beats old D141 `.569253308209` by `.004236765`, remains positive and above n9 `.429682791149`.

---

## 2. Coordinate swaps/permutations: D invariance, order dependence

For column permutation π: `K_π=K P_π`, `K_π⊥=P_π^T K⊥`, `D_π=P_π^T D`. Box/weights permutation-invariant ⇒ rank, hitting, `|D|=153`, Z, weight multiset, Ea, target, Cfull, Rfull, H−L invariant. **Sequential R2/Rphi/RJ are order-dependent** (prefix conditional collisions permute); only full-row/H quantities invariant. All66 swaps preserve rank/hitting automatically; each needs exact Rphi/R2/RJ/Rfull evaluation. D141 optimized order vs identity order differs `.004646`, so the D153 order0..11 record is not guaranteed permutation-optimal; ordering is a legitimate independent lever. Symmetry stabilizers of K give equal values (ties), not improvements.

**Separating prefix:** exhaustive coordinate subsets on D153: no size4 or5 subset injects D153; **size6:55 injective subsets** (e.g. `[0,1,2,3,4,5]`); size7:199; size8:248. An injective 6-prefix order has up to six trailing deterministic levels (`C_i=1`, φ=0), a concrete order-search target; early-prefix collisions also change, so no guaranteed drop.

---

## 3. Single-entry edit effects

All `4×12×6=288` raw edits `K[i,j]→K[i,j]+δ` from D153:
- **rank drops: 0/288** (all remain rank4 in this classification);
- **hitting failures: 183/288**;
- **rank4 hitting candidates: 105/288** (unique row spaces may be fewer; dedup RREF optional).

Mechanism: editing one entry replaces a row by `row+δ e_j`; subspace/D/trie change nonlocally, hitting often breaks, and D size/profile/target/Rphi can move either way. D153 vs D141/D149/D171 shows no monotonic D-size→Rphi rule. The 105 feasible raw edits need exact D-trie evaluation (w1/w2/w4); some may be equivalent to original/other candidates via GL4/RREF; no Rphi evaluation in this theory member.

---

## 4. Permutation landscape and search guidance

- Fixed subspace K, `Rphi(π)` over π∈S12 varies only through sequential collisions; D/Z/weights/Ea/target/Cfull/Rfull/H−L fixed. Landscape is nonconvex permutation optimization; can have swap-local minima, plateaus/ties from stabilizers; random permutation Rphi distribution much higher than optimized-tail orders (Phase45/50 experience). No rearrangement/closed-form optimal order known; exact evaluation needed.
- Search guidance: (1) verify baseline rank4/hitting/D153 exact; (2) all66 swaps exhaustively (cheap), evaluate exact Rphi, record best; (3) all288 edits classify/dedup, evaluate feasible105 exact; repair hitting for failures if exploring; (4) permutation greedy swap hillclimb from baseline and random restarts, first/best improvement, SA/tabu, insertion/reversal/2-swap moves; track best π/Rphi/R2/D, ties/stabilizers; (5) target injective 6-prefix orders (trailing deterministic levels); (6) D-profile archive/diversity; D size alone nonmonotone (D153 .565, D141 .569, D149neg .658, D171 .631). 
- Only bounds `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L`; stochastic search cannot prove global min; no new best/negative in this theory member. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase61/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_D153_theory.py` → `outputs/01_D153_theory.json`, `outputs/01_run.log` | D153 rank/hitting/D153/Z/weight hist verification, separating-prefix subset counts, all288 single-entry edit rank/hitting classification, swap/order/search-guidance theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase60 synthesis/D153 rows, phase61 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| D153 baseline rank4,bad0/2400,D153,Z3.241831803465,weight hist as listed; values Rphi .565016543052–59,R2 .343297148991,RJ .257369186786,Rfull−.147573449896 | exact enumeration+Phase60 values | §1; JSON |
| Coordinate swaps preserve rank/hitting/D multiset/Z/weights/invariants, change sequential R2/Rphi/RJ; 66 swaps hitting-safe; stabilizer ties | theory | §2 |
| D153 separating prefix: no size4/5; size6=55 injective subsets (e.g.[0,1,2,3,4,5]); size7=199;size8=248; up to6 trailing deterministic levels | exhaustive subsets | §2; JSON |
| All288 single edits:0 rank drops,183 hitting failures,105 rank4 hitting candidates; D/Rphi nonlocal; need exact D-trie eval | exact classification | §3; JSON |
| Permutation search guidance/hillclimb/SA/insertion/reversal; D size nonmonotonic; no global proof/new best/negative | theory/open | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
