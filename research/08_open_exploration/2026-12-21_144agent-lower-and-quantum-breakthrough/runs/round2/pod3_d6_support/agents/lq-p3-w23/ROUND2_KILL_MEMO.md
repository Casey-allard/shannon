# ROUND2_KILL_MEMO — R2-4 structural kill + d6 feasibility arithmetic

**Agent:** lq-p3-w23 (Pod 3, Round 2, shared task `task-31`, tree
`tree-cf3b9aaf4be9b9c1`). **Orders:** R2-4 (R2-1/R2-2 arithmetic support).
**Companion script/output:** `round2_kill_checks.py` →
`round2_kill_results.json` (exact integers; Decimal only for displayed
roots). No searches were run.

Exact baseline: `B = 32588407547461085 / 10^16 = 3.2588407547461085`.
A discrete witness `(d,M)` beats it iff
`M·10^{16d} > 32588407547461085^d`.

## 1. Exact thresholds (least M with M^{1/d} > B)

Verified by exact integer comparison from the definition (both
`threshold−1` false and `threshold` true):

| d | threshold M | threshold root (display) |
|---:|---:|---|
| 5 | **368** | 3.259639438692658041 |
| 6 | **1198** | 3.258938285739358838 |
| 7 | **3904** | 3.258913474021245450 |
| 8 | **12721** | 3.258855894814645255 |
| 9 | **41455** | 3.258847982729342977 |
| 10 | **135093** | 3.258841848015585433 |
| 11 | **440246** | 3.258841362306745556 |
| 12 | **1434689** | 3.258840818218376976 |
| 13 | **4675422** | (results table) |
| 14 | **15236456** | (results table) |
| 15 | **49653182** | (results table) |
| 16 | **161811813** | 3.258840755325536338 |

(`round2_kill_results.json` has the full d=1..16 table with exact checks.)

## 2. d=6 feasibility arithmetic

- `1197` fails: `1197·10^96 < 32588407547461085^6`.
- `1198` beats: `1198·10^96 > 32588407547461085^6`;
  `1198^{1/6} = 3.258938285739358838498309935539...`.
- Base Round-1 intermediate record `M=1120`:
  `1120^{1/6} = 3.222574778605177387139388643738... < B` **by a wide
  margin**; exact `1120·10^96 < 32588407547461085^6`.
  Threshold gap: `1198 − 1120 = 78` additional codewords.
- `M=1119`: root `3.222095050285577...`, gap 79; `M=1118` root
  `3.221614964573153...`; all strictly below `B`.
- These are intermediate integer records only; **no corridor movement**.

## 3. Product arithmetic (exact)

- **d5 M368 → d10:** `368^2 = 135,424 > 135,093` (d10 threshold) by 331;
  exact `135424·10^160 > B_NUM^10`. Only available once a d5 M368 witness is
  certified. Control `367^2 = 134,689 < 135,093` (below by 404), explaining
  Round-1 d10 M134,689.
- **d6 M1198 → d12:** `1198^2 = 1,435,204 > 1,434,689` (d12 threshold) by
  515; exact `1435204·10^192 > B_NUM^12`. Control
  `1197^2 = 1,432,809 < 1,434,689` (below by 1,880).
- **d6 M1120 controls:** `1120^2 = 1,254,400 < 1,434,689` (below by
  180,289); `1120^3 = 1,404,928,000 < 1,714,844,418 = threshold(d=18)`.
  Rate of every power remains `3.2225747786... < B`.
- **Dimension clarification:** `1198^2 = 1,435,204` is the square of a d=6
  code and therefore lives in **d=12**, not d=10 (strong-product dimension is
  additive). The d=10 squared-product object is `368^2=135,424` from d=5.
  `1198` is not a d=5 factor.

## 4. Why no sub-baseline lift can beat B (R2-4 kill)

**Exact product lemma.** If each factor satisfies
`M_i·10^{16d_i} < B_NUM^{d_i}` (i.e. `M_i^{1/d_i} < B`), then
`D = Σ d_i`, `M = ∏ M_i` obeys

`M·10^{16D} = ∏(M_i·10^{16d_i}) < ∏ B_NUM^{d_i} = B_NUM^D`

by exact integer multiplication of positive inequalities. Equivalently the
product rate `M^{1/D} = exp(Σ d_i log r_i / D) ≤ max_i r_i < B`.
All seed factors check this exactly, and so do the Round-2 carry-over
`M1119`, `M1120`: their every finite power stays below `B` (verified for
`k=1..5` in results).

The Round-1 lift ledger closes the multiplicative/twist/torus routes:
- pure strong products: geometric-mean bound above;
- automorphism twists `x→±x+b` and coordinate permutations: isometries,
  size unchanged; non-automorphism `a∈{2,3,4,5}` fail with explicit d5
  conflicts (and `a=6≡−1` is an automorphism);
- weighted blow-up on an **independent base**:
  `W(A) ≤ α_d α_e`, rate `≤ max(α_d^{1/d}, α_e^{1/e})`, product-bounded;
- general-base uniform blow-ups: clique/ambient constraints kill explicit
  small instances (`(5,1,w≥1)`: `32>3`; `(1,2,w=5)`: `35>α_3=33`;
  `(1,1,w=2)`: `4>3`; `(2,2,w=2)`: `16>10`), but the crude ceiling
  `((7/2)^d α_e)^{1/(d+e)}→3.5>B` is **not** a universal kill — recorded
  honestly, not overclaimed;
- continuous torus packings: `floor(2x)` / reverse `x/2` give exact
  cardinality-preserving equivalence with `Z7^d`; cannot exceed `α_d`;
- Polak–Schrijver 382 in `C_{108,382}^5`: ratio `191/54>7/2`, maps to
  `C_{2,8}^5`, not `C7^5`; killed as a lift;
- Bohman–Holzman/Zhu good boxes: complement-specific, C7 analogue rate `→2`.

**Consequence:** starting from any sub-baseline material (M1119/M1120 or
seeds), no pure product, isometric twist, torus re-encoding, or
independent-base blow-up can move the corridor. A baseline improvement must be
a **genuinely non-multiplicative new construction** or a direct record
improvement reaching `M ≥ 1198` at d=6 (or `M ≥ 368` at d=5 for the shortest
ceiling gain). Where a lift is realized as an independent set in a larger
dimension, it is bounded by the ambient `α(C7^D)`; no multiplicative closure
of sub-baseline factors crosses `B`.

## 5. Observed Round-2 candidate comparison (at script time)

Three JSONs were present and inspected read-only; all exact two-method
verified (forward 2^d box disjointness + direct cyclic pairwise):

| witness | d | M | sha256 | root | beats B? | threshold gap |
|---|---:|---:|---|---|---|---:|
| common/base/witness_d6_M1119.json | 6 | 1119 | (results) | 3.2220950503 | **No** | 79 below |
| common/base/witness_d6_M1120.json | 6 | 1120 | `ed86c4fe…` | 3.2225747786 | **No** | 78 below |
| pod1_d6_push/START_d6_M1120.json | 6 | 1120 | (results) | 3.2225747786 | **No** | 78 below |

`observed_round2_summary.best_verified_candidate = M1120` (not a baseline
beat). No Round-2 witness with `M>1120` existed at script time. Any new
candidate must be exact-verified and satisfy `M·10^96 > B_NUM^6` (i.e.
`M≥1198`) before any corridor movement; an M=1121..1197 is a new intermediate
integer record only.

## 6. Kill/blocker ledger (concise)

| family | exact arithmetic | verdict |
|---|---|---|
| d6 M1120/M1119 | roots 3.22257…/3.22209… < B; M≥1198 required | intermediate only |
| d5 M368 → d10 | 368²=135,424 > 135,093 | valid only after d5 M368 |
| d6 M1198 → d12 | 1198²=1,435,204 > 1,434,689 | valid only after d6 M1198 |
| d5 M367² → d10 | 134,689 < 135,093 | sub-baseline |
| d6 M1120² / ³ | 1,254,400 < 1,434,689; cubic < threshold d18 | sub-baseline |
| sub-baseline product closure | `∏(M_i10^{16d_i}) < B_NUM^D` | structurally cannot beat B |
| non-multiplicative / direct | no claim here | only remaining route |

No closed upper-bound bucket (1–37) is proposed or revived. All exponent
comparisons above are exact integer checks recorded in
`round2_kill_results.json`; roots are display-only Decimal values.
