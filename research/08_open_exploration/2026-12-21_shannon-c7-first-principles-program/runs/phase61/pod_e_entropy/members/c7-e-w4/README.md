# c7-e-w4 — Phase 61: D153 record verified; all swaps/edits/permutation SA find no lower Rφ

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 61; same roster) |
| Target | verify D153 n12 Rφ record; all66 swaps, all288 single-entry edits, permutation hillclimb/SA; seek below `.565016543052` or ≤0; validate any new best |
| Status | **No Rφ below record, no Rφ≤0.** D153 baseline independently verified exact: rank4, hitting bad0/2400, **D153**, Rφ **`.5650165430524439`**, R2 `.3432971489908172`, R_J `.257369186785597`, R_full `−.147573449896414`, E4.034708077850. **All66 swaps** evaluated (min grid Rφ `.565023006027` = baseline grid value; no swap improves). **All288 single-entry edits:** rankfail0, hitfail183, **105 feasible** evaluated; min grid Rφ `.565023006027`; no edit improves. Greedy permutation hillclimb: 0 improving swap neighbors (baseline order is local min). SA: 10 restarts×120 swap trials (1210 trials) best grid `.565023006027`, no improvement. EOH out of scope; corridor unchanged. |

## 1. Baseline verification

Loaded D153 RREF rows from Phase61 brief/Phase60 synthesis:
`[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],
[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]`.
RREF rank4; brute hitting 0 bad/2400; D=K⊥∩{0,±1}^12 via MITM6+6 gives
**D153**; exact scalar φ trie gives **Rφ=.5650165430524439**, R2
`.3432971489908172`, R_J `.257369186785597`, R_full `−.147573449896414`,
matching Phase60 record `.565016543052` to 1e−12. `scripts/01_D153_search.py`,
`outputs/D153_search.json`.

## 2. Neighborhood scans

### All66 coordinate swaps
Hitting/rank/D invariant; order-dependent Rφ/R2/RJ/Rfull. All66 evaluated
(grid φ10001). Minimum grid Rφ `.56502300602676`; baseline grid value is the
same `.56502300602676` (exact baseline .565016543052; grid offset +6.46e−6).
No swap lowers Rφ; no Rφ≤0. D remains153 all.

### All288 single-entry edits
4×12×6 alternatives; canonicalize/rank; rankfail **0**; hitting fail **183**;
feasible **105** evaluated. Minimum grid Rφ `.56502300602676`, again no
below baseline; no negative. Full rows/values in `outputs/D153_search.json`.

### Permutation hillclimb/SA
- Best-improvement swap hillclimb from identity: **0 improving neighbors**
  (baseline order is a local minimum under all66 swaps), path length0.
- SA: 10 random-permutation restarts ×120 swap moves = **1210 trials**,
  temperature .005→.0002; best grid Rφ `.56502300602676` (identity/equal),
  no permutation below baseline exact record. No Rφ≤0.
- No new best candidate; all swaps/permutations retain D153/hitbad0; edits
  feasible candidates all above.

## 3. Coverage/status

Complete all66 swaps + all288 edits (105 feasible) + exhaustive best-swap
hillclimb +1210 SA permutation trials from baseline D153; exact baseline
validation. Total elapsed ~31.0s. No Rφ below `.565016543052` or ≤0; no
new best. Search over permutations/one-entry edits only (no global proof;
Grassmannian huge). No uniform proof; no unconditional Θ claim; EOH out of
scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_D153_search.py` → `outputs/D153_search.json`, `.log`
Read-only inputs: Phase60/61 D153 rows and record values. Only this member
dir written; no pycache; no git.
