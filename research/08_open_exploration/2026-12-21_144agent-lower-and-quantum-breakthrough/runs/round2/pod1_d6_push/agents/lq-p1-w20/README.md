# lq-p1-w20 — Round 2 (R2-1 / task-29): d=6 fiber-lift / catalyst deconstruction from M=1120

**Pod:** `pod1_d6_push` · **Agent:** `lq-p1-w20` · **Round:** 2 · **Tree:** `tree-cf3b9aaf4be9b9c1`
**Best verified M (d=6): 1120** — the read-only START witness only. **No verified witness with M>1120 was found.**
**Status:** `computer-assisted (exact arithmetic)` for the M=1120 verification and exact slice/pair negative results; search for M>1120 is a **negative numerical result**, not an optimality proof.

## Verification of the START witness (two independent exact methods)

Input (read-only): `runs/round2/pod1_d6_push/START_d6_M1120.json` (witness_id `lq-p1-w09-d6-M1120-lns-v1`)
SHA-256: `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`
d=6, M=1120, distinct points in `[0,6]^6`.

* **Method A — exact big-integer bitmask** (`d6_tools.verify_bitmask`, Python int over `7^6=117,649` bits; Minkowski sum `S+{-1,0,1}^6 mod 7`): `popcount(S)=1120`, `popcount(S∩(S+{-1,0,1}^6))=1120`, conflicts=0, ok=true.
* **Method B — direct cyclic-coordinate/Chebyshev test** (`d6_tools.verify_direct`, exact int16 numpy, all unordered pairs): `conflicts=0`, ok=true.
* Receipt: `output.json` / `output.txt` (written by `finalize_verify.py`). **No new witness file is saved because no M>1120 candidate exists.**

## Fiber-lift / catalyst deconstruction (exact)

**k=1 (coord 0) 7-fiber ring in Z7^5.** Slices `T_a = {tail : (a,tail) ∈ S}`, a=0..6, each an independent set in Z7^5; adjacent slices `T_a,T_{a+1}` are cross-independent (equivalently `T_a ∪ T_{a+1}` is an independent set in Z7^5). Sizes:

`|T_0..T_6| = [197, 145, 208, 84, 213, 122, 151]`, sum = **1120**.
Adjacent sums `|T_a|+|T_{a+1}| = [342, 353, 292, 297, 335, 273, 348]` (all ≤ 367; note `M = 1/2 Σ adjacent sums`).
Allowed-region sizes `A_a = Z7^5 \ N(T_{a-1}∪T_{a+1})`: `[1271, 674, 1524, 341, 1850, 375, 535]`.

**Exact single-slice optimality (`slice_max_ind.py`, MILP via SciPy/HiGHS):** for every a=0..6, the maximum independent-set size of the allowed region equals the current slice size: `α(A_a) = |T_a| = [197,145,208,84,213,122,151]` (all 7 solved `Optimal`, node count 1, ~0.9–10.3 s each). Hence no single-slice replacement (with all other slices fixed) can improve M.

**Single-fiber/prefix extension tests (exact):** single-point addition candidates per coord-0 slice = `[0,0,0,0,0,0,0]`; for the k=2 prefix decomposition (all 49 prefixes of `Z7^2` occupied, tails in `Z7^4`, sizes 7–39) single-tail addition candidates = 0 for all 49 prefixes. The seed is saturated for all single-point additions at both decompositions.

**k=2 / k=3 / k=4 decomposition facts:** prefix k=2: 49 distinct prefixes (all occupied), 49 distinct tail sets, group sizes 7–39. k=3: 334 distinct prefixes, 298 distinct tail sets, sizes 1–8. k=4: 958 distinct prefixes, 83 distinct tail sets, sizes 1–2. No shared catalyst/fiber product structure at k≥2 (every prefix has a distinct tail set), unlike the R1 d=8 seed; the only clean fiber decomposition is the coord-0 7-ring above.

**Exact pair-slice optimization (`pair_opt.py`):** fix outer neighbors `T_{a-1}, T_{a+2}`; any feasible replacement of `(T_a,T_{a+1})` corresponds to an independent set `U ⊆ B = (Z7^5\N(T_{a-1})) ∪ (Z7^5\N(T_{a+2}))`, so optimum = α(B). MILP results (captured `output/pair_opt.json`):
| pair | current | |B| | α(B) result | status |
|---|---:|---:|---|---|
| (0,1) | 342 | 3065 | **342** | Optimal |
| (1,2) | 353 | 7303 | none | time limit (no incumbent) |
| (2,3) | 292 | 3002 | **292** | Optimal |
| (3,4) | 297 | 4035 | incumbent 161.0 | time limit |
| (4,5) | 335 | 7630 | none | time limit |
| (5,6) | 273 | 1954 | **273** | Optimal |
| (6,0) | 348 | 5104 | incumbent 184.0 | time limit |

For the 3 pairs solved to optimality, α(B)=current pair sum → no improvement; the other 4 pairs are unresolved (incumbents below current; not optimality proofs). **No pair improvement found.**

## LNS / structured perturbation negative search

Own LNS implementation `lns_d6.py` (precomputed `Z7^6` neighborhood table; ball, random-k, local, and coord-0 slice/adjacent-slice release moves; greedy refill; sideways moves accepted). From M=1120:
* 6 parallel seeds (`run_batch.sh 101..106`), 180 s each: 16,311 / 15,380 / 15,403 / 16,642 / 16,596 / 15,529 iterations; **gains=0, best M=1120** for all six (logs `output/lns_r2s101..106.txt`).
* Earlier smoke/bench runs (seeds 1–3) also ended at best M=1120 with 0 gains.
* No witness JSON with M>1120 was produced.

## Threshold accounting

Certified baseline `3.2588407547461085`; d=6 minimal integer packing to beat it is **M≥1198**. M=1120 is below both the intermediate-improvement threshold (M≥1121) and the baseline threshold; it equals the START seed. **No new record is claimed; no corridor movement.**

## Files

Scripts:
* `d6_tools.py` — load/encode START, exact bitmask + direct verifiers, witness JSON writer (`WITNESS_FORMAT discrete_z7`), optional `Z7^6` neighbor table.
* `finalize_verify.py` — final exact verification of START + structure/saturation + pair/LNS summary; writes `output.json`, `output.txt`.
* `analyze_m1120.py`, `analyze_structure.py`, `slice_regions.py` — exploratory decomposition/slice/region analysis.
* `slice_max_ind.py` — exact MILP max-independent-set per single-slice allowed region (α(A_a)=|T_a|).
* `pair_opt.py` — exact MILP pair-slice optimization α(B) (results in `output/pair_opt.json`).
* `lns_d6.py`, `run_batch.sh` — randomized LNS (own implementation) and 6-seed batch runner.

Outputs / data:
* `output.json`, `output.txt` — exact verification + negative-search receipt.
* `output/pair_opt.json` — pair MILP results (exact for pairs (0,1),(2,3),(5,6); time-limited for others).
* `output/lns_r2s101.txt` … `lns_r2s106.txt` — captured LNS logs (all best M=1120, gains=0).

## Falsifier

Re-run `finalize_verify.py`: a non-self conflict reported by bitmask (`intersection>1120`) or direct test (`conflicts>0`) refutes the START verification. Any explicit 0-conflict `Z7^6` witness with M≥1121 refutes the "no improvement found in this seat's search" statement (M≥1198 would beat the certified baseline). Re-running a stochastic LNS with a different outcome or extending the time-limited pair MILPs to optimality does not refute the recorded negative search; producing a larger feasible 7-ring / catalyst / alternative lift does.

## Closed-bucket check

Closest buckets: 19 and 35 (not used). This is a direct constructive discrete independent-set / fiber-ring and tail-lift search for the Pod 1 lower-bound mission; it does not revive any closed upper-bound bucket (1–37), POD1C, T4-SHEARER-TC-1118, or single-vertex P3 local-field variance floor.

## Blockers

M=1120 is locally saturated: exact single-slice optimum equals current for all 7 coord-0 slices; no single-point additions at k=1 or k=2; LNS (~96k iterations across 6 seeds + earlier runs) found no gain; only 3/7 exact pair optimizations completed (others hit time limits). Further improvement requires a genuinely different 7-ring / multi-slice redesign or a stronger global solver.
