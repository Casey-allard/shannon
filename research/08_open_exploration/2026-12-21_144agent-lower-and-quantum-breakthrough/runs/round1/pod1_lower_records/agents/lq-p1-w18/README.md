# lq-p1-w18 — d=8 lower-bound records (SA/PT assignment)

**Agent:** `lq-p1-w18` (Pod 1, `pod1_lower_records`, Round 1)
**Assignment:** d=8 simulated annealing / parallel tempering for explicit
zero-conflict integer codes in `Z_7^8`.
**Campaign:** 2026-12-21 lower-bound / quantum 144-agent campaign.

## Headline result (honest status)

| item | value |
|---|---|
| **Best verified M at d=8** | **12143** (= the read-only seed, re-verified; **not** a new record) |
| New zero-conflict witness with M > 12143 | **none found** |
| New witness file `witness_*.json` | **none written** (no new record exists to claim) |
| Seed verified zero-conflict, two methods | **yes** — big-int bitmask dilation **and** direct cyclic Chebyshev |
| Seed maximal in `Z_7^8` | **yes** — 0 empty points with conflict count 0 (18,143,337... see output.json) |
| Exact single-fiber improvements | **none** — all 34 small residual fibers solved by exact MILP have MIS = current slice size |
| Certification vs baseline `3.2588407547461085` | not beaten; d=8 needs M >= 12721 (and intermediate integer record needs M >= 12144) |
| `status` | `computer-assisted (exact arithmetic)` — exact verification + exact negative local evidence; **no new record** |

**SA/PT production search was NOT run to completion.** The session was
interrupted by a harness restart before the annealer ran; what is on disk is
(a) the exact two-method verification and conflict-structure analysis of the
seed, (b) a full fiber decomposition with exact small-fiber saturation, and
(c) benchmarks of the proposed SA/PT primitives (bitset-plane query engine,
separable convolution, dense updates). The honest conclusion is: *no
SA/annealing improvement >12143 was found or is claimed; best verified M
remains 12143.*

## Exact evidence

### 1. Seed verification (read-only input; not a candidate record)

`seeds/d8_M12143.txt` (12145 lines: 2 comment lines + 12143 coordinate lines),
SHA-256 `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`.

Two independent exact deterministic checks in `z7lib.py`:

* **Method (i) — big-integer bitmask dilation** (`bitmask_verify`): build the
  7^8-bit occupancy integer, dilate it by ±1 in each of the 8 cyclic
  coordinates with exact big-integer shifts/AND/OR using precomputed cell
  masks, then test `occupancy & dilation == occupancy`. PASS.
* **Method (ii) — direct cyclic-coordinate Chebyshev test** (`direct_verify`):
  chunked pairwise `min(|Δ|, 7−|Δ|) ≤ 1` test over all coordinates and pairs,
  plus range/duplicate checks. PASS.

Run: `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error final_evidence.py`
(also `analyze_seed.py`). Captured in `output.txt` / `output.json` /
`analysis_seed.txt`.

### 2. Conflict structure of the seed

Exact separable integer sliding-window convolution over `Z_7^8`
(`hist_conf.py`, `final_evidence.py`):

* occupied points all have closed-neighborhood occupancy 1; energy
  (conflicting pairs) = **0**;
* **empty points with conflict count 0: 0** → the seed is a *maximal*
  independent set, so no point can be added directly;
* empty points with conflict count 1: **2194** (single-conflict plateau
  candidates); conflict count 2: 41279;
* full histogram in `output.json` / `hist_conf.txt`.
* `translation e_j invariance = 0/12143` for every j (no translational
  symmetry).

### 3. Fiber decomposition and exact saturation of small fibers

`structure*.py`, `fiber_analysis.py`: grouping by the first three coordinates
`(x0,x1,x2)` gives a 67-vertex base in `Z_7^3`; each fiber over the last 5
coordinates is an independent set in `C_7^⊠5`:

* slice-size histogram: `{8: 29, 26: 5, 341: 5, 359: 25, 367: 3}`, sum = 12143.
* 6 translation-normalized slice orbits (`structure2.txt`).
* For each base triple we computed the allowed suffix region in `Z_7^5`
  (candidates not conflicting with any neighboring fiber), then solved the
  induced maximum independent set **exactly** with HiGHS MILP
  (`scipy.optimize.milp`, `mip_rel_gap=0`) on every fiber with allowed region
  size ≤ 60 (`fiber_solve.py`, `final_evidence.py`):
  * 29 fibers with current size 8, allowed 8 or 16 → **MIS = 8** for all;
  * 5 fibers with current size 26, allowed 43 → **MIS = 26** for all;
  * **34/34 saturated; no single-fiber improvement; no M ≥ 12144 from
    single-fiber release.**
* Larger fibers (341/359/367 with allowed 11,619–16,807) were not solved to
  exactness; the 3 size-367 fibers have allowed = full `Z_7^5`, so improving
  them would require a d=5 set of size > 367 (outside this agent's assignment).

### 4. SA/PT primitives benchmarked (`bench.py`, `bench2.py`, `bench3.py`)

On the loaded machine (heavily oversubscribed by concurrent campaign agents,
load average ~140), measured:

* separable full conflict convolution over 7^8: **0.48 s**;
* dense uint16 fancy-index neighborhood update (6561 entries): **265 µs**
  (memory-latency bound);
* 4+4 bitset-plane representation (`planes[hi]` = 2401-bit int over low
  coordinates): one closed-neighborhood count query `count_at` warm **~10.6 µs**
  (2,401-bit AND + popcount over 81 planes); point toggle updates a single
  plane int (**O(1)**);
* 5+3 or 3+5 splits were slower under load; 4+4 is the chosen layout.
* The SA fixed-M move `p -> q` (`q` sampled from the closed neighborhood of
  `p`) has exact energy delta `cq - cp` using two `count_at` queries, i.e.
  ~21 µs/proposal warm, with O(1) plane updates — intended engine for
  constrained fixed-M annealing and plateau walks. `debug_bitset.py` confirms
  `count_at` reproduces the exact conflict count on all seed points.

## Files

Scripts (all runnable with the pinned interpreter prefix):
`z7lib.py` (exact two-method verifier + witness writer),
`analyze_seed.py`, `structure.py`, `structure2.py`, `hist_conf.py`,
`fiber_analysis.py`, `fiber_solve.py`, `final_evidence.py`,
`bench.py`, `bench2.py`, `bench3.py`, `debug_bitset.py`.

Captured outputs: `output.json`, `output.txt`, `analysis_seed.txt`,
`structure.txt`, `structure2.txt`, `hist_conf.txt`, `fiber_analysis.txt`,
`fiber_solve.txt`.

No `witness_*.json` is present because no new zero-conflict code with
M > 12143 was found; the seed is a read-only input and is not a candidate.

## Falsifier

Re-run `final_evidence.py`: (1) either exact verifier failing on the seed, or
(2) `fiber_solve.py` reporting `MIS > cur` on a small fiber; or produce any
zero-conflict `Z_7^8` witness with M ≥ 12144 (format `WITNESS_FORMAT.md`) to
refute "no new record found".

## Closed-bucket check

This is a constructive finite discrete lower-bound verification/search, not an
upper-bound proposal: no closed bucket 1–37 (spectral / entropy / conic /
Haemers / NPA engines) is invoked or revived, and no asymptotic bound is
claimed. `closest_buckets: []`.
