# p3-w14 — Round-2 T-4 independent zero-shared-code verification

**Agent:** p3-w14 · **Pod:** pod3_globald · **Workstream:** t4_globald · **Round:** 2
**Status:** finite-level verification only (`is_candidate: false`, `gate_passed: false`).
**No Θ(C₇) bound, no all-d theorem, no corridor movement.**

Environment: Python `3.15.0`, NumPy `2.5.4`, `CUDA_VISIBLE_DEVICES=""`,
`PYTHONDONTWRITEBYTECODE=1`, `python3 -B -W error`. Frozen gate
`checks/verify_candidate.py` version `2026-12-20-v7`, SHA-256
`428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`.
All records were loaded directly from authoritative repo/campaign paths; no
teammate module or evaluator was imported by `script.py`.

Reproduce:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`script.py` writes `verification.json` and the captured `fresh_*` candidate
artifacts in this directory, then prints the identical JSON object to stdout
(`output.json`). Exit 0, stderr empty, runtime about 7 s.

## 1. Corrected records — hashes, parsing, uniqueness, exact independence, Parseval

The two corrected d=6 M=1118 text files contain one leading `#` comment line
each; comments are skipped and all 1118 six-coordinate rows are parsed with
strict 0..6 coordinates (no silent mod-7 reduction). Exact integer independence
uses base-7 neighbor membership at all `3^d` shifts `{0,+1,-1}^d mod 7`;
FFT autocorrelation `ifftn(|fftn(x)|^2).real` is rounded at the same shifts and
compared cell-by-cell with the exact integers.

| record | d | M | SHA-256 matches | '#' comment lines | unique | exact adjacent pairs | exact nonzero shift hits | FFT residual (3^d shifts) | FFT vs exact mismatches | Parseval rel. err | bias max│x̂│/M | argmax mode |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| M108_d4 | 4 | 108 | yes | 0 | 108 | 0 | 0 | 2.842170943040401e-14 | 0 | 0.0 | 0.6846130347527161 | [0,1,6,3] |
| M367_d5 | 5 | 367 | yes | 0 | 367 | 0 | 0 | 1.7053025658242404e-13 | 0 | 0.0 | 0.6740633834483571 | [0,1,3,6,1] |
| **M1118_d6 stage25** | 6 | 1118 | yes (`44dc8835…`) | 1 | 1118 | 0 | 0 | 6.821210263296962e-13 | 0 | 1.1102230246251565e-16 | **0.6438110947933214** | [0,3,6,6,0,6] |
| M1118_d6 cycle2 | 6 | 1118 | yes (`e66ea058…`) | 1 | 1118 | 0 | 0 | 2.2737367544323206e-13 | 0 | 0.0 | 0.6510902705903292 | [0,3,6,6,0,6] |
| M1118_d6 sprint25 alias | 6 | 1118 | yes (`24459b31…`) | 1 | 1118 | 0 | 0 | 6.821210263296962e-13 | 0 | 1.1102230246251565e-16 | 0.6438110947933214 | [0,3,6,6,0,6] |
| M1118_d6 chiral JSON | 6 | 1118 | yes (`0bbc6ad0…`) | n/a JSON | 1118 | 0 | 0 | 6.821210263296962e-13 | 0 | 1.1102230246251565e-16 | 0.6438110947933214 | [0,3,6,6,0,6] |
| M3670_d7 | 7 | 3670 | yes (`6c167dea…`) | n/a JSON | 3670 | 0 | 0 | 1.3642420526593924e-12 | 0 | 0.0 | 0.7405813207414514 | [3,6,0,0,0,0,0] |
| M3686_d7 | 7 | 3686 | yes (`a03c2231…`) | 0 | 3686 | 0 | 0 | 2.2737367544323206e-12 | 0 | 0.0 | 0.6924822313683227 | [0,0,0,0,0,1,3] |
| M1109_d6 superseded | 6 | 1109 | yes (`57cf1b4d…`) | 0 | 1109 | 0 | 0 | 2.2737367544323206e-13 | 0 | 0.0 | 0.6791843032152293 | [0,0,0,0,0,3] |

Every record passes: SHA-256 matches the expected source digest, M matches,
all coordinates are integers in 0..6, all points are unique, exact integer
adjacent pairs = 0 with max nonzero-shift count 0, FFT agrees with exact
integer autocorrelation at every one of the `3^d` shifts (0 mismatches), the
rounded inverse-FFT sum over all `7^d` cells equals `M²` (difference 0), DC
coefficient equals M, and Parseval `Σ|x̂|² = 7^d M` holds within `1.11e-16`.
For `M3670_d7` the max FFT rounding residual over all `7^d` cells is
`1.8189894035458565e-12` (vs `1.3642420526593924e-12` over the `3^d` neighbor
shifts); see the scope note in §2.

### Corrected d=6 M=1118 relations (SYNC_01 E3 reproduced)

- `d6_stage25_1118.txt` and `d6_stage25_1118_cycle2.txt` are **two distinct**
  zero-conflict sets: intersection **718**, union **1518**, 400 points only in
  each. Both independent, both size 1118.
- `d6_stage25_1118.txt`, `d6_stage25_sprint25_1118.txt`, and
  `d6_chiral_1118_champion.json` (`vertices`) have **identical ordered point
  lists** and identical point sets (intersection 1118, union 1118). The txt
  comment line records extraction from the JSON champion.
- Old `seed_d6_1109.txt` is a valid zero-conflict set of size 1109; its
  intersection with corrected stage25 is **12**, union **2215**.
- SYNC_01 E3 checks: all true.

## 2. Corrected canonical Fourier statistics and disagreement vs lead/teammates

Independently recomputed definitions: unnormalised `x̂ = fftn(1_I)` on `Z_7^d`;
`b(χ)=#{j: χ_j∈{3,4}}`; non-principal mass excludes `χ=0`; heavy `b=1` modes
are `|x̂|/M ≥ 0.25`; F₇ rank of heavy modes via own Gaussian elimination;
`L4_nonp=Σ_{χ≠0}|x̂|⁴/M⁴`; `L6_nonp=Σ_{χ≠0}|x̂|⁶/M⁶`; spectral entropy
deficit `(log(7^d−1)−H)/d` with `p=|x̂|²/Σ_{χ≠0}|x̂|²`; size deficit
`log7−logM/d`.

Corrected canonical margin values (minimum bias over records at each d):

| d | records | min bias |
|---|---|---:|
| 4 | M108 | 0.6846130347527161 |
| 5 | M367 | 0.6740633834483571 |
| 6 | M1118 stage25 (0.6438110947933214), M1118 cycle2 (0.6510902705903292) | **0.6438110947933214** |
| 7 | M3670 (0.7405813207414514), M3686 (0.6924822313683227) | **0.6924822313683227** |

Comparison against the lead and teammates (all exact integer/string fields
match; no exact mismatches):

| reference | exact fields compared | mismatches | float fields | max abs float discrepancy | location |
|---|---:|---:|---:|---:|---|
| `runs/round2/pod3_globald/lead_corrected_benchmark.json` | 35 | 0 | 45 | **1.7763568394002505e-15** | M3686_d7 `l4_nonprincipal` |
| `p3-w01/corrected_benchmark.json` | 50 | 0 | 20 | **2.2673042408208516e-18** | M1118_d6 `parseval_relative_error` |
| `p3-w02/output.json` (`canonical_records`) | 55 | 0 | 30 | **8.881784197001252e-16** | M3686_d7 `l4_nonprincipal` |
| `p3-w20/output.json` (`summary_table`) | 70 | 0 | 21 | **0.0** | — |

Scope note (not a disagreement): p3-w02 and p3-w20 compute the max FFT
rounding residual over **all `7^d` cells**; p3-w01 and p3-w23 report the max
over the **`3^d` neighbor shifts**. For `M3670_d7` these are respectively
`1.8189894035458565e-12` (all cells) and `1.3642420526593924e-12` (3^d
shifts), a difference of `4.547473508864641e-13`; each reference matches our
same-scope value. All other float discrepancies are at float64 round-off
level (max `1.78e-15`). Every exact field — d, M, SHAs, comment counts,
uniqueness, adjacency, heavy-mode counts/ranks/mode sets, F₇ ranks, argmax
modes — matches.

## 3. Fresh audit of every T-4 gate candidate found

Scanned `runs/round2/t4_globald/contrib/*/candidates/*`; three candidates were
present and had complete manifests at audit time. For each we reran
`evaluate.py` fresh (capture in `fresh_<id>.output.json`) and reran the current
frozen `checks/verify_candidate.py` v7 fresh into `fresh_<id>.gate_result.json`
(only writes inside this directory), then compared shipped records and
independently recomputed each metric from our own coordinates.

| candidate (owner) | metric | fresh evaluator | fresh gate v7 | shipped output vs fresh | shipped gate vs fresh | independent metric recomputation | flags |
|---|---|---|---|---|---|---|---|
| `T4-SHEARER-TC-1118` (p3-w06) | `shearer_bregman_tc_per_coord` | exit 0, 0.18 s | **passed true, 21/21, failed []** | exact JSON equal, max diff 0.0 | key fields equal, IDs match, 0 check mismatches (runtime observed volatile only) | TC(U)/d recomputed from own coordinates: d4 0.08212801571609907, d5 0.07153620970583, d6 0.08218899396220121, d7 0.07750629892505577; **max abs diff 0.0** on values and all per-code TC/H terms | no overclaim; `submission.json` missing at audit time |
| `T4-ENTROPY-FOURIER` (p3-w18) | `entropy_clique_slack_per_coordinate` | exit 0, 0.07 s | **passed true, 21/21, failed []** | exact JSON equal, max diff 0.0 | key fields equal, IDs match, 0 check mismatches | m_d=log(7/2)−log(M)/d independently: d4 0.08223016171431308, d5 0.07169059888445384, d6 0.08288019287619397, d7 0.07957766303397262; **max abs diff 1.1102230246251565e-16** (values and per-code) | no overclaim; stale `gate v6` string in `manifest.json` while live gate v7 passes |
| `T4-BOHR-LINF-1118` (p3-w23) | `t4_bohr_linf_bias_corrected_1118` | exit 0, 1.63 s | **passed true, 21/21, failed []** | exact JSON equal, max diff 0.0 | key fields equal, IDs match, 0 check mismatches | biases recomputed: d4 0.6846130347527161, d5 0.6740633834483571, d6 0.6438110947933214, d7 0.6924822313683227; **max abs diff 0.0**; all 6 pinned data copies match source SHA-256 and ordered coordinates | no overclaim; stale `gate v6` strings in README/manifest; `submission.json` missing at audit time |

Candidate detail notes:

- All three candidate directories were unchanged by our fresh runs (file
  set, sizes, mtimes, and SHA-256 identical before/after; no `__pycache__`
  created); our fresh runs wrote only into this p3-w14 directory.
- `T4-SHEARER-TC-1118` has a valid manifest/evaluate/output/gate_result and
  README at audit time, but no `submission.json` file inside the candidate
  directory (worker-level submission may exist elsewhere); this is a packaging
  note only, not a numeric or gate problem.
- `T4-BOHR-LINF-1118` likewise has no candidate-directory `submission.json`;
  its six copied data files under `data/` all match authoritative sources
  (SHA-256 and ordered coordinate lists). Its README still says gate v6 in
  places while shipped `gate_result.json` and our fresh rerun are v7.
- `T4-ENTROPY-FOURIER` README is updated to v7; only its manifest claim text
  still says "gate v6". It explicitly states numerical only / open target not
  proved. No candidate claims an all-d theorem or Θ(C₇) bound; all carry
  finite-level disclaimers. `overclaim_flags = []` for all three.
- The only difference between shipped and fresh gate records is the volatile
  `runtime.within_60_seconds` observed elapsed time (e.g. T4-BOHR shipped
  6.149573 s vs fresh ~1.88 s); passed/required flags and every deterministic
  observed value match.

## 4. What is proved, what is only numerical, what is killed

- **Exact / computer-assisted:** SHA-256 provenance, parsing/comment handling,
  coordinate domain, uniqueness, exact integer zero-conflict independence over
  all `3^d` shifts, equality of the alias files, intersection/union relations,
  F₇ ranks, and candidate data-copy integrity.
- **Float64 numerical:** Fourier biases, L4/L6, entropy, Parseval residuals,
  FFT autocorrelation rounding residuals, and the entropy/Shearer metric
  tolerances; all checked at finite level on fixed records.
- **Killed / refuted:** nothing new is killed here. This audit confirms the
  corrected benchmark and candidate records; it does not assert any candidate
  is a proof or survivor. All three T-4 candidates remain gate-only
  finite-level diagnostics.
- **Not proved:** any all-d obstruction below `(3/7)^d`, any Θ(C₇) bound, or
  any global-in-d theorem.

## Files

`script.py`, `output.json`, `verification.json`, `submission.json`, `README.md`,
and captured fresh reruns
`fresh_T4-SHEARER-TC-1118.{output,gate_result}.json`,
`fresh_T4-ENTROPY-FOURIER.{output,gate_result}.json`,
`fresh_T4-BOHR-LINF-1118.{output,gate_result}.json`.

## Falsifier

Any exact adjacent-shift hit, duplicate point, SHA-256 mismatch, Parseval
violation >1e-9 relative, FFT-vs-exact autocorrelation mismatch, Fourier/
canonical-stat discrepancy beyond the stated maxima, or fresh candidate
output/gate inconsistency would falsify this verification record. None was
found; only stale `gate v6` documentation strings and missing
`submission.json` files in two candidate directories were flagged.
