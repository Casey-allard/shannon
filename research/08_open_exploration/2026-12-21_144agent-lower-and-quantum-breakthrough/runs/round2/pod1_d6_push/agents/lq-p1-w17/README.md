# lq-p1-w17 — Round-2 d=6 push from START_d6_M1120 (pod1_d6_push)

Agent: `lq-p1-w17` (direct worker, Pod 1 Round-2 `pod1_d6_push`, task-29, tree tree-cf3b9aaf4be9b9c1).
Assignment: exact star-exchange sweep + LNS/tabu from the d=6 M=1120 witness
(`runs/round2/pod1_d6_push/START_d6_M1120.json`, sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`);
target M=1121..1198 (M>=1198 beats the certified baseline `3.2588407547461085`).

## Headline (honest)

- **Best exactly verified d=6 M on disk: 1120 — the START witness only. No set of size > 1120 was found.**
  `witness_d6_M1120_baseline_reverified.json` is a byte-identical copy of the
  read-only START witness (sha256
  `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`), re-verified here:
  it is **NOT a new record** and **NOT** a certified-baseline improvement
  (`1120 < 1198`; `1120^(1/6) = 3.222574778605 < 3.2588407547461085`).
- **Exact negative (completed): exhaustive star-exchange sweep from M=1120.**
  For *every* distinct conflict set `R = C(p)` that occurs for a non-occupied
  candidate `p` (all `p` with `forb(p) in 1..19`, the full possible range since
  max forb = 19), the exact maximum gain
  `max_{X' subseteq X_R independent} (|X'| - |N_R(X')|)` is **0**.
  112,018 distinct R-sets tested (r=1..19); max gain 0 in every size class.
  Hence **no improving star exchange of any order exists from the M=1120 seed**
  (no `R = C(p)` can be repacked to strictly more points).
- **LNS/tabu was NOT run.** The search loop was being prepared when the
  Round-2 wrap-up "STOP launching new searches" order arrived; only the
  neighbourhood-table utility (`nbrtable.py`) was written (and is not needed
  for any claim above). No M>1120 witness exists from this agent. No claim
  beyond the exact star-sweep negative and the M=1120 re-verification is made.

All runs used the mandated environment lock:

```bash
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```

## Files

| file | role |
|---|---|
| `z7lib.py` | d=6 library: witness/seed loader, base-7 encode/decode, exact dense forbidden-count builder (separable 3-point cyclic rolling sums), fast flat-index neighbourhoods `Nbr` (729 offsets), exact extra-gain branch & bound `extras_max_gain`, compatibility bitmasks |
| `analyze_seed.py` | diagnostics on the M=1120 START witness (histogram, exclusives, slice counts, update benchmark) |
| `star_sweep_full.py` | **exhaustive star-exchange gain sweep** over every distinct `R=C(p)` for every non-occupied `p` (r=1..19) |
| `verify_witness.py` | independent two-method exact verifier for d=6 witnesses (row-level big-integer bitmasks; direct cyclic Chebyshev pairwise test) + exact threshold comparison |
| `nbrtable.py` | utility to build a 117649×729 int32 flat neighbourhood table (343 MB) for the planned LNS speedup; written but **not run** and unused by any claim |
| `work/analyze_seed.out`, `work/seed_diagnostics.json` | captured diagnostics |
| `work/star_sweep_full_M1120.out`, `work/star_sweep_full_M1120.json` | **captured exhaustive star-sweep negative** |
| `work/verify_baseline_witness.out` | captured two-method verification of M=1120 (PASS, EXIT=0) |
| `work/shared_verifier_baseline.out`, `work/shared_verifier_baseline.json` | captured shared Pod-6 verifier run on M=1120 (`ok: true`, `passed: 1`, `failed: 0`, `EXIT=0`; bound certificate `beats_certified_baseline: false`, `minimal_integer_M_to_beat_baseline: 1198`) |
| `witness_d6_M1120_baseline_reverified.json`, `.sha256` | re-verified START witness (baseline only, NOT a new record) |
| `submission.json` | machine-readable submission |

## Diagnostics on START d6 M=1120 (`work/seed_diagnostics.json`)

- `forb[occupied] == 1` for all 1120 points (witness independent);
  `forb == 0` count = 0 (maximal); max forb = 19.
- forb histogram: `1: 1358`, `2: 1513`, `3: 4625`, `4: 10158`, `5: 15156`,
  `6: 19122`, `7: 19910`, `8: 16855`, `9: 12353`, `10: 7992`, `11: 4506`,
  `12: 2301`, `13: 1052`, `14: 461`, `15: 186`, ... ; max 19.
  (`forb<=5: 32810`, `forb<=10: 109042`.)
- Non-occupied exclusive candidates (`forb=1`): `1358-1120 = 238`.
  Exclusive count per occupied x: `1: 886`, `2: 230`, `3: 4`.
- Coordinate slice counts (0..6), strongly non-uniform on coord 0:
  coord 0 `[197, 145, 208, 84, 213, 122, 151]`;
  coord 1 `[160, 164, 160, 164, 159, 153, 160]`;
  coord 2 `[162, 158, 160, 162, 157, 163, 158]`;
  coord 3 `[154, 168, 155, 164, 158, 160, 161]`;
  coord 4 `[157, 157, 165, 157, 163, 157, 164]`;
  coord 5 `[161, 158, 162, 159, 162, 155, 163]`.

## Exhaustive star-exchange negative (completed)

For `R ⊆ S`, removing `R` leaves candidates
`F_R = {p not in S : C(p) := S ∩ N[p] ⊆ R} = R ∪ X_R`.
Since `R` is independent, `MIS(F_R) = |R| + max_{X' ⊆ X_R independent} (|X'| − |N_R(X')|)`,
so an improving star exchange exists for `R=C(p)` iff the max gain is `>= 1`.

`star_sweep_full.py` collects the exact conflict set `C(p)` of **every**
non-occupied grid point `p` (116,529 candidates; total incidence `M·3^6 =
816,480`), groups them (112,018 distinct conflict sets), and for every distinct
`R` computes `X_R` exactly:
- r<=10: subset lookup in the exact conflict-set dictionary (all subsets present);
- r>=11: union-neighbourhood dense recount (`C(q) ⊆ R ⇔ |R ∩ N[q]| == forb[q]`).

Then it solves the extras gain problem exactly by branch and bound. This
covers **all** star moves from this state, because any `R=C(p)` has
`|R| = forb(p) <= 19 = max forb`. Result (`work/star_sweep_full_M1120.out/.json`,
649.8 s):

| r | distinct R=C(p) | max |X_R| | best gain | keys with gain>0 |
|---:|---:|---:|---:|---:|
| 1 | 234 | 2 | 0 | 0 |
| 2 | 1,364 | 5 | 0 | 0 |
| 3 | 4,176 | 9 | 0 | 0 |
| 4 | 9,442 | 12 | 0 | 0 |
| 5 | 14,531 | 19 | 0 | 0 |
| 6 | 18,343 | 23 | 0 | 0 |
| 7 | 19,288 | 26 | 0 | 0 |
| 8 | 16,353 | 31 | 0 | 0 |
| 9 | 12,040 | 35 | 0 | 0 |
| 10 | 7,791 | 37 | 0 | 0 |
| 11 | 4,413 | 38 | 0 | 0 |
| 12 | 2,267 | 45 | 0 | 0 |
| 13 | 1,035 | 42 | 0 | 0 |
| 14 | 457 | 49 | 0 | 0 |
| 15 | 183 | 52 | 0 | 0 |
| 16 | 58 | 50 | 0 | 0 |
| 17 | 32 | 49 | 0 | 0 |
| 18 | 9 | 45 | 0 | 0 |
| 19 | 2 | 37 | 0 | 0 |

Total 112,018 R-sets; `best_gain = 0` and `keys_with_gain = 0` everywhere:
**no improving star exchange of any order from M=1120.**

Scope of the negative: only moves whose removed set is exactly one candidate
conflict set `R = C(p)`. It does **not** rule out moves with removed set
strictly larger than every `C(q)` of the inserted candidates (e.g. random bands,
unions of conflict sets, spatial/fiber windows). Those were the planned LNS/tabu
moves and are untested here.

## Verification of the M=1120 baseline witness

`verify_witness.py` (two independent exact methods):

1. **Big-integer bitmasks (`Z_7^3 × Z_7^3` row split).** Row `a=(x0,x1,x2)`
   is a 343-bit Python integer `B[a]`; `Nmask3[b]` is the 343-bit integer of
   `b`'s closed 3-coordinate neighbourhood (27 bits). For every occupied
   `x=(a,b)`: `conf_count(x) = Σ_{a' ∈ N3(a)} popcount(Nmask3[b] & B[a'])`;
   independence requires `conf_count(x)==1` for all `x` and sum `== M`.
   Captured: `points=1120 total_closed_nbhd_inclusions=1120 expected=1120 bad_points=0`.
2. **Direct cyclic-coordinate / Chebyshev pairwise test.** All 626,640 pairs:
   `conflicting_pairs=0`, `min_over_pairs(max_j dist)=2`.

Captured output `work/verify_baseline_witness.out`: format PASS, method 1
PASS, method 2 PASS, `M=1120: beats certified baseline ...: False; minimal d=6
M beating baseline: 1198; new record vs previous best 1120: False`,
`VERDICT: PASS`, `EXIT=0`.

Shared Pod-6 verifier: `checks/verify_lower_and_quantum.py --witness
witness_d6_M1120_baseline_reverified.json` →
`work/shared_verifier_baseline.out/.json`: `ok: true`, status `verified`,
`summary: checked 1, passed 1, failed 0, accepted_as_certificate 1`,
bound certificate `beats_certified_baseline: false`,
`meets_or_exceeds_minimal_target: false`, `minimal_integer_M_to_beat_baseline: 1198`,
`SHARED_EXIT=0`.

Witness SHA-256: `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`
(identical to START; sidecar in `witness_d6_M1120_baseline_reverified.sha256`).

## Closed-bucket check

Constructive finite lower-bound witness search only (explicit 0-conflict integer
set in `Z_7^6`). No classical upper-bound engine, no Bucket 1–37 proposal, no
`POD1C`, no `T4-SHEARER-TC-1118`, no single-vertex `P3^⊠d` variance floor.
Result is an intermediate integer record only; `M=1120 < 1198` does not beat
the certified baseline.

## Falsifier

- The M=1120 re-verification is falsified by any conflict pair, duplicate,
  out-of-range or non-integer coordinate in the witness JSON, or by any
  rounding/range failure in `verify_witness.py`.
- The r≤19 star-exchange negative for M=1120 is falsified by any
  `R = C(p)` (`p` non-occupied, `forb(p) ≤ 19`) admitting an independent
  `X' ⊆ X_R` with `|X'| > |N_R(X')|`; re-run `star_sweep_full.py`.
- Any explicit 1121+ point 0-conflict `Z_7^6` witness passing independent
  two-method exact verification refutes the "no improvement found" statement
  (it does not by itself refute the star-sweep negative for the M=1120 seed).

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/agents/lq-p1-w17
TMPDIR=/tmp env CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
TMPDIR=/tmp env CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error star_sweep_full.py
TMPDIR=/tmp env CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py witness_d6_M1120_baseline_reverified.json
# shared verifier, from campaign root:
TMPDIR=/tmp env CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --witness runs/round2/pod1_d6_push/agents/lq-p1-w17/witness_d6_M1120_baseline_reverified.json
```

## Remaining work / blockers

- Round-2 wrap-up order ("STOP launching new searches") arrived before the
  randomized LNS/tabu loop (random band removals, ball+extra, cover-set unions,
  spatial/fiber windows, plateau side moves with exact gain checks) was run.
  `nbrtable.py` (343 MB full neighbourhood table utility for that loop) was
  written but never executed; no large files/binaries are stored in this
  directory.
- General non-star moves remain untested; the star-sweep negative says
  nothing about them.
- No M>1120 witness; best verified d=6 M remains 1120 (START only).
