# p4-w01 — Exact verification of the d=4 (M=108) and d=5 (M=367) record codes

**Agent:** `p4-w01` · **Pod:** `pod4_witness` · **Status:** `computer-assisted (exact arithmetic)`
**No subagents were spawned. No asymptotic upper bound is claimed.**

## What is exactly verified (computer-assisted, exact integer arithmetic)

The two explicit coordinate lists copied into this directory were verified independently by
`script.py` (standalone, Python stdlib only). Coordinates are elements of `Z_7^d`. A pair
`(u,v)` is conflicting iff `(u_j - v_j) mod 7 in {0,1,6}` for every coordinate `j`;
equivalently an independent pair has some coordinate difference in `{2,3,4,5}`.

| Witness | d | M | arity | coords in 0..6 | unique rows | duplicates | unordered pairs checked | conflicting pairs | rate M^(1/d) (float) | result |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---|
| `seed_d4_108.txt` | 4 | 108 | 4/4 correct | all | 108 | 0 | `C(108,2)=5778` | **0** | `3.223709795470626` | **PASS** |
| `seed_d5_367.txt` | 5 | 367 | 5/5 correct | all | 367 | 0 | `C(367,2)=67161` | **0** | `3.257865966783516` | **PASS** |

Each pass requires every one of these checks to be true: no malformed arity lines, all tokens
parse as integers, all coordinates in `0..6`, no duplicate rows, exact zero conflicting pairs,
`M == expected_M`, histograms sum to `M`, sha256/size match the recorded constants, and the
bitmask count agrees with the direct count. All checks are `true` for both witnesses in
`output.json`.

Two independent exact conflict counters were used and agree:

1. exhaustive direct enumeration over all unordered row pairs (`i < j`) with Python integer
   modular differences;
2. the coordinate-bitmask recipe: for each unique vertex `u`, compute
   `AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])` over Python big integers, subtract self,
   and count each unordered pair once. Both return **0**.

### Per-coordinate histograms (values 0,1,2,3,4,5,6)

- `seed_d4_108.txt` (each row sums to 108):
  - coord 0: `[16, 15, 16, 15, 15, 16, 15]`
  - coord 1: `[15, 16, 15, 15, 16, 15, 16]`
  - coord 2: `[17, 14, 17, 14, 16, 15, 15]`
  - coord 3: `[15, 15, 16, 15, 16, 15, 16]`
- `seed_d5_367.txt` (each row sums to 367):
  - coord 0: `[54, 52, 54, 53, 52, 52, 50]`
  - coord 1: `[54, 52, 55, 49, 55, 50, 52]`
  - coord 2: `[53, 52, 48, 56, 51, 56, 51]`
  - coord 3: `[53, 52, 50, 55, 51, 55, 51]`
  - coord 4: `[52, 52, 55, 52, 49, 54, 53]`

## What is exact vs prose vs floating point

- **Exact arithmetic (computer-assisted):** file parsing, arity, coordinate ranges, duplicate
  detection, all unordered-pair conflict counts, bitmask conflict counts, histogram counts,
  base-7 decoding provenance, byte equality, and sha256 values. All use Python arbitrary-
  precision integers / exact byte hashing; no floating point enters any PASS/FAIL check.
- **Floating point (informational only):** the rates `M^(1/d)` are IEEE-754 double evaluations
  (`108^(1/4)=3.2237097954706257`, `367^(1/5)=3.257865966783516`), alongside exact integer
  `(M,d)`. These are finite-dimensional record rates, not asymptotic Θ(C₇) bounds.
- **Prose / prior claims:** the repository statements listed below were read read-only as
  provenance metadata. They were **not** imported by the verifier and are not relied upon;
  every number above was recomputed from the explicit local coordinate copies.
- **Not proved here:** maximality (`α(C₇^⊠d) = M`) is not established by this script; only the
  lower-bound witness facts (valid independent sets of the stated sizes) are verified. No
  asymptotic upper bound or Θ(C₇) bound is claimed.

## Provenance and sha256 (read-only repository inspection)

Local copies in this directory (verified bytes):

- `seed_d4_108.txt` — sha256 `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`, 864 bytes, 108 lines.
- `seed_d5_367.txt` — sha256 `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`, 3670 bytes, 367 lines.

They are byte-identical (`diff -q` and script byte comparison) to:

- canonical repository seeds: `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`
  and `.../seeds/seed_d5_367.txt`;
- the pod lead's staged copies: `runs/round1/pod4_witness/data/seed_d4_108.txt` and
  `.../data/seed_d5_367.txt` (relative to the tournament campaign root).

Generation origin found read-only in `research/02_discovery_stages/stage12/plan_a1_cont_md/prepare_seeds.py`:

- `seed_d4_108.txt` was written by decoding the big-endian base-7 integer list
  `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL4_d4_sz108.txt`
  (sha256 `42af5c953e850d230e31980048527f7f0c91f6204c55c765e63dca6d42eb3f62`, 108 integers).
- `seed_d5_367.txt` was written by decoding
  `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt`
  (sha256 `03c60a0ff02fdabdd5928ab70ace35641212c69214617411d7fb028e5cbc3bb5`, 367 integers).
- `script.py` independently re-decoded both base-7 origin files when the repository root was
  visible; each decode matched the local coordinate rows exactly (`base7_decode_equals_local_rows_exactly: true`,
  no overflow). Base-7 digits are most-significant first; e.g. the first d=5 integer `53`
  decodes to `0 0 1 0 4`, the first line of `seed_d5_367.txt`.

Prior verification claims found read-only (recorded in `output.json` under
`provenance.*.prior_verification_claims_read_only`; **not relied upon**):

1. `prepare_seeds.py` (`verify_zero_float`, used on `cal4_108` and `cal5_367`) asserts arity,
   range `0..6`, and `discrete_edges == 0` over all unordered pairs by exact integer
   arithmetic when generating both seeds.
2. `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_FI4.md`
   (lines 15, 36, 199) reports sha256 `fe438f...ee20` for the d=4 seed and that all
   `C(108,2)=5778` pairs were checked with `bad_pairs=0` (differences not all in `{0,1,6}`).
3. `research/02_discovery_stages/stage21/probes/probe3_shattering_out.json` records
   `edges=5778` (d4_108) and `edges=67161` (d5_367) at `hop_t=0`; its generator
   `probe3_shattering_bottleneck.py` initializes these as `M*(M-1)//2`, so this confirms
   unordered-pair totals, not a conflict audit.
4. `research/02_discovery_stages/stage12/board/a1_01.md` treats both seeds as certified
   calibration seeds and reports separate zero-edge snapped witnesses warm-started from them.
5. `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/README.md`
   (and the primal `cycle3_atlas/README.md`) treats the archived 108- and 367-word codes as
   independent and reports exact coordinate-projection replays reproducing 108 and 367 words.

Honest scope note on prior claims: no prior all-pairs conflict-count statement for the d=5
seed with an explicit numeric conflict count was found beyond the generation-time
`verify_zero_float` assertion; the d=4 seed has the explicit `0/5778` report above. Both are
anyway superseded by this independent verification of the local copies.

Caution: a same-named copy elsewhere in the repository
(`research/03_charter_probes/charter_p3/seed_d5_367.txt`, sha256 `d12a849...` starting
`0 0 0 0 4`) is bytewise different; verification here is tied strictly to sha256
`d10f43a2...` above and the canonical `plan_a1_cont_md/seeds` source.

## Exact reproduction commands

From this directory (`.../runs/round1/pod4_witness/p4-w01`):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cp captured_output.txt output.json
cmp captured_output.txt output.json
```

`script.py` resolves its own directory via `__file__`, verifies the local copies
`seed_d4_108.txt` and `seed_d5_367.txt`, and prints deterministic JSON to stdout. It also
performs optional read-only provenance checks by walking upward to the repository root; if
the repository is absent, the witness verification itself still runs from the local copies
and embedded expected constants. No `__pycache__`, `.pyc`, or compiled binaries are produced
(`-B`, `PYTHONDONTWRITEBYTECODE=1`).

Artifact sha256 at completion:

- `script.py` — `a6077af8032513c2fcc7cf8403a1831cc56220c65fef4d61ed9f1b6f39954a5d`
- `output.json` = `captured_output.txt` — `4882088eab83aa22f87ed3c5e7889c03fb731569a9d4490b624cfac723216918`

## Files

- `script.py` — standalone exact verifier (stdlib only; prints JSON).
- `output.json` — JSON result, byte-identical to captured stdout.
- `captured_output.txt` — captured stdout from `python3 -B -W error script.py`.
- `submission.json` — evidence-contract submission record.
- `README.md` — this file.
- `seed_d4_108.txt`, `seed_d5_367.txt` — verified witness copies.

## Falsifier

An unordered pair of distinct rows in either local witness with all coordinate differences in
`{0,1,6} mod 7` would refute the zero-conflict claim; equivalently rerun `script.py` and
observe `conflicting_pairs > 0` or any failed check.
