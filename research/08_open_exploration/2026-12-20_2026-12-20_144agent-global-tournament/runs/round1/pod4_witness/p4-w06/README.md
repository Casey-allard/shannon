# p4-w06 — second independent exact verifier (`d=8`, `d=7`)

**Status:** `computer-assisted (exact arithmetic)`  
**Assignment:** independent second verification of the two headline records
`d=8 M=12143` and `d=7 M=3686`, plus independent structural verification of
the `12143` lift from the Stage 21 C1 catalyst and Lean `baseR5` fibers.

## Exact results

Both headline coordinate files were parsed from local copies, and each local
copy is byte-identical to the lead's staged input under `../data/`.

| Record | Input sha256 | d | Parsed / unique / duplicates / out-of-range | M | All unordered pairs checked | Exact conflict pairs | Neighborhoods / probes | Rate `M^(1/d)` | Pass |
|---|---:|---:|---|---:|---:|---:|---:|---:|---|
| `d8_stage21_12143.txt` | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` | 8 | `12143 / 12143 / 0 / 0` | 12143 | 73,720,153 | **0** | 12,143 neighborhoods; 79,658,080 probes | 3.2399682127669966 | **PASS** |
| `seed_d7_3686.txt` | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | 7 | `3686 / 3686 / 0 / 0` | 3686 | 6,791,455 | **0** | 3,686 neighborhoods; 8,057,596 probes | 3.2322720320894334 | **PASS** |

Malformed lines, wrong-dimension rows, and rows with any out-of-range
coordinate are all `0` for both records. Exact coordinates counts are
`97,144` (`d=8`) and `25,802` (`d=7`).

## Independent exact methods (no lead bitmask code)

The script does not import or reproduce the lead's coordinate-bitmask
algorithm. It runs two distinct exact methods and requires agreement:

1. **Exact open-neighborhood enumeration/hash (`3^d` method).** For every
   vertex `u`, enumerate all `3^d - 1` nonzero offsets in `{-1,0,1}^d`,
   reduce `u + offset` modulo 7, and query a dense base-7 membership table of
   the record. Every hit is an ordered conflicting pair. Both records have
   `0` directed hits (`0` conflict pairs). The `d=8` run uses all `6,560`
   nonzero offsets per vertex and a `5,764,801`-entry table; the `d=7` run
   uses `2,186` offsets per vertex and an `823,543`-entry table.
2. **NumPy chunked pairwise differences.** For every unordered pair `{u,v}`,
   test whether every coordinate satisfies cyclic distance `<= 1` modulo 7.
   For coordinates in `0..6`, this is exactly `|u_j - v_j| in {0,1,6}`.
   There are `73,720,153` unordered pairs at `d=8` (`147,440,306` ordered
   nonself pairs including both directions; `147,452,449` matrix entries
   including the diagonal) and `6,791,455` unordered pairs at `d=7`
   (`13,582,910` ordered nonself pairs; `13,586,596` entries including the
   diagonal). Both report **0** conflicts.

**Positive control:** two `d=8` tuples differing only by `+1 mod 7` in the
last coordinate are adjacent in `C_7^{\boxtimes 8}`; both verifiers report
exactly `1` conflicting pair on that two-vertex set.

## Independent structure verification of `12143`

- **Catalyst.** Parsed the 70 vertices from read-only
  `research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json`
  (sha256 `175b5036d4592103d1ba687c9f267a6cd3ac4225d3a7fbca3cca5138b48f2b5a`).
  Parsed `70`, unique `70`, duplicates `0`, malformed `0`, out-of-range `0`.
  Actual `h`-fiber counts are `[28, 5, 10, 22, 5]`, matching metadata.
  Direct strong-product check over all `C(70,2) = 2,415` pairs in
  `C_5 ⊠ C_7^3` (closed-neighborhood cyclic distance `<=1` in the `C_5`
  coordinate and all three `C_7` coordinates): **0 conflicts, PASS**.
- **Lean `baseR5` parse.** Parsed the six `Trie7 5` definitions directly from
  read-only `ShannonC7/TandonDataLower.lean` (sha256
  `91ad6bfd48ba5682aa48b0ca40df1df62ec5bffa8921ae12e72754b55d069279`):
  `tB5=359`, `tPH5=8`, `tXV5=19`, `tX05=322`, `tXH5=26`, `tPV5=8`, all
  duplicate-free and in-range; `tXV5 ∩ tX05 = 0`. With fiber order
  `[tB5, tPH5, tXV5 ∪ tX05, tXH5, tPV5]`, the parsed baseR5 fiber sizes are
  **`[359, 8, 341, 26, 8]`**. As an extra exact check, the resulting
  742-vertex zero-split embedding in `C_5 ⊠ C_7^5` has `0` conflicts over all
  `274,911` pairs.
- **Lift equality.** With `tau(h) = 2h mod 5`, `tau(0..4) = [0,2,4,1,3]`.
  The weighted contributions are
  `28*359 + 5*341 + 10*8 + 22*8 + 5*26 = 10052 + 1705 + 80 + 176 + 130 = 12,143`.
  The expected lift has `12,143` rows and `12,143` unique rows. Compared with
  the staged `12,143` tuples, both set differences are empty
  (`symmetric_difference_count = 0`), and the ordered lists also match
  exactly. **Set equality PASS.**

## What is exact and what is numerical

- **Exact (integer/bool) facts:** zero conflicts in the two coordinate sets;
  zero conflicts in the catalyst and baseR5 embedding; parsed fiber sizes;
  weighted lift total; exact set equality with the staged `d=8` tuples.
  These establish finite lower records
  `alpha(C_7^{\boxtimes 8}) >= 12,143` and
  `alpha(C_7^{\boxtimes 7}) >= 3,686` at the witness-existence level.
- **Only numerical/printed:** the rate `M^(1/d)` is a floating-point
  evaluation. It is not an asymptotic bound.
- **Not claimed:** neither record is asserted maximal/optimal; no asymptotic
  upper or lower corridor movement is claimed; no candidate gate is claimed
  (`is_candidate = false`, `gate_passed = false`).
- **Failed or killed:** none. All checks passed; both exact verifiers report
  zero conflicts and agree; the positive control reports the expected one
  conflict.

## Reproduction

From this worker directory:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cp captured_output.txt output.json
```

`captured_output.txt` and `output.json` are the exact JSON output of the
script; `python3 -B -W error -m json.tool output.json` validates it. The script
is deterministic and reads the two local witness copies plus the read-only
catalyst JSON and Lean file from the repository root.

## Provenance / deliverables

- `script.py` — standalone exact verifier (stdlib + NumPy only).
- `output.json`, `captured_output.txt` — captured JSON result (`all_passed: true`).
- `submission.json` — evidence-contract manifest.
- `d8_stage21_12143.txt` — byte-identical copy of `../data/d8_stage21_12143.txt`.
- `seed_d7_3686.txt` — byte-identical copy of `../data/seed_d7_3686.txt`.
- Read-only sources: Stage 21 C1 catalyst JSON and
  `ShannonC7/TandonDataLower.lean` (hashes above).
