# w18 — Provenance / hash rules and verification prototype

**Agent:** `lq-p6-w18` (Pod 6, Round 1)  
**Scope:** provenance and canonical SHA-256 rules for witness JSON files and
large numeric arrays (`.npy`/`.npz`), plus exact seed hash/size verification.
This is verification infrastructure only: it makes **no** upper-bound or
spectral claim and revives **no** closed bucket (Buckets 1–37 untouched).

All files of this worker live in this directory only:

| File | Role |
|---|---|
| `provenance.py` | `dsh-provenance-v1` helper library (stdlib hashing/JSON; NumPy imported lazily for array receipts) and `witness`/`array` receipt CLI |
| `test_provenance.py` | deterministic `unittest` suite, 34 tests (passing and intentionally bad fixtures) |
| `seed_hash_report.py` | verifies `seeds/README.md` prefixes, sizes, row counts; snapshots protocol/template hashes |
| `seed_hash_report.json` | machine-readable exact seed/protocol hash report (`dsh-seed-hash-report-v1`) |
| `seed_hash_report.md` | human-readable version of the same report |
| `test_output.txt` | captured exact test output and exit code |
| `seed_hash_report_run.txt` | captured exact seed-report output and exit code |
| `SHA256SUMS` | raw-byte SHA-256 of every worker artifact in this directory (final self-manifest) |
| `submission.json` | campaign evidence-contract record |

No git commands were run. No files outside this directory were written.

---

## 1. Canonical SHA-256 rules (`dsh-provenance-v1`)

Use lowercase 64-hex SHA-256. Record the full digest. A 16-hex prefix is only a
display convenience and must never be the sole claimed/compared value.

### 1.1 `raw_sha256` — primary file identity (exact stored bytes)

```
raw_sha256(path) = SHA-256(exact bytes on disk)
```

- Streamed in chunks; **no** newline normalization, BOM stripping, JSON
  parsing/re-formatting, Unicode normalization, decompression, or re-encoding.
- This is the authoritative provenance identity of the artifact that was
  audited. It changes for any byte edit, including whitespace/key order or a
  Unicode look-alike.
- Read the file **once** into memory and compute all other hashes/checks from
  that same byte buffer, so the raw hash and decoded content cannot refer to
  different reads.

### 1.2 `canonical_json_sha256` — formatting-independent document identity

Strict JSON domain (`witness-v1`):

1. Input bytes must be UTF-8 **without BOM**, valid strict JSON, top level an
   object for witness files.
2. Object keys must be unique (duplicate keys rejected, not last-wins) and
   strings; keys sorted by Unicode code point.
3. Values: object / array / string / arbitrary-precision JSON integer /
   boolean / null. **JSON floating-point literals are rejected** in strict
   mode (so `1.0`, `1e3`, `0.5` are errors in witness files); `NaN`, `Infinity`,
   `-Infinity` are always rejected. Exact non-integers must be strings
   (e.g. rational torus coordinates).
4. Output: `{` `key` `:` value ... `}` and `[` value ... `]` with separators
   `,` and `:` and **no** insignificant whitespace; no trailing newline.
5. Strings are emitted as UTF-8 without `\u`-escaping of non-ASCII code points
   (control characters, quote, and backslash are escaped as JSON requires).
6. **No Unicode normalization** is applied (`"\u00e9"` NFC and `"e\u0301"` NFD
   hash differently). No rational-spelling normalization is applied here.
7. Integers are base-10 without leading zeros or plus sign.

```python
canonical_json_sha256(obj) = SHA-256(canonical_json_bytes(obj))
```

Properties: invariant under JSON pretty-printing, whitespace, and object key
order; sensitive to every value, string spelling, array order, and any
metadata edit. A diagnostic profile `allow_floats=True` exists only for
float-bearing solver manifests and is **not** part of `witness-v1`; its float
formatting follows CPython shortest-round-trip `repr`, so cross-language
reproducibility for float-bearing docs is not guaranteed (use `raw_sha256` as
authoritative there, or store decimals as strings).

### 1.3 `payload_sha256` — normalized mathematical-content identity

For discrete/torus witnesses, parse per `WITNESS_FORMAT.md` and form:

```json
{"schema":"dsh-witness-payload-v1","kind":"<kind>","d":5,"claimed_M":368,
 "actual_M":368,"points":[...]}
```

then take `canonical_json_sha256` of that object.

- `discrete_z7`: coordinates are exact JSON integers in `[0,6]`.
- `continuous_torus`: coordinates are parsed with `fractions.Fraction` and
  re-emitted as `str(Fraction)`; so `"2/4"`, `"1/2"` and `"2/2"`/`1` normalize
  to `"1/2"`/`"1"`; floats and decimal strings such as `"0.5"` are rejected;
  range is exactly `0 <= x < 7/2`.
- Point order is preserved (reordering points changes the payload digest).
- `witness_id`, `source`, and `notes` are **excluded**: metadata edits do not
  change `payload_sha256`, while math/content edits do. `claimed_M` is included
  so a claimed-count mismatch also changes the digest.
- Distinctness and packing validity are **not** checked by the provenance
  layer (the authoritative verifier owns zero-conflict / cyclic `L∞` checks).

Why three hashes: `raw_sha256` proves *which bytes* were audited;
`canonical_json_sha256` proves *which document* independent of formatting;
`payload_sha256` proves *which mathematical payload* independent of rational
spelling and metadata. Report all three; use `raw_sha256` as the primary
pinned identity.

### 1.4 Large arrays (`.npy` / `.npz`)

`.npy` receipt (`array_receipt_from_bytes`):

- `sha256`: raw-byte SHA-256 of the stored `.npy` file (mandatory);
- `size_bytes`: exact byte length;
- `shape`: list of ints; `dtype`: `numpy.dtype.str` (e.g. `"<f8"`, `"<i8"`,
  `"|u1"`); `dtype_name` (e.g. `"float64"`); `dtype_descr` (JSON-safe
  `dtype.descr`, e.g. `[["", "<f8"]]`); `fortran_order`;
  `npy_version`; `data_offset`; `declared_nbytes`; `trailing_bytes`;
- `content_sha256`:

  ```
  SHA-256( b"dsh-array-content-v1\n"
           + canonical_json_bytes({schema,dtype,dtype_descr,shape,order:"C"}) + b"\n"
           + arr.tobytes(order="C") )
  ```

  This is layout-normalized to C order (same numeric array saved Fortran-order
  has the same `content_sha256` but a different raw `sha256`), but it is not a
  numeric-value normalization across dtypes/endianness. Decoded arrays with
  `dtype.hasobject` (pickle/object) are rejected; `np.load(...,
  allow_pickle=False)` is used. `trailing_bytes != 0` is an anomaly and fails
  `verify_array_entry`.
- Required manifest claims for `.npy`: `sha256` (or alias `raw_sha256`),
  `shape`, and `dtype` (exact `dtype.str`). `size_bytes`, `content_sha256`,
  `dtype_descr`, `dtype_name`, `fortran_order` are optional but recommended.
  Claims may be top-level or nested under `"hashes"`.

`.npz` receipt:

- `sha256`: raw-byte SHA-256 of the `.npz` archive as stored;
- `size_bytes`;
- `members`: sorted list of member receipts, each with `name` (e.g.
  `"effects.npy"`), raw member `sha256`, `size_bytes`, `content_sha256`,
  `shape`, `dtype`, `dtype_name`, `dtype_descr`, `fortran_order`;
- `members_sha256 = canonical_json_sha256({"schema":"dsh-npz-members-v1",
  "members": members})`.
- ZIP metadata/timestamps/compression are not canonical, so repackaging
  changes raw `sha256` but keeps `members_sha256` stable. **Prefer individual
  `.npy` files** for large arrays; if using `.npz`, manifest must claim
  `sha256` and `members_sha256` (per-member `members` list optional; if given,
  missing/unclaimed members and per-member `sha256`/`content_sha256`/`shape`/
  `dtype` mismatches fail). Object arrays, non-`.npy` members, duplicate member
  names, and empty archives are rejected.

### 1.5 Safe artifact paths

`resolve_artifact_path(manifest_dir, relative_path)` rejects absolute paths,
`..` components, NUL bytes, non-regular files, missing files, and symlinks
whose resolved target leaves `manifest_dir`; it reports
`symlink_in_requested_path` and the resolved relative path. Manifest artifact
paths must be relative to the manifest's own directory.

---

## 2. Verifier reporting recommendations (witness_id / hash / provenance)

### 2.1 Recommended manifest entry

```json
{
  "witness_id": "pod1-d5-M368-v1",
  "witness": {
    "path": "witness.json",
    "raw_sha256": "<64 hex>",
    "canonical_json_sha256": "<64 hex>",
    "payload_sha256": "<64 hex>",
    "size_bytes": 12345
  },
  "arrays": [
    {
      "name": "effects",
      "path": "arrays/effects.npy",
      "sha256": "<64 hex>",
      "content_sha256": "<64 hex>",
      "shape": [11, 4, 4],
      "dtype": "<f8",
      "size_bytes": 1408
    }
  ]
}
```

The verifier can call `verify_witness_entry(manifest_dir, entry)` and
`verify_array_entry(manifest_dir, entry)` (or the `*_entries` list variants)
directly; each returns computed receipt, per-field checks, `mismatches`,
`missing_claims`, `status`, and error information.

### 2.2 Recommended per-witness provenance block in verifier output

```json
"provenance": {
  "schema": "dsh-provenance-v1",
  "witness_id": "pod1-d5-M368-v1",
  "kind": "discrete_z7",
  "d": 5,
  "claimed_M": 368,
  "actual_M": 368,
  "file": "relative/path/witness.json",
  "size_bytes": 12345,
  "hashes": {
    "raw_sha256": "<64 hex>",
    "raw_sha256_prefix16": "<16 hex>",
    "canonical_json_sha256": "<64 hex>",
    "payload_sha256": "<64 hex>"
  },
  "claims": {
    "raw_sha256": "match",
    "canonical_json_sha256": "match",
    "payload_sha256": "match",
    "size_bytes": "match"
  },
  "source": {"pod": "...", "agent": "...", "method": "..."},
  "notes": "...",
  "provenance_trust": "self-declared labels; report verbatim, never authenticate or promote"
}
```

Rules for the final verifier:

1. **Report full 64-hex hashes** (plus optional 16-hex prefix for display) and
   `size_bytes`; never report a prefix as if it were the digest, and never
   `startswith`-match a claim unless the claim is explicitly declared as a
   prefix.
2. **Report the computed hash first, then claimed values.** On mismatch include
   `{"field": "sha256", "claimed": "...", "computed": "..."}` with full values;
   do not silently replace or truncate them. `mismatches` should be non-empty
   exactly when the report status is `mismatch`.
3. **Status vocabulary:** `match` (all required claims recomputed equal and
   format/artifact valid), `mismatch` (at least one claim differs, anomalies,
   or conflicting alias claims), `incomplete` (required claim absent — not a
   pass), `rejected` (path traversal/escape/symlink escape), `error`
   (missing/unreadable/invalid artifact), `invalid_witness` (format error in
   witness JSON; never a pass even if its raw hash matches).
4. **Exact math check and provenance are separate gates.** Report both:
   packing validity (`zero_conflict` / exact cyclic `L∞ ≥ 1`, owned by the
   authoritative verifier) and provenance/claim status. A candidate is accepted
   only when both pass. A provenance mismatch must not be hidden by a passing
   numeric result, and a valid hash never makes an invalid witness acceptable.
5. **Provenance labels are untrusted claims.** Enforce `witness_id`
   uniqueness at the campaign level; include `source.{pod,agent,method}` and
   `notes` verbatim for audit, but never use them as verification evidence or
   trust decisions. Only recomputed hashes and exact math checks are evidence.
6. **Compare witness claims:** required `raw_sha256`; recommended
   `canonical_json_sha256`, `payload_sha256`, `size_bytes`, `witness_id`,
   `kind`, `d`, `claimed_M`, `actual_M`. Report `missing_claims` for absent
   optional/recommended fields so a manifest cannot claim a hash it never
   pinned.
7. **Arrays claimed vs stored files:** for each manifest array entry, read the
   stored bytes once; recompute raw SHA-256, size, `shape`, `dtype`
   (`dtype.str`), `dtype_descr`, `fortran_order`, `content_sha256` (and for
   `.npz`, `members_sha256` + per-member fields) from that same buffer. Compare
   every claimed field. This detects: a value edited after manifest creation
   (hash + content mismatch); a hash updated to a tampered file while stale
   metadata remains (shape/dtype mismatch); a truncated/corrupt/garbage file;
   an object/pickled array; appended trailing bytes; a wrong file referenced
   by the same name; a `.npz` member changed/reordered/added without updating
   claims; symlink/path escapes; prefix-only or conflicting alias claims.
   Missing required claims (`sha256`, `shape`, `dtype` for `.npy`; `sha256`,
   `members_sha256` for `.npz`) yield `incomplete`, not pass.
8. **TOCTOU:** read hash and decode from the same in-memory bytes; at the sync
   barrier, audit a frozen copy or re-hash the final files and report the
   snapshot hash. These helpers assume SHA-256 collision resistance and do not
   provide signatures/authentication of the producer.

---

## 3. Seed verification evidence

Verified against `seeds/README.md` (README raw SHA-256
`fbe0805fad8e71ce6b9639075ed23c2942662b43d2c461b2df506ad6ed17eeab`, 772
bytes). Every README 16-hex prefix matches the raw-byte SHA-256; every file is
consistent in size and coordinate row count (`d`, `M` in filename/README,
coordinates integers in `[0,6]`). Full exact report: `seed_hash_report.json`.

| seed file | d | M | bytes | exact SHA-256 | README prefix | match |
|---|---:|---:|---:|---|---|---|
| `d4_M108.txt` | 4 | 108 | 864 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` | `fe438f33338f2401` | yes |
| `d5_M367.txt` | 5 | 367 | 3670 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | `d10f43a2b03eb020` | yes |
| `d6_M1118.txt` | 6 | 1118 | 13553 | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` | `44dc88356a469f9d` | yes |
| `d7_M3686.txt` | 7 | 3686 | 51604 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | `a03c223141d149a9` | yes |
| `d8_M12143.txt` | 8 | 12143 | 194478 | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` | `79e5decb5fe82755` | yes |

Independent cross-check: `shasum -a 256 seeds/*.txt` produced identical full
digests; coordinate row counts are 108/367/1118/3686/12143 (comment lines: 0
for d4/d5, 1 for d6, 0 for d7, 2 for d8; no blank lines). Normalized
coordinate-list digests (`dsh-z7-points-v1`, comments excluded) are recorded in
`seed_hash_report.json` for cross-copy comparison.

Protocol/template snapshot hashes (raw SHA-256) are also in the JSON/MD report:

| document | bytes | raw SHA-256 |
|---|---:|---|
| `COMMON_BRIEF.md` | 12418 | `23d216a942ef07b38e750b240fd250fbc05f9dff46b1b8ddc1c7228337de8acd` |
| `TARGETS.md` | 2920 | `83d878f80789d59a8f593ccf74d378bc613df9b88b18f9c408479739b915ad8a` |
| `WITNESS_FORMAT.md` | 3183 | `21cf76e673993a2d5990137aed9b0e850d60e2d49a182dd429bb5acc7210f99b` |
| `checks/README.md` | 1084 | `bf9a9286bee1243af77e44fcfd72f8d75b518985b7ba1d2adf2716b9d50c8b52` |
| `seeds/README.md` | 772 | `fbe0805fad8e71ce6b9639075ed23c2942662b43d2c461b2df506ad6ed17eeab` |
| `templates/discrete_witness.json` | 370 | `030801a070503ba430ff492fde1ccc63d0cd0aff2fb9def044815d66c5c895f4` |
| `templates/torus_witness.json` | 341 | `10296f7eb72d33b600453dfc936c03995e66bbe13c3fa4c9fb4af2ecf891449d` |
| `templates/submission_template.json` | 476 | `81f7e3a67ab0d4fcca38d6fa093b34af7c7e6ed22672fc12638d46960653a47b` |
| `README.md` (campaign) | 2189 | `4bac5f14a4fad5a37f90cca1f1722a1659fd81d2801f9b3c5811822c1e5f2ec4` |

---

## 4. Commands and pass/fail evidence

Run from this directory (environment lock obeyed: `CUDA_VISIBLE_DEVICES=""`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, no installs, no GPU):

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_provenance.py
# Ran 34 tests ... OK

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error seed_hash_report.py
# all five seeds PASS; all_seed_checks_pass=True; exit 0

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error provenance.py witness ../../../../../templates/discrete_witness.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error provenance.py array /tmp/example.npy
```

Test coverage (`test_provenance.py`, 34 tests, all passing): NIST SHA-256
vectors (`""`, `"abc"`, 448-bit vector), streamed/chunked raw hashing, exact
canonical JSON bytes, key-order/whitespace invariance, big ints/bool
distinction, Unicode non-normalization, strict rejection of duplicate keys /
floats / `NaN` / `Infinity` / BOM / non-UTF-8 / non-object top level,
discrete/torus normalization and rational spelling equivalence, invalid
coordinate cases (float, out-of-range, zero/negative denominator, missing
source, `claimed_M` mismatch), witness receipts and claim matching (metadata
vs math-content tamper), path traversal/absolute/symlink-out rejections,
`.npy` receipts, C vs Fortran layout content-hash equality with different raw
hashes, `.npz` member digest stability across compression, array claim
match/mismatch/incomplete, in-place tamper detection, stale-shape detection,
prefix-only claim failure, conflicting alias claims, truncated/garbage/bad
suffix/object-array/traversal errors, trailing-byte anomaly, `.npz` member
claims, overall pass/fail aggregation, CLI receipts, and the seed report
script end-to-end. No `__pycache__`/`.pyc` is produced or left behind.

---

## 5. Integration notes and limitations

- `provenance.py` is stdlib-only for witnesses/seeds; importing it does not
  require NumPy until an array receipt is computed. The lead can copy the
  module next to `checks/verify_lower_and_quantum.py` or add this agent
  directory to `sys.path`; no shared verifier file was edited by this worker.
- For manifest entries, the authoritative verifier should call
  `verify_witness_entry` / `verify_array_entry` (or `verify_witness_entries` /
  `verify_array_entries`) and merge the returned `status`, `mismatches`, and
  computed receipts into its own JSON/report output. Pass `manifest_dir` as the
  directory containing the manifest, with artifact paths relative to it.
- Array receipts require `.npy` suffix and `sha256` + `shape` + `dtype` claims
  (or `.npz` with `sha256` + `members_sha256`); manifests with missing required
  claims are `incomplete` and must not be treated as verified.
- No blockers. Residual risks are inherent to hashing/provenance: SHA-256
  collision resistance is assumed; hashes provide integrity, not producer
  authenticity; audit the frozen snapshot at sync to avoid TOCTOU; object/pickle
  arrays are rejected; `.npz` raw bytes are not canonical across repackaging
  (use `members_sha256` or prefer `.npy`).
