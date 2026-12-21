# p6-w17 — exact independent-set witness validator for \(C_7^{\boxtimes d}\), \(d=1,\dots,7\)

## Artifacts

| File | Purpose |
|---|---|
| `witness_check.py` | Importable validator and CLI; only NumPy plus the standard library; all checks are exact integer arithmetic. |
| `script.py` | Deterministic self-test driver, including exhaustive construction of the \(d=1,2\) maximum sets, CLI corruption tests, random-\(d=4\) rejection, and staged-record validation. |
| `output.json` | Exact captured stdout of `script.py`. |
| `submission.json` | Machine-readable submission record. |

No candidate evaluator was imported. No other pod output was read, and nothing outside this worker directory was modified.

## Validator specification

A vertex is a tuple in \(\mathbb Z_7^d\). Two distinct vertices \(u,v\) are adjacent in \(C_7^{\boxtimes d}\) iff

\[
(u_j-v_j)\bmod 7\in\{0,1,6\}\quad\text{for every }j=0,\dots,d-1.
\]

`witness_check.py` accepts the canonical JSON schema

```json
{"d": 7, "size": 3686, "vertices": [[...], "..."]}
```

where `vertices` is either:

- a list of length-\(d\) integer coordinate tuples in \(\{0,\dots,6\}^d\), or
- a list of big-endian base-7 integer IDs, the convention already used by repository witnesses:
  \[
  \operatorname{id}=\sum_{j=0}^{d-1} c_j\,7^{d-1-j},\qquad 0\le \operatorname{id}<7^d.
  \]

The CLI is:

```bash
python3 -B -W error witness_check.py --witness <file.json> --d <d>
```

It prints a JSON verdict object. Exit status is `0` for `valid: true`, `1` for a rejected witness, and `2` for file/JSON-read errors. Optional `--json-out <path>` also writes the verdict.

The importable entry points are `check_witness(witness, d)`, `check_vertices(raw_vertices, d, claimed_size=None)`, `is_independent_set(...)`, and `validate_witness(...)`.

### What is enforced

- `d` and JSON `d` must be exact integers in \(1,\dots,7\) and must match `--d`.
- `size` is required by `check_witness`, must be an exact nonnegative integer, and must equal both `len(vertices)` and the number of distinct vertices.
- Vertex representations may not be mixed. Floats (including integral-valued floats such as `0.0`), booleans, strings, wrong-length coordinate rows, and non-integer entries are rejected.
- Base-7 IDs must lie in \([0,7^d-1]\); coordinate entries must lie in \(\{0,\dots,6\}\).
- Duplicate vertices are counted and rejected.
- Every unordered pair is checked for adjacency. Every failure reports `adjacent_pairs` and the first offending pair.

### Exact adjacency method and memory control

For \(d\le 7\), there are \(3^d-1\) nonzero offsets in \(\{0,1,6\}^d\). For each vertex \(u\), the validator computes \(u+\delta\pmod 7\) for all offsets and looks up the result in a Boolean membership table of size \(7^d\le 823{,}543\).

This is complete: every adjacent difference is one of those offsets, and because the offset set is closed under negation, every unordered adjacent pair is encountered from both endpoints. Hence `ordered_adjacency_hits == 2 * adjacent_pairs`. For \(d=7\), \(M=3686\), this is \(2186\times3686=8{,}057{,}596\) neighbor lookups rather than \(M^2/2=6{,}791{,}455\) Python-level pair tests; the lookup arrays are processed in memory-bounded chunks (roughly two million coordinate entries per chunk). The result is exact—there is no floating-point tolerance.

## Staged record-code search and validation

The permitted non-pod repository paths were searched for record-code or independent-set witness files at \(d=4,\dots,7\) with \(M\in\{108,367,1109,3670,3686\}\). Direct coordinate or integer-ID witness files were found for **every requested size**:

| \(d\) | \(M\) | Validated files | Result |
|---:|---:|---:|---|
| 4 | 108 | 3 | all `ACCEPT`, 0 adjacent pairs |
| 5 | 367 | 4 | all `ACCEPT`, 0 adjacent pairs |
| 6 | 1109 | 2 | all `ACCEPT`, 0 adjacent pairs |
| 7 | 3670 | 3 | all `ACCEPT`, 0 adjacent pairs |
| 7 | 3686 | 3 | all `ACCEPT`, 0 adjacent pairs |

The external proof bundle contains witnesses for \(k=2,3,4,5,7\) (plus \(k=10\)); it has **no \(k=6\) witness**. The \(d=6\), \(M=1109\) record was found and validated in two stage-12 files. The \(M=3670\) witness was found and validated in three files: a stage-5 big-endian integer-ID list, a stage-22 coordinate list, and a stage-25 canonical JSON list. The bundled \(M=10\) and \(M=33\) records were also validated.

All 17 files below were accepted with the exact claimed cardinality, no duplicates, no out-of-range/type errors, and zero adjacent pairs. Full paths are in `output.json` under `record_witnesses`.

| Label | \(d\) | \(M\) | SHA-256 | Verdict |
|---|---:|---:|---|---|
| `external_bundle_k2_10` | 2 | 10 | `fdce1ce025497a83c7e6adf372dbec03874c9221e8ba342c6391e0fe090e0f97` | ACCEPT |
| `external_bundle_k3_33` | 3 | 33 | `554ef429a5e5cd877f8920d5dc18f609a4594b3fa8510edc1407b2897e2b7a70` | ACCEPT |
| `external_bundle_k4_108` | 4 | 108 | `6aa5e87401efd697d02b895f816ac033dc7c5f4db19923618cf0d648436a3932` | ACCEPT |
| `external_bundle_k5_367` | 5 | 367 | `942f3cbea98a100596b1b5a23ad547b44b45bc07ac5ce3802cc0b716029497ce` | ACCEPT |
| `external_bundle_k7_3686` | 7 | 3686 | `8e4d1fac25620b75dd124ece31f3a55f3dbaf157132baebb9cab96f0f1568b4d` | ACCEPT |
| `stage12_seed_d4_108` | 4 | 108 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` | ACCEPT |
| `stage12_seed_d5_367` | 5 | 367 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | ACCEPT |
| `stage12_seed_d6_1109` | 6 | 1109 | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` | ACCEPT |
| `stage12_seed_d7_3686` | 7 | 3686 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | ACCEPT |
| `stage12_decoded_core_d6_1109` | 6 | 1109 | `62ee512a83a97322c9d8ae1a9d0deb61a39a412b8769483cf8e5c7e6f8bd5e44` | ACCEPT |
| `stage20_c3_c7_d7_3686` | 7 | 3686 | `5854abbfbf62f2f41c11e84349b0d4ec13d2ce472e65636c3e42fe097f5c6018` | ACCEPT |
| `stage5_WIT_CAL4_d4_108` | 4 | 108 | `42af5c953e850d230e31980048527f7f0c91f6204c55c765e63dca6d42eb3f62` | ACCEPT |
| `stage5_WIT_CAL5_d5_367` | 5 | 367 | `03c60a0ff02fdabdd5928ab70ace35641212c69214617411d7fb028e5cbc3bb5` | ACCEPT |
| `stage5_WIT_STRIKE2_d5_367` | 5 | 367 | `7bc2025f386ebd972325bd6ba98da82c2ae685df5e237861e8e6ead1909b7598` | ACCEPT |
| `stage5_WIT_STRIKE3_d7_3670` | 7 | 3670 | `d234f992f51a258f58b84408f372f3cb17beede88c3c9e2afe14439f0f8a3f91` | ACCEPT |
| `stage22_wa_c2_d7_3670` | 7 | 3670 | `205476ce9aa28ec57c817c341e90015fd62c1760786dccc429df4b86d723c5c2` | ACCEPT |
| `stage25_d7_seed_3670_chiral` | 7 | 3670 | `6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806` | ACCEPT |

This validates the listed files as independent sets of their claimed sizes. It does **not** prove those sizes are maximum for \(d\ge4\), nor does it improve a lower bound.

## Self-test results (exact captured output in `output.json`)

- **Importable API and CLI:** loaded and exercised; **9/9 CLI tests passed** with empty stderr and exit codes matching accept/reject.
- **Exact synthetic sets for \(d=1\):** exhaustive bitset branch-and-bound in the complement graph (fixing vertex 0 by translation invariance and using greedy-colouring bounds) certifies maximum size **3**; found set
  `[[0], [3], [5]]`. Validator accepts with 0 adjacent pairs; direct pairwise oracle agrees. Search nodes: 3.
- **Exact synthetic sets for \(d=2\):** the same exhaustive branch-and-bound certifies maximum size **10**; found set
  `[[0,0], [1,2], [2,4], [2,6], [3,2], [4,4], [4,6], [5,1], [6,3], [6,5]]`.
  Accepted both as coordinate tuples and as big-endian base-7 IDs; 0 adjacent pairs; pairwise oracle agrees. Search nodes: 56.
- **Corrupted witnesses rejected:**
  - duplicate vertex appended to the \(d=2\) set: rejected with `duplicate_vertices` and `claimed_size_mismatch_unique`;
  - adjacent pair `[[0],[2],[1]]` at \(d=1\): rejected with `adjacent_pair`, 2 unordered adjacent pairs;
  - out-of-range base-7 ID `[0,2,7]` at \(d=1\): rejected with `out_of_range`;
  - integral-valued float coordinate `[[0.0],[2],[4]]`: rejected with `invalid_vertex_type`;
  - claimed size 4 for 3 vertices: rejected with `claimed_size_mismatch_raw_length` and `claimed_size_mismatch_unique`;
  - declared \(d=1\) checked under `--d 2`: rejected with `dimension_mismatch`.
- **Random 50-vertex set at \(d=4\):** deterministic sample (seed `20261220`) rejected with **42** unordered adjacent pairs. The offset validator and an independent all-pairs Python oracle both return 42.
- **Staged records:** **17/17 accepted** with 0 adjacent pairs, covering all required sizes; no staged record file failed validation.

## Exact vs. numerical and killed/found summary

- **Exact:** all witness checks, counts, hashes, maximum-set certificates for \(d=1,2\), and corruption rejections use exact integer arithmetic. No numerical approximations, solvers, or tolerances are involved.
- **Found:** the validator and CLI work for \(d=1,\dots,7\); all requested record sizes exist in permitted repository paths and all 17 checked direct witness files are valid independent sets.
- **Killed:** duplicate, adjacent-pair, out-of-range, float, size-mismatch, and dimension-mismatch inputs; the deterministic random \(d=4\) 50-vertex set. No staged record code was killed.

## Closed-bucket check

Closest buckets: **[12, 18, 19]** (additive-energy/Fourier, multi-mode Bohr, and \(2^d\)-cube structural diagnostics on high-\(d\) independent sets). This worker proposes no new \(\Theta(C_7)\) upper-bound engine or spectral point; it only provides an exact primal-witness validator and record audit. It therefore does not revive any closed Bucket 1–28 assumption.
