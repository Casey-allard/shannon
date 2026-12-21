# Exact rational PSD / Farkas certificate manifest — formal specification

**Worker:** `qd-p6-w07` (Pod 6, independent adversarial audit)
**Aligned verifier:** `checks/verify_rational_farkas.py` **v1.0.1**, sha256
`37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`
(size 74,265 bytes, mtime 2026-12-21 00:17:13 EST).
**Machine interface:** `checks/verify_rational_farkas.py --schema` (authoritative;
captured in `evidence/schema_v1_0_1.json`). This document is the formal human
companion, independent mathematical review, edge-case catalogue and reference
example. It aligns with the implemented interface, not with a hypothetical one.

**Status of this worker's deliverable.** Spec + prototype + reference fixtures +
adversarial evidence. The verifier file itself is owned by lead `qd-pod6` and
was not modified by this worker. All writes are under
`runs/round1/pod6_audit/agents/qd-p6-w07/`.

**Critical review result (v1.0.0 -> v1.0.1).** The v1.0.0 exact-PSD oracle had a
soundness bug: it could declare a non-PSD symmetric matrix PSD, and therefore
could accept a bogus `exclusion_certificate`. Counterexample
`[[2,1,2],[1,2,0],[2,0,2]]` (determinant −2) was reported to the lead, fixed in
v1.0.1 (pivot-row snapshot), and is now rejected. Regression + independent
fuzz results are in Appendix A. Four non-soundness gaps remain documented in
§9 (model binding, `reduced_system` not used, float metadata, minor items).

---

## 0. TL;DR for producers (Pod 1) and auditors

1. A `rational_farkas` manifest is a JSON object with
   `manifest_kind = "rational_farkas"`, `claim_id`, `claim_type`, `system`,
   `certificate`, `reconstruction`.
2. `system` encodes an exact rational conic feasibility problem with **PSD
   matrix blocks** `X_b ⪰ 0` and **free scalar variables** `z_v`, subject to
   linear equations `Σ_b ⟨C_{b,k}, X_b⟩ + Σ_v F_{v,k} z_v = rhs_k`.
3. An **exclusion** certificate is a rational multiplier vector
   `y = reconstruction.map @ reconstruction.reduced_y` such that the PSD
   slacks `S_b = Σ_k y_k C_{b,k}` are all exactly PSD, every free variable is
   exactly stationary, and `y·rhs < 0` strictly. No floats are used anywhere in
   the check.
4. A **feasibility** certificate is the alternative: exact rational PSD primal
   blocks `X_b` and free values `z_v` satisfying every equation exactly.
5. `ok = true, accepted = true` proves only infeasibility (resp. feasibility) of
   the **manifest-supplied rational system**. It does **not** by itself prove
   `alpha*(C7⊠2) ≤ 10`: the system-to-model binding is an additional Pod-6
   audit step (§9.1).
6. Rational values: JSON integer (not bool) or string `"p/q"` with `q > 0`.
   Floats/exponents/NaN/Inf are rejected at every rational parse site.
7. Canonical hashes: SHA-256 of canonical JSON (sorted keys, compact
   separators, ASCII, no NaN); they are sensitive to rational-string spelling
   and dense-vs-sparse representation (see §2.3).

---

## 1. Mathematical problem class and semantics

### 1.1 The rational conic system

Let `L ≥ 1` (number of equations). The `system` object defines:

- a non-empty list of PSD blocks `b = 1..B`, block `b` of size `n_b ≥ 1`;
- free scalar variables `v = 1..V` (possibly `V = 0`);
- rational vectors `rhs ∈ Q^L`;
- for each block `b` and each `k ∈ {0,…,L−1}`, a symmetric rational matrix
  `C_{b,k} ∈ Sym_n_b(Q)`;
- for each free variable `v`, a rational vector `F_{v,·} = (F_{v,0},…,F_{v,L−1}) ∈ Q^L`.

The **system `Sys(system)`** is the existence of

```
X_b ∈ Sym_n_b(Q)  with  X_b ⪰ 0      for b = 1..B
z_v ∈ Q                              for v = 1..V
```

satisfying, for every `k = 0..L−1`,

```
Σ_b ⟨C_{b,k}, X_b⟩ + Σ_v F_{v,k} z_v = rhs_k,          (E_k)
```

where the pairing is the **full Frobenius sum**

```
⟨C, X⟩ := Σ_{i=0}^{n−1} Σ_{j=0}^{n−1} C[i][j] · X[i][j]
        =  Σ_i C[i][i] X[i][i] + 2 Σ_{i<j} C[i][j] X[i][j]     (C, X symmetric).
```

`⟨C, X⟩ = trace(C X)` for symmetric `C, X`. Note the factor 2 on off-diagonal
entries; this is exact and matters when encoding a scalar constraint from a
matrix entry (use `E_ij + E_ji` with coefficient `1/2` to extract `X_ij` for
`i < j`, or `E_ii` for a diagonal entry).

`X_b ⪰ 0` means positive semidefinite over the reals; the verifier decides it
by exact rational arithmetic (§5.3), never by floating eigenvalues.

### 1.2 Mode A — exclusion (infeasibility Farkas certificate)

Certificate: `certificate.kind = "infeasibility_farkas"` with multipliers
`y ∈ Q^L` obtained exactly as

```
y_full = reconstruction.map @ reconstruction.reduced_y .
```

Acceptance requires, **exactly over Q**:

```
(i)   S_b := Σ_k y_full[k] · C_{b,k}   is symmetric PSD,   for every block b;
(ii)  Σ_k y_full[k] · F_{v,k} = 0,                          for every free var v;
(iii) obj := Σ_k y_full[k] · rhs_k < 0  (strictly; margin := −obj > 0).
```

**Theorem 1 (Farkas exclusion).** If a certificate satisfies (i)–(iii), `Sys`
has no solution.

*Proof.* Let `(X,z)` solve `Sys`. Multiply `(E_k)` by `y_k` and sum over `k`:

```
Σ_b ⟨S_b, X_b⟩ + Σ_v (Σ_k y_k F_{v,k}) z_v = Σ_k y_k rhs_k = obj.
```

The free-variable term is `0` by (ii). Each `⟨S_b, X_b⟩ = trace(S_b X_b) ≥ 0`
because `S_b ⪰ 0` and `X_b ⪰ 0`. Hence the left side is `≥ 0`, while the right
side is `obj < 0` by (iii). Contradiction. ∎

The identity is a formal algebraic identity in the data (`y = map @ reduced_y`,
`S_b = Σ y_k C_{b,k}`, stationarity, `obj = y^T rhs`); no numerical tolerance
or eigenvalue approximation participates.

**Remarks.**

- Sign convention is fixed: `obj < 0` is required. `obj = 0` is inconclusive
  and rejected (`farkas.dual_objective_negative`).
- Any positive rational rescaling `y → λ y` (`λ > 0`) preserves (i)–(iii);
  `obj` and `margin` scale by `λ`. There is no normalization requirement.
- A variable that must be nonnegative is **not** a free variable; model it as
  a size-1 PSD block `X = [[s]]` with coefficient `±1`.
- Only the supplied `system` is used for the proof; `reduced_system` is not
  consulted (see §6 and §9.2).

### 1.3 Mode B — feasibility (rational primal certificate)

Certificate: `certificate.kind = "feasibility_primal"` with

- `certificate.blocks`: object keyed by **exactly** the block names; each value
  is a symmetric rational `n_b × n_b` matrix `X_b` (dense list of rows, or a
  symmetric sparse object per §2.2), required to be exactly PSD;
- optional `certificate.free_values`: rational vector of length `V` (default
  `[]` when omitted; `null` or wrong length is rejected).

Acceptance: every `X_b` is exactly PSD and every equation `(E_k)` holds exactly
with `z = free_values`. This certifies feasibility of `Sys`, not exclusion;
`claim_type` must be `feasibility_certificate` for `accepted = true`.

### 1.4 Objective bounds exposed as exact "objective gap"

The verifier has no separate optimization mode; an upper bound is encoded as
an infeasibility instance by adding a size-1 PSD block and one equation.

Let the base system (equations `k = 0..L0−1`) be feasible set `F`, and let an
objective be

```
q(X, z) := Σ_b ⟨Q_b, X_b⟩ + Σ_v q_v z_v
```

with symmetric rational `Q_b`, rational `q_v`. To prove `q(X,z) < T` for all
feasible `(X,z)`, add a size-1 PSD block `t` (variable `τ ≥ 0`) and equation
`k = L0`:

```
Σ_b ⟨Q_b, X_b⟩ + Σ_v q_v z_v − τ = T.                       (E_L0)
```

The augmented system is feasible iff there is `(X,z) ∈ F` with `q(X,z) ≥ T`
(take `τ = q − T ≥ 0`). Therefore an `infeasibility_farkas` certificate for the
augmented system proves `q(X,z) < T` for every `(X,z) ∈ F`.

**Theorem 2 (objective gap).** Let `y = (y_0,…,y_{L0})` be such a Farkas
certificate. The block `t` has `S_t = −y_{L0} ≥ 0`, so `y_{L0} ≤ 0`.

- If `y_{L0} < 0`, set `τ_dual := −y_{L0} > 0`, `r_k := y_k / τ_dual`
  (`k < L0`), and `β_dual := Σ_{k<L0} r_k b_k`. Dividing (i)–(iii) by
  `τ_dual` gives

  ```
  Σ_{k<L0} r_k C_{b,k} − Q_b ⪰ 0      (all b),
  q_v = Σ_{k<L0} r_k F_{v,k}          (all v),
  T − β_dual = −obj / τ_dual > 0.
  ```

  For every `(X,z) ∈ F`:
  `q(X,z) = β_dual − Σ_b ⟨Σ_k r_k C_{b,k} − Q_b, X_b⟩ ≤ β_dual < T`.
  `T − β_dual` is the exact certified objective gap.
- If `y_{L0} = 0`, the base system `F` is itself infeasible (the certificate
  uses none of `(E_L0)`): the bound is vacuous.

*Reference example 3* (§8.3) instantiates this with `max x` subject to
`0 ≤ x ≤ 2`: `T = 5/2`, `β_dual = 2`, exact gap `1/2`.

The producer must record the objective, threshold `T`, and interpretation in
optional manifest metadata (`target`); the verifier itself only proves
infeasibility of the augmented system.

### 1.5 What is *not* built into the verifier

- No graph, NPA degree, localizer, message count, or `alpha*` semantics is
  parsed or checked. `system` is an arbitrary rational conic system.
- No symmetry-reduction validity check. `map`/`reduced_y` are only an exact
  parameterization of `y_full`; the Farkas test is performed on the full
  `system`. (This is sound: the proof only needs `y_full` to satisfy (i)–(iii)
  for that `system`.) See §6 and §9.2.
- No float-vs-exact cross-check of a solver; a CLARABEL/SCS solve can only
  *locate* candidate data. Only the rational manifest is certified.

---

## 2. Formal manifest schema (v1.0.1)

### 2.1 Top-level object

| key | type | required | semantics / checks |
|---|---|---|---|
| `manifest_kind` | string | yes | must equal `"rational_farkas"` |
| `claim_id` | string | yes | non-empty after `.strip()`; echoed in result |
| `claim_type` | string | yes | one of `exclusion_certificate`, `feasibility_certificate`, `diagnostic` |
| `system` | object | yes | inline system object, or reference `{"path": str, "sha256": hex64}` (§2.4) |
| `certificate` | object | yes | certificate object (§2.5) |
| `reconstruction` | object | yes | multiplier map + canonical hashes (§2.3); required for **every** manifest, including `feasibility_primal` |
| `reduced_system` | object | no | optional system object (inline or reference); parsed, must be a valid system, and its `system_sha256` must equal `reconstruction.reduced_system_sha256`; otherwise unused |
| `target` | any | no | optional metadata; if a dict it is echoed to `result["target"]`; not validated |
| `source` | any | no | optional metadata; if a dict it is echoed to `result["source"]`; not validated |
| anything else | any | no | ignored by checks; still covered by the raw manifest bytes (`manifest_sha256`) |

### 2.2 System object

```json
{
  "psd_blocks": [
    {"name": "M", "size": 2, "constraint_coeffs": [C_0, ..., C_{L-1}]}
  ],
  "rhs": [b_0, ..., b_{L-1}],
  "free_variables": [
    {"name": "u", "coeffs": [F_0, ..., F_{L-1}]}
  ]
}
```

All three keys are required (exact key presence: `"psd_blocks"`, `"rhs"`,
`"free_variables"`).

- `psd_blocks`: non-empty list. Each entry object needs
  - `name`: non-empty string, unique across blocks;
  - `size`: JSON integer `n ≥ 1` (`type is int`, bool rejected);
  - `constraint_coeffs`: list of length exactly `L = len(rhs)`; each element is
    a symmetric `n × n` rational matrix in dense or symmetric-sparse form.
- `rhs`: non-empty list of `L` rationals.
- `free_variables`: list (possibly `[]`). Each entry needs
  - `name`: non-empty string, unique across free variables;
  - `coeffs`: list of length `L` of rationals.

**Matrix encodings** (used for `constraint_coeffs`, certificate primal blocks,
factor `L`):

1. *Dense symmetric*: `[[r_00, …, r_0,n−1], …, [r_n−1,0, …, r_n−1,n−1]]`;
   must be square with exactly `n` rows/cols; symmetry is checked entrywise
   (`C[i][j] == C[j][i]` exactly); violations reject.
2. *Sparse symmetric* (added in v1.0.1; only where symmetry is required):
   `{"sparse": [[i, j, rational], ...]}` with JSON-int indices
   `0 ≤ i ≤ j < n`, **no duplicate `(i,j)`**, unspecified entries zero, and
   each listed entry sets both `M[i][j] = M[j][i]`. Lower-triangle entries
   (`i > j`), out-of-range indices, non-integer/bool indices and duplicates
   are rejected. Sparse is **not** accepted for the non-symmetric factor matrix
   `L` (§2.5).
3. Anything else (dict without `"sparse"`, wrong length, non-list) rejects.

### 2.3 Reconstruction object and canonical hashes

```json
"reconstruction": {
  "map": [[ ... ], ...],          // L rows x R rationals
  "reduced_y": [ ... ],           // R rationals (R may be 0)
  "system_sha256": "<hex64>",
  "blocks_sha256": "<hex64>",
  "equations_sha256": "<hex64>",
  "reduced_system_sha256": "<hex64>"   // required iff reduced_system is present
}
```

- `reduced_y`: list of `R ≥ 0` rationals; `R = len(reduced_y)`.
- `map`: list of exactly `L` rows, every row a list of exactly `R` rationals.
  (`R = 0` is allowed: rows are `[]` and `y_full` is the zero `L`-vector. This
  is the natural choice for a primal-only `feasibility_certificate`.)
- `y_full := map @ reduced_y` over `Fraction` (exact). This is the only use of
  `map` / `reduced_y` in the certificate check (*not* checked against
  `reduced_system`).
- For an unreduced dual certificate: `R = L`, `map = I_L`, `reduced_y = y`.
- `system_sha256`, `blocks_sha256`, `equations_sha256` are **required**
  lowercase hex64 and must equal the canonical hashes recomputed from the raw
  system object:

```
canonical_json(obj) := json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                 ensure_ascii=True, allow_nan=False)
sha256_hex(x)       := hex(SHA-256(canonical_json(x).encode("utf-8")))

system_sha256    = sha256_hex(raw_system_object)
blocks_sha256    = sha256_hex(raw_system_object["psd_blocks"])
equations_sha256 = sha256_hex({"rhs": raw_system_object["rhs"],
                               "free_variables": raw_system_object["free_variables"]})
```

  "Raw system object" means the inline `system` value, or — for a reference —
  the JSON object parsed from the referenced file (not the reference wrapper).
- `reduced_system_sha256`: if a non-null `reduced_system` is present, it is
  required and must equal `system_sha256` of that reduced system; otherwise it
  is not checked.
- Hash sensitivity (important for producers): canonical JSON normalises key
  order and whitespace only. It does **not** normalize rational string
  spelling (`"1/2"` ≠ `"2/4"` → different `system_sha256`) nor matrix encoding
  (dense vs sparse forms of the same matrix → different hashes). Emit
  normalized rationals (integer if denominator 1, else reduced `"p/q"`) and a
  fixed encoding. `--hash-system SYSTEM.json` prints the three hashes for a
  standalone system file.

### 2.4 Inline vs referenced system

A `system` (or `reduced_system`) section is either

- the inline system object, or
- `{"path": "<file>", "sha256": "<hex64>"}`: the file bytes' SHA-256 must equal
  the declared lowercase hex64, the file must be valid strict JSON, and the
  parsed JSON value is then used as the raw system object. Relative paths
  resolve against the manifest's directory; absolute paths are accepted.
  Missing file, unreadable file, SHA mismatch, invalid JSON or invalid UTF-8
  fail closed.

`--hash-system FILE` reads a system JSON file (strict JSON, duplicate keys
rejected) and prints `raw_file_sha256`, the three canonical hashes and a
structural summary; exit 0 iff it parses as a valid system.

### 2.5 Certificate objects

#### A. `infeasibility_farkas`

Required: `kind = "infeasibility_farkas"`. Optional fields:

| field | type | check |
|---|---|---|
| `y` | list of `L` rationals | must equal `y_full = map @ reduced_y` exactly (check `certificate.y_equals_map_reduced_y`) |
| `claimed_dual_objective` | rational | must equal `obj = y_full · rhs` exactly |
| `claimed_margin` | rational | must equal `−obj` exactly and be `> 0` |
| `psd_factors` | object | optional explicit rational PSD factorizations; if present, must be a dict with **exactly** the block names as keys (unknown → `psd_factors.keys` fail; missing → `psd_factors.complete` fail) |

Each `psd_factors[block_name]` must be one of:

1. `{"weights": [w_0,…,w_m], "vectors": [[v_00,…,v_0,n−1], …, [v_m0,…,v_m,n−1]]}`
   with `len(weights) == len(vectors)`, all `w_j ≥ 0`, and exact identity
   `S_b = Σ_j w_j v_j v_j^T` (checked entrywise over `Q`); or
2. `{"L": <dense n×n rational matrix>, "D": [d_0,…,d_{n−1}]}` with all
   `d_i ≥ 0` and exact identity `S_b = L diag(D) L^T`.
   `L` is parsed with `symmetric=False`: it must be the full dense `n × n`
   list-of-lists form (sparse dict not allowed; non-square rejected).
   `D` must have length `n`.

Even when `psd_factors` is supplied and verified, the verifier independently
runs its own exact elimination PSD decision on every `S_b`; both must pass.
A factorization is an *additional* auditable witness of PSD-ness, not a
replacement for the elimination test.

#### B. `feasibility_primal`

Required: `kind = "feasibility_primal"`, `blocks`.

- `blocks`: JSON object whose key set must equal **exactly** the set of block
  names (`primal.block_keys`); values are symmetric rational `n_b × n_b`
  matrices, dense or symmetric-sparse (§2.2). Every block must pass exact PSD
  elimination (`primal.psd:<name>`). (PSD factorizations are not accepted here;
  the explicit matrix is the witness.)
- `free_values`: optional list of rationals of length `V` (number of free
  variables); omitted → `[]`; `null` or wrong length → `primal.free_values`
  fail. Extra keys ignored.
- Every equation `(E_k)` is evaluated with the full Frobenius pairing and must
  equal `rhs_k` exactly (`primal.equation:k`).

### 2.6 `claim_type` ↔ certificate kind

| `claim_type` | allowed `certificate.kind` | `ok` | `accepted` |
|---|---|---|---|
| `exclusion_certificate` | `infeasibility_farkas` only | all checks pass | `ok` |
| `feasibility_certificate` | `feasibility_primal` only | all checks pass | `ok` |
| `diagnostic` | either | all algebra/hash checks pass | always `false` |

A mismatch fails `claim_type_matches_certificate` and stops before algebra
checks (so `ok=false`, `accepted=false`). `accepted` is true iff `ok` and the
claim type matches the certificate kind. For `exclusion_certificate`, the
verifier has no other notion of "exclusion": it is exactly infeasibility of
the supplied `system` under the certificate.

---

## 3. Exact rational encoding

A **rational** is:

- a JSON integer (Python `type(x) is int`; booleans `true`/`false` rejected),
  interpreted as `x/1`; or
- a JSON string fully matching `^[+-]?[0-9]+(/[0-9]+)?$`; if it contains `/`,
  the denominator (digits only) must be `> 0`; value is `Fraction(int(num), den)`
  and is reduced for internal arithmetic.

Rejected at every rational parse site: JSON floats (`1.0`, `-0.5`), exponent
strings (`"1e3"`), `"1.5"`, empty string, whitespace, `null`, booleans, NaN /
Infinity constants (the strict JSON loader rejects non-finite constants and
duplicate object keys everywhere), `"1/0"`, negative denominators, non-numeric
strings.

Accepted as values (parsed by `Fraction`, normalized on output): `"+5"` → 5,
`"007"` → 7, `"1/02"` → 1/2, `"2/4"` → 1/2, `"-0/3"` → 0. Output rationals in
reports (`summary.dual_objective`, `summary.margin`, check details) use the
canonical form `str(numerator)` if denominator 1 else `"num/den"` in lowest
terms with positive denominator.

**Gap G3:** the strict JSON loader does not globally reject float tokens; only
values that reach a rational parser (system matrices/rhs/free coeffs,
reconstruction map/reduced_y, certificate y/claimed_*/factors/free_values) are
checked. A float placed in ignored metadata (e.g. `target`, `source`, or an
unused top-level key) is accepted while `ok=true, accepted=true`
(reproduced in `reference/adversarial/metadata_float_accepted_by_v1_0_0.json`).
No float in ignored metadata influences any check or reported exact value.

---

## 4. Acceptance conditions (check-by-check)

The verifier collects named checks; `ok = all checks pass`. For a
`manifest_kind="rational_farkas"` manifest the check names emitted (v1.0.1) are:

**Shape / hashing**

1. `manifest.kind` — `manifest_kind == "rational_farkas"`.
2. `claim_id` — non-empty string (stripped).
3. `claim_type` — in the allowed tuple.
4. `system.hashable` — system object has `rhs` + `psd_blocks` and canonical
   hashes can be computed. (Hash computation precedes strict structure parse;
   missing `free_variables` fails later in `system.structure`.)
5. `system.structure` — full system parse: non-empty blocks, unique names,
   positive int sizes, `len(constraint_coeffs) == L`, every coefficient
   symmetric square rational; `rhs` non-empty; unique free-variable names,
   `coeffs` length `L`.
6. `reconstruction.present`; then `reconstruction.system_sha256`,
   `reconstruction.blocks_sha256`, `reconstruction.equations_sha256` — each
   lowercase hex64 and exactly equal to the recomputed canonical hash. A
   failure in any `reconstruction.*` check stops verification early.
7. `reconstruction.map` — `L` rows of length `R = len(reduced_y)`; `reduced_y`
   parsed as rational list (raises → `input_error` fail).
8. If `reduced_system` is present and non-null: its own parse checks
   (`reduced_system.structure`) and `reconstruction.reduced_system_sha256`
   equality; failure stops early.
9. `certificate.present`; `certificate.kind` in allowed tuple.
10. `claim_type_matches_certificate` — §2.6; failure stops early.

**Infeasibility certificate (`infeasibility_farkas`)**

11. `certificate.y_equals_map_reduced_y` — only if `certificate.y` is present.
12. `farkas.dual_objective_negative` — `obj = Σ y_full[k] rhs[k] < 0`.
13. `farkas.claimed_dual_objective` — only if present; exact equality with `obj`.
14. `farkas.claimed_margin` — only if present; exact equality with `−obj` and
    `> 0`.
15. `farkas.free_variable_zero:<name>` for each free variable — exact zero of
    `Σ_k y_full[k] F_{v,k}`.
16. `psd_factors.object` / `psd_factors.keys` / `psd_factors.complete` — shape,
    no unknown block names, all blocks covered (i.e. exactly the block-name
    key set) when `psd_factors` is present.
17. For every block: `psd.block:<name>` — exact Gaussian elimination PSD
    verdict on `S_b`; optional `psd.factor:<name>` — exact factorization
    identity check when a factor for that block is supplied.
18. `input_error`/`internal_error` would fail closed (not expected on valid
    schema).

**Feasibility certificate (`feasibility_primal`)**

19. `primal.blocks`, `primal.block_keys` — object keyed by exactly the block
    names.
20. `primal.psd:<name>` for every block — exact PSD via elimination.
21. `primal.free_values` — rational list of length `V` (empty if `V=0` and
    omitted).
22. `primal.equation:<k>` for every `k` — exact equation equality.

**Verdicts**

- `ok = all checks pass`.
- `accepted = ok ∧ ((claim_type=="exclusion_certificate" ∧ kind=="infeasibility_farkas") ∨ (claim_type=="feasibility_certificate" ∧ kind=="feasibility_primal"))`.
- `diagnostic`: `accepted=false` always.
- Result fields: `tool`, `version` (`"1.0.1"`), `path`, `manifest_kind`,
  `ok`, `accepted`, `checks` (`{name, ok, detail}` list), `failed_checks`,
  `summary` (structural counts; exact `dual_objective`/`margin` strings when
  Farkas; `y_full_sha256`; `psd_blocks_verified` or `primal_blocks_verified`),
  `system_hashes`, `system_info` (`inline` or reference path/file_sha256),
  `manifest_sha256` (raw manifest bytes, when read from a file),
  `claim_id`, `claim_type`, `certificate_kind`, and optional `target`/`source`
  (dict only).
- Exit codes: `--manifest`/`--scan-dir`/`--selftest` → 0 iff report `ok`;
  1 if any checked object fails (or `--hash-system` parse fails); 2 on CLI
  usage errors. `--json-out PATH` writes the same JSON atomically.
- `--scan-dir DIR`: recursively scans `*.json`; a file is verified only if it
  parses as a JSON object with top-level `manifest_kind == "rational_farkas"`;
  invalid JSON and other JSON files are counted as `skipped_json_files`, not
  failures. Use explicit `--manifest` for fail-closed single-file verification.

---

## 5. Exact PSD decision and factorization checks

### 5.1 The elimination algorithm (v1.0.1)

`symmetric_psd_evidence(M)` copies `M` to `A` (exact `Fraction` entries) and
for `i = 0..n−1`:

1. if `A[i][i] < 0` → **not PSD** (`negative_diagonal`, index `i`);
2. if `A[i][i] == 0`: scan `A[i][j]` for `j > i`; any nonzero entry → **not
   PSD** (`zero_diagonal_nonzero_offdiag`); otherwise record a zero pivot and
   `continue` (the remaining row/column is zero);
3. if `A[i][i] > 0`: record pivot, set `inv = 1/A[i][i]`, snapshot
   `pivot_row = A[i][:]`, and for every `r > i` with `a = A[r][i] != 0` set
   `factor = a·inv`, `A[r][c] −= factor·pivot_row[c]` for `c = i+1..n−1`,
   `A[r][i] = 0`; after the `r`-loop zero `A[i][r]` for `r > i`.

If the loop completes → **PSD**; evidence lists positive pivots and zero
pivots. This is exact symmetric Gaussian elimination (Schur-complement
congruence); it decides PSD exactly over `Q`.

**Correctness.** For symmetric `M`: if `M₀₀ < 0` not PSD. If `M₀₀ = 0`, for
PSD `M` we must have `M₀ⱼ = 0` for all `j` (2×2 principal minor
`M₀₀M_jj − M₀ⱼ² = −M₀ⱼ² ≥ 0`). If `M₀₀ > 0`, `M ⪰ 0` iff its Schur
complement `M_rest − M[:,0]M[0,:]/M₀₀ ⪰ 0` (inertia congruence). Induction
gives the algorithm. The pivot row must stay immutable during all trailing
row updates (the v1.0.0 bug violated this; see Appendix A).

### 5.2 Factorizations checked

`check_psd_factor(S, factor)` accepts exactly:

- `{"weights": [w], "vectors": [v]}`: requires `len(w)==len(v)`, `w_j ≥ 0`,
  computes `Σ_j w_j v_j v_j^T` exactly and compares all `n²` entries;
- `{"L": L, "D": D}`: `L` dense `n×n` rational, `D` length-`n` rationals with
  `D_i ≥ 0`; computes `L diag(D) L^T` exactly and compares all `n²` entries.

Rational factorization is a sufficient PSD witness; the verifier additionally
runs elimination. A producer may emit either form (or omit `psd_factors`).

### 5.3 Why not eigenvalues / principal minors alone

Float eigenvalues are never used. All-principal-minors `≥ 0` is a correct PSD
test but requires `2^n − 1` determinants (exponential; used only in our
independent small-`n` fuzz ground truth). Leading principal minors alone are
**not** sufficient for PSD (e.g. `[[0,0],[0,−1]]` has leading minors `0, 0`).
Elimination is polynomial and exact.

---

## 6. Symmetry reduction, the reconstruction map, and hashes — exact meaning

The implemented interface's notion of "reconstruction" is:

```
reduced_y ──map──▶ y_full ∈ Q^L ──▶ (S_b = Σ_k y_full[k] C_{b,k}, stationarity, obj)
```

- `map` is an arbitrary rational `L × R` matrix; `reduced_y` is a length-`R`
  vector in the symmetry-reduced dual coordinates. `y_full = map @ reduced_y`.
- The verifier checks the Farkas conditions on **`system`** with `y_full`.
- The three canonical hashes bind the manifest's `reconstruction` to the exact
  equation/block data of `system` (and the raw-file SHA-256 binds an external
  system file).

What this **does** prove: if `system` is the symmetry-reduced full moment/
localizer SDP (or any exact rational conic system) and `y_full` satisfies
(i)–(iii), then `system` is infeasible. The map is not needed for soundness
once `y_full` is known; it documents how the full multiplier was obtained from
the reduced dual and permits the producer to store only `reduced_y` plus the
map.

What this **does not** prove (see §9.2): that `map` is the symmetry-reduction
adjoint, that `reduced_y` solves any reduced-level Farkas system, that
`reduced_system` (if supplied) is related to `system` by `map`, or that
`system` is the C7⊠C7 degree-4 clique-localizer model. `reduced_system` is
parsed and hashed but is never read by `_verify_infeasibility` or
`_verify_feasibility`.

For an infeasibility proof only the **dual** reconstruction is relevant; a
primal reconstruction map from reduced moment variables to full moments is not
part of the v1.0.1 manifest. If Pod 1 wants to record it, put it in optional
metadata / `reduced_system` / the audit report; `feasibility_primal` can
certify a full primal feasible point directly.

**Guidance for Pod 1 (encoding the C7⊠C7 degree-4 system).** No code change is
needed to encode a symmetry-reduced SDP in the `system` schema:

1. Put each real symmetric PSD matrix variable (symmetry-reduced moment block,
   localizer block, or realified complex Hermitian block) as a `psd_blocks`
   entry `X_b`; put free scalar parameters (`p`, traces, scalars eliminated
   from equalities, etc.) as `free_variables`.
2. Convert every linear equality to `(E_k)` form: each entry/functional
   `Σ c_i x_i = b` becomes `Σ_b ⟨C_{b,k}, X_b⟩ + Σ_v F_{v,k} z_v = b`, with
   symmetric `C_{b,k}`: for a diagonal coordinate `(X_b)_{ii}` use `E_ii`; for
   an off-diagonal coordinate `(X_b)_{ij}` (`i<j`) use `(E_ij + E_ji)/2`
   (because `⟨E_ij + E_ji, X⟩ = 2 X_ij`). For scalar linear inequalities
   `a·x ≤ b` add a size-1 PSD block `s` and equation `a·x + s = b`; for
   `a·x ≥ b` use `a·x − s = b`.
3. For inequality-type PSD constraints `S_j(x) ⪰ 0` affine in free variables
   `x`, introduce a PSD block `X_j` and entrywise equations
   `(X_j)_{ij} = (S_j(x))_{ij}`; or directly keep only block variables and
   add their relation equations. Either representation yields the same cone.
4. Compute `y_full` (rationalized dual multipliers), arrange `map`/`reduced_y`
   so `y_full = map @ reduced_y` (for an unreduced certificate use the
   identity), and compute hashes with `--hash-system`.
5. Supply `reduced_system` only if you want its hash recorded; it is optional
   and has no effect on `accepted`.

**Complex Hermitian blocks — realify exactly (Appendix B).** With
`H = R + iS` (`R` real symmetric, `S` real skew-symmetric), the real symmetric
matrix `Φ(H) = [[R, −S], [S, R]]` is PSD iff `H` is PSD. For Hermitian `C`,
`Re tr(C H) = ½ ⟨Φ(C), Φ(H)⟩_F`. Thus encoding `Re tr(C H) = b` with block
`Φ(H)` requires coefficient `Φ(C)` and `rhs = 2b`, or coefficient `Φ(C)/2`
and `rhs = b`. Do not mix the two conventions. If your symmetry-adapted basis
uses complex roots of unity (`ζ7`), transform to a rational basis (or a
rational realification) *before* building the manifest: the verifier accepts
only rational entries.

---

## 7. Edge cases and failure catalogue (observed on v1.0.1)

| Case | Behaviour | Evidence / notes |
|---|---|---|
| `rhs = []` (L=0) | reject (`system.structure`: rhs non-empty) | selftest `system.empty_equations.rejected` |
| `psd_blocks = []` | reject | parser |
| block `size` 0 / negative / float / bool | reject | `type(size) is int and size >= 1` |
| duplicate block name / free-var name | reject | parser |
| duplicate JSON key anywhere | reject (`InputError`) | strict loader |
| `NaN`, `Infinity`, `-Infinity` token | reject | `parse_constant` |
| malformed JSON / non-object manifest | reject | loader / manifest.object |
| float in a rational slot (e.g. matrix entry, rhs, map, y, factor, free_values) | reject | `parse_rational` |
| `true`/`false` in a rational slot or rhs | reject | `type(x) is int` excludes bool |
| `null` in a rational slot / `free_values` / `psd_factors` / `reduced_system` | reject (where parsed); `reduced_system: null` treated as absent | parser |
| `"1/0"`, `"1/-2"`, `"1.5"`, `"1e3"`, `""`, `" 1"` | reject | rational regex/den>0 |
| `"+5"`, `"007"`, `"1/02"`, `"2/4"`, `"-0/3"` | accepted as 5, 7, 1/2, 1/2, 0 | `evidence/edge_probe.json` |
| non-reduced/differently spelled rationals | same value, **different** canonical hash | `hash_encoding_sensitive` in edge probe |
| dense matrix not symmetric | reject (`system.structure`) | selftest `system.non_symmetric_matrix.rejected` |
| dense matrix wrong shape | reject | parser |
| sparse lower-triangle / out-of-range / duplicate `(i,j)` / bool index | reject | selftest + edge probe |
| sparse dict for factor `L` | reject (`sparse encoding is only allowed for symmetric matrices`) | parser |
| sparse dict in `certificate.blocks` (primal) | accepted (symmetric) | edge probe `sparse_certificate_block_accepted` |
| `free_variables = []` | accepted | reference exclusion/objective examples |
| free var treated as nonneg automatically | **no** — free means unrestricted; model `≥0` as size-1 PSD block | §1.2 |
| `map` has wrong row count | reject `reconstruction.map` | selftest `map_row_mismatch` |
| row lengths inconsistent | reject `reconstruction.map` (parse length R) | parser |
| `R = 0` (`reduced_y=[]`, `map=[[]...[]]`) with primal cert | accepted | `feasibility_primal_zero_map_edge.json` |
| identity map unreduced | accepted | `R=L`, `map=I_L` |
| `certificate.y` differs from `map @ reduced_y` | reject | selftest |
| `obj = 0` | reject (`farkas.dual_objective_negative`) | adversarial fixture |
| `obj > 0` | reject | selftest `farkas.positive_objective.rejected` |
| `S_b` negative diagonal | reject | selftest |
| `S_b` zero diagonal with nonzero off-diagonal | reject | selftest `zero_diag_nonzero_row` |
| `S_b = 0` matrix | PSD (accepted; e.g. objective example block X) | reference objective example |
| row-mutation bug matrix `[[2,1,2],[1,2,0],[2,0,2]]` | v1.0.0 accepted; v1.0.1 rejects (`psd.block:X`) | Appendix A |
| `claimed_dual_objective` / `claimed_margin` mismatch | reject | selftest |
| `claimed_margin` present but non-positive | reject (must equal `−obj > 0`) | code |
| `psd_factors` missing a block / unknown block / non-dict | reject | selftest + code |
| wrong factor identity or negative weight/D | reject | selftest |
| empty weights/vectors with zero matrix | valid factorization (vacuously) | reference objective example |
| `L` factor non-square / sparse | reject | parser |
| `psd_factors` present but `S_b` non-PSD | reject (independent elimination still runs) | code |
| `primal.blocks` missing/extra key | reject | code |
| `primal` block non-PSD | reject | selftest |
| `primal` equation off by any nonzero rational | reject | selftest |
| `free_values` absent with V>0 | default `[]` → length mismatch reject | code |
| `free_values: null` | reject | edge probe |
| `claim_type` mismatch with cert kind | reject | selftest |
| `claim_type: diagnostic`, valid algebra | `ok=true`, `accepted=false` | selftest |
| `claim_type: diagnostic`, invalid algebra | `ok=false`, `accepted=false` | code |
| missing `reconstruction` | reject | selftest |
| wrong `system_sha256` / `blocks_sha256` / `equations_sha256` | reject | selftest |
| external ref bad sha / missing file | reject | selftest |
| `reduced_system` present without `reduced_system_sha256` or mismatch | reject | code |
| `reduced_system: null` | treated as absent | code |
| extra unknown keys in manifest / system / blocks / cert | ignored by checks; hashed in `system_sha256` if inside system | code |
| non-dict `target`/`source` | ignored (not echoed) | edge probe |
| float in unused metadata (`target`, top-level extra) | **accepted** (gap G3) | adversarial fixture |
| `--scan-dir` on unparseable JSON | skipped, not failed | code |
| very large rationals / big blocks | exact big-int fractions; no arbitrary caps; dense elimination O(n³) per block; sparse system encoding available | §9.4 |

---

## 8. Reference examples (exact, hand-checkable)

All files are in `reference/`, generated by `reference/build_reference_examples.py`,
and were run through `checks/verify_rational_farkas.py` v1.0.1 by
`reference/check_reference.py`; captured results are in
`evidence/reference_checks.json` and `evidence/verifier_v1_0_1_examples.json`.

### 8.1 `exclusion_reference.json` — symmetry-reduced Farkas exclusion

System (`system_sha256 = 527e0669…b6af1`,
`blocks_sha256 = 8fe755bd…dcdb`, `equations_sha256 = 51cb2ef2…ea8`):

- Blocks: `M` size 2, `s` size 1.
- Free variables: `u` with `coeffs = [3, 5, 0]`.
- `rhs = [1, 1, "1/2"]`.
- Equations:
  - `k=0`: `x00 + x11 + 2s + 3u = 1` (`C_{M,0} = I_2`, `C_{s,0} = [[2]]`)
  - `k=1`: `x00 − x11 + 5u = 1` (`C_{M,1} = diag(1,−1)`, `C_{s,1}=[[0]]`)
  - `k=2`: `x01 + 0·u = 1/2` (`C_{M,2} = [[0,1/2],[1/2,0]]`, `C_{s,2}=[[0]]`)
- Reconstruction: `reduced_y = ["1/8", "-1/2"]`,
  `map = [[5,0],[-3,0],[0,2]]`, so `y_full = (5/8, −3/8, −1)`.
- Certificate: `kind = "infeasibility_farkas"`,
  `claimed_dual_objective = "-1/4"`, `claimed_margin = "1/4"`,
  `psd_factors = {"M": {"weights":["1"], "vectors":[["1/2","-1"]]},
                 "s": {"L":[[1]], "D":["5/4"]}}`.

Hand check:

```
S_M = (5/8) I + (−3/8) diag(1,−1) + (−1) [[0,1/2],[1/2,0]]
    = [[1/4, −1/2], [−1/2, 1]] = [1/2, −1]^T [1/2, −1]  ⪰ 0
S_s = 2·(5/8) = 5/4 ⪰ 0
u stationarity: 3·(5/8) + 5·(−3/8) + 0·(−1) = 0
obj = (5/8)·1 + (−3/8)·1 + (−1)·(1/2) = −1/4 < 0
```

Verifier result: `ok=true, accepted=true`, `failed_checks=[]`;
`summary.dual_objective="-1/4"`, `summary.margin="1/4"`,
`summary.y_full_sha256 = 142e82f8…9c36`. Check list includes
`farkas.dual_objective_negative`, `farkas.claimed_dual_objective`,
`farkas.claimed_margin`, `farkas.free_variable_zero:u`, `psd.block:M`,
`psd.factor:M`, `psd.block:s`, `psd.factor:s`, `psd_factors.complete`.

### 8.2 `feasibility_primal_reference.json` — exact primal feasible point

System (`system_sha256 = 6180595f…3b14f8`): blocks `M` (size 2), `s` (size 1);
free `u` with `coeffs=[0,2]`; `rhs=[3,"1/2"]`; equations
`k=0: x00 + x11 + s = 3`, `k=1: x01 + 2u = 1/2`.
Certificate: `blocks = {"M": [[1,"1/2"],["1/2",1]], "s": [[1]]}`,
`free_values = [0]`. `M` has eigenvalues `3/2, 1/2 > 0` (det `3/4 > 0`);
`x00 + x11 + s = 1+1+1 = 3`; `x01 + 2·0 = 1/2`. Reconstruction is the identity
map (`R=L=2`, `reduced_y=[0,0]`). Result: `ok=true, accepted=true`;
`primal.equation:0/1` pass, `primal.psd:M/s` pass.

`feasibility_primal_zero_map_edge.json` uses the same system/certificate with
`reduced_y=[]`, `map=[[],[]]`; result `ok=true, accepted=true` (documents the
boilerplate-free R=0 case for primal-only manifests).

### 8.3 `objective_gap_reference.json` — exact upper bound via Farkas

Toy SDP: `max x` subject to `x ≥ 0`, `x + s = 2`, `s ≥ 0`, optimum `2`.
Threshold `T = 5/2`, augmented with block `t` (`τ ≥ 0`) and equation
`x − τ = 5/2`. System blocks: `X` (`coeffs [1],[1]`), `s` (`[1],[0]`),
`t` (`[0],[-1]`); `rhs = [2, "5/2"]`; no free vars.
Reconstruction identity `map=[[1,0],[0,1]]`, `reduced_y=[1,-1]` → `y=(1,−1)`:
`S_X = 1·1 + (−1)·1 = 0 ⪰ 0`, `S_s = 1 ⪰ 0`, `S_t = (−1)(−1) = 1 ⪰ 0`;
`obj = 1·2 + (−1)·(5/2) = −1/2 < 0`.
The augmented system is infeasible, so every feasible `x < 5/2`; with
`τ_dual = −y_1 = 1`, `r_0 = y_0/τ_dual = 1`, `β_dual = r_0·2 = 2`, exact gap
`T − β_dual = 1/2 = −obj/τ_dual`. Verifier result: `ok=true, accepted=true`,
`summary.dual_objective="-1/2"`, `summary.margin="1/2"`; the zero slack block
`X` exercises the `S_b = 0` PSD case. `psd_factors` uses empty weights/vectors
for `X` and `L=[[1]], D=[1]` for `s,t`.

### 8.4 Adversarial fixtures (all in `reference/adversarial/`)

| file | expected on v1.0.1 | actual |
|---|---|---|
| `psd_oracle_bug_bogus_exclusion.json` | rejected (`psd.block:X`; v1.0.0 accepted!) | rejected, `accepted=false` |
| `nonpsd_2x2_rejected.json` | rejected (`psd.block:X`) | rejected |
| `zero_objective_rejected.json` | rejected (`farkas.dual_objective_negative`) | rejected |
| `metadata_float_accepted_by_v1_0_0.json` | accepted (documented gap G3) | `ok=true, accepted=true` |

The PSD-bug fixture system is `<A,X> = −1`, `X ⪰ 0`, with
`A = [[2,1,2],[1,2,0],[2,0,2]]`, and it is **feasible**:
`X = (1/2) u u^T`, `u = (−3,1,2)` (so `u^T A u = −2` and `(1/2)u^T A u = −1`).
Explicit rational witness:
`X = [[9/2, −3/2, −3], [−3/2, 1/2, 1], [−3, 1, 2]] ⪰ 0` (rank 1).
With `y = 1`, `S = A` (non-PSD) and `obj = −1 < 0`: v1.0.0's oracle returned
PSD for `A` (positive pivots 2, 3/2; zero pivot at index 2), so every check
passed; v1.0.1 returns `ok=false` (`psd.block:X`, elimination hits
`negative_diagonal` −2/3 at index 2). Direct evidence:
`prototype/psd_oracle_v1_0_0_repro.py` runs the verbatim v1.0.0 oracle body
monkeypatched into v1.0.1 on this manifest → `ok=true, accepted=true,
dual_objective="-1"`, while unpatched v1.0.1 → `ok=false, accepted=false`
(captured in `evidence/psd_v1_0_0_oracle_repro.json`).

---

## 9. Remaining gaps and recommended hardening

These are properties of the implemented v1.0.1 interface, not bugs in its
stated algebra. They were reported to lead `qd-pod6`, who acknowledged them.

### 9.1 G1 (highest priority) — no semantic binding to C7⊠C7 / the degree-4 NPA model

`accepted=true` certifies infeasibility (or feasibility) of the **supplied**
`system` object. The verifier:

- does not require `graph`, `level`, `m`, `model`, or any `alpha*` statement;
- does not validate `target` / `source` (they are optional, arbitrary, and only
  echoed if dicts);
- checks only self-consistency hashes of the supplied `system`; a manifest can
  hash a wrong/trivial system and be accepted.

**Campaign acceptance rule (mandatory until the schema changes):** a
`rational_farkas` exclusion certificate counts as an `alpha*(C7⊠2) ≤ 10`
exclusion **only after** a Pod-6 binding audit records, for the exact manifest:

1. the full-system builder script + inputs (graph C7⊠C7, 49 vertices, degree-4
   clique-localizer/NPA moment model with 2×2 clique master localizers
   `K_i(Q)`, message count `m=11`, corrected blockers: no explicit-zero bloat /
   missing zero rows / redundant inequalities removed or accounted) pinned by
   SHA-256;
2. an independent fresh re-run of that builder (or a checked canonical
   generator inside the audit pipeline) that reproduces
   `reconstruction.system_sha256`, `blocks_sha256`, `equations_sha256` and the
   manifest's `system` canonical hash exactly;
3. a check that the equation set is the claimed relaxation (normalization,
   traciality/sum rules, zero-product/orthogonality relations, PSD blocks for
   moment and localizer matrices) and that no invalid inequality was added
   (e.g. the known-invalid `V_Q ⪯ H` localizer `L_{R_Q}` must not appear);
4. a `model_binding_verified: true` flag + evidence hashes in `SYNC_01.json`.

Until then, reports must say "exact exclusion certificate for the supplied
rational system", not "proved alpha* ≤ 10".

**Recommended schema extension** (backward-compatible optional fields, then
made mandatory for `exclusion_certificate` in a future v1.1+):

```json
"model": {
  "graph": "C7⊠C7", "n_vertices": 49, "level": 4,
  "model_kind": "degree4_clique_localizer_npa", "m": 11,
  "claim": "alpha*(C7⊠C7) <= 10",
  "builder_script_sha256": "<hex64>",
  "model_digest": "<sha256 of canonical full model data>"
}
```

with a verifier mode (e.g. `--require-model-binding`) that rejects excluding
certificates lacking these fields and compares `model_digest` against a
canonical generator shipped with the verifier.

### 9.2 G2 — `reduced_system` and symmetry reduction are not verified

`reduced_system` is parsed structurally and hash-checked, but never used in the
Farkas test. `map` / `reduced_y` need not be the adjoint of any symmetry
reduction; any rational factorization `y_full = map @ reduced_y` is accepted.
This is sound (the proof is on `system` with `y_full`) but means the phrase
"symmetry-reduced certificate" is provenance, not a checked claim.

**Options:** (a) keep as-is and state the scope (this SPEC does); or (b) add a
reduced-level verification: `reduced_y` must satisfy the reduced Farkas
conditions for `reduced_system`, and `map` must satisfy a checked reconstruction
identity (e.g. `map^T C_full ...`); or (c) drop `reduced_system`/`map` entirely
and accept `y_full` directly (simplest; loses the "reduced" audit trail).
If (b) is added, also check that `reduced_system` is actually derivable from
`system` by the claimed symmetry group (group generators + orbit/block map),
otherwise it remains decorative.

### 9.3 G3 — float tokens in unused metadata are accepted

`no_floats_in_certificate: true` in `--schema` is true only for parsed
certificate data. A float anywhere else (e.g. `target`, `source`, an ignored
top-level key, an extra key inside `system`/blocks) is accepted; reproduced in
`reference/adversarial/metadata_float_accepted_by_v1_0_0.json`
(`ok=true, accepted=true`). It cannot affect the algebra or the exact reported
values, but it contradicts a literal reading of the flag.

**Recommendation:** reject any JSON float globally for `rational_farkas`
manifests (e.g. `parse_float` hook raising `InputError`, or a recursive scan
over the parsed manifest), or reword the schema flag to
`no_floats_in_parsed_certificate_data`. Low soundness risk.

### 9.4 G4 — performance / representation notes

- The sparse symmetric coefficient encoding `{"sparse": [[i,j,rational],...]}`
  added in v1.0.1 removes the dense `L × Σ_b n_b²` storage blow-up. Use it for
  the full degree-4 system. Note `system_sha256` hashes the sparse form as
  written; dense and sparse versions of the same system have different hashes.
- PSD elimination is dense `O(n_b³)` exact `Fraction` arithmetic per block;
  rational entries can grow. For large blocks production of `psd_factors` is
  useful as an auditable witness, but v1.0.1 still runs elimination too.
  There are no arbitrary size caps (per campaign policy).
- `parse_matrix` allocates dense `n×n` `Fraction` matrices from sparse input
  (necessary for elimination).

### 9.5 G5 — documentation / ergonomics nits

- Module docstring in v1.0.1 still says `Tool version 1.0.0`; `VERSION` and
  `--schema` correctly report `1.0.1`. Update the docstring.
- `reconstruction` is mandatory for `feasibility_primal` manifests even though
  the primal check never uses `map`/`reduced_y`; the documented workaround is
  `reduced_y: []`, `map: [[], …, []]` (L empty rows), verified accepted.
- `reduced_system: null` is silently treated as absent; a present non-null
  `reduced_system` requires `reconstruction.reduced_system_sha256`.
- `--scan-dir` silently counts unparseable JSON as skipped; explicit
  `--manifest` fails closed. Keep this distinction in audit reports.
- Optional metadata (`target`, `source`) is unvalidated; non-dict values are
  silently dropped from the report.

### 9.6 G6 — hash canonicalization is representation-sensitive

Canonical JSON does not canonicalise rational strings or dense/sparse forms.
Producers must emit normalized rationals and a fixed matrix encoding, and
compute hashes from the exact object placed in the manifest (`--hash-system`
helps for external system files). If a system is transformed after hashing,
all three reconstruction hashes must be recomputed. This is intentional
(integrity of the exact submitted bytes), but should be stated in producer
instructions.

### 9.7 G7 — factorization shape restrictions

`psd_factors` with `L,D` requires `L` to be a full dense `n×n` rational matrix
and `D` length `n`; a thin `n×r` factor is not accepted. Pad with zero columns
and zero `D` entries if needed. `weights`/`vectors` accepts any number `m` of
rank-one terms including 0.

### 9.8 G8 — objective-bound semantics are not encoded in the verifier

There is no explicit "upper bound" certificate kind; the objective-gap theorem
(§1.4) is a producer-side encoding pattern using a 1×1 slack block and an extra
equation, with the threshold `T` and interpretation recorded in `target`
metadata. Auditors must check that the augmented system really encodes
`q(X,z) ≥ T` (sign of the slack and coefficient matrices) when interpreting
`accepted=true` as a bound. Recommended: add a first-class `objective` section
in a future schema version and have the verifier check its encoding.

---

## Appendix A — PSD oracle postmortem (v1.0.0 → v1.0.1)

**v1.0.0 bug.** `symmetric_psd_evidence` looped rows `r > i` and set
`row_i[r] = 0` inside the loop (where `row_i = A[i]`, the pivot row). Later
rows `r' > r` then read `row_i[r] == 0` when updating column `r`, dropping the
Schur-complement term `−factor · A[i][r]`; the lower-triangle entry
`A[r'][r]` stayed stale, and the next pivot used an incorrect
`a = A[r][i]`. Trace of the counterexample `A = [[2,1,2],[1,2,0],[2,0,2]]`:

- pivot 0 = 2. Correct Schur complement of the remaining 2×2 block is
  `[[2,0],[0,2]] − ½·[1,2]^T[1,2] = [[3/2, −1], [−1, 0]]`.
  - r=1: `A[1][1] := 2 − ½·1 = 3/2`, `A[1][2] := 0 − ½·2 = −1`; then the
    buggy code sets `row_0[1] = 0`.
  - r=2: `a = A[2][0] = 2`, factor 1; column `c=1` reads the already-zeroed
    `row_0[1] = 0`, so `A[2][1]` stays `0` instead of becoming `−1`;
    column `c=2` gives `A[2][2] := 2 − 1·2 = 0` (correct here).
  After pivot 0 the buggy matrix has `A[1][2] = −1` but `A[2][1] = 0`.
- pivot 1 = 3/2; `a = A[2][1]` is **0 instead of −1**, so the update is
  skipped and `A[2][2]` stays `0`; index 2 is then a zero pivot with zero
  row → v1.0.0 returned **PSD** (positive pivots 2, 3/2; zero pivot at 2).
  The true elimination gives `A[2][2] := 0 − (−1)²/(3/2) = −2/3 < 0`, hence
  non-PSD, consistent with `det A = −2 < 0`.

**Fix in v1.0.1.** Snapshot `pivot_row = A[i][:]` before the trailing-row
updates; use `pivot_row[c]` throughout the `r`-loop; only zero `A[i][r]` after
all rows are updated. Regression matrices added to `--selftest`
(`indef3_pivot_row_bug_a/b/c` incl. `[[2,1,2],[1,2,0],[2,0,2]]`), plus an
exhaustive 3×3 integer-matrix check against all-principal-minors (729
matrices).

**Independent evidence** (`prototype/exact_psd_reference.py`,
`prototype/psd_fuzz_check.py`, captured in
`evidence/psd_fuzz_check_v1_0_1.json`):

- counterexample: truth non-PSD (det −2); v1.0.0 returned PSD; v1.0.1 returns
  non-PSD; independent corrected elimination returns non-PSD and exact LDL
  returns no factor;
- exhaustive 3×3 symmetric matrices with entries in `{−1,0,1}` (729): v1.0.1
  vs all-principal-minors ground truth — **0 mismatches**; independent
  corrected reference — **0 mismatches**;
- 600 deterministic random 4×4 symmetric integer matrices (entries in
  `{−2,…,2}`): v1.0.1 — **0 mismatches**; reference — **0 mismatches**;
- `--selftest` v1.0.1: **47/47 manifest/parser cases**, exhaustive 3×3
  **729/729**, rational-parser and PSD unit tests pass
  (`evidence/selftest_v1_0_1.json`).

End-to-end bogus manifest: `reference/adversarial/psd_oracle_bug_bogus_exclusion.json`
is `ok=false, accepted=false` on v1.0.1 with `failed_checks=["psd.block:X"]`
(`evidence/reference_checks.json`). Running the verbatim v1.0.0 oracle body
inside the otherwise identical v1.0.1 code accepts it
(`ok=true, accepted=true, dual_objective="-1"`), confirming the PSD oracle was
the only defect needed: `evidence/psd_v1_0_0_oracle_repro.json`.

---

## Appendix B — converting Hermitian / complex symmetry reductions to rational real blocks

The verifier only sees real symmetric rational matrices. For a Hermitian
`n×n` matrix `H = R + iS` with `R` real symmetric and `S` real skew-symmetric,
define the real symmetric `2n×2n` matrix

```
Φ(H) = [[ R, −S ],
        [ S,  R ]] .
```

- `H ⪰ 0 ⇔ Φ(H) ⪰ 0` (Φ(H) is orthogonally similar to `diag(H, conj H)`
  after the unitary basis change `(x,y) ↦ x + iy`, so its eigenvalues are
  those of `H` and `conj(H)`).
- For Hermitian `C = A + iB` and `H`, `Re trace(C H) = ½ trace(Φ(C)Φ(H)) = ½ Σ_{a,b} Φ(C)_{ab} Φ(H)_{ab}`.
  To encode `Re trace(C H) = b` with block `Φ(H)`:
  use coefficient `Φ(C)` and `rhs = 2b`, or coefficient `Φ(C)/2` and
  `rhs = b`. Be consistent across all equations, free-variable coefficients,
  and the PSD blocks; a duality/multiplier factor must follow the same
  convention.
- For a real symmetric block no doubling is needed. If a symmetry-adapted
  Basis is written over `Q(ζ7)` or `Q(√2)`, apply the exact rational change of
  basis first (or work in the rational group-algebra basis: orbit sums of
  matrix units, which have integer entries). The manifest cannot contain
  algebraic numbers, only rationals as defined in §3.

---

## Appendix C — deliverables, hashes, reproduction

All paths relative to `runs/round1/pod6_audit/agents/qd-p6-w07/`.

| file | purpose |
|---|---|
| `SPEC.md` | this document |
| `README.md` | worker summary, findings, file map |
| `submission.json` | roster submission |
| `prototype/exact_psd_reference.py` | independent exact PSD + LDL^T evidence prototype (corrected elimination) |
| `prototype/psd_fuzz_check.py` | cross-check v1.0.1 PSD oracle vs principal minors / independent reference |
| `prototype/edge_probe.py` | probes documented edge behaviours (non-reduced rationals, sparse primal block, metadata float, target handling) |
| `prototype/psd_oracle_v1_0_0_repro.py` | verbatim v1.0.0 oracle body monkeypatched into v1.0.1; shows bogus manifest accepted under the bug, rejected on v1.0.1 |
| `reference/build_reference_examples.py` | deterministic generator of the 3 reference + 4 adversarial manifests and `INDEX.json` |
| `reference/check_reference.py` | runs `--hash-system` and `--manifest` on all fixtures; compares expected verdicts |
| `reference/*.json`, `reference/adversarial/*.json`, `reference/systems/*.json`, `reference/INDEX.json` | fixtures + extracted systems + canonical hashes |
| `evidence/schema_v1_0_1.json` | `--schema` capture of v1.0.1 |
| `evidence/selftest_v1_0_1.json` | `--selftest` capture (47/47, 729/729) |
| `evidence/reference_checks.json` | hash + verdict checks for all fixtures |
| `evidence/verifier_v1_0_1_examples.json` | full verifier report for the 8 fixtures |
| `evidence/psd_fuzz_check_v1_0_1.json` | PSD fuzz evidence on v1.0.1 |
| `evidence/psd_v1_0_0_oracle_repro.json` | end-to-end v1.0.0-oracle reproduction (bogus manifest accepted) vs v1.0.1 (rejected) |
| `evidence/edge_probe.json` | edge-probe output |
| `evidence/final_identity.json` | final verifier sha256 + selftest/fixture/fuzz summary |

**Key canonical hashes** (`reference/INDEX.json`):

```
exclusion_system      527e0669a8330983dafce7cc25c9ef899031ad1b742b7906ffb63420c56b6af1
exclusion_blocks      8fe755bda09e12c50b40bb651997b7843a54f3b4c8a00622358837b6cce5dcdb
exclusion_equations   51cb2ef208ffcea26f310dacdb67e986bc5efc18ef654d60a51f6fba1c7ebea8
primal_system         6180595fb283431d40cbc76adea3e665df15a42aa6c11975de4b2b63e3bb14f8
objective_gap_system  55212621d4dd08f9eadb96e0173d14a296152adcef21ff348e8a46df42b657bd
psd_bug_system        32ddd80b8f7008168ddd3df8c8ab3e7b8e04d8ceee12d2d392b7842e6c7c776e
```

**Reproduce** (pinned environment, from the agent directory; no `__pycache__`):

```sh
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
CAMP=/Users/casey.allard/Library/Mobile\ Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough

# 1. verifier interface + selftest (independent capture)
$PY -B -W error "$CAMP/checks/verify_rational_farkas.py" --schema
$PY -B -W error "$CAMP/checks/verify_rational_farkas.py" --selftest

# 2. build fixtures, check hashes + verdicts, PSD fuzz, edge probe
$PY -B -W error reference/build_reference_examples.py
$PY -B -W error reference/check_reference.py
$PY -B -W error prototype/psd_fuzz_check.py
$PY -B -W error prototype/edge_probe.py

# 3. one manifest explicitly
$PY -B -W error "$CAMP/checks/verify_rational_farkas.py" \
  --manifest reference/exclusion_reference.json
```

Verifier identity at the time of capture:
`sha256(checks/verify_rational_farkas.py) =
37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232` (v1.0.1).
