# qd-p4-w19 — Round-2 Pod5 certification handoff (task-44)

**Agent:** `qd-p4-w19` · **Pod:** `pod4_vq_certification` · **Round:** 2
**Assignment:** Pod5 certification handoff — schema/hash/CLI notes, ready-to-use
template manifest for any rational dual or PSD block from the V_Q model,
synthetic parser round-trip (accepted/rejected), handoff steps. Read-only
inspection of Pod5 Round-2 tools/manifests, `checks/verify_rational_farkas.py`,
`VQ_MODEL_INTERFACE.md`.
**Status:** complete; **no V_Q certificate exists**, this is infrastructure +
binding/sign audit only.

---

## 1. Deliverables (all under this directory)

| file | purpose |
|---|---|
| `SCHEMA_HASH_CLI_NOTES.md` | exact verifier v1.0.1 schema, canonical/raw hash rules, CLI/exit codes, Frobenius/svec semantics, V_Q model facts, **sign-bug erratum**, resource warning |
| `build_rational_manifest.py` | builder: exact rational system + Farkas `y_full` or `reduced_y`+`map`, or primal blocks → conforming `rational_farkas` manifest with canonical hashes, optional external system (`--reference-system`), `--verify --require-accepted`; `--hash-system` mode |
| `wrap_psd_block.py` | certifies any single rational symmetric matrix is PSD through the verifier (feasibility_primal wrapper, equation `<I,X>=tr(M)`) |
| `make_templates.py` | builds V_Q-shape system templates (32 blocks / 10 V_Q blocks) from read-only Pod1 metadata |
| `sign_binding_check.py` | corrected-sign handoff guard (fails closed on missing sign banner, forbidden/uncorrected hash, corrected-system hash mismatch) |
| `inspect_environment.py` | read-only inventory snapshot: verifier/Pod5/Pod1/Pod6 hashes, Pod1 corrected-model hash verification (21/21 match) |
| `test_parser_roundtrip.py` | deterministic synthetic round-trip suite (42 cases) + CLI probes + sign-guard probes |
| `templates/` | `VQ_full_shape_TEMPLATE.json` (32 blocks, placeholder zeros, L=1), `VQ_ten_blocks_shape_TEMPLATE.json` (10 V_Q blocks, 13,552 svec rows), `template_exclusion_farkas.json`, `template_feasibility_primal.json`, `manifest_field_reference.json`, `sign_binding_metadata.json`, `TEMPLATE_README.md` |
| `outputs/` | `verifier_schema.json`, `verifier_selftest.json` (47/47), `roundtrip_summary.json`, `roundtrip/*.json`, `environment_inventory.json`, `templates_build.json`, logs |
| `fixtures/` | synthetic systems, raw accepted/rejected manifests, verifier reports, PSD-block wrapper outputs |

**128 files** in the agent directory (scripts/templates/fixtures/outputs).
No `__pycache__`/binaries, no git, no protected paths, CUDA_VISIBLE_DEVICES="".

---

## 2. Verifier identity and exact schema (summary; details in SCHEMA_HASH_CLI_NOTES.md)

- `checks/verify_rational_farkas.py` **v1.0.1**, 74,265 B,
  sha256 `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`;
  `--selftest` **47/47 passed** (exact 3×3 PSD cross-check 729/729).
  Do **not** use stray older `checks/verify_rational_farkas 2.py`
  (sha256 `59b24d73…`).
- CLI: `--manifest PATH` (repeatable), `--scan-dir DIR` (repeatable),
  `--hash-system FILE`, `--json-out PATH`, `--selftest`, `--schema`;
  exit 0 iff report `ok` (algebra passes — **not** the same as `accepted`),
  1 on failed check/load, 2 on usage. `accepted` requires `ok` **and**
  `claim_type` matching `certificate.kind` (`exclusion_certificate` ↔
  `infeasibility_farkas`; `feasibility_certificate` ↔ `feasibility_primal`;
  `diagnostic` never accepted).
- Manifest: `manifest_kind:"rational_farkas"`, `claim_id`, `claim_type`,
  `system`, `certificate`, `reconstruction`. System: `psd_blocks[{name,size,
  constraint_coeffs:[C_0..C_{L-1}]}]`, `rhs` (length L), `free_variables
  [{name,coeffs:[F_0..F_{L-1}]}]`. Equations are full Frobenius
  `Σ_b <C_{b,k},X_b> + Σ_v F_{v,k} z_v = rhs_k`; symmetric matrices dense or
  `{"sparse":[[i,j,rat],...]}` upper triangle; inequalities = 1×1 PSD slack
  blocks. Rationals = JSON int or string `^[+-]?[0-9]+(?:/[0-9]+)?$` positive
  denominator; floats/bools/NaN/Inf/negative denominators rejected.
- Farkas acceptance: `y_full = map @ reduced_y` (`map` L×R, `reduced_y` R;
  identity for unreduced); for every block `S_b = Σ_k y_k C_{b,k}` exactly PSD;
  `Σ_k y_k F_{v,k}=0` for each free variable; `y·rhs < 0` strictly. Optional
  `y`, `claimed_dual_objective`, `claimed_margin`, `psd_factors`
  (`weights/vectors` or `L,D`) checked exactly and required complete if present.
- Primal acceptance: `certificate.blocks` exactly the system block names, all
  exactly PSD; `free_values` length = number of free variables; all equations
  exact.
- Hashes: canonical
  `sha256(json.dumps(obj,sort_keys=True,separators=(",",":"),ensure_ascii=True,allow_nan=False).encode())`
  for `system_sha256` (whole raw system object), `blocks_sha256`,
  `equations_sha256` (`{"rhs","free_variables"}`). Referenced system
  `{"path","sha256"}` uses **raw file bytes** sha256, resolved relative to the
  manifest; `reduced_system` metadata-only with `reduced_system_sha256`.
  Rational spelling (`"1"` vs `1` vs `"2/2"`) is part of the hash.

---

## 3. V_Q model interface + CRITICAL SIGN BUG (recorded & guarded)

Read-only snapshot: `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md`
(sha256 `6b2f83ff…`) and `model/` (21 declared files hash-verified, **0
mismatches**; `VQ_MODEL_SHA256.json` sha256
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`,
`exported_utc 2026-12-21T16:23:35Z`).

- 4,957 variables (reduced 4,208), **32 realified PSD blocks** = 22 prior +
  10 V_Q (`VQ:A1_triv` 84, `A1_std` 40, `A2_triv` 24, `A2_std` 12,
  `B1_triv` 48, `B1_std` 24, `B2_triv` 48, `B2_std` 24, `E_triv` 96,
  `E_std` 48), total **33,048 svec rows** (19,496 + **13,552 V_Q rows**);
  equality 793 valid → 749 independent; 44 inequalities; reduced `x=N z`.
- Row-major svec (SCS) vs column-major (CLARABEL) perm
  `VQ_svec_col_row_perm.npy`.
- **SIGN BUG (pre-fix export, invalid):** PSD rows `19496:33048` were `+R`
  instead of `-R` in `A x + s = b`, enforcing **`K_V <= 0`**. Pre-fix hashes
  (do not bind): `VQ_full_Apsd_colmajor` `e856cdd3…`, rowmajor `d31132f7…`,
  red4208 `ff7e1246…` / `df0cd59a…`; pre-fix interface sha `43a84a35…`.
- **CORRECTED-SIGN re-export (11:23 EST / 16:23:35Z):** VQ rows negated
  (`A_vq = -Rstack`), enforcing **`K_V >= 0`**; corrected hashes
  `VQ_full_Apsd_colmajor` `cd68fa43…`, rowmajor `51caee1a…`,
  red4208 `5fcc30dc…` / `3d1a3a2d…`, manifest `ab7f1a54…`.
- **Binding rule:** any rational dual manifest must bind
  `reconstruction.system_sha256` (and raw file sha if referenced) to the
  **exact rational corrected-sign** V_Q system — never to the pre-fix sign or
  to un-audited float rationalizations. The verifier only proves infeasibility
  of the manifest-supplied system; model/sign binding is a separate audit
  obligation. Use `templates/sign_binding_metadata.json` as manifest
  `target`/`source` and run
  `sign_binding_check.py --manifest M --corrected-system <exact_corrected.json>`
  (tested: valid bound manifest rc0; missing banner rc1; forbidden hash rc1; all
  checks fail closed). The pre-fix erratum is recorded in that metadata and
  in `SCHEMA_HASH_CLI_NOTES.md` §4.1.
- Exact rational V_Q system `VQ_exact_rational_*` is still **PENDING**
  (interface §6); no V_Q certificate exists yet.

---

## 4. Test results (run `test_parser_roundtrip.py`; `outputs/roundtrip_summary.json`)

**42/42 test cases passed**, all run through the pinned verifier CLI as
subprocesses (per-case reports in `outputs/roundtrip/`):

- Accepted: Farkas inline, referenced system, non-identity reconstruction map
  (`reduced_y=["1/2"], map=[[2],[0]]`), explicit `psd_factors` weights+vectors
  and L/D forms; primal dense and sparse; diagnostic with valid algebra
  (`ok=true, accepted=false`); **V_Q-shape placeholder** zero primal on the
  32-block template (`ok=true, accepted=true` — placeholder zero system only,
  **not** a model claim).
- Rejected (rc=1, ok/accepted false) with expected failed checks: zero y
  (objective 0), non-PSD slack + non-stationary free variable, wrong claimed
  objective/margin, full-y mismatch, each of 3 hash mismatches, missing
  reconstruction, float/bool/negative-denominator/zero-denominator tokens,
  non-symmetric system, sparse duplicate/out-of-range/lower-triangle, map
  dimension, claim-type mismatch, wrong manifest_kind, missing claim_id,
  referenced-file hash mismatch/missing file, primal missing block/non-PSD/
  equation mismatch/missing free_values, bad/incomplete psd_factors, duplicate
  JSON key, NaN, malformed JSON, zero y on V_Q shape.
- CLI probes: `--hash-system` matches independent canonical hashes and
  pinned verifier; builder CLI accepted referenced Farkas
  (manifest sha `6633b3e5…`); builder zero-primal V_Q shape accepted
  (`eae82ba9…`); `wrap_psd_block.py` accepts 3×3 rational PSD fixture
  `[[4,2,2],[2,5,-1],[2,-1,4]]` and rejects non-PSD `[[1,2],[2,1]]`
  (`primal.psd:NONPSD2`).
- Sign-binding guard probes: unbound manifest without banner → rejected;
  explicit override flags → accepted for toy; toy bound-with-banner and
  corrected-system hash match → accepted; forbidden hash → rejected;
  published-model-hash metadata → accepted.
- Verifier self-test 47/47 captured in `outputs/verifier_selftest.json`.

---

## 5. Handoff steps (Pod1 → Pod6 verifier → Pod5 Lean binding)

1. **Exact corrected-sign system.** Pod1 exports the exact rational
   corrected-sign V_Q system (`VQ_exact_rational_*`): all 32 block coefficient
   matrices as exact integers/rationals in the exact isotypic basis (not
   rounded float64/float32), with rows `A=-R` convention and VQ rows negated
   (`K_V>=0`). Save as strict JSON system `{psd_blocks, rhs, free_variables}`;
   no floats, no duplicate keys; fix rational spelling.
2. **Hash/freeze.** Run
   `python -B -W error build_rational_manifest.py --hash-system SYSTEM.json`
   (or verifier `--hash-system`) and record `raw_file_sha256`, canonical
   `system_sha256`, `blocks_sha256`, `equations_sha256`. Confirm the system is
   the corrected-sign export (interface/manifest hash `ab7f1a54…`); fill
   `sign_binding_metadata.json` `corrected.corrected_system_sha256` with the
   canonical hash.
3. **Certificate.** From the solve, extract exact rational dual multipliers in
   the reduced basis: either `reduced_y` (R rationals) + `map` (L×R rationals,
   `y_full = map @ reduced_y`) or full `y_full` length L. Scale/repair to exact
   rationals so `S_b = Σ y_k C_{b,k}` is PSD exactly and `y·rhs < 0`; build
   `psd_factors` (prefer unit-lower-triangular `L`, `D>=0` for Pod5). For a
   primal feasible witness or single PSD block use
   `--mode primal --blocks` / `wrap_psd_block.py`. For a pure format dry-run use
   `--mode farkas` with no `--y-full` (zero ray → diagnostic non-certificate).
4. **Build & verify manifest.**

   ```bash
   CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
   /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
     build_rational_manifest.py \
     --system VQ_exact_rational_system.json \
     --mode farkas --reduced-y reduced_y.json --map reconstruction_map.json \
     --reference-system --claim-id "<pod1-vq-m11-exclusion>" \
     --claim-type exclusion_certificate \
     --target templates/sign_binding_metadata.json \
     --out out/rational_farkas_manifest.json \
     --verify --require-accepted --json-out out/verifier_report.json
   ```

   Only `results[0].accepted == true` with rc 0 is a certificate; `ok` alone
   is not enough. Record manifest sha256 and verifier report path.
5. **Sign/model guard.** Run
   `sign_binding_check.py --manifest out/rational_farkas_manifest.json
   --corrected-system VQ_exact_rational_system.json --forbidden-system-hash
   <any pre-fix rational system hash>`; require rc 0.
6. **Pod5 binding.** Pod5 Round-1 `qd-p5-w23/INTEGRATION_GUIDE.md` schema
   `pod5-rational-cert/1.0`: send the accepted manifest path + its sha256 +
   system raw/canonical hashes + verifier report + exact `y_full` /
   `reduced_y+map` + PSD slack blocks `S_b` with exact rational
   **unit-lower-triangular LDL^T (`L`, `D>=0`)** or Cholesky `G` (verifier's
   L/D factor form accepts any L; Pod5 Lean `ldlValid` needs unit lower
   triangular). Pod5 `export_lean_check.py` consumes
   `sdp_infeasibility={equations,y,S,S_ldl}` or `psd_blocks/farkas` sections and
   emits a Lean file; Pod5 w23 states full 4,957-var scale is not yet
   kernel-checked (scale path: generic checker + once-proven soundness).
   Final kernel-certified handoff requires: accepted manifest + sha256 +
   corrected-sign binding + Pod5 Lean module `#print axioms` subset.
7. **Honest scope.** Pod5 Round-2 directory at snapshot contained only
   `agents/qd-pod5/tools/verify_M134753.json` (a Pod3 d10 witness check), no
   rational_farkas manifests yet. This seat ran only synthetic/placeholder
   fixtures; the full V_Q exact system is PENDING and, per the resource
   warning below, current verifier dense-parses coefficient matrices.

---

## 6. Limitations / risks

- **No V_Q certificate or exact rational system exists at snapshot time**;
  templates are format artifacts (placeholder zero coefficients; the
  "accepted_zero_primal_VQ_shape_placeholder" case only proves the parser
  handles the 32-block labels/sizes/L=1 shape, not the V_Q model).
- **Sign bug:** pre-fix export invalid (`K_V<=0`). Any certificate bound to
  pre-fix hashes or an unbound system must be rejected. Binding depends on
  auditing that the manifest system is the corrected exact model; the verifier
  itself does not know the model.
- **Resource:** `verify_rational_farkas.py` v1.0.1 parses every `(block,k)`
  coefficient into a dense rational matrix even for sparse JSON:
  `L × Σ_b n_b²` cells. Full V_Q: `Σ_b n_b²=64,877`; L=749→48.6M cells,
  L=793→51.4M, L=4,209→273M, L=4,958→322M, L≈33,885→2.2B. Not practical in
  pure Python on this host; full V_Q exact verification needs a sparse/
  streaming verifier or a reduced/split certificate. Round-1 11MB diagnostic
  was skipped by Pod6 for this reason.
- Pod5 Round-2 tools/manifests not fully published at snapshot; rerun
  `inspect_environment.py` later. Pod5 w23 guides are Round-1; Pod5 w23 notes
  direct `by decide` kernel scope is small matrices only (scale path open).
- `wrap_psd_block.py` sparse input infers `n` from largest index (use dense or
  include a diagonal entry for trailing zero rows); it certifies PSDness only.
- Optional `target`/`source` metadata is not validated by the verifier;
  `sign_binding_check.py` is a separate guard. `templates/sign_binding_metadata.json`
  lists npz raw hashes, not canonical rational-system hashes; pass explicit
  `--forbidden-system-hash` for known uncorrected rational systems.

---

## 7. Reproduce (pinned env)

```bash
cd runs/round2/pod4_vq_certification/agents/qd-p4-w19
E='CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error'
# verifier self-test/schema (captured in outputs/)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  ../../../../checks/verify_rational_farkas.py --selftest --json-out outputs/verifier_selftest.json
# templates, tests, inventory
make_templates.py ; test_parser_roundtrip.py ; inspect_environment.py
```

Final evidence: `outputs/roundtrip_summary.json` (42/42, all probes true),
`outputs/environment_inventory.json`, `outputs/verifier_selftest.json`.
