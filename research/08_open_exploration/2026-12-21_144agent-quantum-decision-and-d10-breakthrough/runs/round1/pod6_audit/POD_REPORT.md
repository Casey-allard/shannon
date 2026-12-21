# Pod 6 — independent adversarial audit: pre-sync report

**Status:** SYNC_01 written after explicit root signal; awaiting Round 2 / SYNC_02. Task-40 in progress.
**Lead:** `qd-pod6` · **Shared task:** `task-40` (in progress) · **Tree:** `a7e8c2de89848c9d`.
**Roster:** exactly 24 = 1 lead + 23 direct workers `qd-p6-w01..qd-p6-w23`
(`ROSTER.json`), spawned in one batch, no backups. All 23 workers completed
with `README.md` + `submission.json` + captured outputs (4,085 files under
`agents/`).

**Round-1 isolation:** Pod 6 read no Pod 1–5 Round-1 outputs of this campaign
before the root signal. Pre-sync writes are confined to
`runs/round1/pod6_audit/` and the Pod-6-owned
`checks/verify_rational_farkas.py`.

## 1. Verifiers

| Verifier | Version / sha256 | Selftest | Notes |
| :--- | :--- | :--- | :--- |
| `checks/verify_lower_and_quantum.py` | v1.1.0 / `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d` | **64/64** | Byte-identical to base; runs from new root; `--schema` OK. Pinned; not edited. |
| `checks/verify_rational_farkas.py` | v1.0.1 / `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232` | **47/47** manifest cases + parser/PSD units + **729/729** exhaustive 3x3 PSD | New Pod-6 exact rational PSD/Farkas verifier; no floats in certificate path. |

Captured: `out/verify_lower_quantum_selftest.json`,
`out/verifier_rational_selftest.json`, `out/verifier_rational_schema.json`,
`out/verifier_rational_cli_checks.txt` (scan-dir missing => exit 1, missing
manifest => exit 1, deep JSON clean rejection, huge-digit rational => clean
InputError, `--hash-system` works).

Rational certificate format is documented in `RATIONAL_FARKAS_FORMAT.md`
(manifest_kind `rational_farkas`; exact rational `system` with symmetric PSD
blocks, rhs and free variables; required `reconstruction` map+reduced_y+three
canonical hashes; certificate kinds `infeasibility_farkas` and
`feasibility_primal`; exact rational PSD via symmetric Schur/LDL elimination or
explicit `psd_factors` weights+vectors / L+D; sparse symmetric coefficient
encoding; inequalities via 1x1 PSD slack blocks).

**Soundness bug found and fixed during pre-sync.** v1.0.0
`symmetric_psd_evidence` zeroed the pivot row inside the trailing Schur loop
and could both accept indefinite matrices and reject PSD ones (counterexamples
found independently by w07, w08, w23). v1.0.1 snapshots the pivot row before
updating; regression matrices, full-manifest regressions, exhaustive 3x3 vs
all-principal-minors (729/729), and independent fuzzes now pass (w08:
15,625/15,625 3x3 over {-2..2}, 360 random rationals n=1..6, 150/150 singular
PSD factorizations; w09: 27,000 random symmetric rational n=2..5, 0
mismatches; w07: 0/729 and 0/600). Scope caveat: `accepted` proves infeasibility
of the manifest-supplied exact system only; Pod-6 SYNC audit must bind the
system to the C7⊠² degree-4 clique-localizer/NPA model by regenerating/checking
the builder and hashes (gap G1). `reduced_system` is hash-checked but the
symmetry-reduction derivation is not verified; Farkas is checked on the full
system (sound).

## 2. Worker deliverables (all under `agents/qd-p6-wNN/`)

| Worker | Key results |
| :--- | :--- |
| w01 | Verifier audit: 46 CLI cases; found **CRITICAL F4 POVM missing-data bypass**, NPA self-declared float acceptance, static-only Lean capture trust, scan-dir malformed skip, procedural `--authorize-pod-scan`. Hash unchanged. |
| w02 | `discrete_z7` adversarial suite: **115/115** fixtures + 2 multi-witness tests; deterministic (360/360 files byte-identical); no defect in exact discrete path. |
| w03 | Fraction `continuous_torus` suite: **129/129** (29 accept, 100 reject); no accept/reject defect; independent oracle agrees. |
| w04 | `npa_degree4` suite: **150/150** matched (124 reject, 26 ok, 23 accepted); schema-only/prose fallback findings; synthetic acceptance does not bind to a real SDP solve. |
| w05 | `povm_code` suite: 57/57 required fixtures conform; found same **W05-F1 missing/non-object data accepted as verified_m11_code**; 6 honest controls ok/accepted=false. |
| w06 | Lean manifest suite: 133 fixtures / 141 invocations, 123/123 contract + 18/18 probes; all 45 forbidden tokens + hash tokens rejected; found static-only gaps (private/public import, forged capture accepted without `--rerun-lean`), `lean.command` never used by active replay. |
| w07 | Formal SPEC (1,079 lines) + reference/adversarial fixtures; found v1.0.0 PSD bug; v1.0.1 fuzz 0/729 + 0/600; ref exclusion accepted with exact margin 1/4; documents gaps G1–G8. |
| w08 | Independent exact PSD/Farkas prototype: 31/31 test methods; confirmed v1.0.1 fix; 15,625/15,625 + 360 random + 150 singular PSD probes agree; no remaining counterexample. |
| w09 | Independent manifest fixture suite: **221/221** (34 accept, 187 reject) vs CLI and independent reference on v1.0.1; 27,000-matrix fuzz 0 mismatches; 9 regression fixtures tagged. |
| w10 | Exact Q(ζ7) cyclotomic/rational POVM helpers: 27/27 selftests; exact rational and ζ7-phased m=2 controls verified; proposed exact manifest. Finding: pinned float64 POVM accepts a 1e-13 perturbation of an m=2 control; exact path rejects rationalized version. Pinned normalization is per-message Σ_u E_{i,u}=ρ. |
| w11 | Independent `Z7^d` double/triple-method checker: agrees on d=1 exhaustive (128 subsets, 29 zero-conflict), d=2 exhaustive, random/structured, and all 4 seeds; 44 cross-checks vs pinned (19 acc/25 rej, 0 mismatch). Corrected semantics: discrete conflict iff every coordinate cyclic distance ≤1, i.e. zero-conflict needs D∞≥2. |
| w12 | Independent Fraction torus checker: **859/859** assertions, 42/42 verdicts, 6/6 conflict pairs; criterion D∞≥1 with strict conflict <1; equivalence to discrete half-grid verified; integer-LCM branch exact/equivalent. Doc ambiguity: schema says 2e6 but switch at pairs*d≤120000. |
| w13 | Protected-path mtime/stat tool: 19,590 entries baseline; selftest 18/18; live drift only in concurrent 2026-12-20 tournament subtree; other six roots clean. |
| w14 | Protected-path content-hash tool: 17,338 regular files / 1,143,778,586 B; baseline digest `38642e06…`; selftest 44/44; compares show diffs only in concurrent 2026-12-20 tournament; prior campaign clean. Reported one read-only `git status` slip (no state change). |
| w15 | Prior audit/SYNC lessons: formats, verified counts, traps (ok/accepted/beats conflation, copies as records, fixtures counted as official, etc.), SYNC checklist. |
| w16 | Pinned Lean replay harness: 12/12 selftests; tiny manifest verifier `--rerun-lean` 40/40 checks; documents active replay ignores `lean.command`, rebuilds in temp dir with pinned Lean 4.32.2, capture still mandatory, require `--rerun-lean` and pinned sha check (verifier only enforces version string). |
| w17 | Fresh seed verification 4/4 accepted: d5 M367 (sha `d10f43a2…`), d6 M1120 (`ed86c4fe…`), d8 M12143 (`79e5decb…`), d10 M134705 (`c44357cb…` matches expected); none beats baseline. |
| w18 | Exact threshold audit 95/95 assertions: d7 3904, d8 12721, d9 41455, d10 135093, d11 440246, d12 1434689; 12566^(1/8)=3.25386576 and 40948^(1/9)=3.25439527 below baseline; d10 M134705 is 388 short. |
| w19 | Rationalization design note + toy prototype: 33/33 selftests; exact LDL/factor/interval pitfalls; strict-margin rounding non-monotonic; symmetry-lift toy; schema for rational certificates. |
| w20 | Rational SDP toy fixtures: 43/43 matched on v1.0.1 (5 accepted certificates incl. 32-eq/3-block non-identity reconstruction map, 1 diagnostic, 37 rejected); independent oracle 43/43. |
| w21 | SYNC discovery/audit-ledger tooling: 26/26 self-tests; `--root-sync-signal` guard; runner pins verifier hash and runs fresh `--scan-dir … --authorize-pod-scan --rerun-lean`; seeds 2 verified, 0 beats. |
| w22 | Exact rational linear algebra prototype: 15/15 test functions; exact RREF/rank/det/nullspace/LDL/PSD; exhaustive det/PSD tests; tamper rejects. |
| w23 | Red-team tamper suite: **352/352 core manifest** + **39/39 core CLI** matched on v1.0.1; 39/39 positive controls accepted; 311 negative core + advisory; all v1.0.0 regressions verified fixed. Remaining advisory: `psd_factors:null` treated absent; external ref path traversal/absolute accepted when hash matches; `--scan-dir` silently skips malformed JSON (advisory, documented). |

## 3. Copied verifier v1.1.0 findings (not edited; hash pinned)

These are documented so SYNC acceptance never relies on bare `accepted: true`:

1. **CRITICAL POVM bypass (w01 F4, w05 F1):** a `povm_code` manifest with
   `claim_type: povm_m11_code` and `data` absent/null/[] passes with
   `ok=true, accepted=true, status=verified_m11_code` and no array checks.
   Compensating gate at SYNC: require `data` dict + file hash + all data/PSD/
   completeness/orthogonality checks + independent numpy POVM recomputation.
2. **NPA (w01 F1, w04):** `npa_degree4` can be accepted from self-declared
   float objectives/residuals/PSD eigenvalue list with no matrix files; it is
   numerical evidence, not an exact proof. Exact exclusion requires the
   rational Farkas verifier.
3. **Lean (w01 F5, w06, w16):** captures trusted unless `--rerun-lean`;
   replay ignores manifest `lean.command` but recompiles source with pinned
   Lean in a temp dir (stronger). Always pass `--rerun-lean`; additionally
   check pinned Lean sha/commit (verifier only checks version string) and use
   w16's harness for strict replay. w06 F2: `public/private import` slips
   plain static scan but is caught by rerun.
4. **scan-dir/authorization (w01 F6–F7):** `--scan-dir` skips malformed JSON
   silently; `--authorize-pod-scan` is procedural only (explicit
   `--manifest`/`--witness` and ancestor scans are ungated). For SYNC audit
   we run explicit discovery plus independent classification.
5. Numeric tolerances: POVM is float64 tolerance-based (1e-9/1e-12), not
   exact; torus/discrete paths are exact. w10's exact ζ7 path rejects a
   rationalized 1e-13 perturbation that the pinned float path still accepts.

## 4. Protected/read-only paths

Baselines (w13 mtime/stat; w14 content hash) were captured before any Pod-6
write to protected paths; Pod 6 has written none of them. The concurrent
`2026-12-20_..._144agent-global-tournament/` was being externally written
during the baseline window (drift confined to its `runs/round2_agy/pod5_lean`
subtree); the other six roots (ShannonC7, papers, RESULTS.md,
research/02_discovery_stages, research/05_exact_theta_stages, prior 2026-12-21
campaign) matched the baselines with zero content diffs. This is recorded
honestly; drift is not caused by Pod 6. w14 reported one read-only
`git status --short | head -3` slip during hygiene (no git state changed; no
git commands by the pod otherwise).

## 5. Pre-sync ready state and next steps

- All 23 workers complete; roster counts 24.
- Both verifier selftests pass in the new root; rational verifier documented
  and independently fuzz-audited; seeds and thresholds verified.
- SYNC audit driver prepared (`scripts/sync_audit.py`, AST-valid, not run on
  Pod 1–5 outputs; runs only after root signal): fresh selftests, fresh
  `verify_lower_and_quantum.py --scan-dir … --authorize-pod-scan --rerun-lean`
  per pod, fresh rational verifier scan per pod, independent strict POVM/NPA
  gates, metadata/roster counts, protected-path re-checks, and exact
  threshold/baseline aggregation.
- **Holding `SYNC_01` until the root's explicit signal.** After signal: read
  all Pod 1–5 Round-1 outputs, re-run verifiers fresh, audit every claim for
  overclaim, count verified survivors/baseline beats only, write campaign-root
  `SYNC_01.md` + `SYNC_01.json`; then Round 2 and `SYNC_02.md/.json`. Task-40
  remains in progress until `SYNC_02`.
