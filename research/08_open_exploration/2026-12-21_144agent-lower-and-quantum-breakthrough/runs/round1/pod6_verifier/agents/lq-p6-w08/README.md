# w08 — Requirement-to-test compliance matrix

**Agent:** `lq-p6-w08` (Pod 6 verifier, direct worker)  
**Artifacts:** `COMPLIANCE_MATRIX.json` (machine-readable authority), `COMPLIANCE_MATRIX.md` (readable mirror), `VALIDATION.json` (runnable audit receipt).

## Result

Extracted **114 mandatory requirements** from `COMMON_BRIEF.md`, `TARGETS.md`, `WITNESS_FORMAT.md`, `checks/README.md`, and all **Buckets 1–37** of `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (plus templates and seeds README). Mapped them to **71 concrete tests/audits**: verifier positive/bad selftests, exact-threshold checks, path/closed-bucket audits, and **SYNC_01/SYNC_02** report checks. Every requirement maps to at least one test; every test maps back to requirements.

- **Exact thresholds:** recomputed `M_min = floor(Fraction('3.2588407547461085')**d)+1` for **d=1..16**. Values d=1..16: `4, 11, 35, 113, 368, 1198, 3904, 12721, 41455, 135093, 440246, 1434689, 4675422, 15236456, 49653182, 161811813`.
- **Threshold correction preserved:** d6/7/8 `1186/3865/12596` (and d4 `108`) do **not** beat the certified baseline; d5 `368` does. Valid packing and `improves_certified_bound` must be separate verdicts.
- **Closed-bucket rejection:** all 37 buckets are catalogued with closure anchors/reject-if rules; extra closures are `POD1C`, `T4-SHEARER-TC-1118`, single-vertex `P3^⊠d` local-field variance floors; the old degree-3 SCS pseudo-moment is inadmissible as certificate/code. Three-gate filter (valid/submultiplicative; C5 `>=sqrt(5)`; complement duality `>2.109916…`) is recorded for upper-point screening, and never overrides closure. Screening uses the **claimed output/mechanism**, not keyword matching against allowed lower-bound search heuristics.
- **Protected/old path audit:** any changed path (A/C/D/M/R/T/U), rename source **or** destination, or resolved symlink target matching protected prefixes `ShannonC7/`, `papers/`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`, file `RESULTS.md`, or old prefix `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/` fails. Normalize POSIX repo paths, reject traversal/NUL, Unicode NFC + casefold compare, `realpath` symlinks. Teammates only their assigned subdir; root only campaign + explicitly declared registry/index updates; default-deny everything else. 17 concrete path cases included.

## Main ambiguities and proposed exact resolutions (23 total in matrix)

1. **Quantum POVM condition was underspecified (AMB-012):** WITNESS only says "effects/matrices … Gram/orthogonality residual". Resolution adopts the prior exact unrestricted-ensemble CLMW condition: `H` Hermitian PSD, `Tr H=1`, `A_i^u >=0`, `sum_u A_i^u=H`, and `A_i^u A_j^v=0` for every `i!=j` and every confusable `(u,v)` including `u=v` and adjacency in `C7⊠2`. Both orders checked; no same-message orthogonality.
2. **POVM residual/scaling (AMB-013):** define absolute Frobenius residuals `r_H,r_PSD,r_sum,r_orth,r_gram,r_mask`; all listed residuals `<1e-12` at `Tr H=1` yields a **numerical candidate only**. A proved/exact code requires exact `Q(i)` entries or rigorous interval enclosures/lift proving PSD, marginals, trace and exact zero products. `m=10` is calibration only; only valid `m=11` supports `alpha*=11`.
3. **"Exact dual-eigenvalue receipt" vs floating CLARABEL (AMB-010/011):** require full dual matrix/block receipt with exact rational/algebraic arithmetic or outward-rounded intervals proving PSD and a rational/interval dual objective strictly `<10` with positive margin. CLARABEL must be the decisive solver with raw status `optimal`; `optimal_inaccurate`, `NumericalError`, unknown, or SCS-only never certify. SCS is supplementary only. Degree-4 with explicit `2×2` clique localizers is required.
4. **Witness format gaps (AMB-001..008):** strict RFC-8259 JSON (no duplicate keys/NaN/BOM/bool-as-int); shared integer `d∈1..16`, `claimed_M==len(points)`; global unique ids and source `{pod,agent,method}`; raw-byte lowercase SHA-256 outside the self-hashed witness. Index-addressed big-int bitsets vs independent direct cyclic pair loop (so d=16 is not a 7^16-bit universe). Torus accepts JSON integers or `p`/`p/q` strings with positive denominator, rejects JSON floats/decimal strings, and uses exact `0<=x<7/2`, modulus `7/2`, boundary distance exactly 1 passes. "Wrong denominator" is resolved to include zero/malformed denominators **and** a wrong-modulus regression (pair `1/4` vs `13/4` is a conflict under 7/2, would falsely pass under 7).
5. **Other gaps:** rank/local dimension metadata (`r=rank(H)`, `D_A,D_B>=r`; search ranges are coverage, not rejection caps); `.npy/.npz` per-array shape/dtype/raw SHA-256 with `allow_pickle=False`; positive quantum selftests must use synthetic/toy or known m=10 calibration (cannot require solving open target); Lean 4.32.2 Init-only static+kernel logs and theorem-statement-to-claim matching; canonical submission/roster/report schemas; deterministic selftests vs non-byte-identical floating solver logs; proposed `lq-sync-v1` JSON schema.

## Files

- `COMPLIANCE_MATRIX.json` — full requirements/tests/ambiguity/path/closed catalog and resolved contracts.
- `COMPLIANCE_MATRIX.md` — generated mirror with all tables and resolution wording.
- `build_compliance_matrix.py` — deterministic builder (stdlib only; reads mandated sources read-only; writes only in this directory).
- `validate_compliance_matrix.py` — independent integrity validator; writes `VALIDATION.json`.
- `VALIDATION.json` — check-by-check receipt, artifact hashes, exact threshold evidence.
- `submission.json` — evidence-contract handoff.

## Commands (exact CPU-locked form)

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w08/build_compliance_matrix.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w08/validate_compliance_matrix.py
```

## Limitations / handoff

This is a normative compliance extraction and proposed contract, not an edit to `checks/verify_lower_and_quantum.py`; the Pod-6 lead owns integration. No Pods 1–5 Round-1 outputs were read, no `git`, no subagents, no installs, no GPU/network. Remaining ambiguity is policy adoption by the lead: exact residual definitions/tolerances, exact-vs-interval dual receipt, quantum manifest/discovery paths, and SYNC schema wording above.
