# qd-p1-w10 — Round 2: Pod-6 `rational_farkas` system & manifest packaging for the VQ model

**Agent:** `qd-p1-w10` · **Pod 1** (`pod1_quantum_upper_vq`, Round-2 task-41) · **Tree:** `tree-a7e8c2de89848c9d`
· **Write scope:** only `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w10/`.

## Bottom line (honest status)

- **Built and hash-pinned the exact rational Pod-6 system for the corrected V_Q-strengthened
  m=11 model** from qd-p1-w03's `VQ_exact_rational_*` export (Gaussian-integer isotypic basis,
  realified to plain symmetric rational blocks). Corrected model only (lead sign erratum: PSD
  rows `−R`, slack `+svec(B_k(x))`; old `+R` exports invalid and unused).
- **No exclusion certificate exists.** No rational dual `(y, λ, Y_k)` was received at wrap-up;
  the corrected-sign VQ model appears FEASIBLE near p≈1/49 (SCS diagnostic p≈0.0204, not
  converged). The built `rational_farkas_manifest.json` in the package is therefore
  `claim_type: diagnostic` (empty certificate), not a proof.
- `build_vq_manifest.py` is ready to package any rational dual certificate: it independently
  re-checks exact dimensions, λ≥0, exact PSD of all 32 Y_k (rational Gaussian elimination),
  exact stationarity zero, exact D<0; only then emits `claim_type: feasibility_certificate`
  (Pod-6 v1.1.0 approved dual-feasibility form) and runs `verify_rational_farkas.py --manifest`.
- Format tests on a synthetic VQ-like toy pass 12/12 (`outputs/vq_builder_selftest.json`),
  covering BOTH Pod-6 encodings: dual-feasibility `feasibility_certificate`
  (accepted by Pod-6 v1.1.0) and native `infeasibility_farkas` `exclusion_certificate`
  (accepted by Pod-6 v1.1.0).

## Deliverables / paths

| Path | Contents |
|---|---|
| `scripts/build_vq_manifest.py` | builder: `--exact-model model/` (w03 exact rational export) → exact Pod-6 system JSON + canonical hashes; `--certificate CERT.json` → exact checks + manifest + Pod-6 verifier run; `--toy SPEC --certificate CERT` both encodings; `--selftest` |
| `outputs/vq_exact_package/vq_system.json` | **exact rational Pod-6 dual-feasibility system** for corrected VQ model (8,055,192 bytes) |
| `outputs/vq_exact_package/system_hashes.json` | raw file sha256 + canonical `system/blocks/equations` hashes (matches `--hash-system` CLI) |
| `outputs/vq_exact_package/rational_farkas_manifest.json` | diagnostic template manifest (claim_type `diagnostic`; not a certificate) |
| `outputs/vq_exact_package/binding.json`, `VQ_BINDING.md` (also `outputs/VQ_BINDING.md`) | full binding doc: model, blocks/equations, orbit ordering, svec/realification convention, basis congruence, certificate mapping, semantics, hashes |
| `outputs/vq_exact_package/build_report.json`, `pod6_verifier_report.json`, `SHA256SUMS.json` | build record + template status |
| `outputs/vq_builder_selftest.json` | 12/12 synthetic VQ-like toy format tests (both encodings, hash-system agreement, bad-certificate refusal) |
| `submission.json` | evidence contract |

## Exact rational VQ system (for Pod 5 / Pod 6 / lead)

- **File:** `outputs/vq_exact_package/vq_system.json` (8,055,192 bytes, canonical JSON).
- **Raw sha256 = canonical system_sha256:**
  `8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3`
- `blocks_sha256`: `c305aea9eb7361ae3b61ff0ad1267979a258655536c8f41cf0076dd06460d73e`
- `equations_sha256`: `1e51b08769a6729f8e19e9b3e39dc11cdf1e067988189d78da3b0170406d8d3a`
  (confirmed by `checks/verify_rational_farkas.py v1.1.0 --hash-system`).
- **Shape:** Pod-6 dual-feasibility encoding: 76 PSD blocks = 32 `Y_<VQ_LABELS[k]>` blocks
  (sizes `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]`)
  + 44 `lambda_jjj` 1×1 blocks; 749 sparse free variables `y_eq_rrr`; **L = 4958** equations
  (4957 stationarity `−Σ_k<S_ik,Y_k>_F + Σ_j Aineq[j,i]λ_j + Σ_r Aeq[r,i]y_r = 0`
  + normalisation `−Σ_k<S0_k,Y_k>_F − Σ_j bineq_j λ_j − Σ_r b_eq_r y_r = −D = rhs > 0`).
- **Primal VQ model binding:** A_eq = 749×4957 int64 (`VQ_exact_rational_E749.npz`, b_eq=0);
  A_ineq = 44×4957 int64 (`VQ_exact_rational_Aineq44.npz`; b_ineq only b[1]=1, row 49p≤1,
  convention `A_ineq x + s = bineq`); 32 PSD blocks `S_k(x)=S0_k+Σ x_i S_ik` plain real symmetric
  rational via realification `[[Re,−Im],[Im,Re]]` of w03's Gaussian-integer complex Hermitian
  blocks (`VQ_exact_rational_blocks_full4957.npz`, 197,027 entries → 196,533 upper entries);
  constant S0 only `old:M2_triv` (0,0)=1 (`VQ_exact_rational_constants.npz`).
  Corrected float model hashes: `VQ_MODEL_SHA256.json` `ab7f1a54…`, rowmajor `51caee1a…`,
  colmajor `cd68fa43…`. w03 exact hashes: `VQ_exact_rational_SHA256.json` `784c7ece…`.
- **Certificate mapping:** y = 749 equality multipliers; λ_j = 1×1 inequality multipliers ≥0;
  Y_k = 32 dual slack matrices ≥0. Exclusion: `D < 0` (with c=0) ⇒ primal VQ SDP infeasible
  ⇒ no m=11 protocol satisfies the valid V_Q localizer ⇒ α*(C7⊠2) ≤ 10.
  Semantics & equations: `VQ_BINDING.md` §3 (verified algebraically in builder).

## Certificate input (for any rational dual candidate)

`--certificate CERT.json`: `{"schema":"vq-dual-certificate/1", "claim_id": "...",
"y_eq":[...749 rationals], "lambda":[...44 rationals ≥0],
"Y_blocks":[{"name":"old:A1_triv","matrix": dense or {"sparse":[[i,j,"p/q"],...]}}, ... 32 in VQ_LABELS order],
"claimed_D":"p/q"}`. `Y_sparse` upper-triangle triples accepted too. The builder checks all
conditions exactly and, if valid, writes `claim_type: feasibility_certificate` manifest and runs
`checks/verify_rational_farkas.py --manifest`, storing the raw report.

## Test evidence (synthetic toy only)

`outputs/vq_builder_selftest.json`: 12/12 passed —
- native encoding: build ok, exact check ok, `claim_type=exclusion_certificate`, Pod-6 v1.1.0 `accepted=true`, `--hash-system` CLI == canonical hashes;
- dual-feasibility encoding: build ok, exact check ok, `claim_type=feasibility_certificate`, Pod-6 v1.1.0 `accepted=true`, `--hash-system` CLI == canonical hashes;
- corrupted certificate (wrong y): builder exits 2 / `--require-certificate`, emits diagnostic only, not accepted.

## Interface notes / open items

1. **Pod-6 approval vs lead wrap-up note:** qd-pod6 explicitly confirmed (message 2026-12-21)
   that the dual-feasibility `feasibility_certificate`/`feasibility_primal` form is acceptable
   Pod-1 exact exclusion evidence provided the binding (primal model hashes, mapping,
   stationarity/objective equations, D<0 normalisation) ships; lead's wrap-up note said Pod-6
   exclusion needs native `infeasibility_farkas`. Both recorded; builder supports both encodings
   for small models; at full VQ scale native needs ≈168M dense rational coeffs and is impractical.
   Verifier v1.1.0 sha256 `51f6f137dc1974f7063f11b9d2bbcaa864644b29245717156ae4b99860cd6886`.
2. The template manifest was not run through Pod-6 (claim_type `diagnostic`, empty certificate;
   builder `--skip-verifier` at wrap-up). The toy manifests were verified with v1.1.0 accepted.
3. If a rational dual candidate appears, run:
   `python3 -B -W error scripts/build_vq_manifest.py --exact-model ../../model --certificate CERT.json --out outputs/vq_certified_package`
   (~30 s) — it builds the same system (same hash), verifies exactly, writes the manifest and runs Pod-6.

## Reproduce

```bash
export CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w10
$PY -B -W error scripts/build_vq_manifest.py --selftest            # 12/12 toy format tests
$PY -B -W error scripts/build_vq_manifest.py --exact-model ../../model \
    --out outputs/vq_exact_package --skip-verifier                  # ~27 s, exact system + hashes
```
No git/installs; only this agent dir written; no `__pycache__`/`.pyc`.
