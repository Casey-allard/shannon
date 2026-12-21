# qd-p5-w23 — Round 2: rational_farkas manifest -> Lean kernel certificate compiler

**Status: DONE for the small-fixture compiler scope; no Pod-1 VQ certificate exists yet (no dual produced).**

## Result

* `manifest_to_lean.py` accepts a `rational_farkas` manifest only after
  `checks/verify_rational_farkas.py` returns `ok=true, accepted=true` (canonical
  system/blocks/equations hashes, stationarity, exact PSD blocks, strict negative
  dual objective). It reconstructs exact `y = map @ reduced_y` and
  `S_b = sum_k y_k C_{b,k}`, converts supplied `psd_factors` (weights/vectors or
  L/D) or synthesizes an exact rational LDL-based SOS decomposition
  (`rational_verifier_ref.exact_ldl_psd`, copied from Round 1 w23), and emits a
  standalone `import Init` Lean 4.32.2 module with `by decide` theorems for:
  map identity, free-variable stationarity, weighted-rhs negativity, every PSD
  block's slack identity + SOS PSD certificate, and the combined certificate.
* Deterministic fixture `fixtures/main_multiblock_freevars.json`: 3 PSD blocks
  (sizes 2,2,1), 2 free variables, 4 equations, non-identity map 4x2,
  `reduced_y=[1,2]`, `y=(1,2,1,2)`, mixed L/D and weights/vectors `psd_factors`,
  `y.rhs=-1<0`; Pod6 verifier **accepted=true**. Tampered variants
  (`rhs`, `stationarity`, `nonpsd`, `hash`, `factor`, `reduced_y`, `map_shape`)
  are **rejected by the Pod6 verifier and the compiler exits 1 with no Lean
  emitted** (`outputs/tampered_rejection.log`). A no-factors accepted variant
  exercises synthesized LDL SOS (`outputs/nofactors_emitted.lean`, Lean exit 0).
* Primary `qd-p5-w23.lean` = compiled output for the main fixture (namespace
  `Pod5Main`, 7 theorems, all `#print axioms` in `compile.log`/`axioms.log`).
  Strict v1.1.0 manifest `lean_manifest.json` verified with `--rerun-lean`:
  `ok=true, accepted_as_certificate=1` (`verifier_result.json`).
  Axiom union subset `{propext, Classical.choice, Quot.sound}` (`expMap_valid`,
  `expCertificate_valid`: `[propext]`; block/stationarity/rhs checks: none).

## Pod-1 corrected-VQ handoff (see POD1_VQ_HANDOFF.md)

There is **no VQ certificate/dual at the time of this report** (Pod1 reports no
dual). Once an exact rational corrected-sign 32-block VQ system + accepted
`infeasibility_farkas` manifest exists, the same compiler can emit its Lean
certificate: shapes are 32 blocks (dims up to 96), 44 1x1 inequality blocks,
749 free variables, up to 4958 equations. Small-fixture `by decide` is verified;
the full 32-block literal export is a scale handoff (huge coefficient data), to
be split/modularized or handled by a generic verified sparse checker. The
sign-binding rule remains: bind only to the corrected `-R` VQ system (pre-fix
`+R` is invalid/withdrawn; no pre-fix certificate may be certified).

## Files

`manifest_to_lean.py`, `rational_verifier_ref.py` (Round-1 copy), `tests/make_fixtures.py`,
`fixtures/` (9 JSON manifests), `outputs/` (verifier reports, emitted Lean,
logs, meta), `qd-p5-w23.lean`, `compile.log`, `axioms.log`, `exit_code.txt`,
`lean_manifest.json`, `verifier_result.json`, `verifier_stdout.txt`,
`POD1_VQ_HANDOFF.md`, `README.md`, `submission.json`.

Reproduce:
```sh
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  tests/make_fixtures.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  manifest_to_lean.py --manifest fixtures/main_multiblock_freevars.json \
  --out outputs/main_emitted.lean --namespace Pod5Main
/opt/homebrew/bin/lean qd-p5-w23.lean > compile.log 2>&1; echo $? > exit_code.txt
```
