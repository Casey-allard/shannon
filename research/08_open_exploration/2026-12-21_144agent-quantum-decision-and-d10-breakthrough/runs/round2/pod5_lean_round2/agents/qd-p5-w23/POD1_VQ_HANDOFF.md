# Pod-1 corrected-VQ rational dual -> Lean handoff (qd-p5-w23, Round 2)

Status at handoff: **no Pod-1 VQ dual/certificate exists yet** (no rational dual
reported; exact rational VQ data `VQ_exact_rational_*` built by qd-p1-w03, but no
accepted `rational_farkas` manifest). Do not certify pre-fix VQ sign exports.

## Required manifest contract (Pod6 `checks/verify_rational_farkas.py` v1.1.0)

`manifest_kind: rational_farkas`, `claim_type: exclusion_certificate`,
`system` (inline or referenced `{path,sha256}`), `certificate.kind:
infeasibility_farkas`, `reconstruction.{map,reduced_y,system_sha256,
blocks_sha256,equations_sha256}`. Sign binding: system must be the **corrected**
VQ system (`A_vq = -R`, K_V >= 0; pre-fix `+R` `K_V<=0` is invalid/withdrawn).

Target shape: 32 PSD blocks (dims up to 96; 22 prior + 10 `VQ:*`), 44 1x1
inequality/slack blocks, 749 free variables, up to 4958 equations. Supply either
`y` (L rationals) or `reduced_y` + `map`; supply exact `psd_factors` per block
(`weights` + `vectors` with `w_j>=0`, or `L` + `D>=0`) when available; otherwise
the exporter synthesizes exact rational LDL SOS via
`rational_verifier_ref.exact_ldl_psd`.

## Compiler pipeline once the manifest lands

1. `checks/verify_rational_farkas.py --manifest M --json-out R` must return
   `ok=true, accepted=true` (hashes, stationarity, PSD, y.rhs<0).
2. `manifest_to_lean.py --manifest M --out VQ.lean --namespace Pod5VQ`:
   verifies first, resolves system, reconstructs `y = map @ reduced_y` and
   `S_b = sum_k y_k C_{b,k}`, converts factors to weights/vectors, emits
   standalone `import Init` Lean with `by decide` theorems per obligation
   (`expMap_valid`, `expStationarity_valid`, `expRhs_negative`,
   `expBlock<i>_valid`, `expCertificate_valid`).
3. `/opt/homebrew/bin/lean VQ.lean > compile.log 2>&1`; build strict
   `lean_manifest.json` (source sha256, declarations, #print axioms) and run
   `checks/verify_lower_and_quantum.py --manifest ... --rerun-lean`.

## Honest scale note

The compiler is end-to-end tested on deterministic small multi-block/free-var
fixtures (and no-factor synthesis). For the full Pod1 VQ manifest the exact
coefficient data is large (32 blocks x up to 4958 equations); a single literal
`by decide` kernel reduction of all dense coefficients is not practical in one
module. Scale path: (a) emit per-block modular Lean files with kernel-checked
slack equalities (sparse representation), or (b) a generic verified sparse
checker + once-proven soundness theorem. The sign/hash binding and the exact
manifest acceptance remain prerequisites. No full VQ certificate is claimed here.
