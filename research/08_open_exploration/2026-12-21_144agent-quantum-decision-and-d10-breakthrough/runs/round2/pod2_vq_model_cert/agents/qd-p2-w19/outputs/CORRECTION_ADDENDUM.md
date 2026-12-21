# Correction addendum (2026-12-21, qd-p2-w19)

The Round-2 README/submission were amended after lead `qd-pod2` reported that
`scs_vq_x` (p = 1.6974e-4) came from Pod-1's **pre-fix sign-inverted export**
(`A_vq = +R` with `b=0`, enforcing `K_V <= 0`). The pre-fix p value, the
"~120x suppression" comparison to the old p ~ 0.0204 point, and any inference
that the valid `K_V >= 0` model forces p/tau to 0 are **WITHDRAWN**.

Pod-1 re-exported the corrected model at 11:22/11:23 (`VQ tail A = -R`,
rowmajor sha `51caee1a...b199b2ad`); independent corrected-model SCS gives
p ~ 0.020408 ~ 1/49.

Still valid:
- Fixed-point `R x` minimum-eigenvalue evaluations of the exported K_V blocks
  at saved x vectors: -0.0426222975 at `scs_probe_x`, -0.02398959 at
  `scs_aug_x`, -2.1265e-06 at the pre-fix `scs_vq_x`.
- The independent PSD-beta polish result: w02 d7 r49 residual improved
  `1.638784746e-06 -> 1.266689932e-06` (separate candidate result).
- GNS extraction from the pre-fix `scs_vq_x` point is non-PSD / not a code;
  it is a diagnostic for that pre-fix point only and not evidence about the
  corrected K_V >= 0 model.

No certificate, no `<1e-12` survivor, no exact lift; alpha*(C7^2) in {10,11}.
