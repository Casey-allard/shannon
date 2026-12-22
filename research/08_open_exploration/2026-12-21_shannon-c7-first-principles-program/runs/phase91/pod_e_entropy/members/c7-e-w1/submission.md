# c7-e-w1 Phase-91 submission — NO strict lower n27 (baseline retained; FINALIZED)

**Worker:** c7-pod-e/p91-w1; **timeline** tree-6be26c8968d658d3.

## Result
- Baseline `K27=K18_D2069 (+) KORDER_D47`: rank 9, pivots `[0,1,2,3,5,9,18,20,22]`, `D=97243`, hitting bad **0/40353606**, `R_phi > 0` and `R2 > 0`; **baseline verification PASS 24/24** (`outputs/01_baseline.json`).
- Independent Decimal prec230 `R_phi = 1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621346368408035...` (agrees with Phase-90 record to 178 decimals; final recorded digit is a rounding carry; matches Pod V independent value).
- **NO strict lower n27 found**, no `R_phi <= 0`, no new record, **no propagation** (n48/n51/n57/n60 unchanged).

## Completed search evidence (fresh seed 910211)
- Hitting-preserving triangular shear families: `LowerShear P in F7^(3x12)` and `UpperShear P in F7^(6x6)`; `P=0` is baseline. Diagonal blocks hit, so hitting is exact for every parameter and rank 9 is preserved; D changes freely.
- Exhaustive single-entry shears: lower 216 evals best `R_phi=1.266689147257991` (`P[0,5]=2`, D=100479); upper 216 evals best `R_phi=1.3642360206375068` (`P[4,0]=2`, D=96971); **0 below baseline** (432 evals).
- Coordinate descent from best lower single-entry returns to `P=0` baseline and stops: `P=0` is a strict coordinate-wise local minimum.
- Random dense/sparse shear smoke probes all far above baseline (lower 1.445-1.511, upper 1.672-2.212): nonzero shear destroys Cartesian trie determinism and inflates `R_phi`.
- Deep multi-start full-budget SA/ILS/beam/evolution waves were **not completed**: parent issued FINALIZE NOW during `02_probe_shear.py`. Framework remains in `scripts/`.

## Evidence files
`README.md`, `submission.json`, `scripts/n27_lib.py`, `scripts/01_verify_baseline27.py`, `scripts/shear_worker.py`, `scripts/02_probe_shear.py`, `outputs/01_baseline.json`, `outputs/01_baseline.log`, `outputs/02_probe_shear_summary.json`, `outputs/02_probe_shear.log`.

Limitations: finite baseline audit + exhaustive single-entry shear probes only; not a global proof; corridor unchanged; EOH out of scope.
