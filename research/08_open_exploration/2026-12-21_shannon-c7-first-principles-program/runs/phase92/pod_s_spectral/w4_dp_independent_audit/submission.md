# Submission — c7-pod-s/c7-s-w4, solve-phase92 (verifier FAILED; honest partial)

**Scope:** `runs/phase92/pod_s_spectral/w4_dp_independent_audit/` only. Prior dirs read-only.

## Results

- Our independent C++ exact subset DP was INVALID: root block mass initialized unnormalized Z instead of1 after p normalization; produced n18 min_Rphi11.409/order[16,1,...] vs true4.5652227. Invalid output quarantined `outputs/INVALID_BUGGY_DO_NOT_TRUST/`; binary/temp D removed; n21 killed, no trusted n21 result from our code. No independent exact DP claim.
- Trusted peer status: w1/w2 n18 exact DP min total Eφ4.56522267466744/.66749,Rphi≈.8201487036600299,identity optimal,ways_optimal362880,no lower; w3 n21 heuristic2540 no lower, exact C++ not completed. Read-only w2 artifact reports n21 opt_total5.3605705544690299,opt_Rphi.94689781016813335,identity diff−8.88e−16 rounding, opt_order[0..9,12,13,15,18,10,11,14,16,17,19,20],tight_states20/edges67 — not independently revalidated here.
- Propagation sensitivity: ΔN=n18 lowering,ΔM=n21 lowering. n27 ΔN; n30 ΔM; n36 ΔM; n39 ΔM+ΔN; n42 2ΔM; n48 ΔM+ΔN; n51 2ΔM; n57 2ΔM; n60 2ΔM+ΔN; n69 ΔN+2ΔM; general M^k kΔM. At ΔN=ΔM=0 all records unchanged.
- Exact all-coordinate-order DP covers permutations only, not GL/row/subspace transformations; no global min; no Rphi≤0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/exact_dp.cpp`, `scripts/01_exact_dp_verify.py` (failed verifier); `outputs/INVALID_BUGGY_DO_NOT_TRUST/INVALID.md`.
