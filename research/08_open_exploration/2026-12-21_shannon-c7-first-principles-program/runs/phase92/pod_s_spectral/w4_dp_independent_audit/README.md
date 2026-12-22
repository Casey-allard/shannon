# Phase 92 / W4 — independent exact-order DP audit (verifier FAILED; honest status)

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase92, tree-6be26c8968d658d3)
**Write scope:** `runs/phase92/pod_s_spectral/w4_dp_independent_audit/` only.

## 0. Bottom line — our independent exact DP verifier is INVALID; do not trust its output

- We attempted an independent C++ exact subset DP over coordinate orders for
  n18 (2^18) and n21 (2^21), with full-kernel MITM D rebuild and direct
  full-order validation.
- **Verifier bug found:** C++ root block mass was initialized to unnormalized
  `Z≈5.8369` instead of `1.0` after probability normalization. This inflated
  empty-prefix edge costs and produced a clearly wrong n18 result:
  - INVALID: `min_Rphi=11.409256459031322`,
    `best_cost_before_target=15.154330430038703`, order `[16,1,...]`;
  - trusted n18 target is total Eφ `4.56522267466744`, Rphi
    `≈.8201487036600299`.
- Invalid output was moved to
  `outputs/INVALID_BUGGY_DO_NOT_TRUST/` and marked INVALID; compiled binary
  and temporary D raw file were deleted; n21 run was killed and **no trusted
  n21 exact result came from our code**. Script retained only as failure
  documentation; not rerun.
- **No independent exact DP claim from this worker.** Remaining trusted
  status from Phase92 PodE peers (per lead update / read-only artifacts):
  - **n18 exact DP complete (w1/w2):** total Eφ
    `4.56522267466744` (also `.66749` cross-impl), **Rphi
    `.8201487036600299`, no lower than baseline**, identity among optimal
    orders, optimal-order count **362880** (at tolerance/ties), D2069, rank6,
    hittingbad0. Exact subset DP covers all coordinate orders (18!), not all
    GL/row/subspace transformations.
  - **n21:** w3 heuristic search (2540 samples/evals) found **no lower order**
    than `.9468978101681191`; full w3 exact C++ DP was not completed at this
    update. A read-only w2 `dp_closed_result.json` artifact reports
    opt_total `5.3605705544690299`, opt_Rphi `0.94689781016813335`,
    identity total `5.3605705544690307` (diff −8.88e−16 = float rounding),
    opt_order `[0,1,2,3,4,5,6,7,8,9,12,13,15,18,10,11,14,16,17,19,20]`,
    tight_states20,tight_edges67 — **not independently revalidated by our
    code; requires audit**, and no strict lowering beyond rounding observed.
- **Rphi positive; no Rphi≤0/counterexample; no finite-only Θ(C7) claim.**

## 1. Propagation sensitivity table (ΔN=n18 baseline−new, ΔM=n21 baseline−new)

At trusted no-lower status **ΔN=ΔM=0**, all records unchanged. General
linear slopes (positive Δ means strict lowering):
- n27=N+C: lowers by **ΔN**
- n30=M+C: lowers by **ΔM**
- n36=M+B: lowers by **ΔM**
- n39=M+N: lowers by **ΔM+ΔN**
- n42=M²: lowers by **2ΔM**
- n48=M+N+C: lowers by **ΔM+ΔN**
- n51=M²+C: lowers by **2ΔM**
- n57=M²+B: lowers by **2ΔM**
- n60=M²+N: lowers by **2ΔM+ΔN**
- n69=n27+2M: lowers by **ΔN+2ΔM**
- generally M^k⊕base lowers by kΔM; N-containing products lower by ΔN.

| target | current baseline Rphi | sensitivity | ΔN=ΔM=0 result |
|---|---:|---|---|
| n18 | .8201487036600299 | ΔN definition | unchanged |
| n21 | .9468978101681191 | ΔM definition | unchanged |
| n27 | 1.2391139908767392 | ΔN | unchanged |
| n30 | 1.3658630973848302 | ΔM | unchanged |
| n36 | 1.6343827662191055 | ΔM | unchanged |
| n39 | 1.7670465138281474 | ΔM+ΔN | unchanged |
| n42 | 1.8937956203362384 | 2ΔM | unchanged |
| n48 | 2.186011801045 | ΔM+ΔN | unchanged |
| n51 | 2.312760907553 | 2ΔM | unchanged |
| n57 | 2.581280576387225 | 2ΔM | unchanged |
| n60 | 2.713944323996267 | 2ΔM+ΔN | unchanged |
| n69 | 3.132909611212979 | ΔN+2ΔM | unchanged |

All no-lower → no propagation updates.

## 2. Files

- INVALID artifacts: `outputs/INVALID_BUGGY_DO_NOT_TRUST/INVALID.md` (only marker retained; wrong JSON removed/quarantined).
- `scripts/exact_dp.cpp`, `scripts/01_exact_dp_verify.py`: failed verifier source for audit; binary removed.
- `README.md`, `submission.md`, `submission.json`.

All prior dirs read-only; no git/installs/pycache/protected paths.
