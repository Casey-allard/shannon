# c7-e-w5 — Phase 41: independent P6 A/rank/feasibility verified; no LP vertices delivered to audit

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-191`. **Harness PASS 2/2** (`outputs/ptc_phase41_report.json/.txt`).

## Independent P6 verification
`W7=I+u1·Adj(C7)` has eigenvalues `[0,0,.7530204,.7530204,1.69202147,1.69202147,2.10991626]`, **rank5** (zeros exact at k=3,4).
- Took `R=W7[:5,:]` (5×7, each row 3 nonzeros, rank5); built sparse **`A=R⊗6`**, shape **(15625,117649)**, nnz **11,390,625**=15625·3^6. Since `rank(A)=rank(R)^6=5^6=**15625**`, full row rank structural.
- Equivalence to `W7⊗6`: `W7=S R` with `S=W7·pinv(R)` (7×5); checked `S·1=1`. Then `W6 p=m1` ⇔ `R6 p=m1` with `m=θ^−6`, and summing W6 equations gives sum p=1.
- RHS is `m·1_{15625}`. Verified:
  - uniform `p=1/N` (`N=117649`): max residual `<1e−14`, exact energy `m=.0007498995262`;
  - **K\*** `v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2)`, support2401: max residual `<1e−14`; (R2 `.030747107975`, R_phi `.328194578`, R_J `−.020398119960`, D11);
  - **lead K** `v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6)`, support2401: max residual `<1e−14`; (R2 `.190253473026`, R_phi `.328820050559`, R_J `.105648766899`, D13).
- Brief’s full `W7⊗6` has 85,766,121 nnz (~0.686GB CSR) and rank15625; our reduced `A` has 11,390,625 nnz and the same solution set, used independently to avoid the 0.69GB full matrix. Standard vertices must have support ≤rank(15625); known crystals support2401 are sparse candidates but **vertex status not established here**.

## Audit (no vertex/LP claims delivered)
- **w3 `01_P6_theory.json`:** variables117649, rankA15625, affine dim102024, single W rank5, tensor rank15625, BFS support bound15625; known K* R2 `.030747107975`/Rφ `.328194578`, lead K R2 `.190253473026`/Rφ `.328820050559`; **warning correct:** lead baseline `.030747107975/.296847404346` pairs K* R2 with the n6 Rφ-min from another orbit (specific K* Rφ `.328194578`; n6 min R2 `.021955432225`/Rφ `.327422050195`; min Rφ `.296847404346`). Theory only (face, rank, support bound, Carathéodory/vertex-sampling caveats); no vertex minima/counterexample claims.
- **w4 `P6_setup.json`:** setup only: vars117649, W1 nnzrow3, Wtensor nnz85,766,121 (~0.686GB), known lead/K* feasibility residual~6.5e−19; `lp_status`: **“FULL HiGHS random-objective vertex sampling NOT run … No vertices sampled; no R2/Rphi at vertices”**; no claim; partial.
- **w1:** output dir empty at audit run; no P6 LP/vertices/values claims.
- **w2:** output dir empty at audit run; no P6 LP/vertices/values claims.
- **Vertex optimality/vertex status/R2-Rphi at vertices:** no sampled LP vertex, solver status, support/basis or objective was delivered by any member, so none could be independently re-evaluated; no vertex drop or counterexample found; no claim from w1/w2/w4 accepted. Baseline n6 minima remain `.030747107975/.328194578` at K*, `.190253473026/.328820050559` at lead K, `.021955432225/.327422050195` at min-R2 orbit, `.296847404346` min-Rφ orbit; no R2/Rφ≤0; no global/all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase41_harness.py`.
