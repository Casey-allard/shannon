# V_Q PSD-row sign fix recipe (minimal, exact)

**Finding (qd-p4-w12, 2026-12-21):** the first Round-2 VQ export stored the 10 V_Q Gram blocks as
`A_vq = +R` (`R x = svec(K_V(x))`), while the old 22 blocks and the declared convention use
`A = -R` for the conic form `A x + s = b, s in K`. With `b=0` on VQ rows this enforced
`s = b - A x = -R x = -svec(K_V(x)) in PSD`, i.e. **`K_V(x) <= 0`**, which is invalid:
every genuine protocol has `K_V(x) >= 0` with `tau(H^2) > 0`, so `-K_V` has a negative
eigenvalue. The Round-1 `scs_vq_probe.py` had the same sign error (stacked `+R` rows).

This file is the minimal correction; Pod 1 re-exported the corrected model at
2026-12-21T16:23:35Z (manifest header `sign_convention` now states the erratum).

## 1. Exact matrix edit (all row-major svec, float64)

Let `V = VQ_blocks_rowmajor.npz`, `Rstack = vstack([V[f"R{k}"] for k=0..9])` (13,552 x 4957),
and `A_old = VQ_full_Apsd_rowmajor.npz` (33,048 x 4957), whose last 13,552 rows are VQ.

```
A_fixed      = vstack([ A_old[:19496],  -A_old[19496:] ])        # = A_old with VQ block negated
A_fixed_col  = A_fixed[perm, :]                                 # perm = VQ_svec_col_row_perm.npy
A_red_fixed  = A_fixed @ T                                      # T = VQ_T_4208_float.npz
A_red_col_fix = A_fixed_col @ T                                 # = A_red_fixed[perm, :]
```

`b_psd` (only row 3444 = 1), `b_ineq` (only row 1 = 1), `q`, `Aeq749`, `Aineq44` and `T` are
**unchanged**. The VQ rows have `b=0`. Equivalently, in `export_vq_model.py`:

```
vrows = [sp.csr_matrix(-V[f"R{k}"].astype(np.float64)) for k in range(10)]   # <-- minus sign
# or: Apsd_vq = -sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)])
```

and in the Round-1 probe `scs_vq_probe.py`:

```
Vrows = [sp.csr_matrix(-V[f"R{k}"].astype(np.float64)) for k in range(len(vmeta))]
```

## 2. Why this is the only change needed

- The old 19,496 rows are exactly the w06 export (`A = -R_old`, `b = svec(const)`), verified
  numerically: difference to prior export has Frobenius norm 0 / nnz 0
  (`out/model_integrity.json`).
- The VQ blocks were built by `_svec_rows_complex_psd(KV, 0, n)`, which returns
  `R x = +svec(K_V(x))`; the w06 exporter negates `R` when writing `A`. The Round-2 exporter
  copied `R` directly. Negating the VQ rows makes every PSD row follow `A = -R`, so
  `s = b - A x = +svec(M(x)) in PSD` for all 32 blocks.
- Negation commutes with the row-major -> column-major permutation and with right
  multiplication by `T`, so negate the full row-major matrix first, then derive the other
  three (`out/model_sign_snapshots.json` confirms the re-exported files equal `-Rstack` etc.).

## 3. Verification recipe (run from workspace root)

```bash
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w12
"$PY" -B -W error scripts/audit_postfix_model.py        # checks current model == -R, hashes
"$PY" -B -W error scripts/audit_operator_validity.py    # genuine protocols: K_V PSD
python - <<'PY'   # direct sign/norm check on current model
import numpy as np, scipy.sparse as sp
from pathlib import Path
M=Path("../../../../../../pod1_quantum_upper_vq/model").resolve()
A=sp.load_npz(M/"VQ_full_Apsd_rowmajor.npz").tocsr(); V=np.load(M/"VQ_blocks_rowmajor.npz")
R=sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(float)) for k in range(10)]).tocsr()
print("VQ rows == -R:", ((A[19496:]+R).nnz==0) or np.abs((A[19496:]+R).toarray()).max()==0)
PY
```

Path in the snippet above is illustrative; use `scripts/audit_postfix_model.py` which locates
the workspace root robustly.

## 4. Snapshot hashes

| file | pre-fix sha256 (bad, +R) | post-fix sha256 (good, -R) |
|---|---|---|
| `VQ_full_Apsd_rowmajor.npz` | `d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91` | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| `VQ_full_Apsd_colmajor.npz` | `e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503` | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| `VQ_red4208_Apsd_rowmajor.npz` | `df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02` | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` |
| `VQ_red4208_Apsd_colmajor.npz` | `ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb` | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |
| `VQ_MODEL_SHA256.json` | (old manifest) | `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` |

`out/model_sign_snapshots.json` records both snapshots and confirms the new manifest matches
the re-exported files.

## 5. Corrected-sign SCS diagnostic (out/scs_corrected_sign.json)

Run in memory on the corrected matrix (= pre-fix rows with last 13,552 negated; identical to
the post-fix on-disk model): 4957 variables, 749 equalities, 44 inequalities, 32 PSD blocks
(dims sum rows 33,048), SCS 3.4.0, `eps_abs=eps_rel=1e-5`, `max_iters=3500`,
`time_limit_secs=150`; returned `status = solved (inaccurate - reached time_limit_secs)`,
401 iterations, elapsed 215.8 s:

- `p = 0.020410126` (≈ 1/49 = 0.020408163), `49p = 1.000096` (within 9.6e-5 of cap 1)
- dual bound `+0.02041447`; `Aeq749` residual 3.7e-8; ineq violation 9.6e-5;
  PSD slack min eig −9.67e-5 (old blocks; VQ blocks min eig −2.68e-10, max +2.48)
- **No 120x drop.** The Round-1/early-Round-2 report `p = 1.697e-4` is an artifact of the
  wrong-sign (`K_V <= 0`) constraint and is not evidence of near-infeasibility of the valid
  `K_V >= 0` model.
- This is a diagnostic only: SCS time-limited/inaccurate, not a certificate, and not proof
  that the corrected model is feasible. It only shows the corrected model has not exhibited
  infeasibility near p=1/49 at this accuracy and iteration budget.
