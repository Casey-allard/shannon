# qd-p2-w02 — Independent full-space K_V / K_0 rebuild (1080×1080)

**Agent:** `qd-p2-w02` (Pod 2, `pod2_vq_model_cert`, Round-2 task-42)  
**Assignment:** Independent FULL-SPACE rebuild of `K_V` at the round-1 SCS candidate
via `x_full` from `reduction_map.npz`, spectrum/min eig/min eigenvector;
compare with Pod1 reduced-block union min eig and rebuild `K_0`.  
**Status:** diagnostic rebuild only — **no certificate, no SDP solve, no PSD claim
for the SCS point**. All writes are under this agent directory.

## 1. Headline result

At round-1 SCS candidate `scs_probe_x.npz` with reconstructed full parameter
vector `x_full = T @ x_red` (length 4957, `p=x[0]=0.02040544716098619`):

| object | full shape | full-space min eig | reported Pod1 value | agreement |
|---|---:|---:|---:|---|
| `K_V = [[L_H2,L_HVQ],[L_VQH,L_VQ2]]` | 1080×1080 | **−0.04262229747729354** | full direct in `vq_block_probe.json`: −0.042622297477293514; reduced-block union in `vq_blocks_at_scs.json`: −0.042622297525739636 | matches full direct to **3e-17**; differs from reduced union by **4.84e-11** (float32 R-block roundoff, see §4) |
| `K_0 = [[L_H2,L_HB0],[L_B0H,L_B0^2]]` | 1080×1080 | **−1.217864620504799e-17** | `vq_block_probe.json`: −1.6185921796222306e-17 | both zero to machine precision; abs diff 4.0e-18 |

Full `K_V` diagnostics: max eig `2.6737433987330452`, trace `76.57725479534317`,
**14 eigenvalues < −1e-6**, Hermiticity error raw `0.0`; min-eigenvector residual
`||K_V v − λ v||_F = 1.95e-15`; min-eigenvector norm split top/bottom = `0.4535`
of squared norm in the top (H) 540-block. `K_0`: max eig `1.449895171987441`,
trace `29.952871424290024`, 0 eigenvalues < −1e-6; min-eigenvector residual 2.17e-17.
So at this SCS point `K_0` is PSD to roundoff (~1e-17), while the valid omitted
localizer `K_V` is strongly **negative** — consistent with the round-1 diagnostic
that SCS did not impose K_V. This is **not** a proof of infeasibility of the
strengthened model; it only evaluates the valid constraint at one diagnostic
SCS point.

## 2. Independent construction from definitions

We reconstruct `x_full = T @ x_red` from round-1 qd-pod1
`outputs/reduction_map.npz` and `outputs/scs_probe_x.npz`. We do **not** call
`build_vq_blocks.py` and do **not** build `K_V` from its reduced blocks. From
`x_full` we assemble the full 2D×2D (D=1+11·49=540) matrices with word basis
`W = span{1} ∪ {A_{j,v}}` and `τ` inner product:

```
K_V = [[L_{H²},   L_{H V_Q}],
       [L_{V_Q H}, L_{V_Q²}]]          V_Q = Σ_{i=0}^{10} B_i(Q0),  B_i(Q0)=Σ_{u∈Q0} A_i^u
K_0 = [[L_{H²},     L_{H B_0(Q0)}],
       [L_{B_0(Q0) H}, L_{B_0(Q0)²}]]   Q0={(0,0),(0,1),(1,0),(1,1)}
```

Entries assembled explicitly:
- `HH = L_{H²}`: old degree≤3 pieces `τ(H²)`, `τ(H²A_s)` + new `X[s,t]=τ(A_s H² A_t)`
  from `x_full[392:412]` via the 20 X orbits.
- `HA = L_{H V_Q}`: old degree≤3 pieces `τ(HV_Q)=m τ(HB_0)`,
  `τ(HV_Q A_s)=τ(HB_0 A_s)`-type count `c_rel[0,v]+(m-1)c_rel[1,v]`, and new
  `T_V[s,t]=Σ_i τ(A_s H B_i(Q0) A_t)` from the 3082 T variables. Message counting
  derived by relabeling `i→0`: if `msg(s)=msg(t)`, `T_V=val0+(m-1)val3`;
  else `val1+val2+(m-2)val4` on the D4(Q0) vertex-pair orbit.
- `AA = L_{V_Q²}`: old `τ(V_Q²)=m τ(B_0²)`, `τ(V_Q² A_s)` counts, and
  `E_V[s,t]=Σ_i τ(A_s B_i(Q0)² A_t)` from the 1463 E variables with the same
  message counting.
- Hermitian assembly: `K = [[HH,HA],[HA†,AA]]`; bottom-left uses `HA†`.
- Historical functions used only to decode the exported parameter convention
  (`clique_localizers.build_orbits/build_layout/build_old_functionals` for orbit
  maps and linear old-moment functionals); all full-space blocks and V_Q message
  counting are implemented in `scripts/rebuild_full_K.py`.

Full matrices and eigenvectors are saved in `outputs/full_K_V.npz`,
`outputs/full_K_0.npz` (keys `K`, `eigvals`, `min_eigvec`, `HH`, `HA`, `AA`);
machine-readable receipt in `outputs/full_K_receipt.json`.

## 3. Cross-check against Pod1 reduced blocks

- Round1 `vq_blocks.npz` and current canonical `model/VQ_blocks_rowmajor.npz`
  both evaluate at `x_full` to union min eig
  **−0.042622297525739636** (weighted union of the 10 realified blocks;
  pair-repeat error 1.8e-15). Weighted union dimension = 2160 realified = each
  complex full eigenvalue twice.
- Our own projections `Q_ext† K_V Q_ext` (10 H0-isotypic blocks from
  `clique_localizers.build_group_bases`) give union min eig
  **−0.04262229747729372** and match the full complex spectrum to **4.5e-15**.
  Their spectra match the 10 reduced realified blocks (round1/new model,
  float32) to ≤8.63e-9.
- The 4.84e-11 offset between our full direct K_V and the reduced-block union is
  due to the reduced `R_k` blocks being stored **float32**, while the full
  rebuild uses float64 `x_full`; the full-space value matches Pod1's own full
  direct `vq_block_probe.json` value to 3e-17. No index/permutation or
  validity mismatch found. (Pod1 interface's statement of an exact match
  between the full direct and reduced-union mantissas is slightly overstated;
  the two agree to ~5e-11.)

## 4. Canonical model export audit (corrected 11:22/11:23 export)

Current `runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json`
(`exported_utc 2026-12-21T16:23:35Z`): **18/18 file hashes match** current
on-disk files (including `VQ_full_Apsd_rowmajor.npz` sha256
`51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`). The
corrected VQ rows of `VQ_full_Apsd_rowmajor.npz` (rows 19496..33047) evaluated
at `x_full` satisfy `tail = -R_k @ x` (max abs diff **2.22e-16**) and not
`+R_k` (diff 2.54), with `b_psd=0` on all VQ rows. Thus the corrected export
imposes `+svec(K_V(x)) = b-Ax ⪰ 0`, the valid `K_V⪰0` sign. Round-1
`scs_vq_probe.py` used the old `+R` sign in its conic constraint (as flagged by
lead); its diagnostic is not used as validation here. Note our full-space K_V
itself is unchanged by the export sign fix.

## 5. Scripts / outputs

Scripts (`scripts/`):
- `rebuild_full_K.py` — main independent full-space rebuild and all cross-checks
  (run time ~30 s, CPU only).
- `model_export_audit.py` — current manifest hash + sign/b=0 audit of canonical
  model files.

Outputs (`outputs/`):
- `full_K_receipt.json` — full numeric receipt: shapes, eigenvalues first/last,
  min eigenvectors, Hermiticity, hashes, reduced-union comparisons, per-block
  projection comparison, model tail check, verdict flags.
- `full_K_V.npz`, `full_K_0.npz` — full 1080×1080 matrices, eigenvalues,
  min eigenvectors, HH/HA/AA blocks.
- `rebuild_full_K.log`, `model_export_audit.log`,
  `model_export_audit.json`.
- `MANIFEST.json` — sha256 of every artifact.

## 6. Reproduction

```bash
cd runs/round2/pod2_vq_model_cert/agents/qd-p2-w02/scripts
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error rebuild_full_K.py
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error model_export_audit.py
```

## 7. Honesty statement

- Result is a **diagnostic evaluation** at the round-1 SCS `scs_probe_x`
  moment point, not a feasible protocol and not a certificate. The negative
  `K_V` min eig proves this SCS point violates a valid constraint; it does not
  by itself prove the strengthened SDP is infeasible or exclude m=11.
- No overclaim: `alpha*(C7⊠2) ∈ {10,11}` remains open; no primal code, no
  Farkas dual, no `<1e-12` claim. No git/installs; prior and other pods read-only;
  no `__pycache__`.
