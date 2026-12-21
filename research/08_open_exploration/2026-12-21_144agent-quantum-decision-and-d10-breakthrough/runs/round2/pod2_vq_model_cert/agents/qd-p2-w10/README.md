# qd-p2-w10 — Round-2 audit: alternative localizers, hidden assumptions, Pod1 V_Q export

**Pod:** `pod2_vq_model_cert` (Round 2, task-42). **Assignment:** audit which
localizers are valid under the CLMW protocol, prove `B_iB_j=0` and
`V_Q²=Σ_iB_i²`, check whether Pod1's 10 `K_V` blocks hide `R_Q⪰0` or
`Tr(V_Q)≤?`, reproduce an explicit non-uniform protocol with `R_Q` not PSD,
and check which blocks Pod1 actually exports against the intended valid
`K_V`.

## Numeric result / status

- **No m=11 code or alpha* certificate claimed here**; this is a validity
  audit (finite, exact where stated).
- **Valid localizers:** `L_{B_i(Q)²}`, `L_{(H−B_i(Q))²}`, `L_{H²}`, `K_0`,
  `L_{(H−V_Q)²}=L_{R_Q²}`, `L_{V_Q²}`. **Invalid to impose:** `L_{R_Q}`
  (`R_Q⪰0` is false for non-uniform `H`).
- **Explicit non-uniform exact rational protocol (m=2, d=2, Tr H=1):**
  `H=[[1/2,1/4],[1/4,1/2]]`, `A_0^{(0,0)}=diag(3/8,0)`,
  `A_0^{(3,3)}=H−diag(3/8,0)`, `A_1^{(0,1)}=diag(0,3/8)`,
  `A_1^{(3,5)}=H−diag(0,3/8)`. Verified exactly: PSD, each message sums to
  `H`, all 882 confusable cross pairs product 0. `V_Q=diag(3/8,3/8)`,
  `R_Q=H−V_Q=[[1/8,1/4],[1/4,1/8]]` has **exact eigenvalues −1/8, 3/8**
  (not PSD); `Tr V_Q=3/4≤Tr H=1`.
- On this protocol: `K_V` min eig ≈ −8.9e−17 (PSD to rounding),
  `L_{V_Q²}`, `L_{R_Q²}`, `L_{B_i²}`, `L_{(H−B_i)²}`, `L_{H²}`, `K_0` all
  PSD to ~1e−16; identities `L_{V_Q²}=Σ_iL_{B_i²}`,
  `L_{R_Q²}=[I,−I]K_V[I;−I]^T`, `K_V=Gram{H w,V_Q w}` exact (0 error).
  **`L_{R_Q}` has min eig −0.02282349329301339** and an exactly verified
  rational negative quadratic form
  `−71052956366367547783151/3113150096167046305395200`.
- **`B_iB_j=0` and `V_Q²=Σ_iB_i²`** proved from pairwise confusability of
  `Q0={(0,0),(0,1),(1,0),(1,1)}` and verified exact zero on the protocol.
- **Pod1 export audit (corrected files, 11:22/11:23 ET):**
  `VQ_full_Apsd_rowmajor.npz` sha256 `51caee1a…b199b2ad` has `V_Q` tail
  `A=−R` exactly (max diff 0 to `−Rstack`; old 22 blocks equal prior
  `Araw=−R`), so conic slack `b−Ax=+svec(K_V(x))`. Independent full-space
  1080×1080 `K_V(x)` rebuild (using only prior w06 orbit/D4 data) matches all
  10 reduced blocks to **max relative error 4.43e−8** (float32 storage) across
  5 test points; weighted realified spectrum dim 2160=2×1080 matches.
  At old Round-1 SCS probe `x`, `K_V(x)` min eig `−0.04262229748` (interface
  reports `−0.04262229753`; matches to ~5e−11).
- **Critical sign issue caught:** the initial ~11:11 export stacked VQ rows as
  `+R`, so `Ax+s=b` enforced `−K_V(x)⪰0` (invalid opposite sign); reported
  immediately. Pod1 corrected all four Apsd exports, updated hashes/erratum,
  and withdrew the Round-1 `scs_vq_probe` `p≈1.70e−4`. Current corrected
  export has VQ tail `−R` exactly. Residual note: standalone
  `VQ_blocks_rowmajor.npz` hash `b05bd57f…` still stores raw `+R` coefficient
  arrays for rebuild; its meta note "A_row=−R" is stale/misleading if
  stacked directly.
- **No hidden invalid inequality in the 10 VQ blocks:** variable `p`
  (column 0) is exactly zero in all 10 blocks (`max abs=0`), so no linear
  `τ(V_Q)` term or `L_{R_Q}` row (`[0,0]=5p` at m=11) lies in their span;
  entries are only `H²/HV/V²` moments (old variables + X/T/E), exactly
  matching `K_V`. `K_V⪰0` does not imply `R_Q⪰0` (counterexample), and
  `Σ_i K_i=K_V+diag((m−1)L_{H²},0)`, so `K_V` is strictly stronger than the
  ten single-message blocks. The trace bound `Tr V_Q≤Tr H` is valid by a
  support-projection argument from the protocol, not imposed by `K_V`.

See [AUDIT_REPORT.md](AUDIT_REPORT.md) for full proofs and numbers.

## Artifacts

- `scripts/audit_localizers.py` → `outputs/localizer_audit.json`,
  `outputs/log_audit_localizers.txt`.
- `scripts/audit_kv_exports.py` → `outputs/kv_export_audit.json`,
  `outputs/log_audit_kv_exports.txt`.
- `AUDIT_REPORT.md`, `README.md`, `submission.json`.

Reproduce with:
```
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_localizers.py
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_kv_exports.py
```
No files outside this agent's directory were written; no git/installs/
subagents; no `__pycache__`.
