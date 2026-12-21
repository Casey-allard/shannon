# qd-p2-w05 — Formula audit of V_Q Gram localizer blocks & exported-model sign check

**Agent:** `qd-p2-w05` (Round 2, task-42, Pod 2 `pod2_vq_model_cert`)
**Assignment:** Audit round-1 `qd-pod1/scripts/build_vq_blocks.py` against the direct
full-space definitions of `K_V`, checking `per_site` coefficients, T/E orbit
combinations, `AA_V` terms, Hermitian symmetry, and `R_k x_full` vs
symmetry-projected full `K_V` at SCS and random consistent `x_full`; compare with
the round-2 exported model.
**Status:** formula audit PASS (no factor/index/missing-conjugate error in
`build_vq_blocks.py` coefficients); **critical export/solver sign error found**
in the original round-2 model and round-1 `scs_vq_probe.py` (`+R` instead of
`-R` for all 10 VQ PSD blocks), reported to lead and **corrected by Pod1** at
`2026-12-21T16:23:35Z` (rowmajor sha256
`51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`).
No `<1e-12` claim and no SDP certificate is made here.

---

## 1. Headline

1. **Round-1 `build_vq_blocks.py` gives the correct coefficient formulas.**
   Independent raw moment re-summation from `OLD.tval_dense` / degree-2 orbit
   moments matches every closed-form coefficient at `scs_probe_x` and at two
   random consistent `x_full = VQ_T_4208 z` to `<= 2.6e-13` absolute
   (`<= 6.9e-16` relative). The T/E orbit combinations with factors
   `1, m-1, m-2` match a brute-force sum over the actual message index `i` to
   `5.2e-18` (SCS) / `3.2e-14` (random). Direct full 1080x1080 `K_V` at SCS x
   has min eig `-0.042622297477294`, and the ten reduced blocks `R_k x` match
   the symmetry-projected full `K_V` to `max = 2.22e-8` absolute
   (`1.75e-8` relative) — exactly the float32 storage precision of
   `vq_blocks.npz` (`R_k` are float32; round-2 `VQ_blocks_rowmajor.npz` is
   bit-identical, max diff `0.0`).
2. **Only error found is a sign error in PSD-row assembly, not in `R_k`.**
   Round-1 `vq_blocks.npz` stores `R_k` such that `R_k x = svec(K_V(x))`
   (positive svec); this is correct and unchanged. But the original round-2
   export stacked `A_vq = +R_k` with `b=0`, and round-1 `scs_vq_probe.py`
   likewise stacked `Vrows = R_k` into the conic system, whereas the old rows
   use `A=-R` (`svec = b - A x`). Since `b=0`, the slacks became
   `-K_V(x)` and the PSD cones enforced **`K_V(x) <= 0` instead of
   `K_V(x) >= 0`**. The corrected export now has `A_vq = -R_k`.
3. **The reported `-0.0426222975` is unaffected** by the export sign bug: it is
   the true min eigenvalue of the direct `K_V(x_scs)` and is reproduced by
   both the independent full-space rebuild (`-0.042622297477`) and the
   corrected-model slack at SCS (`-0.04262229752574`). However, the round-1
   SCS run `p ≈ 1.6974e-4` and any solve of the pre-correction exported model
   used the sign-inverted VQ constraints and are **not** valid evidence for
   the strengthened model.

---

## 2. Direct full-space definitions used

For `A_s = A_{j}^{v}` self-adjoint words, `H`, `B_i(Q0)=sum_{u in Q0} A_i^u`,
`V_Q = sum_{i=0}^{m-1} B_i(Q0)`, `tau(X)=Tr(X)/d`, `tau(1)=1`, `m=11`,
`D=1+m*49=540`:

```
L_{X Y}[w,w'] = tau(w^dagger X Y w'),   w,w' in {1} U {A_s}
K_V = [[ L_{H^2}, L_{H V_Q} ],
       [ L_{V_Q H}, L_{V_Q^2} ]]       (1080 x 1080, complex Hermitian)
```

Direct entries used in the independent rebuild:
`tau(H V_Q)`, `tau(V_Q^2)` re-summed from degree-2 orbit values;
`tau(H V_Q A_{j,v})`, `tau(A_{j,v} H V_Q)`, `tau(V_Q^2 A_{j,v})` re-summed
term-by-term from `OLD.tval_dense`; `T_V[s,t]=sum_i tau(A_s H B_i A_t)` and
`E_V[s,t]=sum_i tau(A_s B_i^2 A_t)` assembled by brute-force sum over actual
message `i` using the degree-4 orbit values `tvals[o], evals[o]` read from `x`
(no use of `build_vq_blocks.py` formulas).

---

## 3. Formula-by-formula audit results

All checks in `outputs/audit_vq_formulas.json` (`term_level_checks`).
Consistent x vectors: round-1 SCS `x_scs` (`reduction_map @ scs_probe_x`, p =
`0.020405447160986193`) and two random `x_rand = VQ_T_4208 z` with
`max|Aeq793 x_rand| <= 4.2e-13`.

### 3.1 `per_site` coefficients (`cHA1_rel[0]+(m-1)cHA1_rel[1]`, etc.)

| term | raw re-sum vs formula (max abs diff) | at random x | message-j independence |
|---|---:|---:|---:|
| `tau(H V_Q)` vs `m*cHA` | `1.11e-16` | `<= 2.27e-13` | — |
| `tau(V_Q^2)` vs `m*cA2` | `1.11e-16` | `<= 2.27e-13` | — |
| `tau(H V_Q A_{j,v})` vs `cHA1_rel[0]+(m-1)cHA1_rel[1]` | `6.94e-18` | `<= 2.56e-13` | `6.94e-18` / `<= 2.0e-13` |
| `tau(A_{j,v} H V_Q)` vs `cAH1_rel[0]+(m-1)cAH1_rel[1]` | `6.94e-18` | `<= 2.56e-13` | `6.94e-18` / `<= 2.0e-13` |
| `tau(V_Q^2 A_{j,v})` vs `cAA1_rel[0]+(m-1)cAA1_rel[1]` | `0.0` | `0.0` | `0.0` |

`j=0,1,2` were independently summed for all 49 vertices. The formulas match
the direct full-space sums; the coefficients are independent of the message
label as required by `S_m` symmetry (to roundoff/equality-subspace accuracy).

### 3.2 T/E same-diff orbit combinations (factors `1, m-1, m-2`)

For every ordered site pair `(s,t)` (all 539x539 pairs), the brute-force
`sum_{i=0}^{m-1}` over the actual message index using the five orbit categories
`0=all same, 1=s&i same, 2=t&i same, 3=s,t same !=i, 4=all distinct` was
compared with the closed-form combination

```
same message(s,t):   val0 + (m-1)*val3
different messages:  val1 + val2 + (m-2)*val4
```

Results: `max|T_V_bruteforce - combination| = 5.2e-18` (SCS) and `<= 3.2e-14`
(random); `max|E_V_bruteforce - combination| = 4.2e-17` (SCS) and `<= 2.0e-14`
(random). The factors `(1, m-1, m-2)` and categories are correct; no
factor-of-2 or misindex.

### 3.3 `AA_V`: `cA2V = m*cA2` and `cAA1V`

* `tau(V_Q^2) = m*cA2` verified against direct quadratic re-summation over
  `i,k,u,w` (above `1.1e-16` at SCS).
* `AA_V[0,s] = tau(V_Q^2 A_s) = (cAA1_rel[0]+(m-1)cAA1_rel[1])[v] @ xold`
  verified with `0.0` difference at both SCS and random x; the lower entry
  `AA_V[s,0] = conj(AA_V[0,s])` and block `AA_V[1:,1:]=E_V` are Hermitian
  (`AA_hermiticity_err = 0.0`). The `np.conj(cAA1V_site)` placement in the
  second einsum is correct.

### 3.4 Hermitian symmetry `HA[1:,0] = conj(HA[0,1:])`

At the direct full-space level:
`max |HA_V[1:,0] - conj(HA_V[0,1:])| = 0.0` at SCS x, `<= 1.14e-13` and
`<= 2.56e-13` at the two random consistent x (relative `<= 6.9e-16`).
`K_V` itself is Hermitian to `0.0` (`KV_hermiticity_err = 0.0`) because the
lower-left block is assembled as `HA^H`. (The full upper-right block
`HA = L_{H V_Q}` is not symmetric on its own: `HA_hermiticity_err = 0.00506`
at SCS from the site-site T block — expected since `H V_Q` need not be
self-adjoint unless `H` and `V_Q` commute; this is not required for Hermitian
`K_V` and does not affect the audited identity.) At coefficient-array level
`cAH1_rel` and `conj(cHA1_rel)` differ off the equality subspace, but the
two published formulas evaluate to the same values on consistent moment
vectors and the required identity holds numerically.

### 3.5 `R_k x_full` vs symmetry-projected full `K_V`

For each of 10 groups `g` with orthonormal isotypic basis `Q_g` (D x b,
`max|Q^TQ-I| <= 2.8e-15`, real), full-space projection is
`P_g^T K_V P_g`, `P_g = diag(Q_g, Q_g)` (complex block size 2b x 2b).
`R_k x` was inverted from row-major sqrt2 realified svec to the complex
2b x 2b matrix and compared with `P_g^T K_V P_g`.

At `x_scs`:
* direct full `K_V` 1080x1080 min eig = **`-0.042622297477294235`**,
  max eig `2.67374339873305`;
* union of the ten reduced blocks (with multiplicities) min eig =
  **`-0.04262229752573979`**, matching the reported
  `-0.042622297525739636`; union-vs-full eigenvalue max diff `8.63e-9`;
* max block difference `max|R_k x - K_V_proj| = 2.224e-8` absolute
  (`1.75e-8` relative), entirely consistent with `R_k` stored in float32.
  Per-block min eigs from `R_k x`:
  A1_triv `-4.262229753e-2`, A1_std `7.414197251e-3`,
  A2_triv `-9.240043531e-3`, A2_std `2.806984529e-3`,
  B1_triv `-8.944199723e-4`, B1_std `6.530236993e-3`,
  B2_triv `-9.780975115e-4`, B2_std `1.895366750e-3`,
  E_triv `-1.195347286e-3`, E_std `4.163896282e-3`.

At the two random consistent `x_full`:
* full `K_V` Hermiticity error `0.0`; min eig `-8355.7807626` / `-12237.8371969`
  (random vectors are not feasible protocols, just linear consistency tests);
* max block diff `1.72e-4` / `2.01e-4` absolute, relative `3.6e-8` / `4.0e-8`
  (float32 `R_k` precision), union-vs-full spec error `9.66e-5` / `3.99e-5`;
* all formula checks (3.1–3.4) hold on both random x.

**No formula/factor/missing-conjugate/misindex error in `build_vq_blocks.py`
was found.** Direct `K_V` saved at SCS in `outputs/direct_KV_at_scs.npz`.

---

## 4. Critical export/solver sign error and confirmation of correction

### 4.1 Pre-correction observation (before Pod1 11:22/11:23 local update)

Model hash then: `VQ_full_Apsd_rowmajor.npz` sha256
`d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91`
(matching the first interface manifest). Measured directly:
* VQ tail rows matched **`+R_k`** exactly for all 10 blocks:
  `max|A_tail - R_k| = 0.0`; `max|A_tail + R_k| = 1400.8226318` for A1_triv.
* Old rows were correctly `A = -R_old` (`A_old x = -svec`).
* With conic convention `A x + s = b`, `b_vq = 0`, this gives
  `s = -A_vq x = -R_k x = -svec(K_V(x))`; requiring `s >= 0` imposed
  `K_V(x) <= 0` instead of `K_V(x) >= 0`.
* Round-1 `agents/qd-pod1/scripts/scs_vq_probe.py` has the same defect:
  `Vrows = [csr(V[f"R{k}"]) ...]` stacked directly into `A` with no minus
  (line ~15–18), while its comment says A rows should be `-R`.

### 4.2 Corrected model (current, exported `2026-12-21T16:23:35Z`)

Current measured hashes:
* `VQ_full_Apsd_rowmajor.npz`: `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`
* `VQ_full_Apsd_colmajor.npz`: `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9`
* `VQ_red4208_Apsd_rowmajor.npz`: `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`
* `VQ_red4208_Apsd_colmajor.npz`: `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724`
* `VQ_blocks_rowmajor.npz`: `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315`
  (bit-identical to round-1 `vq_blocks.npz`: max diff `0.0` for all R_k).

Verification at SCS x and random z:
* Matrix-level VQ tail: `max|A_tail + R_k| = 0.0`,
  `max|A_tail - R_k| = 1400.8226`; at SCS x
  `max|A_tail x + Rstack x| = 2.22e-16` (corrected sign `-R`).
* Corrected-model slack at SCS x (`b - A x`, b=0 for VQ):
  reconstructs exactly `K_V`; union min eig =
  **`-0.042622297525739594`**, matching the direct full `K_V` diagnostic.
* Old `clique_K` rows checked against projected direct `K_0(x_scs)`:
  `max|C_slack - K0_proj| <= 1.17e-15` for all 10 blocks, opposite-sign diff
  `~0.09..2.0`; old rows are correctly `A=-R`.
* **Reduced and column-major rows inherit the corrected sign**:
  * `A_col` is exactly the row permutation of `A_row` per block:
    `max|A_col - A_row[perm]| = 0.0` (both full and reduced).
  * At random z with `x = T_4208 z`:
    `max|Ared_row_tail z - Afull_row_tail x| = 2.96e-12`;
    `max|Ared_col_tail z - Afull_col_tail x| = 2.96e-12`;
    `max|Afull_row_tail x + Rstack x| = 2.96e-12`;
    `max|Ared_row_tail z + Rstack x| = 2.73e-12`;
    and `A_col = A_row[perm]` ⇒ both colmajor tails equal
    `-(Rstack)[perm_seg]` (same `-R` sign under their row ordering).
  Thus the pre-correction `+R` sign was inherited by reduced and colmajor
  copies; the corrected export fixes all four representations consistently.

---

## 5. Impact on reported numbers / honest scope

* `-0.042622297525739636` (full `K_V` min eig at SCS x) is **correct and
  unaffected** by the export sign bug; independently reproduced as
  `-0.042622297477` by direct full-space rebuild and `-0.04262229752574`
  from corrected slack. It is a diagnostic of the round-1 SCS moment vector,
  not a certificate.
* The **pre-correction exported model and round-1 `scs_vq_probe.py` enforce
  the wrong sign** (`K_V ⪯ 0`) for the 10 VQ blocks; any SCS/Clarabel result
  obtained on those (including the diagnostic `p ≈ 1.6974e-4`) must be
  discarded/rerun on the corrected model. The corrected model hash is
  `51caee1a…b199b2ad` for rowmajor; reduced/colmajor are consistent as above.
* No factor-of-2, missing-conjugate, or misindex error was found in the
  `build_vq_blocks.py` coefficients; all requested formulas passed.
* No SDP certificate, no `<1e-12` claim, no modification of Pod1/model files.
  Only read-only audits; writes confined to
  `runs/round2/pod2_vq_model_cert/agents/qd-p2-w05/`. CPU only,
  `CUDA_VISIBLE_DEVICES=""`, pinned Python `-B -W error`, no subagents, no
  installs, no git.

---

## 6. Files / reproduction

* `scripts/audit_vq_formulas.py` — full audit (raw moment sums, direct
  full-space `K_V`, symmetry projection, export/sign checks). Ran exit 0 in
  58.96 s; log `logs/audit_vq_formulas.log`.
* `scripts/postprocess_audit.py` — optional supplementary coefficient/block
  HA check script prepared but not executed before wrap-up (numbers in this
  README come from `outputs/audit_vq_formulas.json`).
* `outputs/audit_vq_formulas.json` — complete numeric report.
* `outputs/direct_KV_at_scs.npz` — direct 1080x1080 `K_V(x_scs)` and its
  `HH, HA, AA` blocks (read-only diagnostic array).
* `logs/audit_vq_formulas.log` — captured run log.

Reproduce from this directory:
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/audit_vq_formulas.py
```
