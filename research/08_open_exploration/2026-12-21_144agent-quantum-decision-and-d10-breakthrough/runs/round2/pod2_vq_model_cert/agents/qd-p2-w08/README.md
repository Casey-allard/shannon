# qd-p2-w08 — Round-2 falsification test of K_V on genuine exact protocols

**Pod:** `pod2_vq_model_cert` (task-42). **Assignment:** falsification test of `K_V`
on genuine exact protocols: build explicit exact protocols and check from first
principles that all strengthened localizers `K_0`, `K_V`, `L_{(H−V_Q)²}`,
`L_{V_Q²}`, `L_{B_i²}` are PSD on their moments. Report immediately if any exact
protocol violates a proposed block.

## VERDICT (no violation found; K_V valid)

- **No exact protocol violates `K_V` or any other valid strengthened localizer.**
  14 genuine exact protocols were tested in full space (no symmetry reduction):
  all valid localizers (`K_0`, `K_V`, `L_{(H−V_Q)²}`, `L_{V_Q²}`, `L_{B_i²}` for
  every i, `L_{H²}`, and all `K_i`) are PSD up to floating roundoff; the **worst
  minimum eigenvalue over all valid localizers/protocols is −5.5551e−15**.
  This is exactly as required mathematically: every one of these localizers is a
  Gram matrix `⟨Xw, Yw'⟩_τ`.
- **The known-invalid `L_{R_Q}` (R_Q=H−V_Q) is caught negative** on the
  non-uniform-H protocols: min eig **−0.0228234933** (m=2) and
  **−0.0253717533** (m=3, extension), with `min eig R_Q = −0.125`. This confirms
  the test harness detects a wrong localizer; `L_{R_Q}` must not be imposed.
- **Pod1 sign-corrected export audited:** 21/21 current model file SHA-256 hashes
  match `VQ_MODEL_SHA256.json` (exported 2026-12-21T16:23:35Z); the VQ tail of
  `VQ_full_Apsd_rowmajor.npz` equals `−vstack(R0..R9)` exactly
  (`max|tail+R| = 0.0`); reduced 10-block union spectrum matches independently
  rebuilt full 1080×1080 `K_V(x)` to float32 precision at SCS x and random x.
- **Exact Q(ζ7) protocol:** a DFT-conjugated m=3 Weyl orbit protocol has all
  entries in Q(ζ7); its axioms are verified **exactly** in `Z[ω]` (64,827 exact
  cross-product entry checks zero; `sum_u M_i^u = 49I`; `M_i^u² = 7 M_i^u`,
  `Tr M_i^u = 7`, certifying PSD rank-one). Localizers PSD to −1.79e−18.
- **Honest scope/limitation:** no genuine exact **m=11** protocol is known (that
  would resolve `alpha*(C7⊠²)=11`), so full-space genuine-protocol checks cover
  m≤10. The m=11 exported VQ blocks were audited for algebraic/index/reduction
  consistency at the Round-1 SCS pseudo-moment and random symmetric x, not on an
  m=11 protocol. No certificate of `alpha*≤10` is claimed here; `alpha*(C7⊠²)`
  remains in {10,11}.

## 1. Protocols constructed / loaded (`scripts/vq_protocols.py`, `s03`)

All are verified from first principles in the local matrix dimension d
(`H⪰0, Tr H=1, A_i^u⪰0, Σ_u A_i^u=H`, cross products zero on all 441 ordered
confusable pairs). All pass to numeric tolerance `1e-12`; worst sum residual
2.83e−17, worst cross-product norm 0 in s01 and 2.75e−19 for the Fourier case.

| protocol | m | d | origin | worst valid localizer min eig | invalid L_{R_Q} min eig |
|---|---:|---:|---|---:|---:|
| m10_rank1_w20 | 10 | 1 | Round-1 w20 exact classical rank-1 control | −5.555e−15 | 0 |
| m10_rank7_w20 | 10 | 7 | Round-1 w20 exact commuting projective rank-7 control (ρ=I7/7) | −1.195e−17 | 0 |
| m2_rank1_planted_w21 | 2 | 1 | Round-1 w21 exact planted m=2 control | −1.034e−15 | 0 |
| m2_rank2_w21 | 2 | 2 | Round-1 w21 exact commuting projective rank-2 control | −1.717e−16 | 0 |
| m10_classical_w21 | 10 | 1 | Round-1 w21 exact classical m=10 control | −5.555e−15 | 0 |
| m2_nonuniform_exact | 2 | 2 | DEFINITIONS.md non-uniform counterexample scaled TrH=1 | −8.852e−17 | **−2.282349e−2** |
| m3_nonuniform_exact | 3 | 2 | extension: msg2 at (1,4)=H | −1.627e−16 | **−2.537175e−2** |
| m3_weyl_orbit_diag | 3 | 7 | Z7² Weyl orbit: A_i^u=(1/49)\|e_{a_i+x}><·\|, a=(0,2,4) | −2.198e−18 | −7.873e−19 |
| m3_weyl_orbit_D11 | 3 | 7 | conjugate by Weyl D_{(1,1)} | −1.303e−18 | −8.532e−19 |
| m3_weyl_orbit_D01 | 3 | 7 | conjugate by Weyl D_{(0,1)} | −1.303e−18 | −8.758e−19 |
| m10_directsum_r7_plus_r1 | 10 | 8 | (w20 rank7 ⊕ w20 rank1)/2, non-uniform H | −7.331e−17 | 0 |
| m10_directsum_..._haarU | 10 | 8 | Haar-U conjugation of previous | −8.075e−17 | −8.06e−18 |
| m10_rank7_w20_haarU | 10 | 7 | Haar-U conjugation of rank7 control | −1.635e−17 | −9.55e−18 |
| m3_weyl_orbit_F (s03) | 3 | 7 | DFT F conjugation; entries in Q(ζ7), non-commuting | −1.792e−18 | −6.35e−19 |

The non-uniform H protocols are the sharp falsifiers: `V_Q = diag(3/8,3/8)` vs
`H = [[1/2,1/4],[1/4,1/2]]`, so `R_Q=H−V_Q` has eigenvalue −1/8 (R_Q ≰ 0);
nevertheless `K_0`, `K_V`, `L_{R_Q²}`, `L_{V_Q²}`, `L_{B_i²}` are all PSD, while
only `L_{R_Q}` is negative. The valid localizers' Gram factorizations remain
exact for arbitrary (non-uniform) H.

**Full-space localizer construction** (`localizers_fullspace` in
`vq_protocols.py`): word space W=span{1}∪{A_{j,x}}, dim 1+49m; τ(X)=Tr(X)/d;
`L_P` = Gram of {P w}; `K_V` = Gram of stacked {H w, V_Q w}; `K_0` = Gram of
{H w, B_0 w}; `L_{(H−V_Q)²}` = Gram of {(H−V_Q)w}. Identities checked per
protocol: `L_{V_Q²}=Σ_i L_{B_i²}` and `L_{(H−V_Q)²}=[I,−I]K_V[I;−I]^T`
(max abs differences ≤ ~1e−17).

## 2. Pod1 export audit (`scripts/s02_export_audit.py`)

- **Hashes:** all 21 on-disk model files match current
  `runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json`
  (`all_match_current_manifest=True`).
- **Sign convention (erratum fix):** `VQ_full_Apsd_rowmajor.npz` has shape
  33048×4957; its bottom 13,552 VQ rows equal `−[R0;…;R9]` from
  `VQ_blocks_rowmajor.npz` with `max_abs_tail_plus_R = 0.0` (A=−R conic form;
  slack `b−Ax = +svec(K_V(x))`). The earlier +R export was invalid; not used.
- **Reduction / indexing consistency:** independently rebuilt full 1080×1080
  `K_V(x)` from moment formulas and compared its realified spectrum with the
  10 exported reduced blocks weighted by symmetry copies (weighted realified
  dim 2160 = 2×1080).
  - At Round-1 SCS x (p=0.0204078…, a pseudo-moment, NOT a protocol): full min
    eig `−0.042622297477293514`, reduced union min eig `−0.042622297525739705`
    (Pod1 reported `−0.042622297525739636`); max spectrum abs diff 8.63e−9,
    relative 2.03e−7.
  - Random symmetric x (2 seeds): spectrum relative differences 6.33e−9 and
    1.06e−8.
  - Relative agreement ~1e−8 is expected because `VQ_blocks_rowmajor.npz` stores
    `R` in float32. All relative differences `<1e−6`.
  - Block min eigs at SCS x reproduce Pod1's table: A1_triv −0.0426222975 (6
    negative eigs), A2_triv −0.0092400435 (4), B1_triv −0.0008944200 (2),
    B2_triv −0.0009780975 (4), E_triv −0.0011953473 (6); all `_std` blocks
    positive. (At genuine exact protocols the same blocks are PSD.)
- We found no hidden `R_Q⪰0` assumption in the 10 VQ blocks: they encode only
  `K_V=[[L_{H²},L_{HV_Q}],[L_{V_QH},L_{V_Q²}]]` and match the full Gram
  construction; the invalid `L_{R_Q}` is a separate expression and is negative
  exactly on the non-uniform protocols where R_Q is indefinite.

## 3. Exact Q(ζ7) cell (`scripts/s03_exact_cyclotomic.py`)

Protocol: `H=I_7/7`, `A'_i^u = F A_i^u F†`, `F_{j,k}=ω^{jk}/√7`,
`A_i^{x,y}=(1/49)|e_{a_i+x}><e_{a_i+x}|`, `a=(0,2,4)`. Every entry is
`(1/343) ω^{(j−l)b}` with `b=(a_i+x) mod 7`, `ω=e^{2πi/7}`. Scale
`M_i^u=343 A'_i^u`, `343H=49I`; arithmetic in `Z[ω]` with basis
`1,ω,…,ω⁵` and zero test `c0=…=c5=c6`:
- `hermitian_exact=True`;
- `sum_u M_i^u = 49 I` exact (`sum_u_M_equals_49I_exact=True`);
- cross products `M_i^u M_j^v=0` exact over all 441 confusable pairs × 3 message
  pairs (64,827 matrix-entry checks, zero violations); geometric-sum condition
  d=(a_i−a_j)+(v_x−u_x)≠0 mod 7 holds with min nonzero d=2;
- `M_i^u² = 7 M_i^u` exact, `Tr M_i^u=7>0` ⇒ `M_i^u/7` Hermitian projector ⇒
  `A'_i^u=M_i^u/343=(1/49)(M_i^u/7)` PSD rank-one; `H=I_7/7` PSD.
- Full-space localizers on this exact non-commuting protocol: worst valid min
  eig −1.79e−18.

## 4. Reproduction

```bash
# all under this agent dir, mandated environment:
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s01_fullspace_localizer_test.py   # ~287 s (m=10 full-space eig)
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s02_export_audit.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s03_exact_cyclotomic.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s04_summarize.py
```

## 5. Files

- Scripts: `scripts/vq_protocols.py`, `scripts/s01_fullspace_localizer_test.py`,
  `scripts/s02_export_audit.py`, `scripts/s03_exact_cyclotomic.py`,
  `scripts/s04_summarize.py`.
- Outputs: `outputs/s01_fullspace_results.json`,
  `outputs/s02_export_audit.json`, `outputs/s03_exact_cyclotomic.json`,
  `outputs/summary.json` (aggregate + SHA-256 of every script/output),
  `outputs/logs/{s01_fullspace,s02_export_audit,s03_exact_cyclotomic}.log`,
  `outputs/arrays/*.npz` (8 constructed protocols, H/A arrays).
- Read-only inputs used: Round-1 w20/w21 control `.npz` arrays; prior
  `clique_localizers.py`; Pod1 current model export; Round-1 `scs_probe_x.npz`,
  `reduction_map.npz`; pinned `PRIOR/common/c7sq.py` for cross-verification.

## 6. Honesty

- **Verified numerically (tolerance 1e−12/1e−9):** all 14 protocols exact; all
  valid strengthened localizers PSD to ≤−5.56e−15; invalid `L_{R_Q}` negative on
  m=2/m=3 non-uniform protocols.
- **Verified exactly in Q(ζ7):** protocol axioms, rank-one projector PSD
  certificate for the DFT-conjugated m=3 Weyl orbit.
- **Not claimed:** no m=11 genuine protocol was constructed/tested (open problem);
  m=11 export audit is algebraic/index consistency at pseudo-moments only; no
  `alpha*≤10` certificate or corridor move is claimed.
- No subagents; all writes only under this agent directory; no `__pycache__` or
  binaries left.
