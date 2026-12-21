# qd-p4-w02 — Round-2 independent reconstruction of the V_Q Gram localizer K_V (10 blocks / 13,552 svec rows)

**Agent:** qd-pod4/qd-p4-w02 (task-44)
**Status:** RECONSTRUCTION_DONE — **independent rebuild matches the Pod1 export up to float32 rounding; corrected-sign re-export verified.**
**Write dir (only writes):** `runs/round2/pod4_vq_certification/agents/qd-p4-w02/`

## 1. Assignment and bottom line

Independently reconstruct the valid V_Q Gram localizer operator definition and its
10 H0-reduced Hermitian blocks / 13,552 svec rows from the quantum operator
inequalities/coefficients (no Pod1 or prior code imported/executed), verify
dimensions/coefficients/symmetry, and compare with the Pod1 round-2 export and hashes.

**Bottom line: PASS on the model definition and coefficients.**
Our from-scratch reconstruction reproduces all 10 Pod1 VQ block matrices
(`VQ_blocks_rowmajor.npz`, sha256 `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315`,
identical bytes to Round-1 `vq_blocks.npz`) with maximum absolute difference
**4.019e-14** over all 13,552×4,957 entries (differences only at float32 sub-ULP
noise around exact zeros; **0 entries differ by > 1e-6**). The corrected-sign
round-2 model (`VQ_MODEL_SHA256.json` sha256 `ab7f1a54…`) passes all 21 manifest
hashes, and its last 13,552 PSD rows are exactly **−Rstack** (not +Rstack);
the column-major tail equals the row-major tail permuted by `VQ_svec_col_row_perm.npy`
(maxdiff 0.0). The earlier `+R` export was invalid; it is correctly superseded.

One **documentation erratum** found in `VQ_MODEL_INTERFACE.md` §2 (not a
coefficient/certificate bug): the parenthetical “`L_{V_Q²}` is also `m ×` old block
AA” is **false blockwise in the fixed H0-reduced basis used by the export**.
We verified against a direct rebuild of the old K_0 AA reduced block: the 10
reconstructed `AA_V` blocks differ from `m·AA_old` with relative max-norm
discrepancies 20.0%–46.6% (absolute up to 120). `L_{H²}` is blockwise identical
to the old HH (as stated); `L_{V_Q²}=Σ_i L_{A_i(Q0)²}` is an S_m-sum of conjugates
and is not `m` times one fixed-basis block. The exported VQ rows themselves match
the true operator definition (and our independent rebuild), so only the prose
needs correcting.

## 2. Definitions rebuilt from first principles

Protocol: `V(C7⊠2)=Z7²`, 49 vertices `u=(u0,u1)`, adjacency `max(norm7(du0),norm7(du1)) ≤ 1`;
`m=11` messages; effects `A_i^u ⪰ 0`, `Σ_u A_i^u = H`, `A_i^u A_j^v = 0` for
`i≠j` and `u≈v` (equal or adjacent); `τ(X)=Tr(X)/d`, `τ(1)=1`.

Fix the `2×2` clique `Q0={(0,0),(0,1),(1,0),(1,1)}` (vertices 0,1,7,8 in row-major indexing).
Define `B_i(Q0)=Σ_{u∈Q0} A_i^u` and `V_Q=Σ_{i=0}^{m-1} B_i(Q0)`.
Both `H` and `V_Q` are Hermitian (`V_Q` is a sum of PSD effects), and
`V_Q` is invariant under `S_m × D4(Q0)` (D4 order 8 stabilizer of Q0 in Aut(C7²)).

Word space `W = span{1} ∪ {A_{j,x}}`, dim `1+m·49 = 540`.
For self-adjoint `X,Y`, `L_{XY}[w,w'] = τ(w† X Y w')` is the Gram matrix of
`{Xw}` vs `{Yw}` under `⟨U,V⟩ = τ(U†V)`. Therefore

```
K_V = [[ L_{H²},     L_{H V_Q} ],
       [ L_{V_Q H},  L_{V_Q²}  ]]  ⪰ 0,   L_{V_Q H}=L_{H V_Q}†,
```

equivalently `L_{(cH+dV_Q)²} ⪰ 0` for all real `c,d`. This is valid for every protocol.
`V_Q⪯H` is NOT used (false for non-uniform H); `L_{H−V_Q}` is not imposed.

`V_Q² = Σ_i B_i(Q0)²` because `B_i(Q0)B_j(Q0)=0` for `i≠j` (all pairs of vertices
of Q0 are confusable), so `L_{V_Q²}` is expressed in the E-moments
`E[b,c]=τ(A_b B_0(Q0)² A_c)`; `L_{H V_Q}` uses the T-moments
`T[b,c]=τ(A_b H B_0(Q0) A_c)` and `L_{H²}` uses X-moments `X[b,c]=τ(A_b H² A_c)`.

## 3. Independent construction (no prior code imported)

`reconstruct_vq_blocks.py` rebuilds every ingredient from definitions using only
Python stdlib + NumPy/SciPy linear algebra:

* vertices, adjacency, `Q0`, `Aut(C7²)` order 392, `D4(Q0)` order 8 (explicit
  `r:(x,y)↦(1−y,x)`, `s:(x,y)↦(y,x)`), irreps `A1,A2,B1,B2,E`, orthonormal
  D4-adapted bases by explicit projectors + `eigh` (multiplicities
  `A1=10, A2=3, B1=6, B2=6, E=12`; max intertwine error 7.36e-16);
* `S_{m-1}` Helmert standard vector and the ten H0-adapted basis matrices `Q`
  (`540×b`, verified orthonormal) with block sizes
  `[21,10,6,3,12,6,12,6,24,12]` (sum 112; copies `dimrho·(1 or m−2)` reproduce
  the full `W` dim 540 and doubled `K_V` dim 1080);
* orbit data: 325 `D4(Q0)` vertex-pair orbits, 20 real X orbits
  (`S_m × Aut`), 1625 T/E orbits (5 message categories × 325), zero orbits
  `t_zero=84`, `e_zero=162`;
* old degree-3 parametrization (392 real slots: `p`, 10 `a_d`, 10 `b_d`,
  371 real T3 slots) rebuilt from triple orbits under `Aut(C7²)` and
  `D4(Q0)` (canonical sign/swap orbits, cyclic rotation classes, Hermiticity
  real/imag pairing);
* new layout: old 0..391, X 392..411 (20), E 412..1874 (1463 real),
  T 1875..4956 (3082 real); total **4,957** exactly, matching the interface;
* all old lower-degree pieces rebuilt from their operator definitions:
  `cH2=τ(H²)=49Σ_d n_d a_d`, `cHA=τ(HB_0(Q0))=4Σ_d n_d a_d`,
  `cA2=τ(B_0(Q0)²)=Σ_{u,v∈Q0} a_{orb(v−u)}`,
  `cH2A=τ(H²A_{0,0})=Σ_{u,u'}τ(A_0^u A_0^{u'} A_{0,0})`,
  `cHA1_rel`, `cAH1_rel`, `cAA1_rel` (sums of old T3 moments; category-1
  independence checked exactly, error 0.0);
* V_Q old pieces: `τ(H V_Q)=m·cHA`, `τ(H V_Q A_t)=cHA1_rel[0]+(m−1)cHA1_rel[1]`
  (independent of t's message), `τ(A_s H V_Q)=cAH1_rel[0]+(m−1)cAH1_rel[1]`,
  `τ(V_Q²)=m·cA2`, `τ(V_Q² A_t)=cAA1_rel[0]+(m−1)cAA1_rel[1]`;
* V_Q new pieces from the message-category sum identity for
  `T_V[s,t]=Σ_i T_i[s,t]` and `E_V[s,t]=Σ_i E_i[s,t]`:
  if `msg(s)=msg(t)`: `val0+(m−1)·val3`; else `val1+val2+(m−2)·val4`
  (categories 0=(center,center), 1=(center,other), 2=(other,center),
  3=(other,other same), 4=(other,other distinct)). Projected with the same
  `Q` bases: message-same aggregate `Same_vp` gets weights
  `1·T0 + (m−1)·T3`; message-different aggregate `Diff_vp` gets
  `T1 + T2 + (m−2)·T4` (same formula for E);
* complex doubled blocks assembled as `[[HH,HA],[HA†,AA]]` and converted to
  realified row-major `sqrt2` svec rows (`[[Re,−Im],[Im,Re]]`,
  dim `2·nc=4b`, `rows=nreal(nreal+1)/2`) with `R x = svec(K_V block)`.
  Hermiticity of every coefficient block checked (`max|KV−KV†| ≤ 4.3e-14`,
  from floating sums; same order as Pod1's recorded 1e-14 values).

Resulting dimensions/rows exactly as the interface:

| k | block | b | nreal=4b | svec rows |
|---:|---|---:|---:|---:|
| 0 | A1_triv | 21 | 84 | 3570 |
| 1 | A1_std | 10 | 40 | 820 |
| 2 | A2_triv | 6 | 24 | 300 |
| 3 | A2_std | 3 | 12 | 78 |
| 4 | B1_triv | 12 | 48 | 1176 |
| 5 | B1_std | 6 | 24 | 300 |
| 6 | B2_triv | 12 | 48 | 1176 |
| 7 | B2_std | 6 | 24 | 300 |
| 8 | E_triv | 24 | 96 | 4656 |
| 9 | E_std | 12 | 48 | 1176 |

Total **13,552** rows; all 10 block names, `b`, `nreal`, `rows` match
`VQ_blocks_meta.json`, and `n=4957`, `total_rows=13552`.

## 4. Comparison against Pod1 export / hashes

Read-only comparisons (see `reconstruction_summary.json`, `export_check_summary.json`):

* **Block matrices** vs `model/VQ_blocks_rowmajor.npz`:
  max |difference| = **4.0194e-14** over all 67,194,864 entries; 0 entries differ
  by more than 1e-6; differences are only float32 sub-ULP roundings of exact-zero
  numerical noise (e.g. 1e-14 vs −5e-15). All meaningful coefficients are
  reproduced: verdict `IDENTICAL_UP_TO_FLOAT32_ROUNDING`.
  sha256 of Pod1 `VQ_blocks_rowmajor.npz` = `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315`
  (matches manifest and is byte-identical to Round-1 `vq_blocks.npz` and meta).
* **Manifest**: `model/VQ_MODEL_SHA256.json` sha256 =
  `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`; all 21 listed
  file hashes match on disk; `sign_convention` states `A=-R` for PSD rows (VQ tail corrected).
* **Corrected sign check**: last 13,552 rows of `VQ_full_Apsd_rowmajor.npz` equal
  `−Rstack` (per-block maxdiff 0 in double precision; every block), and are far
  from `+Rstack` (maxdiff > 1e-3; overall `+R` discrepancy ~700); total PSD rows
  33,048 = 19,496 old + 13,552 VQ. `VQ_full_Apsd_colmajor.npz` tail equals
  row-major tail indexed by `VQ_svec_col_row_perm.npy` (maxdiff 0.0; unpermuted
  diff ~700.4). So the corrected model enforces `+svec(K_V(x))` as slack `b−Ax`.
* **SCS-point diagnostic** (at Round-1 exported `x = T·z`, read-only
  `reduction_map.npz` + `scs_probe_x.npz`; NOT a certificate): our reconstructed
  blocks give union minimum eigenvalue **−0.042622297525739636**, exactly matching
  Pod1's recorded direct 1080×1080 full-space minimum and its reduced-block union;
  per-block minima reproduce Pod1's log values, e.g. `A1_triv −0.042622297526`,
  `A1_std 0.007414197251`, `A2_triv −0.009240043531`, `B1_triv −0.000894419972`,
  `B2_triv −0.000978097511`, `E_triv −0.001195347286`, all std blocks > 0.
  This is a diagnostic evaluation of the exported candidate, not a certificate.

## 5. Errata / findings for Pod1

1. **Documentation erratum (minor, non-blocking):**
   `VQ_MODEL_INTERFACE.md` §2 says “`L_{V_Q²}` is also `m ×` old block AA”.
   In the fixed H0-reduced basis this is false blockwise: rebuilt old K_0 AA
   (`L_{B_0(Q0)²}` in the same `Q` basis) times `m=11` differs from reconstructed
   `AA_V = L_{V_Q²}` by max-norm relative 20.0%–46.6% across all 10 blocks
   (absolute max 120). Correct statement: at operator level
   `L_{V_Q²}=Σ_{i=0}^{m-1} L_{A_i(Q0)²}`, an S_m-sum of conjugate localizers;
   in the fixed H0 basis `AA_V` is NOT `m` times a single-message block.
   The exported `AA` coefficients and ours both follow the true sum definition,
   so no exported coefficient is wrong. Only `L_{H²}` is blockwise identical to
   the old HH block.
2. **Confirmed erratum (already fixed by Pod1 at 11:23 UTC):** the first export
   stacked VQ rows as `+R` under `A x+s=b` (enforcing `K_V⪯0`, invalid, and
   withdrawing the Round-1 `p≈1.70e-4` SCS number). Our check of the re-exported
   files confirms the tail is now exactly `−Rstack` as required.
3. `V_Q` invariance: verified the representation-theoretic decomposition
   `W = 1 ⊕ (2·triv ⊕ (m−2)·std) ⊗ 49` reproduces both plain sizes and copies
   (sum 540; doubled 1080). `V_Q` is S_m-invariant since it sums over all messages,
   and D4(Q0)-invariant by construction, hence K_V block-diagonalizes into these
   ten blocks.

## 6. Files in this directory

* `reconstruct_vq_blocks.py` — self-contained independent builder (no Pod1/prior imports).
* `VQ_blocks_reconstructed.npz` — our 10 reconstructed `R0..R9` float32 (13552×4957 total).
* `reconstruction_summary.json`, `reconstructed_meta.json`, `reconstruction.log`,
  `run_stdout.txt` — full build/compare log and summary.
* `check_pod1_export.py`, `export_check_summary.json`, `export_check_stdout.txt` —
  manifest hashes, corrected-sign check, colmajor permutation check.
* `submission.json` — structured submission.

## 7. Limitations

* This is an exact-algebraic reconstruction in the **floating-point** D4/H0-adapted
  isotypic basis (factors `√2`, `√10`); coefficients are float64/float32 images of
  algebraic numbers, not yet the exact rational/integer-basis export
  (`VQ_exact_rational_*`, still PENDING per interface). Agreement is to float32
  rounding (~4e-14 max abs on stored arrays).
* We did not solve any SDP or produce a certificate; no claim about feasibility or
  `α*(C7⊠2)`. The SCS-point evaluation is a diagnostic only (and the Round-1
  `p≈1.70e-4` number is withdrawn with the old sign).
* We did not re-verify Pod1's old 22 PSD blocks or the equality/inequality rows;
  scope is the 10 VQ blocks/definition and the sign/hash comparison of the corrected
  export.
* The `V_Q²` identity `B_i(Q0)B_j(Q0)=0` relies on all pairs of vertices in Q0 being
  confusable (true for the 2×2 clique); the reconstruction verifies orbit zero
  masks and coefficients, not an independent operator-level proof beyond the
  written definition.
