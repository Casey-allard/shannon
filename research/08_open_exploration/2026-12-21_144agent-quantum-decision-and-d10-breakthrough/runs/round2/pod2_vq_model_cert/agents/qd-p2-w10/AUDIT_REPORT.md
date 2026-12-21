# qd-p2-w10 Round-2 audit report — alternative localizers, hidden assumptions, and Pod1 V_Q export

**Agent:** `qd-p2-w10` (Pod 2, Round 2, task-42)
**Scope:** audit of the `V_Q`-strengthened degree-4 clique-localizer SDP model on
`C7⊠C7`, `m=11`. Read-only on Pod1/prior artifacts; all writes under
`runs/round2/pod2_vq_model_cert/agents/qd-p2-w10/`.

## 0. Headline (honest status)

1. **Critical sign issue found and fixed by Pod1.** The initial ~11:11 ET Pod1
   export stacked the 10 new `V_Q` PSD rows as `+R` in `Apsd` while the prior
   22 blocks were `A=-R`. Since `Ax+s=b`, the `V_Q` slack was
   `s=-R x=-svec(K_V(x))`, imposing `K_V(x)⪯0` (invalid opposite sign), not
   `K_V(x)⪰0`. I reported this immediately to `qd-pod2`/`qd-pod1`; Pod1
   corrected the four Apsd exports at ~11:22/11:23 ET and withdrew the
   Round-1 `scs_vq_probe` `p≈1.70e-4` diagnostic. **Current files audited here
   are the corrected ones**: `VQ_full_Apsd_rowmajor.npz` sha256
   `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`;
   `V_Q` tail equals `-R` exactly (max abs diff 0).
2. **Corrected export matches the intended valid K_V**, not a stronger invalid
   object: an independent full-space 1080×1080 rebuild of `K_V(x)` from the
   definitions (using only prior w06 orbit/D4 data, not Pod1's build code)
   matches all 10 reduced blocks to relative error ≤ **4.43e-8** (float32
   storage rounding), and matches spectra to rounding. No invalid `R_Q⪰0`
   or `Tr(V_Q)≤?` inequality is encoded by the 10 blocks.
3. **Alternative localizers:** all listed are valid except `L_{R_Q}`.
   Explicit exact rational m=2 non-uniform full protocol reproduced with
   `R_Q⪰0` false (eigenvalues `-1/8, 3/8`), and `L_{R_Q}` indefinite
   (min eig `-0.02282349329301339`; exact rational negative direction checked).
4. This is a model/validity audit, **not** an alpha* certificate or a code.

## 1. Naming convention

The Round-1 w06 note `DEFINITIONS.md` used `B_i(Q):=H-A_i(Q)`; the Round-2 Pod1
`VQ_MODEL_INTERFACE.md` and this assignment use
`B_i(Q0):=A_i(Q0)=Σ_{u∈Q0} A_i^u`. This audit uses the Round-2 convention:
`B_i = A_i(Q0)`, `V_Q = Σ_i B_i`, `R_Q = H - V_Q`. With this convention
`B_i⪰0`, `0⪯B_i⪯H`, `B_i B_j=0 (i≠j)`, and `V_Q=Σ_i B_i`.

## 2. Validity of the listed localizers (protocol-level proofs)

Word space `W=span{1}∪{A_{j,x}}`, `dim W=1+49m` (=540 at m=11); inner product
`⟨X,Y⟩_τ=τ(X†Y)`, `τ(X)=Tr(X)/d`, which is positive semidefinite. For
self-adjoint `X,Y`, the block
`[[L_{X²},L_{XY}],[L_{YX},L_{Y²}]] = Gram{X w, Y w : w∈W}` is PSD, because
`L_{X²}[w,w']=τ(w†X²w')=⟨Xw,Xw'⟩_τ` and
`L_{XY}[w,w']=τ(w†XYw')=⟨Xw,Yw'⟩_τ`.

| localizer | status | reason |
|---|---|---|
| `L_{B_i(Q)²}` | **VALID** | `B_i` Hermitian PSD ⇒ `B_i²` PSD; Gram of `B_i w` (also bottom-right of `K_i`) |
| `L_{(H−B_i(Q))²}` | **VALID** | `H−B_i` Hermitian (not necessarily PSD) ⇒ its square PSD; Gram of `(H−B_i)w`; compression `[I,−I]K_i[I;−I]^T` |
| `L_{H²}` | **VALID** | `H` Hermitian PSD ⇒ `H²` PSD; Gram of `H w`; top-left of `K_0`/`K_i`/`K_V` |
| `K_0=[[L_{H²},L_{HB_0}],[L_{B_0H},L_{B_0²}]]` | **VALID** | Gram of `{H w, B_0 w}`; equals `K_i` for message 0 |
| `L_{(H−V_Q)²}=L_{R_Q²}` | **VALID** | `R_Q=H−V_Q` Hermitian (indefinite allowed) ⇒ `R_Q²` PSD; Gram of `R_Q w`; equals `[I,−I]K_V[I;−I]^T` |
| `L_{V_Q²}` | **VALID** | `V_Q=ΣB_i` PSD ⇒ `V_Q²` PSD; Gram of `V_Q w`; bottom-right of `K_V`; equals `Σ_i L_{B_i²}` |
| `L_{R_Q}` (`R_Q⪰0`) | **INVALID to impose** | `R_Q` is not PSD for non-uniform `H`; explicit protocol below has `R_Q` eig `-1/8` and `L_{R_Q}` eig `-0.0228235` |

Note `L_H` and `L_{V_Q}` are individually valid localizers because `H⪰0` and
`V_Q⪰0`, but their difference `L_{R_Q}=L_H−L_{V_Q}` need not be PSD unless
`R_Q⪰0`, which the protocol does not imply.

### 2.1 Identities `B_iB_j=0` and `V_Q²=Σ_iB_i²`

All vertices of `Q0={(0,0),(0,1),(1,0),(1,1)}` are pairwise confusable in
`C7⊠C7` (coordinate cyclic differences lie in `{0,±1}`). Hence for `i≠j`,
`B_iB_j=Σ_{u,v∈Q0} A_i^u A_j^v=0` termwise by the protocol zero-product
relations. Then
`V_Q²=(Σ_iB_i)(Σ_jB_j)=Σ_iB_i²+Σ_{i≠j}B_iB_j=Σ_iB_i²`.
Both identities were verified exactly (zero rational difference) on the
explicit protocol of §3.

### 2.2 `K_V` versus the ten `K_i` and the valid trace consequence

Linearity gives
`Σ_i K_i = [[m L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]]`
and
`K_V = [[L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]]`, so
`Σ_i K_i = K_V + diag((m−1)L_{H²},0) ⪰ K_V`.
Thus `K_V⪰0` implies `Σ_i K_i⪰0`, but not conversely; `K_V` is strictly
stronger than summing the ten single-message blocks. Its Schur complement
gives `L_{V_Q²}⪰L_{V_QH}L_{H²}^{+}L_{HV_Q}`, which is the m-times stronger
bound than the one from `Σ_iK_i`. The identity
`Σ_iK_i−K_V−diag((m−1)L_{H²},0)=0` was verified on full matrices
(max abs residual `≤9.1e−13` on random test points).

The only trace-level inequality one can derive for `V_Q` is the valid
`Tr V_Q ≤ Tr H`: let `P_i` be the orthogonal support projection of `B_i`.
Since `B_iB_j=0`, `P_iP_j=0 (i≠j)`; since `B_i⪯H`,
`Tr B_i=Tr(P_iB_iP_i)≤Tr(P_iHP_i)=Tr(HP_i)`; summing gives
`Tr V_Q≤Tr(HΣ_iP_i)≤Tr H`. This uses only the protocol, not `K_V`, and is
satisfied by the counterexample (`3/4≤1`).

## 3. Explicit non-uniform protocol with `R_Q` not PSD (exact rational)

On `C7⊠C7` with `m=2`, local dimension `d=2`, `V=Z7²`:

```
H = [[1/2, 1/4],
     [1/4, 1/2]]      (Hermitian PSD, Tr H=1, eig 1/4, 3/4)
A_0^{(0,0)} = diag(3/8,0),   A_0^{(3,3)} = H - diag(3/8,0)
A_1^{(0,1)} = diag(0,3/8),   A_1^{(3,5)} = H - diag(0,3/8)
all other A_i^u = 0.
```

Exact `Fraction` verification (`outputs/localizer_audit.json`):
- each `A_i^u` Hermitian PSD; `Σ_u A_i^u = H` exactly for both messages;
- all 882 ordered confusable cross-message pairs checked: max product entry
  exactly `0`; the only confusable cross support is `(0,0)~(0,1)` and its
  product is `diag(3/8,0)diag(0,3/8)=0`;
- `B_0=diag(3/8,0)`, `B_1=diag(0,3/8)`, `V_Q=diag(3/8,3/8)`,
  `R_Q=H−V_Q=[[1/8,1/4],[1/4,1/8]]` with exact eigenvalues `−1/8, 3/8`
  (leading minor det `−3/64<0`): **`R_Q` is not PSD**;
- `B_0B_1=0` and `V_Q²−Σ_iB_i²=0` exactly; `Tr V_Q=3/4≤Tr H=1`.

Word-space localizers at `m=2` (`dim W=99`, float64 eigen check):
`L_{B_i²}` min `≈−1.1e−17`, `L_{(H−B_i)²}` min `≈−7.1e−17`,
`L_{H²}` min `≈−5.6e−17`, `K_0` min `≈−1.0e−16`, `K_V` min `≈−8.9e−17`,
`L_{V_Q²}` min `≈−1.5e−17`, `L_{R_Q²}` min `≈−1.4e−17` (all PSD to rounding);
exact identities `L_{V_Q²}=Σ_iL_{B_i²}`,
`L_{R_Q²}=[I,−I]K_V[I;−I]^T`, `K_V=Gram{H w,V_Q w}` have zero error.
In contrast **`L_{R_Q}` has min eig `−0.0228234933`** and an exact rational
negative direction (rationalised eigenvector; exact `Fraction` quadratic form
`=-71052956366367547783151/3113150096167046305395200 < 0`).

Consequence: imposing `L_{R_Q}⪰0` would falsely exclude this valid protocol;
it must not be added. (The m=2 counterexample is sufficient to refute any
message-count-independent claim that protocols imply `R_Q⪰0`; no m=11
counterexample was needed for the validity audit of localizer definitions.)

## 4. What Pod1 actually exports, and hidden-assumption check

Audited current corrected files under
`runs/round2/pod1_quantum_upper_vq/model/` (sha256 checked against the current
`VQ_MODEL_SHA256.json`, all match):
- `VQ_full_Apsd_rowmajor.npz` sha256 `51caee1a…b199b2ad`; shape
  `33048×4957`, nnz 3,463,538.
- `VQ_full_Apsd_colmajor.npz` sha256 `cd68fa43…0db8db9`; equals
  `rowmajor[perm,:]` exactly (max diff 0);
  `VQ_red4208_Apsd_rowmajor.npz` sha256 `3d1a3a2d…`;
  `VQ_red4208_Apsd_colmajor.npz` sha256 `5fcc30dc…`; both equal full×`T`
  exactly (max diff 0). `b_psd` has VQ tail all zero, only nonzero row 3444
  (=1, old:M2_triv constant). `perm` is a valid blockwise permutation.
- Rows `0:19496` are the prior 22 blocks, equal to prior w06 export `A.npz`
  rows exactly (max diff 0). Rows `19496:33048` are the 10 `V_Q` blocks
  `A1_triv,A1_std,A2_triv,A2_std,B1_triv,B1_std,B2_triv,B2_std,E_triv,E_std`
  with dimensions `[84,40,24,12,48,24,48,24,96,48]`, rows
  `[3570,820,300,78,1176,300,1176,300,4656,1176]`, total 13,552.
- **Corrected sign:** `Apsd[VQ tail] = -R` exactly, where `R[k]@x=svec(K_V(x))`
  is the raw round-1 coefficient array. Therefore the conic slack is
  `b−Ax=+svec(K_V(x))` (verified below). Note the standalone
  `VQ_blocks_rowmajor.npz` (hash `b05bd57f…`, same as Round 1) still stores
  the raw `+R` coefficient arrays for independent rebuild; its meta note
  `A_row=-R` is stale/misleading if stacked directly into `A` (this is how
  the original sign error happened). Always use the four corrected Apsd files
  or negate `R` explicitly.
- On the original ~11:11 export the VQ tail was `+R` (max diff to `-R` 1400.82);
  that version's `scs_vq_probe` `p≈1.70e−4` is withdrawn by Pod1. The current
  corrected export does not exclude m=11 (Pod1 reports corrected-sign SCS
  stays near `p≈0.0204`; quoted as Pod1 status, not an independent result of
  this audit).

### 4.1 Independent full-space K_V rebuild

I independently assembled the full `1080×1080`
`K_V=[[HH,HA_V],[HA_V†,AA_V]]` from definitions using only read-only prior
w06 orbit/layout/D4 data for indexing and old degree-3 coefficient vectors.
For old degree-3 pieces I used
`τ(HV_Q)=m·cHA`, `τ(V_Q² A_{j,v})=cAA1[0,v]+(m−1)cAA1[1,v]` etc., and for
`sites×sites` blocks the message-counted sums
`same message: val0+(m−1)val3`; `different messages: val1+val2+(m−2)val4`
(with `val` from the T/E orbit values). Then for each of the 10 D4/S11 group
bases `Q` I formed `Q† K_V Q`, realified it, and compared to Pod1's raw
`R[k]@x` and to the corrected conic slack `-A_tail x`. Results across old SCS
probe and 4 random/scaled test vectors (x length 4957):
- Hermiticity error of full `K_V(x)`: exactly `0.0`;
- max relative block difference raw/interpolated vs independent: **4.43e−8**
  (float32 coefficient storage);
- max relative conic-slack difference: **4.43e−8**;
- weighted realified reduced spectrum dimension 2160 = `2×1080`; full
  spectrum vs union of block spectra matches to float32 rounding (e.g.
  `8.6e−9` at old SCS probe; `≤1.8e−4` absolute on scale ~1.7e4 for random
  points);
- at old Round-1 SCS probe `x`, independent `K_V(x)` min eig
  **−0.04262229748** (matches interface −0.04262229753 to ~5e−11; old SCS
  point violates the valid VQ constraint, as expected);
- `K_V=Gram{Hw,V_Qw}` factorisation error on the m=2 protocol `0.0`.

Thus the 10 exported blocks are exactly the intended `K_V` Gram localizer
(up to float32 representation), not a stronger/different block.

### 4.2 No hidden `R_Q⪰0` or `Tr(V_Q)≤?`

- The **`p` column (variable 0) is exactly zero in all 10 VQ blocks**
  (`max abs = 0.0`). `K_V` entries involve only `τ(w†H²w')`, `τ(w†HV_Qw')`,
  `τ(w†V_Q²w')`; there is no linear `τ(V_Q)` or `τ(H)` moment in `K_V`.
  `L_{R_Q}` would have `[0,0]=τ(R_Q)=τ(H)−τ(V_Q)`, which at m=11 in the
  symmetric moment variables is `(49−4m)p=5p`; since the VQ row space has zero
  coefficient on `p`, no linear combination of VQ block rows can equal
  `L_{R_Q}` or any linear trace inequality involving `p`.
- The blocks contain old degree-3 variables plus X (H²), T (HV) and E (V²)
  columns, with expected supports (max abs old 700.4, X 36, E 324, T 324);
  the exact functional equality with `K_V(x)` for arbitrary x in §4.1 shows
  every row is an entry of the Gram block `K_V`, not of `L_{R_Q}`.
- `K_V⪰0` does not imply `L_{R_Q}⪰0` or `R_Q⪰0`: the explicit protocol has
  `K_V⪰0` (min eig ~0) while `L_{R_Q}` has min eig `−0.0228235`; also the
  formal scaling `V_Q=λH` gives `K_V=[[L_H²,λL_H²],[λL_H²,λ²L_H²]]⪰0` for
  every λ while `L_{R_Q}=(1−λ)L_H` is negative for λ>1. Only the valid
  trace bound `Tr V_Q≤Tr H` (§2.2) survives, and it is derived from the
  protocol, not imposed by the VQ blocks.
- Minor note: 1,767 of the 13,552 VQ svec rows have all-zero coefficients
  (identically-zero symmetry-forced entries of `K_V`); they are harmless
  trivial rows, not invalid inequalities. Weighted reduction dimension check
  2160=2×1080 passes.

## 5. Artifacts and reproduction

Scripts:
- `scripts/audit_localizers.py` → `outputs/localizer_audit.json`,
  `outputs/log_audit_localizers.txt` (exact protocol, identities, all
  localizer eigenvalues, exact negative direction).
- `scripts/audit_kv_exports.py` → `outputs/kv_export_audit.json`,
  `outputs/log_audit_kv_exports.txt` (hashes, signs, svec/perm/reduced
  checks, column support, independent 1080×1080 rebuild comparison at 5
  points, spectrum union, sum-K_i identity).

Run with:
```
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/audit_localizers.py
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/audit_kv_exports.py
```
No files outside this agent's directory were written; no git/installs/
subagents; no `__pycache__`/binaries.
