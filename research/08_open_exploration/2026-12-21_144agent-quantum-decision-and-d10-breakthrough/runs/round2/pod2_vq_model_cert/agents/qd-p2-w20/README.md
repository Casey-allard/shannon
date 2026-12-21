# qd-p2-w20 — Round-2 independent K_V validity / compression audit

**Agent:** `qd-p2-w20`, pod `pod2_vq_model_cert`, assignment "Independent
re-derivation of K_V's validity as a sum-of-squares/compression statement and
check that adding it cannot exclude true protocols; verify moment entries and
Hermitian symmetries against Pod1 E/T/X variables; check implied/missing
valid constraints; numerical checks on random true protocols."

**Status:** complete independent operator-algebra + numerical audit.
**No m=11 exclusion/certificate claimed**; `alpha*(C7⊠²) in {10,11}` unchanged.
All writes under this agent directory. Corrected Pod1 model (VQ tail `A=-R`)
used; hashes verified at 11:48–11:55 ET.

## Key results

1. **K_V is valid for every true protocol.** It is the Gram matrix of
   `{H w : w∈W} ∪ {V_Q w : w∈W}` in `⟨U,V⟩_τ=τ(U†V)`, with
   `W=span{1}∪{A_{j,x}}` (dim 540 at m=11), `B_i=A_i(Q0)`, `V_Q=Σ_i B_i`:
   `K_V=[[L_{H²},L_{H V_Q}],[L_{V_Q H},L_{V_Q²}]]⪰0`.
   Equivalently `K_V=C† M_2 C` is a compression of the full degree-4 moment
   matrix. Hence imposing it removes only fake relaxed points and **cannot
   exclude any true protocol**. Full proof and sum-of-squares identity in
   [`OPERATOR_ALGEBRA_NOTE.md`](OPERATOR_ALGEBRA_NOTE.md).
2. **Moment entries match Pod1's E/T/X variables.** Independent assembly of
   full-space `K_V(x)` (from `X[s,t]=τ(A_s H²A_t)`, `T[s,t]=τ(A_s H B_0 A_t)`,
   `E[s,t]=τ(A_s B_0²A_t)`, with `T_V/E_V` message-category counting
   `same: val0+(m−1)val3; diff: val1+val2+(m−2)val4`), compressed by the 10
   H0 bases and realified √2 svec, matches Pod1 `R0..R9 @ x` on 21 random /
   family-only test vectors: **max abs diff 1.1576e-3 at max output 3.5035e4**
   (float32 export precision; all variables matched). Layout counts match:
   old 392 + X 20 + E 1463 + T 3082 = 4957; 84 zero T / 162 zero E orbits.
   Symmetries verified: X real symmetric; E swap-paired conjugate
   (`E[b,c]=conj(E[c,b])`); T independent complex pairs with bottom-left
   `L_{V_Q H}=L_{H V_Q}^*`; zero patterns match operator vanishing.
3. **Pod1 corrected model integrity / sign:** all 18 model file SHA-256s and
   sizes match `VQ_MODEL_SHA256.json`; 10 VQ block rows total 13,552 and dims
   `[42,20,12,6,24,12,24,12,48,24]`; corrected full row-major `Apsd` last
   13,552 rows equal **−R exactly** (`max |A+R|=0.0`); column-major equals
   row-major permuted with 0 nonzero differences. This is the valid
   `b−Ax=+svec(K_V(x))` convention. (`Aineq44` row0 `−p≤0`, row1 `49p≤1`.)
4. **Implied / missing constraints:**
   - Implied by K_V: `L_{H²}`, `L_{V_Q²}`, `L_{V_Q H}`, and
     `L_{(H−V_Q)²}=[I,−I]K_V[I;−I]^T≽0`; scalar family `L_{(cH+dV_Q)²}≽0`
     is implied (but is strictly weaker than the full block Gram in general).
     `L_{V_Q}` is already old-implied.
   - **Invalid, correctly not imposed:** `L_{R_Q}` / `R_Q⪰0`; scaled m=2
     protocol has `R_Q` min eig **−0.125** while `K_V` PSD.
   - **Trace bounds:** `Tr V_Q≤Tr H` proven generally (pairwise orthogonal
     ranges of `B_i`; `Tr B_i≤Tr(P_iHP_i)`). In symmetrized model
     `τ(H)=49p`, `τ(V_Q)=44p`, so it is `5p≥0`, already implied by row0
     `−p≤0`; `Tr H≤1` is row1 `49p≤1`. No missing linear trace bound at m=11.
   - **Potential additional valid constraint flagged (not certified
     redundant):** full joint Gram `G` of `{H w,B_0w,...,B_{m-1}w}` with
     off-diagonal `L_{B_iB_j}=0` (`i≠j`) and diagonal `L_{B_i²}`. `G⪰0` is
     valid, compresses to `K_V` (sum B blocks), contains every `K_i` as a
     principal block, and is not in the exported 32 blocks. Generic block
     algebra shows `K_i` + `K_V` do not imply `G`; whether S_m×D4 symmetry
     makes it redundant on the invariant cone is untested and recommended.
5. **Random true protocols (6 feasible protocols, m=2,3,5,10; d=2..24):**
   all protocol axioms verified (max violations ≤1e-15); direct Gram
   `K_V` = block assembly with **max diff 0.0**; min eig over all
   **−1.1351e−16** (roundoff, all PSD within 1e-11); `V_Q²=ΣB_i²` diff
   `4.6e-18`; `B_iB_j` diff `5.0e-18`; `L_{(H−V)²}`, scalar localizer,
   `L_{V_Q}` all PSD; trace bound holds; 3 protocols have `R_Q` non-PSD
   (min eig −0.125, −0.01859, −0.03049) while `K_V` stays PSD. No m=11 true
   protocol is known/claimed; proof is m-independent.

## Scripts and outputs

- `scripts/independent_kv_coefficients.py` → `outputs/independent_kv_coefficients.json`
- `scripts/random_protocol_checks.py` → `outputs/random_protocol_checks.json`
- `scripts/model_integrity.py` → `outputs/model_integrity.json`
- `OPERATOR_ALGEBRA_NOTE.md` — rigorous operator-algebra note + constraint audit
- `outputs/logs/` — captured stdout/stderr for all three scripts
- `submission.json`

Run (from this directory; pinned CPU-only Python):
```
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/model_integrity.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/independent_kv_coefficients.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/random_protocol_checks.py
```

**Honest limitations:** no CLARABEL/Farkas certificate, no m=11 feasibility
claim, no exact rational export audit beyond hashes/sign/row consistency;
random true protocols exist only at m≤10 (m=11 is the open question). The
joint Gram `G` is an analytical recommendation, not a solved SDP.
