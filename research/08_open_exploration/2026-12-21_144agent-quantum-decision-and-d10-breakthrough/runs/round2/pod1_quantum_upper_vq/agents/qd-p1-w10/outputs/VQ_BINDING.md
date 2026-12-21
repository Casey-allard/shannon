# VQ_BINDING — exact rational `rational_farkas` system for the corrected V_Q-strengthened m=11 model

**Author:** `qd-p1-w10` (Round-2 task-41). **Status: DIAGNOSTIC TEMPLATE ONLY — no
exclusion certificate is claimed.** No rational dual certificate (y, lambda,
Y_k) exists yet; the VQ model appears feasible near p≈1/49 numerically (SCS
diagnostics, corrected sign, not converged).

## 1. Model (corrected VQ_MODEL_INTERFACE, sign erratum applied)

- Graph `C7⊠²` on Z7×Z7; CLMW protocol H ⪰ 0, Tr H=1, A_i^u ⪰ 0, Σ_u A_i^u = H,
  A_i^u A_j^v = 0 for i≠j, u~v; τ(X)=Tr X/d, p=τ(A_i^u)=1/(49d).
- Strengthened degree-4 clique-localizer SDP (m=11): variables x ∈ Q^4957 in
  full lead ordering `old 0..391 | X 392..411 | E 412..1874 | T 1875..4956`;
  32 PSD blocks in order `VQ_psd_labels.json`:
  0–11 old (`old:A1_triv … old:M2_std`), 12–21 `clique_K:*`, 22–31 `VQ:*`;
  realified dims `[42,20,12,6,24,12,24,12,48,24,50,49, 84,40,24,12,48,24,48,24,96,48, 84,40,24,12,48,24,48,24,96,48]`.
- **Corrected sign convention** (VQ_MODEL_INTERFACE.md erratum, lead fixed
  ~11:23 ET): lead export stores PSD rows `A = −R`, slack `s = b − A x =
  +svec(B_k(x))`; earlier `+R` exports are invalid and unused here.
  Corrected float model hashes: `VQ_MODEL_SHA256.json` sha256
  `ab7f1a54f797dcd9…`; rowmajor `51caee1a03049087…`, colmajor
  `cd68fa434fcf1784…`.
- Exact rational model source (qd-p1-w03 `VQ_exact_rational_*`, 2026-12-21
  11:51–11:57 ET; `model/VQ_exact_rational_SHA256.json` sha256
  `784c7ece86cfe7ac…`):
  - `VQ_exact_rational_blocks_full4957.npz` sha256
    `5b6cbf804e8e2ecdab1f952fd3c84bc13ed99d9f758aa5d9f6f971587449b10a`
    (197,027 Gaussian-integer entries; keys `blk,param,row,col,re,im`;
    B_k(x)=Σ_p x_p C_{k,p}, complex Hermitian blocks, M2 blocks real).
  - `VQ_exact_rational_constants.npz` sha256
    `aee60a360168495c1cbb3da051edb387623b1c4a1f42e589fdf30680f8e047e4`:
    only S0 of block 10 `old:M2_triv` at (0,0)=1; all other blocks homogeneous.
  - `VQ_exact_rational_E749.npz` sha256
    `c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e`
    (= `VQ_full_Aeq749.npz` hash; 749×4957 int64 = w06 independent rows of E793;
    b_eq = 0).
  - `VQ_exact_rational_Aineq44.npz` sha256
    `f17922ae0d2d849453bfeb3320fca79d4963319f65ae474e626d54f34c07333d`
    (44×4957 int64) and `VQ_exact_rational_ineq_rhs_obj.npz` sha256
    `58a07a56c922f325948cf2762c4918551ee90f409b1d96f955f9dd188a5eca8b`
    (`bineq`: only b[1]=1, row 1 = 49 p ≤ 1; convention `A_ineq x + s = bineq`,
    s ≥ 0, i.e. `A_ineq x ≤ bineq`).
  - Basis congruence: `VQ_exact_rational_congruence_maps.npz` sha256
    `a831f48bbbec3c1fb8895e66166d7364f17e632c259333d0f0e1b2f44ae8962d`;
    R_rat = C_k^T R_float C_k (blockdiag(C,C)); rational isotypic basis is
    Gaussian-integer (unnormalised); congruence preserves PSD. w06 float
    D4/S_m-adapted basis (with √2, √10) is congruent to this integer basis;
    the exact rational model is stated entirely in the integer basis (no
    √2/√10 stored).

## 2. Plain real symmetric rational blocks used by the Pod-6 system

`build_vq_manifest.py` converts each complex Hermitian Gaussian-integer block
to a plain **real symmetric** matrix by realification
`R(H) = [[Re(H), −Im(H)], [Im(H), Re(H)]]` (PSD(H) ⇔ PSD(R(H)); eigenvalues
doubled). M2 blocks are already real (dims 50, 49). Result: 32 symmetric
rational matrices `S_k(x) = S0_k + Σ_i x_i S_ik` with 196,533 nonzero upper
entries; no √2 anywhere. Frobenius inner products are the full sum
`<S,Y>_F = Σ_a S_aa Y_aa + 2 Σ_{a<b} S_ab Y_ab`.

Primal VQ feasibility model:
```
A_eq x = b_eq = 0            (749 rows, from E749 int64)
A_ineq x <= b_ineq           (44 rows; A_ineq,b_ineq int64 as above)
S_k(x) = S0_k + Σ_i x_i S_ik >= 0   (k = 0..31, plain symmetric rational)
```
(Objective max p = x_0 with q = −e_0 is not used for the pure Farkas check.)

## 3. Pod-6 `rational_farkas` system (dual-feasibility encoding)

File: `vq_system.json` (8,055,192 bytes). Raw sha256 =
canonical `system_sha256` (serialized as canonical JSON):
`8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3`
`blocks_sha256 = c305aea9eb7361ae3b61ff0ad1267979a258655536c8f41cf0076dd06460d73e`
`equations_sha256 = 1e51b08769a6729f8e19e9b3e39dc11cdf1e067988189d78da3b0170406d8d3a`
(confirmed by `checks/verify_rational_farkas.py v1.1.0 --hash-system`; see
`system_hashes.json`).

System contents:
- **76 PSD blocks**: 32 blocks named `Y_<label>` with sizes equal to the
  realified dims above (dual slack matrices `Y_k`), followed by 44 blocks
  `lambda_000 … lambda_043` of size 1 (inequality multipliers λ_j ≥ 0).
- **749 free variables** `y_eq_000 … y_eq_748` (equality multipliers), encoded
  with v1.1.0 sparse coeffs `{"name": "...", "sparse": [[k, rational], ...]}`.
- **L = 4958 equations**:
  - `i = 0..4956` (stationarity):
    `−Σ_k <S_ik, Y_k>_F + Σ_j A_ineq[j,i] λ_j + Σ_r A_eq[r,i] y_r = 0`
    (constraint coefficients: `C_{Y_k,i} = −S_ik` sparse symmetric upper;
    `C_{lambda_j,i} = A_ineq[j,i]`; free-var coeff `A_eq[r,i]`).
  - `i = 4957` (normalisation):
    `−Σ_k <S0_k, Y_k>_F − Σ_j b_ineq[j] λ_j − Σ_r b_eq[r] y_r = −D = rhs > 0`
    (constraint coefficients `−S0_k`, `−b_ineq[j]`; free coeff `−b_eq[r]=0`).
  - In the diagnostic template `rhs = [0]*4957 + ["1"]`; with a valid
    certificate the builder sets `rhs_last = −D > 0`.
- Certificate for Pod-6 v1.1.0 (approved by qd-pod6 message): `claim_type:
  feasibility_certificate`, `certificate.kind: feasibility_primal`,
  `certificate.blocks = { "Y_<label>": symmetric rational PSD matrix,
  "lambda_jjj": [[λ_j]] }`, `certificate.free_values = [y_0..y_748]`,
  `reconstruction = {"map": [[], …, []], "reduced_y": []}` (R=0 accepted by
  v1.1.0) plus the three canonical hashes.
- Why this is an exclusion proof: any feasible point of this system is exactly
  a Farkas witness for the primal VQ model: Y_k ⪰ 0, λ ≥ 0, stationarity
  `A_eq^T y + A_ineq^T λ − Σ_k <Y_k,S_ik>_F = 0`, and
  `D = y^T b_eq + λ^T b_ineq + Σ_k <Y_k,S0_k>_F = −rhs_last < 0`. Then for any
  primal-feasible x: `0 = x^T(stationarity) = y^T A_eq x + λ^T A_ineq x −
  Σ_k <Y_k, S_k(x) − S0_k>_F ≤ λ^T b_ineq + Σ_k <Y_k,S0_k>_F = D < 0`,
  contradiction ⇒ the VQ SDP is infeasible ⇒ no m=11 CLMW protocol satisfies
  the VQ localizer (K_V = [[L_{H²},L_{HV_Q}],[L_{V_QH},L_{V_Q²}]] ⪰ 0 is valid
  for every protocol, V_Q = Σ_i Σ_{u∈Q0} A_i^u) ⇒ α*(C7⊠2) ≤ 10.
- Note: qd-pod6 confirmed the dual-feasibility `feasibility_certificate` is
  acceptable Pod-1 exclusion evidence with this binding doc; the pod lead's
  wrap-up note said Pod-6 exclusion needs native `infeasibility_farkas`.
  Both positions are recorded; a native `infeasibility_farkas` encoding exists
  in `build_vq_manifest.py --encoding native` (validated on a synthetic toy)
  but its dense free-variable coefficients would be ≈168M rationals at full
  VQ scale, hence it was not emitted for the full model.

## 4. Certificate input format for `build_vq_manifest.py --certificate`

```json
{
  "schema": "vq-dual-certificate/1",
  "claim_id": "pod1-vq-m11-rational-farkas",
  "y_eq": ["p/q", "... 749 entries ..."],
  "lambda": ["p/q", "... 44 entries, all >= 0 ..."],
  "Y_blocks": [
    {"name": "old:A1_triv", "matrix": [[...]] or {"sparse": [[i,j,"p/q"], ...]}},
    "... 32 entries in VQ_LABELS order, each symmetric rational PSD ..."
  ],
  "claimed_D": "-p/q"
}
```
(`Y_sparse`: `[[blk,row,col,"p/q"], ...]` upper-triangle triples is also
accepted.) The builder independently checks exact dimensions, λ ≥ 0, exact
PSD of every Y_k by rational symmetric Gaussian elimination, exact
stationarity residual = 0 over Q, and D < 0; it emits
`claim_type: feasibility_certificate` only when all pass, then runs
`checks/verify_rational_farkas.py --manifest` and stores the raw report.

## 5. Honest status

- No rational dual certificate exists for the corrected VQ model at wrap-up;
  `rational_farkas_manifest.json` in this package is `claim_type: diagnostic`
  (empty blocks, placeholders), NOT a certificate. SCS diagnostics on the
  corrected-sign model indicate p ≈ 0.0204 (near 1/49) at iteration 250 (not
  converged): the model looks FEASIBLE, not infeasible.
- The exact rational system above is a fully concrete, hash-pinned target: any
  future rational dual (y, λ, Y) can be dropped into the certificate input and
  checked in seconds by the builder + Pod-6 verifier.
