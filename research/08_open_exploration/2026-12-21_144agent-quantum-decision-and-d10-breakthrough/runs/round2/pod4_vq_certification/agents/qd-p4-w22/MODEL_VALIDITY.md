# MODEL_VALIDITY — V_Q-strengthened degree-4 clique-localizer SDP for alpha*(C7⊠2) ≤ 10

**Agent:** `qd-p4-w22` (Pod 4 V_Q certification, Round 2 task-44) · **Generated:** 2026-12-21 · **Scope:** consolidated model-validity report

**Status: COMPLETE validity report. No certificate; `alpha*(C7⊠2) in {10,11}` remains OPEN.**

## 0. Executive verdict

1. **The intended mathematical model is valid.** The new constraint is the Gram localizer
   `K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] ⪰ 0`, with `V_Q = Σ_i B_i(Q0)`, `B_i(Q0)=Σ_{u∈Q0} A_i^u`,
   `L_{XY}[w,w']=τ(w† X Y w')`, `W=span{1}∪{A_{j,x}}`. For real c,d, `[c,d] K_V [c,d]^T = L_{(cH+dV_Q)^2}`, a Gram
   matrix of `{(cH+dV_Q)w}`, hence PSD for every genuine protocol. This does **not** require `V_Q ⪯ H`,
   which is **false** (explicit m=2, d=2 protocol counterexample).
2. **The initial Pod-1 Round-2 export (2026-12-21T16:11:21Z) was INVALID.** Its 10 new VQ blocks
   (svec rows 19496:33048, 13,552 rows) stored `+R` instead of the stated conic convention `A = −R`.
   With `b_VQ=0` and slack `s=b−Ax`, it enforced `s = −R x = −svec(K_V(x)) ⪰ 0`, i.e. `K_V(x) ⪯ 0` — the
   opposite cone. Superseded hashes: rowmajor `d31132f7…`, colmajor `e856cdd3…`, red4208 rowmajor `df0cd59a…`,
   red4208 colmajor `ff7e1246…`. Any solve started on those files must be discarded.
3. **The sign error is RESOLVED by Pod-1's re-export at 2026-12-21T16:23:35Z.** Current manifest
   `VQ_MODEL_SHA256.json` sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` (3865 bytes) records `sign_convention =
   "PSD rows A=-R ... VQ rows corrected to -R (initial export had +R; erratum)"`. Current key hashes:
   full rowmajor `51caee1a…` (11,227,253 B), full colmajor `cd68fa43…` (11,058,030 B),
   red rowmajor `3d1a3a2d…`, red colmajor `5fcc30dc…`. Current VQ rows equal `−Rstack` exactly (diff nnz 0);
   old rows equal prior w06 export (diff nnz 0). This report's 12 independent checks (H1–H10) all PASS on
   the corrected re-export. The interface (sha256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`) contains the erratum and its 21-row
   hash table now matches the manifest/current files.
4. **Round-1 `scs_vq_probe.py` result is WITHDRAWN.** It stacked `+R` VQ rows with `b=0` and therefore solved
   the invalid `K_V ⪯ 0` model. Its `p ≈ 1.697e-4` is **not** evidence for the valid strengthened model.
   The corrected-sign SCS diagnostic (w12: 401 iters, 215.8 s, status inaccurate/time-limit; `p≈0.020410`,
   min PSD slack eig `−9.67e-5`, inequality violation `0.0204`) is neither a feasible point nor a
   certificate; it does **not** support near-infeasibility. No CLARABEL/high-precision solution or exact
   rational Farkas certificate exists in the snapshot.

## 1. Exact definitions (protocol, operators, localizers)

- **Graph/protocol.** `G = C7 ⊠ C7` on `Z7²`, 49 vertices; `u~=v` iff cyclic `L∞` distance ≤ 1. `m=11` messages.
  `H ⪰ 0`, `Tr H = 1`; `A_i^u ⪰ 0`; `Σ_u A_i^u = H` for every `i`; `A_i^u A_j^v = 0` for `i≠j`, `u~=v`.
  `τ(X)=Tr(X)/d`, `τ(1)=1`, `τ(H)=1/d`, and for a genuine protocol `p = τ(A_i^u) = 1/(49d) > 0`.
- **Word space.** `W = span{1} ∪ {A_{j,x}}`, `dim W = 1 + 49m = 540` at `m=11`.
- **Localizing / Gram matrix.** `L_{XY}[w,w'] = τ(w† X Y w')`. For `X=Y=P⪰0`, `L_P` is the Gram matrix
  of `{P^{1/2} w}` in the Hilbert–Schmidt inner product `⟨U,V⟩=τ(U†V)`, hence `L_P ⪰ 0`.
- **Clique operators.** `Q0={(0,0),(0,1),(1,0),(1,1)}`; `B_i(Q0) = Σ_{u∈Q0} A_i^u` (clique operator);
  `V_Q = Σ_{i=0}^{m-1} B_i(Q0)`; `R_Q = H − V_Q`.
- **Prior K_i master block.** `K_i(Q0) = [[L_{H²}, L_{H B_i}],[L_{B_i H}, L_{B_i²}]] ⪰ 0`.
- **New V_Q Gram localizer.**
  `K_V = [[L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]] ⪰ 0`; equivalently `L_{(cH+dV_Q)²} ⪰ 0` ∀ real c,d.
- **Why K_V is not implied by the K_i.** Summing the ten K_i blocks gives
  `[[m L_{H²}, L_{H V_Q}],[L_{V_Q H}, Σ_i L_{B_i²}]] ⪰ 0` with `V_Q² = Σ_i B_i²` (because `B_i B_j = 0` for
  `i≠j`; all vertices of Q0 are mutually confusable). Its Schur complement yields only
  `L_{V_Q²} ⪰ (1/m) L_{H V_Q}^* L_{H²}^{-1} L_{H V_Q}`, whereas `K_V ⪰ 0` gives the **m-times stronger**
  `L_{V_Q²} ⪰ L_{H V_Q}^* L_{H²}^{-1} L_{H V_Q}`. Hence K_V is a strictly stronger valid constraint.
- **Compressions.** `L_{V_Q²}` is the bottom-right principal block of K_V;
  `L_{(H−V_Q)²} = [I,−I] K_V [I;−I]^T`; both add nothing once K_V is imposed.
- **NOT valid / not imposed.** `V_Q ⪯ H`, `R_Q ⪰ 0`, `L_{R_Q} ⪰ 0`: false for non-uniform H. Explicit
  m=2,d=2 protocol: `H=[[1,1/2],[1/2,1]]/2` (Tr H=1), scaled `A_1(Q0)`, `A_2(Q0)` with `V_Q=diag(3/8,3/8)`,
  then `R_Q` has eigenvalue `−1/8`, and `L_{R_Q}` has min eig `−0.04565`; nevertheless `K_V` is PSD and
  `V_Q²=Σ_i B_i²`. Only `Tr V_Q ≤ Tr H` survives. w20 found no `R_Q` first-order block label in the export.
- **Exclusion semantics.** Raw affine feasibility is vacuous (`x=0` feasible). m=11 is excluded iff the
  homogeneous cone satisfies `C ∩ {p=1} = ∅`, equivalently an exact dual with `D ≤ 0`; since `x=0` is
  feasible, necessarily `D = 0`. `max p` or positive dual bounds like `8.49e-5` are not exclusions.

## 2. Operator-inequality checks

**Proof (valid for every genuine protocol).** H and V_Q are Hermitian; for real c,d, `P=cH+dV_Q` is
Hermitian, so `P² ⪰ 0`; `L_{P²}[w,w'] = τ(w† P² w')` is the Gram matrix of `{P w}` under `⟨U,V⟩=τ(U†V)`,
hence PSD. `[c,d] K_V [c,d]^T = L_{(cH+dV_Q)²}`, so K_V ⪰ 0. This uses only Hermiticity; it is valid
even though `V_Q ⪯ H` is false.

**Independent numeric operator checks** (w12 `operator_validity.json`, w20 `model_validity_checks.json`):

| Test | K_V min eig | K_V max eig | V_Q ≤ H? | Notes |
|---|---:|---:|---|---|
| m=2,d=2 non-uniform protocol | −1.77e-16 | 1.3242466 | **false** (R_Q min eig −0.125) | K_0 PSD; L_{R_Q} min eig −0.04565; L_{R_Q²} PSD (compression of K_V) |
| classical m=10,d=1 independent set | −1.16e-14 | 22.0 | n/a (d=1) | K_V=K_0 PSD, trace 22 |
| m=1 uniform POVM d=2 | −1.22e-16 | 2.0544161 | n/a | K_V=K_0 PSD |

**Exported-block eigenvalue checks** (this report, corrected export):

- At the pre-VQ weak SCS candidate `x_weak = T_reduction @ scs_probe_x`: VQ block min eigs reproduce
  `vq_build3.log` to `1.39e-16`; union min eig `-0.0426222975257398` =
  `vq_blocks_at_scs.union_min_eig` (A1_triv `-0.042622297525739636`). K_0 min eig `-1.6186e-17`.
- At Round-1 SCS candidate x1: all 32 block min eigs reproduce `scs_vq_probe.json` exactly (max diff 0.0);
  min PSD eig `-1.2767528854e-05` (old:M2_triv), augmented-eq max `4.965e-08`,
  inequality violation `1.624e-08`, `p=0.00016973879645575465`.
- Top-left `H²` b×b block of every VQ block equals the matching `clique_K` block's top-left block at
  x1 (max diff `6.32e-19`) and x_weak
  (`6.38e-09`); reconstructed complex blocks are Hermitian (0.0).

## 3. svec convention and signs (critical)

- **Scaling:** upper-triangle, diagonal unscaled, off-diagonal ×√2, so `svec(M)^T svec(N)=Tr(MN)`.
- **Complex realification:** `Z=A+iB` (Hermitian nc×nc) → real symmetric 2nc×2nc `[[A,−B],[B,A]]`;
  `nreal=2nc`. Example: `b=21 → nc=42 → nreal=84 → 84·85/2 = 3570` svec rows.
- **Row-major:** `i` outer, `j≥i` — SCS 3.4 PSD cone expects this order.
- **Column-major:** `j` outer, `i≤j` — CLARABEL `PSDTriangleConeT` expects this order;
  `colmajor[k] = rowmajor[perm[k]]`, `perm` in `VQ_svec_col_row_perm.npy` (blockwise).
- **Conic form:** `A x + s = b`, `s∈K`. PSD rows store **`A = −R`** where `R x = svec(B(x))`;
  `b_psd` is the constant part. Nonneg rows `A_ineq x + s = b_ineq`. `q = −e_p` (index 0).
- **Verified by:** w01 svec convention probe (CLARABEL accepts column-major; SCS row-major);
  w17 exact `Q(√2)` audit over 6 fixtures (all roundtrips exact; wrong order silently changes the matrix
  for `d≥3`); this report H3 exact sparse permutation identity and H10 sign identity.

### 3.1 The sign erratum (resolved)

| | Initial export 16:11:21Z (INVALID) | Corrected re-export 16:23:35Z (current) |
|---|---|---|
| VQ rows 19496:33048 | `A = +R` | `A = −R` (equals `−Rstack`, diff nnz 0) |
| Old rows 0:19496 | `A = −R` | unchanged (equals prior w06 Araw, diff nnz 0) |
| Conic slack for VQ | `s = −R x = −svec(K_V(x))` → enforces `K_V ⪯ 0` | `s = +R x = +svec(K_V(x))` → enforces `K_V ⪰ 0` |
| Rowmajor sha256 | `d31132f7…` (superseded) | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| Colmajor sha256 | `e856cdd3…` (superseded) | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| Manifest sha256 | old / invalid | `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` |

At the old SCS candidate, `K_V` eigenvalues range `[−0.042622, +2.673743]`; the pre-fix exported slack had
min eig `−2.673743` (i.e. its PSD condition failed by `+2.673743`). The fix negates the 13,552 VQ rows in
all four full/reduced row-/column-major PSD exports (column-major perm applied after negation).
The Round-1 `scs_vq_probe.py` also stacked `+R`, so its `p≈1.697e-4` is withdrawn.

## 4. Dimension, block and hash tables

### 4.1 Variables and constraints (full 4,957-variable model)

| Object | Shape / value | nnz / detail |
|---|---:|---|
| variables | 4,957 | old degree-3 392 (`p`, 10 `a_d`, 10 `b_d`, 371 real T3) + X 20 + E 1,463 + T 3,082 |
| `Aeq793_all` | 793 × 4,957 | 16,548 nnz; 53 old + 552 zero-var + 188 sum-rule rows |
| `Aeq749` | 749 × 4,957 | 12,864 nnz; exact rank 749; spans all 793 |
| `Aineq44` | 44 × 4,957 | 251 nnz; rank 21; 19 essential / 25 implied; row 1 is `49p≤1` |
| `b_psd` | len 33,048 | nonzero only row 3444 = 1.0 (`old:M2_triv` top-left τ(1)) |
| `b_ineq` | len 44 | nonzero only row 1 = 1.0 |
| `q` | len 4,957 | nonzero only index 0 = −1.0 (`q=−e_p`) |
| `T` | 4,957 × 4,208 | 18,745 nnz; `x=Tz`; exact integer N denominator 8; `E793@N=0` |
| `Apsd` full row-major | 33,048 × 4,957 | 3,463,538 nnz (old 268,671 + VQ 3,194,867) |
| `Apsd` full column-major | 33,048 × 4,957 | 3,463,538 nnz; equals rowmajor[perm] exactly |
| reduced `Apsd` row/col-major | 33,048 × 4,208 | 6,811,320 nnz each; equals full@T exactly |
| `Aineq` reduced | 44 × 4,208 | 202 nnz |
| full canonical (749 eq + 44 ineq + 33,048 PSD) | 33,841 × 4,957 | 3,476,653 nnz |
| full with all 793 eq | 33,885 × 4,957 | 3,480,337 nnz |
| reduced exported (PSD32 + ineq44) | 33,092 × 4,208 | 6,811,522 nnz |

### 4.2 PSD blocks (32 = 22 prior + 10 VQ)

| # | label | dim | svec rows | row start | row end |
|---:|---|---:|---:|---:|---:|
| 0 | `old:A1_triv` | 42 | 903 | 0 | 902 |
| 1 | `old:A1_std` | 20 | 210 | 903 | 1112 |
| 2 | `old:A2_triv` | 12 | 78 | 1113 | 1190 |
| 3 | `old:A2_std` | 6 | 21 | 1191 | 1211 |
| 4 | `old:B1_triv` | 24 | 300 | 1212 | 1511 |
| 5 | `old:B1_std` | 12 | 78 | 1512 | 1589 |
| 6 | `old:B2_triv` | 24 | 300 | 1590 | 1889 |
| 7 | `old:B2_std` | 12 | 78 | 1890 | 1967 |
| 8 | `old:E_triv` | 48 | 1176 | 1968 | 3143 |
| 9 | `old:E_std` | 24 | 300 | 3144 | 3443 |
| 10 | `old:M2_triv` | 50 | 1275 | 3444 | 4718 |
| 11 | `old:M2_std` | 49 | 1225 | 4719 | 5943 |
| 12 | `clique_K:A1_triv` | 84 | 3570 | 5944 | 9513 |
| 13 | `clique_K:A1_std` | 40 | 820 | 9514 | 10333 |
| 14 | `clique_K:A2_triv` | 24 | 300 | 10334 | 10633 |
| 15 | `clique_K:A2_std` | 12 | 78 | 10634 | 10711 |
| 16 | `clique_K:B1_triv` | 48 | 1176 | 10712 | 11887 |
| 17 | `clique_K:B1_std` | 24 | 300 | 11888 | 12187 |
| 18 | `clique_K:B2_triv` | 48 | 1176 | 12188 | 13363 |
| 19 | `clique_K:B2_std` | 24 | 300 | 13364 | 13663 |
| 20 | `clique_K:E_triv` | 96 | 4656 | 13664 | 18319 |
| 21 | `clique_K:E_std` | 48 | 1176 | 18320 | 19495 |
| 22 | `VQ:A1_triv` | 84 | 3570 | 19496 | 23065 |
| 23 | `VQ:A1_std` | 40 | 820 | 23066 | 23885 |
| 24 | `VQ:A2_triv` | 24 | 300 | 23886 | 24185 |
| 25 | `VQ:A2_std` | 12 | 78 | 24186 | 24263 |
| 26 | `VQ:B1_triv` | 48 | 1176 | 24264 | 25439 |
| 27 | `VQ:B1_std` | 24 | 300 | 25440 | 25739 |
| 28 | `VQ:B2_triv` | 48 | 1176 | 25740 | 26915 |
| 29 | `VQ:B2_std` | 24 | 300 | 26916 | 27215 |
| 30 | `VQ:E_triv` | 96 | 4656 | 27216 | 31871 |
| 31 | `VQ:E_std` | 48 | 1176 | 31872 | 33047 |

Block-order: 12 `old:*` (indices 0–11) + 10 `clique_K:*` (12–21) + 10 `VQ:*` (22–31).
Total PSD svec rows **33,048** = 19,496 + 13,552. Each block row count `= dim(dim+1)/2`.
VQ block complex sizes `b` = [21,10,6,3,12,6,12,6,24,12], realified `nreal=4b` = [84,40,24,12,48,24,48,24,96,48].

### 4.3 Symmetry / orbit counts (w11, w02)

`|Aut(C7²)|=392`, `|S11|=39,916,800`, `|Aut×S11|=15,647,385,600`; `H0=S10×D4(Q0)`, `|H0|=29,030,400`,
`|D4(Q0)|=8`; D4 isotypic multiplicities `(A1,A2,B1,B2,E)=(10,3,6,6,12)`; K/VQ complex sizes
`[42,20,12,6,24,12,24,12,48,24]`; old complex sizes `[21,10,6,3,12,6,12,6,24,12]`; M2 real `[50,49]`;
X 20, E 1,463, T 3,082, D4 ordered-pair orbits 325, translation H0 site-pair orbits 1,625.
Zero rows: 5,134 full / 5,282 reduced; zero columns 0 after reduction.

### 4.4 Hashes (current corrected export; sha256 of exact file bytes)

Manifest `VQ_MODEL_SHA256.json`: sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`, 3865 bytes, exported `2026-12-21T16:23:35Z`.
Interface `VQ_MODEL_INTERFACE.md`: sha256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`, 12201 bytes.

| file | bytes | sha256 |
|---|---:|---|
| `VQ_full_Apsd_rowmajor.npz` | 11227253 | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| `VQ_full_Apsd_colmajor.npz` | 11058030 | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| `VQ_red4208_Apsd_rowmajor.npz` | 17016233 | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` |
| `VQ_red4208_Apsd_colmajor.npz` | 16967298 | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |
| `VQ_full_Aineq44.npz` | 1242 | `0c29dca8d392d0857e760a181505910f2d9de3dfd9fafb0cd6d4af4a17126791` |
| `VQ_red4208_Aineq44.npz` | 1246 | `4d5a0032101245490be0539add1d8efaa90429e95f921cf456cca01383caef2c` |
| `VQ_full_Aeq749.npz` | 23849 | `c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e` |
| `VQ_full_Aeq793_all.npz` | 26406 | `38f4c0afc4a87c81080e7996ac15e3071c8186aceb1698bdb32d61ff7aa10e2e` |
| `VQ_T_4208_float.npz` | 32807 | `a808274ebb0a3fb9c5af622eeb919292a76b65076b11990887ddcf470365e212` |
| `VQ_full_q.npy` | 39784 | `a696f2b15e07d3b4eb2cbe3d557eeafc85f93e037ec621e8be4d9ba6f0d5d6b5` |
| `VQ_full_bpsd.npy` | 264512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` |
| `VQ_full_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` |
| `VQ_red4208_q.npy` | 33792 | `7049a514fa578282ca2162ce2b8053ee001b8bdaa01b7960da34c78231482735` |
| `VQ_red4208_bpsd.npy` | 264512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` |
| `VQ_red4208_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` |
| `VQ_psd_dims.npy` | 384 | `b316ca5abfa8e38b44a1f5f61528557389c300400f6f971220b7a8e5645a7909` |
| `VQ_svec_col_row_perm.npy` | 264512 | `e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd` |
| `VQ_eq749_row_indices.npy` | 6120 | `797dd668ceffd8eec7cf4f4e16ada71e0cb1a4a4d610cf70b032fb833efb0bad` |
| `VQ_psd_labels.json` | 1051 | `03dde296b9b2ba64b785251f280018a22fd648eb5b19fd409609614c161bdcd1` |
| `VQ_blocks_rowmajor.npz` | 11486390 | `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315` |
| `VQ_blocks_meta.json` | 1219 | `af48cbb871ece9285d9479137e18f72ad03088f8a422d86aa1bf360674d06fa1` |

Superseded (invalid pre-fix) hashes: see `hash_tables.old_superseded` in `MODEL_VALIDITY.json`; key ones:
rowmajor `d31132f7…`, colmajor `e856cdd3…`, red rowmajor `df0cd59a…`, red colmajor `ff7e1246…`.

## 5. What is verified vs unverified

**Independently verified in this report (all 12 H-checks pass on the current corrected export):**
- Current re-export hash integrity: 21/21 files in VQ_MODEL_SHA256.json match actual bytes/sha256 (H1); current manifest sha256 ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a, exported 2026-12-21T16:23:35Z, sign_convention field present.
- Dimensions/labels: 32 PSD blocks, dims match manifest, per-block svec rows = d(d+1)/2, total 33,048 = 19,496 old22 + 13,552 VQ10, row offsets contiguous (H2).
- Row-major vs column-major: column-major matrix equals row-major[perm] exactly (nnz diff 0), perm is a bijection of 0..33047 (H3).
- Equalities: E749 = E793[keep] exactly; E793@T = 0 and E749@T = 0 (max abs 0.0 floating); T equals the exact integer parameterization N/8 (max diff 0.0) with E793@N=0 exactly (H4).
- Reduced matrices: Apsd_full@T equals reduced row-major/col-major exports (max abs diff 0.0), Aineq@T equals reduced Aineq (0.0), qred = T^T q (0.0) (H5).
- VQ blocks are identical to the Round-1 source vq_blocks.npz (max abs diff 0.0); metadata identical; b_psd nonzero only at row 3444=1.0, b_ineq only at row 1=1.0, q=-e_p at index 0 (H6).
- Corrected sign convention: current VQ rows 19496:33048 equal -Rstack exactly (diff nnz 0); old rows 0:19496 equal prior w06 Araw PSD rows (diff nnz 0); interface erratum present; all 21 interface hash-table rows match the current manifest/current files (H10).
- Round-1 SCS candidate x1 (scs_vq_x, 4957): p=0.00016973879645575465, q@x=-p, E749 residual max 4.965e-08, ineq violation 1.624e-08, 32-block min eig -1.276753e-05 reproduces scs_vq_probe.json block min eigs exactly (max diff 0.0).
- Pre-VQ weak SCS candidate (T_reduction @ scs_probe_x): VQ block min eigs reproduce round-1 vq_build3.log (max diff 1.388e-16), union min eig -0.0426222975257398 = vq_blocks_at_scs.union_min_eig.
- K_V operator structure check: complex top-left b x b block of each VQ block equals the top-left H^2 block of the matching clique_K block at both x1 and x_weak (max abs diff 6.322e-19 / 6.376e-09); reconstructed complex blocks Hermitian (0.0).
- Mathematical validity of K_V: Gram matrix of {H w, V_Q w} in the tau inner product, hence PSD for every genuine protocol; equiv. L_{(cH+dV_Q)^2}>=0 for all real c,d (proof + w12/w20 exact/symbolic tests incl. m=2 protocol with V_Q not <= H).
- Independent structural audits on same structure (sign-invariant): w04 129/129 checks PASS; w01 manifest 21/21 hashes match; w17 Q(sqrt2) svec row/column-major + realification audit; w11 orbit/facial/redundancy counts; w18 provenance/hashes; w21 reference re-verification 25/25 PASS.

**Unverified / pending:**
- Independent first-principles derivation of all 10 V_Q coefficient matrices: this report verifies the exported matrices against the Round-1 coefficient source (vq_blocks.npz) and reproduces its spectra, but does not itself re-derive the W=span{1,A} Gram coefficients from protocol algebra. w02 orbit census is present; w03/w13 independent coefficient validation is not yet complete/present in the snapshot.
- No exact rational / interval PSD or Farkas certificate for the corrected-sign model. No CLARABEL / high-precision primal-dual solution; no verified dual Y>=0 with D<=0.
- The corrected-sign SCS diagnostic (w12, 401 iters, 215.8 s, status inaccurate, time limit) gives p~0.020410 with min PSD slack eig -9.67e-5 and ineq violation 0.0204: it is neither a feasible point nor a certificate and cannot be read as evidence of infeasibility or feasibility.
- Exact rational/integer-isotypic export promised in interface section 6 (VQ_exact_rational_*) is absent at snapshot; all arrays are float64/float32 images of exact algebraic coefficients.
- w07 alternating-projection 'dual candidate' has bTy=+8.491e-5>0 (not a Farkas exclusion); w07 sign_audit records it as not a certificate for the valid model; corrected-sign stationarity numbers need final reconciliation.
- Threading/mathematical sufficiency: whether K_V is strong enough to exclude m=11 is OPEN; no claim of infeasibility/feasibility is made here.

## 6. Invalidity risks and mitigations
1. SIGN BUG (pre-fix export; RESOLVED by 16:23:35Z re-export): initial export stacked VQ rows as +R instead of -R under the stated A=-R convention. With b_VQ=0 and s=b-Ax, that enforced s=-R x=-svec(K_V(x)) >=0, i.e. K_V<=0 (opposite cone). Old hashes (rowmajor d31132f7, colmajor e856cdd3, red rowmajor df0cd59a, red colmajor ff7e1246) are superseded/invalid; any solve started before the re-export on old files must be discarded. Round-1 scs_vq_probe.py also stacked +R; its p=1.697e-4 is WITHDRAWN and is not evidence for the valid model. Current corrected hashes: rowmajor 51caee1a..., colmajor cd68fa43..., red rowmajor 3d1a3a2d..., red colmajor 5fcc30dc....
2. Do NOT impose V_Q <= H / R_Q >= 0 / L_{R_Q} >= 0: false for non-uniform H (explicit m=2, d=2 protocol in w12/w20/w06 notes: scaled H=[[1,1/2],[1/2,1]]/2 with V_Q=diag(3/4,0)+diag(0,3/4) scaled, R_Q min eig -1/8; L_{R_Q} min eig -0.04565). K_V uses only Hermitian squares; L_{R_Q^2} is valid and a compression of K_V. w20 found no R_Q first-order block label in the export.
3. Notation collision B_i(Q): prior w06 notes defined B_i(Q)=H-A_i(Q) (complement); the Round-1/Round-2 V_Q build uses B_i(Q)=sum_{u in Q} A_i^u. The built V_Q=sum_i sum_{u in Q0} A_i^u equals the prior note's V_Q; do not confuse with the complement. Also H_0=D4 x S_{m-1} and D7 wr S3 order conventions differ between documents (w11: Aut(C7^2) order 392, S11 order 39,916,800, Aut x S11=15,647,385,600, H0=S10 x D4 order 29,030,400).
4. svec convention mix-up: SCS 3.4 consumes row-major upper-triangle sqrt2 svec; CLARABEL PSDTriangleConeT consumes column-major. Complex Hermitian blocks are realified [[Re,-Im],[Im,Re]] (nreal=2*nc, e.g. b=21 -> nc=42 -> nreal=84). Wrong order silently changes the matrix for d>=3 (w17 exact fixtures); use VQ_svec_col_row_perm.npy (colmajor[k]=rowmajor[perm[k]]).
5. Float images: all coefficients float64/float32; row counts are exact but rational Farkas/POD5 certification must not treat float arrays as exact; reconstruct exact rational/integer blocks (T integer N denominators {1,2,4,8}) before an exact certificate.
6. Raw affine feasibility is vacuous: x=0 is always feasible; naive p=1 in raw variables is unsound (N p<=1); the correct exclusion is the homogeneous cone C cap {p=1}=empty or exact dual with D<=0 (D=0 needed). A positive dual bound (e.g. 8.49e-5) is not an exclusion.
7. Re-export / stale table: w01 snapshot at 16:25Z found manifest 21/21 match but 8 interface table rows stale; current interface (sha256 6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef, 12201 bytes) contains the erratum and its 21-row table now matches the current manifest/files (H10). Always re-hash before use.
8. Some worker outputs were produced on the pre-fix export (hashes d311.../e856.../df0c.../ff7e...), e.g. w11 counts/facial, w14 exposed-block audit, w16 candidate spectra, w04 historical audit hashes. Their structural counts are sign-invariant, but their hash tables and VQ spectra/sign diagnostics refer to superseded files; cite corrected-export checks (this report H1-H10) for current state.
9. Expectation risk: the corrected-sign SCS diagnostic (w12) no longer shows p collapsing to ~1e-4; it sits near 1/49 (0.02041) in an inaccurate, time-limited run. Do not cite w12 as evidence that K_V makes the model infeasible; it is only a diagnostic. No feasibility claim either (residuals large).
10. Operator-validity checks confirm K_V is a valid constraint, not that all 10 exported VQ blocks are correctly indexed/projected; this rests on coefficient consistency with the validated-clique-localizer source plus pending w03/w13 first-principles rebuild. A misindexed block could over-constrain and create a spurious exclusion.

## 7. Worker evidence consolidated (key items)

| worker | artifact (under campaign root) | finding |
|---|---|---|
| qd-pod1 | `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` | published interface + ERRATUM (corrected hashes, withdrawn Round-1 p=1.70e-4). |
| qd-pod1 | `runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json` | current manifest: exported 2026-12-21T16:23:35Z; sign_convention states VQ rows corrected to -R. |
| qd-pod4/qd-p4-w01 | `runs/round2/pod4_vq_certification/agents/qd-p4-w01/INTERFACE_AUDIT.md` | interface/hash audit: 21/21 manifest files match; at 16:25Z 8 interface table rows stale; svec convention probe (SCS row-major, CLARABEL col-major). |
| qd-p4-w02 | `runs/round2/pod4_vq_certification/agents/qd-p4-w02/run_stdout.txt` | independent orbit/layout reconstruction log (D4 isotypic multiplicities {A1:10,A2:3,B1:6,B2:6,E:12}, blocks [21,10,6,3,12,6,12,6,24,12]). |
| qd-p4-w04 | `runs/round2/pod4_vq_certification/agents/qd-p4-w04/outputs/audit_report.json` | full strengthened SDP assembly audit: 129/129 PASS on structural dimensions, indices, svec ordering, ranks, reduced parameterization (pre-fix hash table; structure sign-invariant). |
| qd-p4-w08 | `runs/round2/pod4_vq_certification/agents/qd-p4-w08/outputs/vq_model_meta.json` | independent rebuild; caught sign: 'R_k gives svec(K_V(x)) positive; valid strengthening is R_k x >=0 i.e. A_vq=-R_k'; R_sign_correct_r nnz 2,771,531. |
| qd-p4-w08 | `runs/round2/pod4_vq_certification/agents/qd-p4-w08/outputs/clarabel_probe_correct_30s.log` | correct-sign CLARABEL probe log (30s limit; no completed iteration/result in snapshot). |
| qd-p4-w11 | `runs/round2/pod4_vq_certification/agents/qd-p4-w11/outputs/part1_counts.json` | group/orbit counts, rank/redundancy (Aeq793 rank 749, Aineq44 rank 21, 19 essential/25 implied), zero rows; sign_diagnostic on old export (+R). |
| qd-p4-w12 | `runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/audit_export_sign.json` | decisive sign audit: old VQ export = +R exactly (fro diff 0.0 vs +R; 49149.6 vs -R); at old SCS candidate K_V eig [-0.042622, 2.673743], exported-slack min eig -2.673743. Corrected-sign SCS diagnostic p~0.020410 (inaccurate). |
| qd-p4-w12 | `runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/operator_validity.json` | operator validity: m=2 d=2 protocol with V_Q not <= H (R_Q eig -0.125), K_V PSD (-1.8e-16..), L_{R_Q} non-PSD (-0.04565), L_{R_Q^2} PSD; classical m=10 d=1 and m=1 uniform controls. |
| qd-p4-w14 | `runs/round2/pod4_vq_certification/agents/qd-p4-w14/outputs/audit_exposed_blocks.json` | exposed-block rational/POD5 audit (pre-fix hashes). |
| qd-p4-w17 | `runs/round2/pod4_vq_certification/agents/qd-p4-w17/outputs/svec_audit_ledger.json` | exact Q(sqrt2) svec row/column-major + realification audit; 6 fixtures, all exact; wrong order changes matrix for d>=3. |
| qd-p4-w18 | `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/ADDENDUM_VQ_SIGN_ERROR.md` | provenance/hash audit unchanged (hashes authentic) + addendum recording sign error and need for re-export. |
| qd-p4-w20 | `runs/round2/pod4_vq_certification/agents/qd-p4-w20/outputs/model_validity_checks.json` | model-validity cross-review from Pod2 perspective: exact m=2 counterexample (V_Q<=H false, K_V PSD), general identities, corrected export structure (A=-R), no R_Q block labels found. |
| qd-p4-w21 | `runs/round2/pod4_vq_certification/agents/qd-p4-w21/AUDIT.json` | independent round-2 audit: reference VQ verification 25/25 PASS; stage snapshot. |
| qd-pod4 | `runs/round2/pod4_vq_certification/agents/qd-pod4/lead_model_linalg_audit.json` | lead linear-algebra/dimension/hash audit of model. |
| qd-p4-w07 | `runs/round2/pod4_vq_certification/agents/qd-p4-w07/outputs/sign_audit.json` | dual candidate y bTy=+8.491e-5 (not exclusion); sign audit across published/corrected conventions. |
| qd-p4-w16 | `runs/round2/pod4_vq_certification/agents/qd-p4-w16/outputs/direct_clarabel_corrected.json` | independent CLARABEL attempt on corrected model: NumericalError after 1 iteration, x=0 candidate (no result). |

## 8. Reproduction

```bash
cd <repo root>/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w22
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/model_validity_checks.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_model_validity_report.py
```

`model_validity_checks.py` performs read-only hash/shape/sign/consistency and eigenvalue checks; it writes
only `captured/model_validity_checks.json`. `build_model_validity_report.py` writes `MODEL_VALIDITY.json/md`,
`submission.json`, `README.md`.

## 9. Limitations
- This report validates the mathematical model and the exported arrays; it does NOT decide alpha*(C7^2) in {10,11} and produces no certificate.
- Independent coefficient derivation from first principles (w03/w13) was not complete in snapshot; validation of V_Q coefficients rests on consistency with the Round-1 source + operator proof + finite tests.
- Numerical values from workers are quoted as recorded; no long solver was rerun here (my checks are linear algebra/hash/consistency checks only).
- Corrected-sign SCS/CLARABEL diagnostic runs were inaccurate/time-limited or NumericalError; their p values are not feasible points and prove nothing.
- Some worker artifacts (w04, w11, w14, w16 candidate) were produced on the pre-fix export; structural results are sign-invariant but hash lists/sign diagnostics refer to superseded hashes.
- The interface was updated after w01's 16:25Z snapshot; current interface digest is reported here and was rehashed at report time.

