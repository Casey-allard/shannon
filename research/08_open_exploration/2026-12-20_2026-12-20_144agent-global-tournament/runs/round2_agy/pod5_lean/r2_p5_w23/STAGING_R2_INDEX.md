# `r2_p5_w23` — Round-2 Lean 4.32.2 Staging Index & `ShannonC7/` Zero-Diff Audit

**Generated (UTC):** `2026-12-21T05:33:55Z`  
**Toolchain:** `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)` (`/opt/homebrew/bin/lean`, pure `Init` only, no `-o` / no `.olean`)  
**Staging Directory:** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging`  
**Status:** Audit & index complete — not an upper-bound candidate (`is_candidate: false`).

## 1. Executive Summary

- **R2 staging `.lean` files present:** `21` (non-`.lean` entries in `staging/`: `0`)
- **Compile pass rate:** **`19 / 21`** (exit code `0`, total warnings `34`, total errors `126`, total compile time `583.7108s`)
- **Total size / lines:** `1,589,950` bytes, `33,778` lines
- **Declarations:** `2,355` theorems/lemmas (`2,212` public), `1,090` defs/abbrevs, `100` structures/classes/inductives, `126` instances
- **External imports:** `0` (standalone `Init`-only across every module)
- **Forbidden tokens in comment/string-stripped code:** `0` (`sorry`, `admit`, `axiom`, `unsafe`, `partial`, `native_decide`, `ofReduceBool`, `ofTrustCompiler`, `trustCompiler`, `sorryAx`, `implemented_by`, `extern`, `opaque`)
- **`#print axioms` checks:** `406` reported declarations (`428` in-file `#print axioms` commands); non-standard axiom hits: **`9`**; union of axioms used: `['Classical.choice', 'Quot.sound', 'propext', 'sorryAx']`
- **Top-level namespace collisions:** `0`
- **Round-1 filename collisions in `staging/`:** `0`
- **Code-level references to `ShannonC7` in R2 staging:** `0` (imports: `0`)
- **Root `ShannonC7/` zero-diff audit:** **`59 / 59`** core `.lean` files SHA-256 byte-for-byte identical to the read-only Round-1 mirror (`0` mismatches, `0` missing, `0` unexpected non-test additions); **`0 / 74`** files modified since `2026-12-20T00:00:00Z` (max mtime `2026-12-14T21:16:50Z`).
- **Pod 5 Round-2 sibling slots populated at snapshot:** `21 / 22` (`r2_p5_w01..r2_p5_w23`); absent at snapshot: `r2_p5_w17, r2_p5_w18`.

## 2. R2 Staging Module Matrix

| # | File | Owner | Lines | Bytes | Exit | Time (s) | Thm/Lem (Pub) | Defs | Types | `#print axioms` | Axioms | Top Namespace | Imports | Suspect |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|
| 1 | `AlphaC13Sq39.lean` | `r2_p5_w04` | 1,307 | 56,771 | 0 | 43.54 | 64 (64) | 41 | 3 | 14 | `Classical.choice, Quot.sound, propext` | `AlphaC13Sq39` | 0 | 0 |
| 2 | `AlphaC9Sq18.lean` | `r2_p5_w03` | 839 | 38,412 | 0 | 18.64 | 79 (75) | 33 | 2 | 27 | `Classical.choice, Quot.sound, propext` | `AlphaC9Sq18` | 0 | 0 |
| 3 | `BaseV8.lean` | `r2_p5_w01` | 1,262 | 50,117 | 0 | 14.84 | 81 (75) | 98 | 4 | 0 | `none` | `BaseV8` | 0 | 0 |
| 4 | `Bucket29Gamma2.lean` | `r2_p5_w13` | 2,756 | 138,751 | 0 | 22.20 | 158 (141) | 42 | 14 | 0 | `none` | `Bucket29Gamma2` | 0 | 0 |
| 5 | `Bucket30DiagSlice.lean` | `r2_p5_w14` | 2,370 | 112,569 | 0 | 12.62 | 132 (132) | 51 | 15 | 17 | `Classical.choice, Quot.sound, propext` | `Bucket30DiagSlice` | 0 | 0 |
| 6 | `Bucket31S4Gauge.lean` | `r2_p5_w15` | 2,784 | 154,102 | 0 | 94.38 | 156 (125) | 76 | 12 | 12 | `Classical.choice, Quot.sound, propext` | `Bucket31S4Gauge` | 0 | 0 |
| 7 | `Bucket33Pinching.lean` | `r2_p5_w16` | 1,983 | 78,267 | 0 | 13.90 | 173 (173) | 57 | 5 | 36 | `Classical.choice, Quot.sound, propext` | `Bucket33Pinching` | 0 | 0 |
| 8 | `Bucket34NeutralFlips.lean` | `unassigned` | 3,254 | 159,698 | 1 | 86.96 | 148 (148) | 90 | 1 | 0 | `none` | `Bucket34NeutralFlips` | 0 | 0 |
| 9 | `Bucket35ConstR.lean` | `unassigned` | 2,438 | 130,625 | 1 | 45.50 | 171 (159) | 42 | 3 | 43 | `Classical.choice, Quot.sound, propext, sorryAx` | `Bucket35ConstR` | 0 | 0 |
| 10 | `Bucket36PolarRecip.lean` | `r2_p5_w19` | 1,026 | 44,188 | 0 | 5.06 | 67 (67) | 36 | 5 | 35 | `Classical.choice, Quot.sound, propext` | `Bucket36PolarRecip` | 0 | 0 |
| 11 | `Cbar9CoHom.lean` | `r2_p5_w10` | 1,631 | 74,258 | 0 | 13.25 | 109 (89) | 43 | 2 | 42 | `Classical.choice, Quot.sound, propext` | `Cbar9CoHom` | 0 | 0 |
| 12 | `HaemersCbar7Exact.lean` | `r2_p5_w07` | 1,848 | 85,278 | 0 | 16.57 | 130 (130) | 55 | 6 | 15 | `Classical.choice, Quot.sound, propext` | `HaemersCbar7Exact` | 0 | 0 |
| 13 | `P6EquivKbar3.lean` | `r2_p5_w02` | 914 | 41,787 | 0 | 34.68 | 58 (51) | 33 | 3 | 15 | `Classical.choice, Quot.sound, propext` | `P6EquivKbar3` | 0 | 0 |
| 14 | `Paley17SRG.lean` | `r2_p5_w09` | 725 | 29,133 | 0 | 5.98 | 58 (58) | 19 | 0 | 18 | `Classical.choice, Quot.sound, propext` | `Paley17SRG` | 0 | 0 |
| 15 | `PetbarPinch.lean` | `r2_p5_w06` | 1,542 | 77,863 | 0 | 48.62 | 157 (154) | 73 | 3 | 0 | `none` | `PetbarPinch` | 0 | 0 |
| 16 | `RefuteP2W22.lean` | `r2_p5_w12` | 1,321 | 61,944 | 0 | 32.13 | 106 (91) | 61 | 3 | 25 | `Quot.sound, propext` | `RefuteP2W22` | 0 | 0 |
| 17 | `RefutePod1c.lean` | `r2_p5_w08` | 1,230 | 58,244 | 0 | 14.40 | 105 (94) | 52 | 3 | 19 | `Classical.choice, Quot.sound, propext` | `RefutePod1c` | 0 | 0 |
| 18 | `SmallPosetCoHom.lean` | `r2_p5_w11` | 1,002 | 42,755 | 0 | 7.07 | 44 (35) | 57 | 5 | 29 | `Classical.choice, Quot.sound, propext` | `SmallPosetCoHom` | 0 | 0 |
| 19 | `Species1V8Verifier.lean` | `r2_p5_w21` | 1,014 | 42,012 | 0 | 4.55 | 104 (104) | 56 | 4 | 14 | `Classical.choice, Quot.sound, propext` | `Species1V8Verifier` | 0 | 0 |
| 20 | `Species2V8Verifier.lean` | `r2_p5_w20` | 1,209 | 54,574 | 0 | 18.73 | 125 (125) | 51 | 4 | 24 | `Classical.choice, Quot.sound, propext` | `Species2V8Verifier` | 0 | 0 |
| 21 | `VarthetaIrrational.lean` | `r2_p5_w05` | 1,323 | 58,602 | 0 | 30.07 | 130 (122) | 24 | 3 | 21 | `Classical.choice, Quot.sound, propext` | `VarthetaIrrational` | 0 | 0 |

## 3. Module Summaries, SHA-256 & Cross-References

### `AlphaC13Sq39.lean`
- **SHA-256:** `98ef68354002454e3a6516bee612b020b21a2c4b1ed958c62016223e16af4bc3`
- **Modified (UTC):** `2026-12-21T04:53:20Z` | **Lines / Bytes:** `1,307` / `56,771`
- **Owner:** `r2_p5_w04` | **Status:** `proved (Lean)` | **Buckets:** `[3, 10, 36]`
- **Claim:** Standalone pure Lean 4.32.2 (Init-only, zero sorry, zero native_decide, standard axioms only, exit code 0) kernel-verifying the explicit 39-vertex maximal zero-conflict independent set S = {(r, (2r + 4j) mod 13) : r in Fin 13, j in Fin 3} in C_13^{boxtimes 2}, proving alpha(C_13) = 6 and phi(C_13)^2 >= 39 for every valid submultiplicative functional, certifying theta(C_13) <= 129/20 = 6.45 via an exact integer Cholesky+strictly-diagonally-dominant dual PSD matrix (10000 * M20 = B^T B + R, min DD margin = 4036), proving 13^3 * 129^94 < 39^50 * 20^94 (zero axioms), and thereby killing P2-W15-THETA-REFLECT-T097.
- **Compile:** exit `0` in `43.5428s` (warnings: `0`, errors: `0`)
- **Axioms:** `14` reports (`14` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['AlphaC13Sq39']`, all=`['AlphaC13Sq39', 'Qnn']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 64):** `le_refl`, `le_trans`, `mul_le_mul`, `pow_num`, `pow_den`, `pow_le_pow`, `ofNat_le_mul_self_iff`, `eqv_mul_ofNat_pow`, `t097_pow100_eqv`, `not_le_of_lt`

### `AlphaC9Sq18.lean`
- **SHA-256:** `60e9e7c266e969f15e353e0ed72856771c545b63cfca123e30db949b9696c73d`
- **Modified (UTC):** `2026-12-21T04:52:42Z` | **Lines / Bytes:** `839` / `38,412`
- **Owner:** `r2_p5_w03` | **Status:** `proved (Lean)` | **Buckets:** `[1, 3, 37]`
- **Claim:** Standalone pure Init-only Lean 4.32.2 module (AlphaC9Sq18.lean, zero sorry/admit/native_decide/warnings, only standard axioms propext/Classical.choice/Quot.sound) kernel-verifies via decide an explicit maximal dominating 18-vertex zero-conflict independent set in C_9^{boxtimes 2} (the 2-coset union <(2,1)> U (<(2,1)> + (0,2)) in Z_9^2), proves cleared-denominator phi(C_9)^2 >= 18 under both validity+submultiplicativity and Vrana Axiom 1 uniform radius, brackets sqrt(18) to 9 decimals (4.242640687 < sqrt(18) < 4.242640688), and kills both P2-W15-CHIBARF-RATIO-T016 (reported 4.027612819175876; exact core 9^25 < 2^83) and P2-W15-THETA-RATIO-T004 (reported 4.2408627025426044; exact core 84573^50 < 4 * 18^25 * 19397^50).
- **Compile:** exit `0` in `18.6442s` (warnings: `0`, errors: `0`)
- **Axioms:** `27` reports (`27` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['AlphaC9Sq18']`, all=`['AlphaC9Sq18', 'Q']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 75):** `zero_num`, `zero_den`, `one_num`, `one_den`, `ofNat_num`, `ofNat_den`, `add_num`, `add_den`, `mul_num`, `mul_den`

### `BaseV8.lean`
- **SHA-256:** `6e3cfb542c451ba55d3441e5b533999c52e2d9f590aa02be651b4712a5fa9c01`
- **Modified (UTC):** `2026-12-21T04:50:45Z` | **Lines / Bytes:** `1,262` / `50,117`
- **Owner:** `r2_p5_w01` | **Status:** `proved (Lean)` | **Buckets:** `[3, 16, 25, 27, 37]`
- **Claim:** Standalone pure Lean 4.32.2 staging module runs/round2_agy/pod5_lean/staging/BaseV8.lean (Init only, 1262 lines, 50117 bytes, zero external imports, zero sorry/admit/native_decide/custom axioms) provides reusable SimpleGraph, IsIndepSet/IsClique/IsIndepList/mask checkers, complement, strongProd/strongPow, disjointUnion, GraphHom/GraphIso/CoHom, standard Gate v8 graphs (incl. K1, K2, P3, C4, P6, C5, C7, C9, C11, C13, C7bar, C9bar, C7barUnionK1, Pet, Petbar, Paley17), 13 kernel-checked co-homomorphism witnesses, and ExactRat exact rational helpers; compiles cleanly in 7.4131s (exit code 0, 0 warnings) with 88/88 checked declarations using only {Classical.choice, Quot.sound, propext}.
- **Compile:** exit `0` in `14.8413s` (warnings: `0`, errors: `0`)
- **Axioms:** `0` reports (`0` in-file `#print axioms`), unique: `[]`, standard-only: `True`
- **Namespaces:** top=`['BaseV8']`, all=`['BaseV8', 'SimpleGraph', 'GraphHom', 'GraphIso', 'CoHom', 'ExactRat']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 75):** `adj_symm`, `adj_comm`, `not_adj_self`, `irrefl`, `ne_of_adj`, `ne_of_adj_symm`, `bot_adj`, `top_adj`, `isIndepSet_iff`, `isIndepSet_empty`

### `Bucket29Gamma2.lean`
- **SHA-256:** `d0d7db3c5bde2cb74ed4684219436d27045038ef768d8fd1ef17c0d400e2b9c6`
- **Modified (UTC):** `2026-12-21T05:17:49Z` | **Lines / Bytes:** `2,756` / `138,751`
- **Owner:** `r2_p5_w13` | **Status:** `proved (Lean)` | **Buckets:** `[29, 3]`
- **Claim:** In pure standalone Lean 4.32.2 (Init only, zero sorry/admit/native_decide/custom axioms), unital state compression and Schur-product positivity preserve orthonormal representations, proving algebraically over any linearly ordered commutative ring/field that M_k-amplified Schur, asymmetric (P,Q) Paulsen 2x2 dilations, and gamma_2-gap relaxations collapse identically to scalar Lovasz vartheta(G).
- **Compile:** exit `0` in `22.2049s` (warnings: `0`, errors: `0`)
- **Axioms:** `0` reports (`0` in-file `#print axioms`), unique: `[]`, standard-only: `True`
- **Namespaces:** top=`['Bucket29Gamma2']`, all=`['Bucket29Gamma2', 'Mat', 'SimpleGraph']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 141):** `add_zero'`, `neg_add_cancel'`, `mul_one'`, `add_mul'`, `add_left_cancel'`, `zero_mul'`, `mul_zero'`, `neg_eq_of_add_eq_zero`, `neg_zero'`, `neg_neg'`

### `Bucket30DiagSlice.lean`
- **SHA-256:** `1b77345e38dbe7db3256523d4f01eb1dbe7c055fc5b6af08e0f3edfe5eaf39ae`
- **Modified (UTC):** `2026-12-21T05:13:01Z` | **Lines / Bytes:** `2,370` / `112,569`
- **Owner:** `r2_p5_w14` | **Status:** `proved (Lean)` | **Buckets:** `[2, 8, 16, 30]`
- **Claim:** Pure Init-only Lean 4.32.2 proof that for any graph G and any k-tensor T with T_{i,...,i}=1 and T_{i,j,...,j}=0 on non-edges (and more generally any bipartition p, clique-fitting k-tensor, middle cut F_{12|34} of a 4-tensor, P_3-fitting 3-tensor, or r-block tensor), the slice matrix embeds verbatim as a submatrix of the flattening and is a valid Haemers matrix, locking flattening rank >= H_f^F(G); plus unconditional all-characteristic proofs H_f^F(C_5) >= 5/2 and H_f^F(C_7) >= 7/2 (hence scalar flattening rank >= 4 and m-block rate r/m >= 7/2 on C_7), with a tight F_2 rank-4 P_3 witness.
- **Compile:** exit `0` in `12.6229s` (warnings: `0`, errors: `0`)
- **Axioms:** `17` reports (`17` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['Bucket30DiagSlice']`, all=`['Bucket30DiagSlice', 'RingLike', 'FieldLike']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 132):** `neg_add_self`, `add_left_cancel`, `add_right_cancel`, `zero_mul`, `mul_zero`, `neg_mul`, `mul_neg`, `neg_zero`, `neg_neg`, `neg_add`

### `Bucket31S4Gauge.lean`
- **SHA-256:** `71a642bdda15e6d2180cbdc35e5b5be3a98c017ba80da812cea1752ac6d9ba28`
- **Modified (UTC):** `2026-12-21T05:26:07Z` | **Lines / Bytes:** `2,784` / `154,102`
- **Owner:** `r2_p5_w15` | **Status:** `proved (Lean)` | **Buckets:** `[31, 6, 3, 10]`
- **Claim:** Pure Init-only Lean 4.32.2 proof classifying all 30 subgroups H <= S_4: exactly the 15 subgroups in B_2 union Stab_A force c = 0 in J_4 on every non-complete graph (and collapse D_2 to Lovasz theta), while all 15 remaining subgroups admit a single universal rank-3 exact PSD witness Q8 attaining c_max(Kbar_2) = 1/8 (with 8*c <= 1).
- **Compile:** exit `0` in `94.3759s` (warnings: `13`, errors: `0`)
- **Axioms:** `12` reports (`12` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['Bucket31S4Gauge']`, all=`['Bucket31S4Gauge', 'RatQ', 'Q', 'Perm4']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 125):** `add_zeroR`, `neg_addR`, `mul_oneR`, `right_distribR`, `zero_mulR`, `mul_zeroR`, `neg_mulR`, `mul_negR`, `neg_negR`, `neg_zeroR`

### `Bucket33Pinching.lean`
- **SHA-256:** `4aa8bc431fdc9aa37fad9b03bf3453d75f5e6e0b9945a5b3d087ceb12a593d34`
- **Modified (UTC):** `2026-12-21T05:32:57Z` | **Lines / Bytes:** `1,983` / `78,267`
- **Owner:** `r2_p5_w16` | **Status:** `proved (Lean)` | **Buckets:** `[33]`
- **Claim:** Pure Init-only Lean 4.32.2 proof over Int and Rat matrices that averaging D_sigma A D_sigma over all 2^n diagonal sign matrices sigma in {+-1}^n projects any diagonal-1 matrix A onto I_n, locking every D_sigma-invariant subadditive positively homogeneous functional (and seminorm/norm) at alpha(I_n) <= alpha(A) (and >= n whenever alpha(I_n) >= n).
- **Compile:** exit `0` in `13.9033s` (warnings: `0`, errors: `0`)
- **Axioms:** `36` reports (`36` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['Bucket33Pinching']`, all=`['Bucket33Pinching']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 173):** `rat_add_le_add`, `rat_mul_le_mul_of_nonneg_right`, `rat_mul_nonneg`, `rat_le_of_mul_le_mul_left`, `rat_lt_of_lt_of_le`, `rat_natCast_add`, `rat_natCast_mul`, `rat_natCast_nonneg`, `rat_natCast_pos`, `rat_pow2_pos`

### `Bucket34NeutralFlips.lean`
- **SHA-256:** `fc3abe49487aa57b99653e760fc40899547c5bcc827ab6b471e325cb35272b57`
- **Modified (UTC):** `2026-12-21T05:33:45Z` | **Lines / Bytes:** `3,254` / `159,698`
- **Compile:** exit `1` in `86.9583s` (warnings: `13`, errors: `79`)
- **Axioms:** `0` reports (`22` in-file `#print axioms`), unique: `[]`, standard-only: `True`
- **Namespaces:** top=`['Bucket34NeutralFlips']`, all=`['Bucket34NeutralFlips']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 148):** `countFilter_nil`, `countFilter_cons`, `countFilter_append`, `countFilter_flatMap`, `countFilter_map`, `countFilter_congr`, `countFilter_eq_length_of_all`, `countFilter_add_not`, `countFilter_split`, `countFilter_and_eq_sub`

### `Bucket35ConstR.lean`
- **SHA-256:** `4ce9475ce6c8db6cacac2a97a9953acc16943ee2bbb087abec3d5d40bf3c8264`
- **Modified (UTC):** `2026-12-21T05:33:56Z` | **Lines / Bytes:** `2,438` / `130,625`
- **Compile:** exit `1` in `45.4999s` (warnings: `8`, errors: `47`)
- **Axioms:** `43` reports (`43` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext', 'sorryAx']`, standard-only: `False`
- **Namespaces:** top=`['Bucket35ConstR']`, all=`['Bucket35ConstR', 'ZRho', 'OrdCommRing', 'PrimRoot7']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 159):** `zero_def`, `one_def`, `add_def`, `neg_def`, `sub_def`, `mul_def`, `pow_zero`, `pow_succ`, `add_assoc`, `add_comm`

### `Bucket36PolarRecip.lean`
- **SHA-256:** `7dc23c6998b9678b12a6ba3d5a2d657684caa38d75b66ea478a4dd03293875b5`
- **Modified (UTC):** `2026-12-21T05:31:09Z` | **Lines / Bytes:** `1,026` / `44,188`
- **Owner:** `r2_p5_w19` | **Status:** `proved (Lean)` | **Buckets:** `[36]`
- **Claim:** Pure Init-only Lean 4.32.2 proof of the exact algebraic polar-paired reciprocal law (f(G^k)/f(G)^k)*(f(compl(G^k))/f(Gbar)^k)=1 over any CommField (and cleared-denominator CommRing form), the ordered-field submultiplicativity violation equivalence, the exact graph distinction compl(G⊠H)=Gbar*Hbar vs Gbar⊠Hbar (with edge-inclusion co-homomorphism giving >=1 and concrete C5/C7/C5xC7 witnesses and C7^2 degrees 8/40/24), and exact rational verification of the p2_w19 F5 kappa=0.05 point and kappa=0.0005 bracket.
- **Compile:** exit `0` in `5.0635s` (warnings: `0`, errors: `0`)
- **Axioms:** `35` reports (`35` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['Bucket36PolarRecip']`, all=`['Bucket36PolarRecip']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 67):** `npow_zero`, `npow_succ`, `mul_one'`, `add_zero'`, `add_neg_cancel'`, `mul_zero'`, `zero_mul'`, `right_distrib'`, `mul_neg'`, `npow_one`

### `Cbar9CoHom.lean`
- **SHA-256:** `2f48dfd7777516d9650bbbad84a12e91762782b00e0ee6fb1f9142230a6ef2ab`
- **Modified (UTC):** `2026-12-21T05:13:38Z` | **Lines / Bytes:** `1,631` / `74,258`
- **Owner:** `r2_p5_w10` | **Status:** `proved (Lean)` | **Buckets:** `[37]`
- **Claim:** Pure standalone Lean 4.32.2 (Init-only, zero sorry/admit/native_decide) kernel-verifies explicit Gate v8 co-homomorphisms K_2<=Cbar_9, Cbar_9<=Cbar_7, C_7<=C_9, C_7<=Pet (plus general cycle families, strict non-reversibility, non-injectivity of C_7<=Pet), complement dualities C_9*Cbar_9>=9 and Pet*Petbar>=10, and the abstract ordered-monoid spectral_gate_v8_suite bundle across 42 axiom-audited theorems.
- **Compile:** exit `0` in `13.2488s` (warnings: `0`, errors: `0`)
- **Axioms:** `42` reports (`42` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['Cbar9CoHom']`, all=`['Cbar9CoHom']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 89):** `compl_adj_iff`, `compl_compl`, `nonEdge_iff_compl_adj`, `isCoHom_iff_isGraphHom_compl`, `isCoHom_compl_iff_isGraphHom`, `coHomLE_compl_iff_graphHomLE`, `isCoHom_refl`, `coHomLE_refl`, `isCoHom_comp`, `coHomLE_trans`

### `HaemersCbar7Exact.lean`
- **SHA-256:** `814adb76aeb2ff1e3e09fdaf1b9b4f842ade9b8e415cacd529dc5dedf54ee297`
- **Modified (UTC):** `2026-12-21T04:57:09Z` | **Lines / Bytes:** `1,848` / `85,278`
- **Owner:** `r2_p5_w07` | **Status:** `proved (Lean)` | **Buckets:** `[16, 2]`
- **Claim:** Formalized the exact 10-row rational certificate from p1_sl_w1 (3 A21.2(u,v) rows at (0,2),(0,5),(3,5) + 3 submodularity rows + 4 monotonicity rows => -6*r(V) + 8 <= -6 => r(V) >= 7/3) in standalone pure Init-only Lean 4.32.2 (zero imports, zero errors, zero warnings, zero sorry, zero admit, zero native_decide) proving H_f^F(Cbar_7) = 7/3 across every cancellative ordered additive commutative monoid (fields, skew fields/division rings, rationals QRat, and II_1 von Neumann factor dimensions), together with exact tightness (triangleIncidence, d=3, realized by a 21x21 k=3 block Haemers matrix verified on 128/128 subsets over Q, F_2, F_3, F_5, F_7), complement-duality slack ((7/2)*(7/3)=49/6>7), algebraic separation above vartheta(Cbar_7), and U_{2,7} necessity counterexample.
- **Compile:** exit `0` in `16.5733s` (warnings: `0`, errors: `0`)
- **Axioms:** `15` reports (`15` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['HaemersCbar7Exact']`, all=`['HaemersCbar7Exact', 'Subset', 'OrdAddCommMonoid', 'OrdAddCancelCommMonoid', 'SubmodHaemersAxioms', 'CertRowKind', 'QNN', 'QRat']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 130):** `ext`, `sub_refl`, `sub_univ`, `cardAux_congr`, `cardAux_false`, `cardAux_mono`, `cardAux_add_one_at`, `cardAux_union_add_inter`, `cardAux_eq_zero_of_all_false`, `cardAux_exists_true`

### `P6EquivKbar3.lean`
- **SHA-256:** `8490e9ede82d67b8aa10109aa89a83ef7b8d95ba09e9f7f78de130bd7a271309`
- **Modified (UTC):** `2026-12-21T04:54:32Z` | **Lines / Bytes:** `914` / `41,787`
- **Owner:** `r2_p5_w02` | **Status:** `proved (Lean)` | **Buckets:** `[6, 14, 24, 37]`
- **Claim:** Pure-kernel Lean 4.32.2 (Init-only, zero sorry/admit/native_decide) proves exact bidirectional co-homomorphisms P_6 <=> Kbar_3 (exact counts 6 and 24, P_6 != Kbar_3, all-d P_6^{boxtimes d} === Kbar_{3^d}, P_6 <= C_7, forcing phi(P_6) = 3 for every spectral point) and certifies the exact Gate v7/v8 kills of P2-W22 (exact global min q(P_6)=61/201 via rank-4 centrosymmetric rational SOS + 20904*x1*x4, phi(P_6)=201/61 = 3+18/61 > 3) and p2_w11 (phi_3^{min}(Kbar_3)=3 and phi_3^{min}(P_6) > 3.266140 > 3 via exact rational witness (198,44,125,125,44,198)/734).
- **Compile:** exit `0` in `34.6801s` (warnings: `0`, errors: `0`)
- **Axioms:** `15` reports (`15` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['P6EquivKbar3']`, all=`['P6EquivKbar3', 'Q']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 51):** `coHomLE_refl`, `isCoHom_comp`, `coHomLE_trans`, `coHomEquiv_symm`, `isCoHom_inj_on_indep`, `isCoHom_strongProd`, `coHomLE_strongProd`, `coHomEquiv_strongProd`, `strongProd_Kbar_eq`, `strongPow_Kbar`

### `Paley17SRG.lean`
- **SHA-256:** `540142adbf565d58a46791031aa1460273f096509c7e64e0e00fabc18e6cc578`
- **Modified (UTC):** `2026-12-21T05:05:36Z` | **Lines / Bytes:** `725` / `29,133`
- **Owner:** `r2_p5_w09` | **Status:** `proved (Lean)` | **Buckets:** `[37]`
- **Claim:** Pure Init-only Lean 4.32.2 kernel-verifies Paley(17) as SRG(17,8,3,4): irreflexivity, adjacency symmetry, vertex-transitivity, self-complementarity (u -> 3u mod 17), uniform degree 8 (|E|=68), common neighbors lambda=3 (adj) and mu=4 (non-adj), integer matrix identity A^2 + A - 4I = 4J, exact bounds omega(Paley(17)) = alpha(Paley(17)) = 3 (witnessing R(4,4) > 17), and triangle/indep3 counts 68.
- **Compile:** exit `0` in `5.9820s` (warnings: `0`, errors: `0`)
- **Axioms:** `18` reports (`18` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['Paley17SRG']`, all=`['Paley17SRG']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 58):** `mem_allV`, `forall_of_allV_all`, `countP_congr`, `nodup_map_of_inj`, `perm_of_nodup_subset`, `countP_perm_map`, `mem_qrList_of_isQR`, `isQR_eq_isQRDef`, `isQR_iff_exists_sq`, `isQR_mod`

### `PetbarPinch.lean`
- **SHA-256:** `bf0745f4abed5fd6948e7361c2c469090fe476ef4868a3aaabeea602459b82e6`
- **Modified (UTC):** `2026-12-21T05:02:26Z` | **Lines / Bytes:** `1,542` / `77,863`
- **Owner:** `r2_p5_w06` | **Status:** `proved (Lean)` | **Buckets:** `[3, 37]`
- **Claim:** Standalone pure Lean 4.32.2 module staging/PetbarPinch.lean (Init only, 1542 lines, zero imports, zero sorry/admit/native_decide/custom axioms) formally verifies the exact closed-form Q(sqrt(5)) and Z[phi] dual matrix, 3-square SOS factorization, first-principles orthonormal-rep weak duality, rank-3 primal tightness certificate with strong complementary slackness, complete 6-eigenpair spectrum of W*Z, C_7 x Petbar size-7 independent-set/closed-walk orbit witness, and exact 10-decimal bracket 3.2360679774 < 1 + sqrt(5) < 3.2360679775 < 3.258840 < 3.3176672073940954 (gap > 0.022772). Compiles cleanly in 21.116s (exit code 0, empty stdout/stderr) with 154/154 theorems audited using only standard axioms {Quot.sound, propext}.
- **Compile:** exit `0` in `48.6237s` (warnings: `0`, errors: `0`)
- **Axioms:** `0` reports (`0` in-file `#print axioms`), unique: `[]`, standard-only: `True`
- **Namespaces:** top=`['PetbarPinch']`, all=`['PetbarPinch', 'Zphi', 'Q5', 'OrderedCommRingPhi']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 154):** `zero_def`, `one_def`, `add_def`, `neg_def`, `sub_def`, `mul_def`, `add_comm`, `add_assoc`, `zero_add`, `add_zero`

### `RefuteP2W22.lean`
- **SHA-256:** `d642a920acca73073b39252ccdb20ecd46f68af22f0113ef8f35c7fd2766ba8b`
- **Modified (UTC):** `2026-12-21T05:15:28Z` | **Lines / Bytes:** `1,321` / `61,944`
- **Owner:** `r2_p5_w12` | **Status:** `proved (Lean)` | **Buckets:** `[1, 9, 21, 37]`
- **Claim:** Standalone pure Lean 4.32.2 module runs/round2_agy/pod5_lean/staging/RefuteP2W22.lean (Init only, 1321 lines, 61944 bytes, zero external imports, zero sorry/admit/native_decide/custom axioms) proves in exact Int/Q rational arithmetic that for P2-W22-MS-QUAD-47 (M_G = I + (4/7) A_G, q(G) = min_{x in Delta} x^T M_G x, phi(G) = 1/q(G)): (1) P_6 <=> Kbar_3 and P_6 <= C_7 via explicit co-homomorphisms, forcing phi(P_6) = phi(Kbar_3) = 3 for every spectral point; (2) q(Kbar_3) = 1/3 globally on Delta_3 (phi(Kbar_3) = 3); (3) x* = (61,0,49,21,21,49)/201 and mirror y* = (49,21,21,49,0,61)/201 lie in Delta_6, attain q(P_6) = 61/201, and satisfy exact KKT optimality (support grad 61/201, off-support grad 440/1407 = 61/201 + 13/1407 > 61/201, complementary slackness = 0); (4) exact rank-4 SOS + 20904*x1*x4 certificate (denominator 118188 = 84*1407) proves global minimality q(P_6) = 61/201 and uniqueness {x*, y*} on ALL of the rational simplex Delta_6; hence phi(P_6) = 201/61 = 3 + 18/61 > 3 = phi(Kbar_3), refuting P2-W22-MS-QUAD-47. Compiles cleanly in 27.8252s (exit 0, 0 warnings, 0 errors); 25/25 checked declarations use only axioms subset of {propext, Quot.sound} (zero Classical.choice).
- **Compile:** exit `0` in `32.1287s` (warnings: `0`, errors: `0`)
- **Axioms:** `25` reports (`25` in-file `#print axioms`), unique: `['Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['RefuteP2W22']`, all=`['RefuteP2W22', 'Q', 'QForm6']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 91):** `denI_pos`, `denI_ne_zero`, `denI_add`, `denI_mul`, `equiv_refl`, `equiv_symm`, `equiv_of_le_le`, `le_of_equiv`, `lt_of_le_of_ne`, `nonneg_num_of_zero_le`

### `RefutePod1c.lean`
- **SHA-256:** `273f4b8e7e99d14529581d0d390335e74631117395d29b234a596c12b76eb329`
- **Modified (UTC):** `2026-12-21T05:19:08Z` | **Lines / Bytes:** `1,230` / `58,244`
- **Owner:** `r2_p5_w08` | **Status:** `proved (Lean)` | **Buckets:** `[37]`
- **Claim:** Pure Init-only Lean 4.32.2 proof that for c = 30685/100000 (= 6137/20000) and every rational q >= 3317667/1000000 (and sharply every q > 20000/6137), c * q > 1 (1.01802611895 > 1.018 > 1), coupled with an exact rational 7x7 LDL^T Schur-complement PSD certificate for b_ext in TH(compl(Cbar_7 sqcup K_1)), formally refuting any TH(compl .)-default global disjoint-union extension of POD1C-FINITE-POSET-ANSATZ at 8 vertices.
- **Compile:** exit `0` in `14.3998s` (warnings: `0`, errors: `0`)
- **Axioms:** `19` reports (`19` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['RefutePod1c']`, all=`['RefutePod1c', 'Q']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 94):** `equiv_refl`, `equiv_symm`, `equiv_trans`, `le_refl`, `le_of_equiv`, `le_of_lt`, `lt_irrefl`, `lt_of_lt_of_equiv_right`, `lt_of_equiv_left_of_lt`, `le_trans`

### `SmallPosetCoHom.lean`
- **SHA-256:** `14054b958b5874e6a80e8cbf85f78b97add00fa50176a3c6c88dbe7d068950b1`
- **Modified (UTC):** `2026-12-21T05:07:00Z` | **Lines / Bytes:** `1,002` / `42,755`
- **Owner:** `r2_p5_w11` | **Status:** `proved (Lean)` | **Buckets:** `[37]`
- **Claim:** Pure Init-only Lean 4.32.2 kernel verification of exact co-homomorphisms P_3<=Kbar_2, C_4<=Kbar_2, P_6<=C_7 (plus reverses, alternates, P_6<=Kbar_3<=C_7 factorization, Kbar_4<=Pet, Kbar_2<=Petbar), exact independence numbers alpha(P_3)=2, alpha(C_4)=2, alpha(P_6)=3, alpha(C_7)=3, alpha(Pet)=4, alpha(Petbar)=2 (both explicit witnesses and matching universal upper bounds via Pet≃KG(5,2)), and no-(alpha+1)-independent-tuple corollaries.
- **Compile:** exit `0` in `7.0723s` (warnings: `0`, errors: `0`)
- **Axioms:** `29` reports (`29` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['SmallPosetCoHom']`, all=`['SmallPosetCoHom', 'SimpleGraph', 'CoHom']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 35):** `ne_of_adj`, `map_nonadj`, `coHom_iff_nonadj`, `isIndepSet_of_list`, `nodup_and_indep_of_bool`, `CoHom.map_indepList`, `CoHom.alpha_le`, `nodup_map_on`, `no_indep_tuple_of_alpha_le`, `list_length_le_fin`

### `Species1V8Verifier.lean`
- **SHA-256:** `b8f6e86689afaf8a53a7b59cb516b0f0cae31746f13fd3883ad1bf8e71112f07`
- **Modified (UTC):** `2026-12-21T05:31:37Z` | **Lines / Bytes:** `1,014` / `42,012`
- **Owner:** `r2_p5_w21` | **Status:** `proved (Lean)` | **Buckets:** `[18, 25, 27]`
- **Claim:** Pure Init-only Lean 4.32.2 formalization Species1V8Verifier.lean verifies the exact Gate v8 Species 1 check (strict beats of (3/7)^d*(1+1e-9) at d=5,6,7 with d=4 advisory, C_5@sqrt(5) control <= tol for d=4..7, explicit certification flags, and integer-M validity 1 <= M <= floor(vartheta(C_7)^d) backed by kernel-checked cubic root brackets for d=1..7) with 5 passing and 20 failing decide tests and zero sorry/admit/native_decide/custom axioms.
- **Compile:** exit `0` in `4.5470s` (warnings: `0`, errors: `0`)
- **Axioms:** `14` reports (`14` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['Species1V8Verifier']`, all=`['Species1V8Verifier', 'Q']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 104):** `eqBool_eq_true_iff`, `leBool_eq_true_iff`, `ltBool_eq_true_iff`, `den_pos_int`, `den_ne_zero_int`, `equiv_refl`, `equiv_symm`, `le_refl`, `lt_irrefl`, `le_of_lt`

### `Species2V8Verifier.lean`
- **SHA-256:** `4f9914e59c6d5ac4fe3b85e131104b28b3adc1110dde9e9a05a7159e694eaf14`
- **Modified (UTC):** `2026-12-21T05:33:32Z` | **Lines / Bytes:** `1,209` / `54,574`
- **Owner:** `r2_p5_w20` | **Status:** `proved (Lean)` | **Buckets:** `[37]`
- **Claim:** Standalone Init-only Lean 4.32.2 verifier formalizes all 19 Gate v8 Species 2 graph keys and all 37 exact rational inequality predicates (lower bounds, monotonicities, validity, submultiplicativity, cubic-bracketed Gate 3 thresholds with 1e-9 relative margin, and complement dualities), with soundness/completeness iff proofs, 10 kernel-proved implication/redundancy theorems, and passing/failing decide tests covering all 37 checks.
- **Compile:** exit `0` in `18.7263s` (warnings: `0`, errors: `0`)
- **Axioms:** `24` reports (`24` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['Species2V8Verifier']`, all=`['Species2V8Verifier', 'ExactRat', 'Species2Key', 'Species2Cert']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 125):** `denInt_pos`, `denInt_nonneg`, `denInt_ne_zero`, `leB_eq_true`, `ltB_eq_true`, `eqB_eq_true`, `num_add`, `denInt_add`, `num_mul`, `denInt_mul`

### `VarthetaIrrational.lean`
- **SHA-256:** `bf67b188f62e87862250047b1cb5d76a32fb7468a937050b192580178e393da8`
- **Modified (UTC):** `2026-12-21T04:59:57Z` | **Lines / Bytes:** `1,323` / `58,602`
- **Owner:** `r2_p5_w05` | **Status:** `proved (Lean)` | **Buckets:** `[13]`
- **Claim:** Pure Init-only Lean 4.32.2 proof over Z[rho]/(rho^3 - rho^2 - 2*rho + 1) that vartheta(C_7)^d is irrational (not in Q, hence not in Z) for every integer d >= 1, with explicit certificates for d=1..7, mod-2 irreducibility, Galois norm N(vartheta^d) = (-49)^d, injective embedding into any characteristic-0 commutative ring, and disqualification of P3-W23's literal Boolean premise |I| = vartheta(C_7)^d.
- **Compile:** exit `0` in `30.0718s` (warnings: `0`, errors: `0`)
- **Axioms:** `21` reports (`21` in-file `#print axioms`), unique: `['Classical.choice', 'Quot.sound', 'propext']`, standard-only: `True`
- **Namespaces:** top=`['VarthetaIrrational']`, all=`['VarthetaIrrational', 'ZRho', 'Mat3', 'CharZeroCommRing']`
- **External imports:** `[]` | **Suspect hits:** `{}` | **Code refs to `ShannonC7`:** `[]`
- **Sample public theorems/lemmas (10 of 122):** `zero_def`, `one_def`, `add_def`, `neg_def`, `sub_def`, `mul_def`, `pow_zero`, `pow_succ`, `ofInt_zero`, `ofInt_one`

## 4. Namespace Collisions & Hygiene Checks

- **Top-level namespace collisions:** `none` (every R2 staging module uses a distinct top-level namespace).
- **All-namespace reuse (nested/inner namespaces):** `{'CoHom': ['BaseV8.lean', 'SmallPosetCoHom.lean'], 'ExactRat': ['BaseV8.lean', 'Species2V8Verifier.lean'], 'Q': ['AlphaC9Sq18.lean', 'Bucket31S4Gauge.lean', 'P6EquivKbar3.lean', 'RefuteP2W22.lean', 'RefutePod1c.lean', 'Species1V8Verifier.lean'], 'SimpleGraph': ['BaseV8.lean', 'Bucket29Gamma2.lean', 'SmallPosetCoHom.lean'], 'ZRho': ['Bucket35ConstR.lean', 'VarthetaIrrational.lean']}`
- **Non-`.lean` entries in R2 `staging/`:** `[]`
- **Filename overlap with Round-1 `pod5_lean/staging/`:** `[]`

## 5. Root `ShannonC7/` Zero-Diff Audit

- **Method:** read-only SHA-256 + byte-size + mtime audit (zero git commands)
- **Root `ShannonC7.lean` exists:** `False`
- **Root `ShannonC7/` files:** `74` (`59` core + `15` `Tests/`), `34,367,782` bytes total, non-`.lean` files: `[]`
- **Round-1 mirror:** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/ShannonC7` (`59` files)
- **Exact SHA-256 + size matches:** **`59 / 59`**
- **Mismatched files:** `[]`
- **Only in R1 mirror:** `[]`
- **Only in root (non-`Tests/`):** `[]`
- **Only in root (`Tests/`):** `15` files (max mtime `2026-12-14T21:16:50Z`)
- **Timestamp range (all 74 root files):** `2026-12-14T21:16:50Z` .. `2026-12-14T21:16:50Z`
- **Files modified since `2026-12-20T00:00:00Z`:** `0`
- **Root `ShannonC7/` manifest SHA-256 (all 74 files):** `c75f221396a06462a731dd72cfcee494a350e5208bec7eb1b15606ab16bcd398`
- **Verdict (`zero_diff_vs_r1_mirror` / `zero_modifications_during_r2`):** **`True`** / **`True`**
- **Note:** Git commands are prohibited by Round-2 rules; the 59 non-Test core files are cryptographically verified SHA-256 byte-for-byte identical to the read-only Round-1 mirror runs/round1/pod5_lean/staging/ShannonC7/, and all 74 files (including all 15 ShannonC7/Tests/*.lean files) carry mtimes <= 2026-12-14T21:16:50Z (well before 2026-12-20 Round-2 start).

## 6. Snapshot Scope & Unpopulated Sibling Slots

- **Present (`21`):** `r2_p5_w01`, `r2_p5_w02`, `r2_p5_w03`, `r2_p5_w04`, `r2_p5_w05`, `r2_p5_w06`, `r2_p5_w07`, `r2_p5_w08`, `r2_p5_w09`, `r2_p5_w10`, `r2_p5_w11`, `r2_p5_w12`, `r2_p5_w13`, `r2_p5_w14`, `r2_p5_w15`, `r2_p5_w16`, `r2_p5_w19`, `r2_p5_w20`, `r2_p5_w21`, `r2_p5_w22`, `r2_p5_w23`
- **Absent at snapshot (`2`):** `r2_p5_w17`, `r2_p5_w18`
- Re-running `script.py` after later workers finish will dynamically index any newly added `staging/*.lean` files and update both index outputs.

## 7. Epistemic Classification

- **Proved (Lean 4.32.2, standalone `Init` only):** Every module with exit code `0`, `0` suspect tokens, and standard-only axioms (`{Classical.choice, Quot.sound, propext}`).
- **Exact (audit / checksums):** SHA-256 hashes, line/byte counts, declaration counts, and 59/59 byte-for-byte mirror verification of root `ShannonC7/` (plus 74/74 mtime check).
- **Numerical:** None.
- **Killed / Not claimed:** No new upper bound on `Theta(C_7)` is claimed; the certified corridor `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` is unchanged. Closed Buckets 1–37 and the 3 Round-2 exclusions are untouched.
