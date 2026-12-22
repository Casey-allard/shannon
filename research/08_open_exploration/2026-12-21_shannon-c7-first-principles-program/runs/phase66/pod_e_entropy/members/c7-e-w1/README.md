# c7-e-w1 — Phase 66: exact n15new ⊕ line, n18new record, and additive n21/n24(/n36) combos

**Member:** c7-e-w1 (pod_e_entropy, Phase 66, tree-6be26c8968d658d3).  
**Verdict:** PASS. **n18new = n15new ⊕ line is a new n18 Rφ record** (`0.854436835857333` vs old `0.855935684630971`; improvement `0.001498848773638`). Neither new n21 additive combo beats the old n21 record (`D153⊕C1`) and neither new n24 combo beats the old n24 record (`D153²`). The brief's `n18new²` entry is actually a **length-36**, rank-12 object, not n24 (flagged below).

## Construction and method

- `n15new` = the Phase-65 rank-5 K (RREF rows from the brief / phase65 w5 audit), 15 coordinates.
- `n18new = block_diag(K15new, [1,2,3])` (rows `[n15new rows | 0^3]` + `[0^15 | 1,2,3]`).
- Factors (all embedded verbatim, RREF checked): `line=[1,2,3]` (len 3), `n6min=[[1,0,3,4,6,2],[0,1,0,3,2,0]]` (len 6), `n9C1=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` (len 9), `n12D153` = 4 RREF rows (len 12).
- Every factor's `D = ker(K) ∩ {-1,0,1}^n` is **directly enumerated over all 3^n vectors** and checked against `K d = 0 mod 7`. For a block-diagonal `K`, `ker(K) = ker(K1) × ker(K2)` exactly, so product `D` is the Cartesian product of the factor `D` sets (exact, no sampling) with weight `wt` = Hamming weight (additive).
- Statistics use the **exact two-level φ+D-trie**: reference scalar trie from phase63 w5 (`trie_stats_ref`) for every factor and for the n15new/n18new/n18old/n21 products, and a numpy-grouped trie (`trie_stats_np`, same formula) for the large product `D` sets; the two agree to ≤1.5e-13 on all cross-checked cases. `Rφ=Σ_i EP_i − target`, `R2=Σ_i EL_i − target`, `RJ=Σ_i −log EC_i − target`, `Rfull=−log Cfull − target`, `H−L = log Z` (`Z=Σ u1^wt`, `u1=1/(2cos(π/7))`, `target=E_a·ln(1/u1)`).
- Hitting (`bad` = number of **nonzero** rowspace codewords with no coordinate in `{3,4}` mod 7) is counted **brute force** for all rank ≤ 8 objects (n15new 7^5−1=16806; n18 7^6−1=117648; n21 7^7−1=823542; n24 7^8−1=5764800). For the rank-12 n36=n18new⊗n18new object hitting is **structural**: a nonzero codeword `(x,y)` of `block_diag(K18,K18)` has `x≠0` or `y≠0`; each nonzero component is a nonzero codeword of the verified-hitting factor n18new and hits `{3,4}`, and the supports are disjoint.

## Results (exact; float64; all hitting `bad=0` unless noted)

| object | len | rank | pivots | D | hitting | Rφ | R2 | RJ | Rfull | H−L |
|---|---:|---:|---|---:|---|---:|---:|---:|---:|---:|
| **n15new** | 15 | 5 | [0,1,2,4,5] | 539 | brute bad 0/16806 | 0.701946172903685 | 0.429171462758732 | 0.318212694252341 | −0.187679887236440 | 1.470173176852261 |
| **n18new = n15new⊕line** | 18 | 6 | [0,1,2,4,5,15] | 1617 | brute bad 0/117648 | **0.854436835857333** | 0.510422673847383 | 0.399463905340987 | −0.106428676147788 | 1.764207812222713 |
| n18old = D153⊕n6min | 18 | 6 | [0,1,2,3,12,13] | 1683 | brute bad 0/117648 | 0.855935684630971 | 0.506021156928525 | 0.397685586902702 | −0.096233569211658 | 1.764207812222713 |
| n21old = D153⊕n9C1 | 21 | 7 | [0,1,2,3,12,13,18] | 6273 | brute bad 0/823542 | 0.988771071438771 | 0.595517854630459 | 0.454424140590282 | −0.191549122810752 | 2.058242447593166 |
| n21 = n15new⊕n6min | 21 | 7 | [0,1,2,4,5,15,16] | 5929 | brute bad 0/823542 | 0.998793577245055 | 0.601126252708302 | 0.464103713702369 | −0.139508776157892 | 2.058242447593166 |
| n21 = n18new⊕line | 21 | 7 | [0,1,2,4,5,15,18] | 4851 | brute bad 0/823542 | 1.006927498810983 | 0.591673884936041 | 0.480715116429625 | −0.025177465059134 | 2.058242447593166 |
| n24old = D153² | 24 | 8 | [0,1,2,3,12,13,14,15] | 23409 | brute bad 0/5764800 | 1.118176560579294 | 0.668132733958033 | 0.503589134905481 | −0.288809360580307 | 2.352277082963618 |
| n24 = n18new⊕n6min | 24 | 8 | [0,1,2,4,5,15,18,19] | 17787 | brute bad 0/5764800 | 1.151284240198761 | 0.682377463797034 | 0.545354924791216 | −0.058257565069162 | 2.352277082963618 |
| n24 = n15new⊕n9C1 | 24 | 8 | [0,1,2,4,5,15,16,21] | 22099 | brute bad 0/5764800 | 1.131628964052902 | 0.690622950410326 | 0.520842267390217 | −0.234824329756893 | 2.352277082963618 |
| **n36 = n18new⊗n18new** (brief's "n18new²") | 36 | 12 | [0,1,2,4,5,15,18,19,20,22,23,33] | 2614689 | structural | 1.708873671732112 | 1.020845347704920 | 0.798927810691507 | −0.212857352287837 | 3.528415624445427 |

All pivots above are from `outputs/01_phase66_w1_products.json`, which also carries every product's EC/EL/EP vectors and additive checks.

### Additivity / exactness cross-checks
- Every product's exact trie values match the sum of factor statistics (Z and Cfull multiply) with max abs diff ≤ 2.1e-13 for n21/n24 and 1.7e-11 for the 36-coordinate n36 (float accumulation order only).
- Scalar reference trie vs numpy trie max abs diffs: n15new 3.6e-15, n18new 1.9e-14, n18old 3.1e-14, n21(n15new⊕n6min) 1.5e-13, n21(n18new⊕line) 8.5e-14.
- n15new baseline matches brief to ~4e-15: Rφ `0.7019461729036891`, R2 `0.429171462758733`, RJ `0.31821269425234`, Rfull `−.18767988723644`, D 539, rank 5, bad 0/16806.
- n18new matches the additive prediction `Rφ .8544368358573396, R2 .510422673847386, RJ .399463905340992, Rfull −.106428676147787, H−L 1.764207812222712` to ≤1e-14 (computed Rφ slightly below prediction: `0.854436835857333`).
- **Independent full enumeration** (`scripts/02_n18new_direct_D.py`): scanned all 3^18 = 387,420,489 vectors in `{-1,0,1}^18` against the rank-6 `K18new` (no product shortcut) → exactly **1617** kernel vectors (weight histogram in `outputs/02_n18new_direct_D.json`); scalar-trie stats there: Rφ `0.8544368358573453`, R2 `0.5104226738474016`, RJ `0.3994639053409763`, Rfull `−0.10642867614778773`, agreeing with script 01 to ≤1.9e-14.

## Comparisons

- **n18:** new `0.854436835857333` beats old n18 record `0.855935684630971` (recomputed; brief value `0.8559356846309742`) by **`0.001498848773638`** (brief-diff `0.001498848773641`). New n18 record confirmed.
- **n21:** old record `D153⊕C1` Rφ `0.988771071438771` (brief `0.9887710714387481`). New: `n15new⊕n6min` `0.998793577245055`, `n18new⊕line` `1.006927498810983` — both **above** (worse than) old record; none beats it.
- **n24:** old best `D153²` Rφ `1.118176560579294` (brief `1.1181765605792`). New: `n15new⊕n9C1` `1.131628964052902`; `n18new⊕n6min` `1.151284240198761` — both **above** `D153²`; `D153²` remains the best n24 candidate among these. Best new n24 is `n15new⊕n9C1`.
- **Brief correction / flag:** the item listed under "n24 options" as `n18new²` with rank 12, D=1617²=2,614,689, Rφ≈1.708873671715 is length **36**, not 24 (it equals `n18new ⊗ n18new`; predicted Rφ = 2×0.8544368358573396 = 1.7088736717146792). Computed n36: rank 12, D 2,614,689, Rφ `1.708873671732112`, R2 `1.020845347704920`, RJ `0.798927810691507`, Rfull `−0.212857352287837`, H−L `3.528415624445427`, hitting structural (not brute; rank 12 ⇒ 7^12 codewords). It is not an n24 candidate and is not compared against the n24 record.

## Scope / honesty
All statements are exact finite-`n` rank/hitting/D/trie computations. Hitting is brute for rank ≤ 8 and a proved block-diagonal structural argument for n36 only. No all-`n` proof, no unconditional Θ(C7) claim; corridor unchanged. No claims about global optimality of Rφ or of rank.

## Files
- `scripts/01_phase66_w1_tensor.py` — main exact evaluator (factors, products, brute hitting, additive checks).
- `scripts/02_n18new_direct_D.py` — independent direct 3^18 enumeration of `D(n18new)` + scalar trie.
- `outputs/01_phase66_w1_products.json` — full structured results + checks.
- `outputs/01_phase66_w1.log`, `outputs/01_console.log`, `outputs/02_console.log` — logs.
- `outputs/02_n18new_direct_D.json` — direct enumeration certificate (D rows, histogram, stats).
- `submission.json` — concise machine-readable submission.
