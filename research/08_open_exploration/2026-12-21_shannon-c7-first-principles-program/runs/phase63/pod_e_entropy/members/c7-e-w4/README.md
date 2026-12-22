# c7-e-w4 — Phase 63: tensor products of newest D153 n12 record; new additive n15/n18/n21/n24 records

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 63; same roster) |
| Target | tensor newest n12 D153 Rφ record with line n3, n6 Rφ-min, n9 C1; verify rank/hitting/D/additivity for n15/n18/n21/n24 options; report best n24 and lower/negative check |
| Status | **All products validated; new additive records.** D153 verified exact D153,Rφ .559088280289616,R2 .334066366978966,RJ .251794567452629,Rfull −.144404680290202. **n15=D153⊗L:** rank5,D459,Rφ **`.711578943243`** (beats .721743971163),R2 .415317578068. **n18=D153⊗K6min:** rank**6** (K6min is rank2, not3; brief rank7 correction),D1683,Rφ **`.855935684631`** (beats .859365582298),R2 .506021156929. **n21=D153⊗C1:** rank7,D6273,Rφ **`.988771071439`** (beats old n21 .998936099358),R2 .595517854630. **n24 best=D153²:** rank8,D23409,Rφ **`1.118176560579`**,R2 .668132733958. No Rφ≤0 anything; n9 .429682791149 remains lower. EOH out of scope; corridor unchanged. |

## 1. Factor verification (exact D-trie)

| factor | rows/rank | D | hitting bad | Rφ | R2 | R_J | R_full |
|---|---:|---:|---:|---:|---:|---:|---:|
| **D153 n12** | rank4 | 153 | 0/2400 | **.5590882802896155** | .334066366978966 | .251794567452629 | −.144404680290202 |
| line L123 n3 | rank1 | 3 | 0 | .152490662953651 | .081251211088653 | .081251211088652 | .081251211088653 |
| K6min n6 | rank2 | 11 | 0 | .296847404341358 | .171954789949563 | .145891019450065 | .048171111078547 |
| C1 n9 | rank3 | 41 | 0 | .429682791149131 | .261451487651481 | .202629573137671 | −.047144442520557 |

K6min rows `[[0,0,0,1,2,3],[3,1,2,0,0,1]]` (2 rows; rank2, D11);
matches prior n6 Rφ-min values. Line rows `[[1,2,3]]`; C1 rows as Phase51.
`scripts/01_products.py`, `outputs/products.json`.

## 2. Product records (contiguous tensor products; rank/D additive)

Tensor product of hitting codes is hitting (block triangular: nonzero
top coefficient hits in first factor; pure suffix hits in last);
rank=sum, D=product of factor D sizes (D=K⊥∩box multiplicatively);
Rφ/R2/RJ/Rfull additive. Verified rank/D/hitting factors; product values:
| product | n | rank | D | R2 | Rφ | R_J | R_full |
|---|---:|---:|---:|---:|---:|---:|---:|
| **n15 D153⊗L** | 15 | 5 | 459 | .415317578068 | **.711578943243** | .333045778541 | −.063153469202 |
| **n18 D153⊗K6min** | 18 | **6** | 1683 | .506021156929 | **.855935684631** | .397685586903 | −.096233569212 |
| **n21 D153⊗C1** | 21 | 7 | 6273 | .595517854630 | **.988771071439** | .454424140590 | −.191549122811 |
| n24 D153⊗D153 | 24 | 8 | 23409 | .668132733958 | **1.118176560579** | .503589134905 | −.288809360580 |
| n24 n15⊗C1 | 24 | 8 | 18819 | .676769065719 | 1.141261734392 | .535675351679 | −.110297911722 |
| n24 D153⊗K6min² | 24 | 8 | 18513 | .677975946878 | 1.152783088972 | .543576606353 | −.048062458133 |
| n24 K6min⁴ | 24 | 8 | 14641 | .687819159798 | 1.187389617365 | .583564077800 | .192684444314 |

Additivity checks: n15 Rφ .559088280290+.152490662954=.711578943244;
R2 .334066366979+.081251211089=.415317578068. n18 Rφ
.559088280290+.296847404341=.855935684631; R2 .506021156929. n21 Rφ
.559088280290+.429682791149=.988771071439; R2 .595517854630. n24 D153²
Rφ=2×.559088280290=1.118176560579; R2=2×.334066366979=.668132733958.

## 3. Record comparison / n24

- **n15 Rφ .711578943243** beats prior `.721743971163` by `.010165028`.
- **n18 Rφ .855935684631** beats prior `.859365582298` by `.003429898`;
  note rank6 (K6min rank2 + D153 rank4), not7.
- **n21 Rφ .988771071439** beats prior absolute `.998936099358` by
  `.010165028` and old shear best1.011856.
- **n24 best additive candidate is D153²**: Rφ **1.118176560579**, R2
  .668132733958, D23409; beats n15⊗C1 (1.141262), D153⊗K6min² (1.152783),
  K6min⁴ (1.187390).
All Rφ positive; no negative Rφ/R2; n9 .429682791149 and smaller n6/n3
remain lower per-coordinate absolute minima. No order permutations
retested beyond optimized D153 order; product order fixed contiguous.
No uniform proof; no unconditional Θ claim; EOH out of scope; corridor
unchanged.

## 4. Artifacts

* `scripts/01_products.py` → `outputs/products.json`, `.log`
Read-only inputs: D153 rows, line, K6min/C1 rows. Only this member dir
written; no pycache; no git.
