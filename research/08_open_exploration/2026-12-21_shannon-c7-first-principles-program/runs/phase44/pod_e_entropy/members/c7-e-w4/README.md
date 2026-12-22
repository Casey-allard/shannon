# c7-e-w4 — Phase 44: flattening/MI tests; products rank1, nonproducts rank49; no semigroup violation found

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 44; same roster) |
| Target | test literal tensor products of known n12/15/18/21 R2 minimizers via flattening ranks/MI; semigroup predictions 2a/a+b/2b/2a+b; search non-product violation; structural evidence |
| Status | **Product bases are literal rank-1 tensor products:** direct sums K*⊕K*, K*⊕n9best, n9best², n9best²⊕line have MI=0 and flattening rank1 by block factorization/support rectangle; their R2 values equal tensor sums of components. **Non-product n6 K/K* and n9best/n9 Rφ-min have MI=ln49=3.891820298 and flattening rank49 (split3+3 or3+6), not rank1.** Semigroup arithmetic verified; prior minima 2a `.043910864`, a+b `.028246191`, 2b `.012581517534`, 2a+b `.050201623218` are positive and consistent with additive products. **No non-product n12/15/18/21 crystal matching/beating the semigroup predictions was found or claimed; search beyond product bases not completed.** EOH out of scope; corridor unchanged. |

## 1. Flattening/MI results

Uniform p on K⊥; reshape support indicator to 7^a×7^(n−a); literal product iff
rank1 iff MI=H(left)+H(right)−H(p)=0 and support is Cartesian rectangle.
`scripts/01_flattening_semigroup.py`, `outputs/flattening_semigroup.json`.
| crystal | split | support | distinct L/R | MI | rank | product? |
|---|---:|---:|---|---:|---:|---|
| n9best nonproduct | 3+6 | 117649 | 343 / 16807 | **3.891820298** | **49** | no |
| n9 Rφ-min nonproduct | 3+6 | 117649 | 343 / 16807 | **3.891820298** | **49** | no |
| n6 K* nonproduct | 3+3 | 2401 | 343 / 343 | **3.891820298** | **49** | no |
| n6 K nonproduct | 3+3 | 2401 | 343 / 343 | **3.891820298** | **49** | no |
| n12 K*⊕K* | 6+6 | 2401² | — | **0** | **1** | **yes** (block) |
| n15 K*⊕n9best | 6+9 | 2401·117649 | — | **0** | **1** | **yes** (block) |
| n18 n9best² | 9+9 | 117649² | — | **0** | **1** | **yes** (block) |
| n21 n9best²⊕line | 18+3 | 117649²·49 | — | **0** | **1** | **yes** (block) |

Product rows are structural block direct sums (support = Cartesian product,
so MI0/rank1); no giant dense matrix needed. Nonproduct n9 rows computed by
Gram A A^T rank; MI=ln(343·16807/117649)=ln49. Thus known n12/15/18/21
minimizers built as direct sums are literal tensor products; n6-nonproduct
factors are not themselves tensor products under natural splits.

## 2. Semigroup/additivity arithmetic

Set a=.021955432225 (n6 R2-min orbit), b=.006290758767 (n9best). Predicted:
n12 2a **.043910864450**; n15 a+b **.028246190992**; n18 2b
**.012581517534**; n21 2a+b **.050201623218** — all positive and matching
reported minima/rounding (n15 reported .028246190993 vs arithmetic .028246190992,
1e−12 display). **Verified additive values of explicitly available product
bases:** K*⊕K* R2 `.061494216=2×.030747108`; K*⊕n9best `.037037867=
.030747108+.006290759`; n9best² `.012581517534=2b`; n9best²⊕line `.093832729
=2b+.081251211`. These use K* (b_R2=.030747108) not the a-orbit; additivity
holds exactly (tensor product). No violation of tensor additivity/semigroup
arithmetic observed.

## 3. Non-product search status / missing proof

No non-product n12/15/18/21 crystal/state matching or beating the semigroup
minima was evaluated; only direct-sum/product bases and their structural
flattening were tested. Thus no violation found, but this is not a proof
that non-products cannot beat/equal products. No KKT/block-factorization
theorem proved; candidate missing argument: KKT/R2 variational structure
forcing minimizer support to split into blocks (unproved). No R2/Rφ≤0
counterexample; no unconditional Θ claim; EOH out of scope; corridor
unchanged.

## 4. Artifacts

* `scripts/01_flattening_semigroup.py` → `outputs/flattening_semigroup.json`, `.log`
Read-only inputs: known K/K*/n9best/n9Rphimin rows, prior values. Only this
member dir written; no pycache; no git.
