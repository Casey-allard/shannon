# c7-e-w5 — Phase 44: direct-sum semigroup minimizers are literal tensor products (rank1 flattening, MI=0); no member claims delivered

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-200`. **Harness PASS 3/3** (`outputs/ptc_phase44_report.json/.txt`).

## Components and semigroup predictions
- n6 R2-min orbit: `a=.021955432225420513`, `Rphi a=.3274220501949836`; K rows `v1=(2,5,5,1,0,4), v2=(4,1,5,5,6,1)` (D11, K⊥2401).
- n9best: `b=.006290758767102833`, `Rphi b=.5164315747890063`; RREF rows `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]` (D39, K⊥117649).

## Direct-sum constructions: product structure + semigroup values
For block direct sum `K=⊕Ki` in `F7^n`, `K⊥=∏Ki⊥`; verified `|K⊥|=∏|Ki⊥|` and block rank additivity ⇒ support is an exact rectangle `S1×S2`; uniform `p=⊗uniform(Ki⊥)` is a **literal tensor product**. Flattening `M=u⊗v` has **rank1**, **MI=0**, product residual0, only singular value `1/√(N1N2)` (no dense 7^n materialization needed).

| construction | split | K rank | |K⊥| | flattening rank | MI | product residual | R2 | R_phi |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| n12 `2a`: K6a⊕K6a | 6+6 | 4 | 5,764,801 | 1 | 0 | 0 | **.043910864451** | **.654844100390** |
| n15 `a+b`: K6a⊕K9 | 6+9 | 5 | 282,475,249 | 1 | 0 | 0 | **.028246190992** | **.843853624984** |
| n18 `2b`: K9⊕K9 | 9+9 | 6 | 13,841,287,201 | 1 | 0 | 0 | **.012581517534** | **1.032863149578** |
| n21 `2a+b`: K6a⊕K6a⊕K9 | 9+12 (and 6+15) | 7 | 678,223,072,849 | 1 | 0 | 0 | **.050201623218** | **1.171275675179** |

R2 predictions/recovered values match known minima: n12 `.043910864451` (diff1.6e−13), n15 `.028246190993` (diff4.8e−13), n18 `.012581517534` (diff2.1e−13), n21 `.050201623218` (diff5.6e−14). Tensor additivity R2/Rφ exact; products are nondegenerate block direct sums. **Flag:** n12 brief Rφ `.573899143626` is not the semigroup product value `.654844100390`; it belongs to a different nonproduct orbit/search point, not the `2a` direct sum.

## Audit
- **w1:** output dir empty at audit run; no flattening/semigroup claims delivered.
- **w2:** output dir empty at audit run; no independent SVD/MI/support claims delivered.
- **w3:** only `01_run.log`: `IndentationError: unexpected indent` at `01_factorization_theory.py` line18; no JSON/theory claims delivered.
- **w4:** only empty `flattening_semigroup.log` (0 bytes); no JSON/nonproduct-violation claims delivered.
- **No non-product crystal/state equal or lower than semigroup R2 was delivered or found here**; no KKT/block-factorization forcing theorem proved; n6/n9/n12/n15/n18/n21 known values remain as tabulated; no R2/Rφ≤0; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase44_harness.py`.
