# c7-e-w5 — Phase 50: independent 343-shear reproduction; no shear beats n12 Rφ record .569253308209; D141 record verified

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-218`. **Harness PASS 3/3** (`outputs/ptc_phase50_report.json/.txt`).

## Shear construction independently reproduced
`K12 = {(v, φ(v)) : v∈K9} ⊕ {(0,tL)}` with `L=(1,2,3)` hitting, `v=(1,1,6)` ∈ L⊥∩{0,±1}³, `φ_i=s_i w`, `w=inv3·v=(5,5,2)` so `φ_i·v=s_i`; 343 classes `s∈F7³`. D12 offsets: `(δ,0)` for `K9δ=0`; `(δ,V)` for `K9δ=−s`; `(δ,−V)` for `K9δ=s`. Rank4/hitting automatic; every shear candidate at best verified rank4/hitting bad0/2400.

**Known n12 D141 record verified** from rows `[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]]`: D=**141**, bad0/2400, Z=3.241831803465, Ea=3.812281431596, target=2.244909977707; **R2=.341589235681**, **Rφ=.569253308209**, RJ=.268343230513, Rfull=−.047301849339; matches record `<1e−9`.

## Independent all343 shear scan (identity order)
| n9 base | min Rφ | s | D | R2 at minRφ |
| :--- | ---: | :---: | ---: | ---: |
| n9 C1 Rφ-min | **.582173454103** | [0,0,0] | 123 | .342702698740 |
| n9bestR2 | .616756646360 | [5,4,1] | 157 | .227861134815 |
| orbit6 split | .625667454901 | [0,0,2] | 143 | — |
| orbit5 split | .625041982814 | [0,0,2] | 121 | — |
| n9bestgap | .609059909037 | [1,6,3] | 151 | — |

Min R2 across shears: n9bestgap `.040428933615`; n9bestR2 `.049675300895`; orbit5 `.174836667606`; C1 `.278329658040`; orbit6 `.352755895203`. D ranges 119–169 (orbit6 to175 in w1). **No shear Rφ below n9 `.429682791149` or ≤0; none improves n12 record `.569253308209`** (closest `.582173454103`). No n9-to-n12 Rφ record moved.

## Audit
- **w1 `n12_shear_scan.json`:** valid; definition matches; six bases (C1,n9bestRphi_ordered,n9bestR2,orbit6,orbit5,n9bestgap) all **343 feasible/hittingfail0**; D ranges match; best Rφ `.5821734541027803` at C1/n9bestRphi s[0,0,0]; min R2 `.04042893361482491` at n9bestgap s[3,5,5]; matches independent values (same-value s ties due representative). No below/improve claim.
- **w2 `01_shear_scan.json`:** valid; 5 bases, **1715 shears**; min Rφ `.5821734541027812` at n9bestRphi s[0,0,0], D123; min R2 `.04042893361482536` at n9bestgap s[3,5,5]; `below_n9_Rphi=False`, `improve_n12_Rphi_best=False`, `any_Rphi_le_0=False`; single-swap order variants best Rφ unchanged `.5821734541027812`, best R2 `.08592059200642`; matches independent.
- **w3 `01_shear_theory.json`:** construction L=[1,2,3],v=[1,1,6],B3; D9zero41,D9total19683; 343 shear classes, D min119 max169, hist/Z~3.241831803465 correct; why343 and rank4/hitting reasoning correct; no overclaim.
- **w4 `shear_scan.json`:** prior five scans match independent Rφ to `<1e−10` (n9bestR2 .616756646360,n9bestRphi .582173454103,orbit6 .625667454901,orbit5 .625041982814,n9bestgap .609059909037); `new_C1_scan` min Rφ `.582177696097` differs from independent `.582173454103` by **4.24e−6** (and from its own prior n9bestRphi same-plane value) — **flagged numerical/evaluator discrepancy**, not a below-record or below-n9 claim. D ranges/targets match; no below/improve claim.
- **No Rφ≤0 or below-n9/n12-record shear delivered**; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase50_harness.py`.
