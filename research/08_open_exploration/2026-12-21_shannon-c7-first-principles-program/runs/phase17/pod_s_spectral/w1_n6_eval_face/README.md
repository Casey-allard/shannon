# Phase 17 / Pod S / worker `c7-s-w1` — n=6 non-product `R_phi`/`R2` evaluation at u1

**Write scope:** only `runs/phase17/pod_s_spectral/w1_n6_eval_face/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No n=6 non-product point with `Rφ<0.304981325907` or `≤0` found.** Best remains `H×H`:
```
Rφ(H×H)=0.3049813259076658, R2(H×H)=0.1625024221773247, target=0.9000740940114079.
```
Exact sparse sequential evaluator validated at H×H (support2401) and against product additivity. Non-product mixtures of hyperplane-code products and the new `p_outer` mixtures all increase both objectives; tangent directions at H×H have positive slopes. No Hessian/global proof; no finite-only Θ claim.

## 1. Evaluator validation

`scripts/sparse6_lib.py` copies Phase16 w2 exact sparse evaluator (each x enumerates ≤3^6=729 W-neighbors; levels i=0..5; `C_i`, `φ(C_i)`, `E[-ln C_i]`, `E_adj`; target `Σ E_adj ln(1/u1)`, m=θ⁻⁶). Verified on `H=H_{1,2,3}` hyperplane:
- H×H support2401: **Rφ .3049813259076658**, **R2 .1625024221773247**, target .9000740940114079, m=θ⁻⁶ to 1e-15; runtime ~10–12 s (matches w2).
- Product additivity: `Rφ(p⊗q)=Rφ(p)+Rφ(q)`; H is n3 minimum `.152490662954`/`.081251211089`, so H×H is the best product.

## 2. Non-product mixtures of hyperplane-code products (`outputs/01_n6_mixtures.json`)

Eight allowed n3 hyperplane points H_d (uniform on 49-point `H_d`, d in the 8 Phase16 directions) are in P3; each product H_a×H_b is in P6 with support2401 and Rφ=.304981325907, R2=.162502422177. Mixtures:

| mixture | support | Rφ | R2 |
| :--- | ---: | ---: | ---: |
| 0.5 P11+0.5 P22 | 4753 | **1.086573181** | 0.916789898 |
| 0.1 P11+0.9 P22 (=0.9/0.1 by symmetry) | 4753 | **0.622491034** | 0.398151909 |
| 0.5 P12+0.5 P21 (cross products) | 4753 | **1.086573181** | 0.916789898 |

All are far above H×H; slopes positive (e.g. `(Rφmix−RφHH)/α` at α=.5 =1.563, at α=.1=3.175). No non-product dip/counterexample in these mixtures.

## 3. Outer non-product point `p_outer` and `p_t=(1−t)H×H+t p_outer` (`outputs/02_outer_mixture.json`)

`p_outer` = uniform on `H6=ker(1,2,3,1,2,3)` in F7^6, support16807, `W^{⊗6}p_outer=θ⁻⁶1`. It contains H×H (first block and second block each in H=ker(1,2,3)). Direct 16807-support evaluator would be expensive; we exploited invariance under `G0=H1×H1` (size2401, index7 in H6): only **7 coset representatives**, exact coset-symmetry evaluator; validated at t=0 against sparse6_lib H×H to 7e-14. `m=θ⁻⁶` check across all t differs ≤1e-18.

| t | Rφ(p_t) | R2(p_t) | target | EH |
| ---: | ---: | ---: | ---: | ---: |
| 0 | **0.304981325908** | **0.162502422177** | 0.900074094011 | 1.488143365 |
| 0.001 | 0.312993094038 | 0.165283111919 | 0.901990223994 | 1.498505126 |
| 0.01 | 0.365359608761 | 0.190331379579 | 0.919149124851 | 1.571905101 |
| 0.1 | 0.710509695857 | 0.442205463152 | 1.082197504039 | 2.116354626 |
| 0.5 | 1.776281817718 | 1.511383334563 | 1.618982291490 | 3.657856582 |
| 1 (p_outer) | **2.460887309355** | **2.301911489431** | 1.858618357316 | 4.392597777 |

Rφ and R2 increase monotonically with t; slope at t=0: **Rφ≈+8.011768**, R2≈+2.78069 (from t=.001). So the non-product tangent direction `d=p_outer−H×H` (ker W^{⊗6}, d≥0 outside H×H support) has positive slope; no descent.

## 4. Tangent directions from n3 (`v⊗H`, `H⊗v`)

Take v=H2−H1 at n=3 (H2 direction (1,2,4)); v∈ker W^{⊗3}, v≥0 outside H1 support. Then d1=v⊗H1 and d2=H1⊗v are feasible tangent directions at H×H. At ε=1e-4:
- n3 mixture `(1−ε)H1+εH2`: Rφ=.153350504722 (vs .152490662954), R2=.081442733981 (vs .081251211089);
- expected n6 via product additivity: Rφ=.305841167676, R2=.162693945070;
- slopes: **Rφ≈+8.598418**, **R2≈+1.915229** (positive). d2 symmetric same.

## 5. Verdict/files

No Rφ≤0 and no value below H×H `.304981325907` / `.162502422177`; best is H×H. No Hessian/global optimality claim; p_outer directions increase. Files:
- `scripts/sparse6_lib.py` — copied exact sparse evaluator.
- `scripts/01_n6_mixtures.py` — H×H validation, hyperplane-product mixtures, n3 tangent slopes → `outputs/01_n6_mixtures.json` (~118 s).
- `scripts/02_outer_mixture.py` — 7-coset exact evaluator for p_t/p_outer → `outputs/02_outer_mixture.json` (<1 s).
- `outputs/summary.json`, `README.md`, `submission.md`.

Run pinned command. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
