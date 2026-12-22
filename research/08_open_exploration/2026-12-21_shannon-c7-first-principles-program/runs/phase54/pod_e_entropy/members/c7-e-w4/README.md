# c7-e-w4 — Phase 54: g=α(−lnC)+β(1−C) candidate feasible on dense grid; G<Rφ all crystals; no bound >Rφ

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 54; same roster) |
| Target | verify g(C)=α(−lnC)+β(1−C)≤φ(C) for α≈−.8025,β≈2.4934; margins/violations; optimize αβ; evaluate known crystals G vs Rφ; seek valid lower bound >Rφ or violation |
| Status | **Candidate α=−.8025,β=2.4934 has no grid violation:** dense grid 200001 points + breakpoints near1/7,1/2,3/5,1/3,2/5,1 gives min margin `0` at C=1 only; tight interior margins near C≈.5/.6 (~2e−3); **not a rigorous interval proof** (dense numeric only). At n9 C1: Eneg=ΣE[−lnC]=1.969911415927, z=Σ(1−EC)=1.483572543364, **G=.409825940066** under rounded αβ (lead approximate .409867; our EC/αβ rounded), Rφ .429682791149, **margin .019856851083**. Across 14 crystals G<Rφ everywhere; min margin `.0012247` at H n3 (G .15126596 vs Rφ .152490663); **no valid lower bound >Rφ found, no candidate violation**. LP aggregate α=−1.0524925,β=2.8177922 raises all G/nearer margins but has tiny dense-grid violation −4.54e−8 at C=.60614 (not strictly feasible). EOH out of scope; corridor unchanged. |

## 1. φ/g grid and candidate feasibility

φ(C)=min entropy over q on≤7 symbols with collision C (two-level formula;
evaluated for m=2..7,k<m). Candidate g=α(−lnC)+β(1−C),
α=−.8025, β=2.4934. Grid: 200001 uniform C∈[1/7,1] plus near
breakpoints1/7,1/3,2/5,1/2,3/5,1 at eps1e−7..5e−2.
Min margin φ−g = **0 at C=1** (both zero); no grid point with margin<−1e−9.
Interior tightest around C=.5/.6 with margin ~.0021–.0027; near C→1
g slope α+β=1.6909 and φ≈(1−C)|ln(1−C)| so margin positive; near1/7 margin
large (~1.37). High-accuracy formula matches prior phase; dense numeric
verification only, no interval/analytic certificate.

## 2. LP optimization of αβ

LP constraints over dense grid+breakpoints: α(−lnC_j)+β(1−C_j)≤φ(C_j).
- **Aggregate G LP** maximize Σ_crystals G = αΣEneg+βΣz−Σtarget over 14
  available crystals: **α=−1.05249250, β=2.81779217**; predicted sumG
  improvement; but a finer dense check found a tiny violation of
  g≤φ at C≈.606143 of **−4.54e−8**, so this exact LP point is **not strictly
  feasible** outside the coarse grid; not safe to quote as valid lower bound.
- **Minimax margin** LP over grid is degenerate because margin=0 at C=1
  for every αβ; returns α=1,β=0 with min margin0 and is not meaningful;
  exclude boundary or normalize needed. No rigorous optimal pair certified.
- Candidate is not aggregate-LP optimal; LP optimum moves toward larger
  β/slope, illustrating feasible-region boundary around C=.5–.6.

## 3. Known-crystal evaluation (G vs Rφ)

Using EC/R2/target from Phase32 `envelope_all.json` + n9 C1 from Phase48:
`Eneg=ΣE[−lnC_i]=R2+target`, `z=Σ(1−EC_i)`,
`G=α Eneg+β z−target`.
| crystal | G candidate | Rφ | margin Rφ−G |
|---|---:|---:|---:|
| H n3 | .151265960 | .152490663 | **.00122470** (min) |
| n9 3lines | .453797878 | .457471989 | .00367411 |
| n9 C1 Rφ-min | **.409825940** | **.429682791** | **.01985685** |
| n6 K* | .281680086 | .328194578 | .04651448 |
| n6 K | .270103357 | .328820051 | .05871669 |
| n9 K*+line | .432946064 | .480685241 | .04773919 |
| n9 K6+line | .421369324 | .481310714 | .05994139 |
| n9best | .423939780 | .516431575 | .09249179 |
| n12 K*+K* | .563360190 | .656389157 | .09302897 |
| n12 K6+K6 | .540206721 | .657640101 | .11743338 |
| n12 K6+K* | .551783458 | .657014629 | .10523117 |
| n15 K*+n9best | .705619879 | .844626153 | .13900628 |
| n15 K6+n9best | .694043139 | .845251625 | .15120848 |
| n15 K*+K*+line | .714626150 | .808879820 | .09425367 |

All G<Rφ; all margins positive; minimum `.0012247` at H n3, then n9 3lines
`.003674`, n9 C1 `.019857`. No G>Rφ; no valid lower bound >Rφ.
Aggregate-LP αβ gives higher G for several crystals (n9 C1 .398622 margin
.031061, H n3 G .152147 margin .000344) but tiny grid violation noted;
even if repaired by tiny inward scaling, still G<Rφ, no >Rφ bound.

## 4. Status / missing rigorous proof

g≤φ candidate holds on dense numeric grid but no exact interval/analytic
proof over all C; a tiny violation of aggregate-LP pair found on finer grid
means that pair is unsafe; candidate appears interior-feasible. No pair
gives G≥Rφ; G≤Rφ is expected because g≤φ pointwise (strict except at
C=1 where both0, finite probability C<1 everywhere except deterministic
levels which cancel). Missing: certified rational/interval proof of
feasibility and characterization of optimal αβ feasible region. No Rφ
counterexample; no unconditional Θ claim; EOH out of scope; corridor
unchanged.

## 5. Artifacts

* `scripts/01_primal_bound.py` → `outputs/primal_bound.json`, `.log`
Read-only inputs: Phase32 envelope_all EC/target, Phase48 C1 EC/values.
Only this member dir written; no pycache; no git.
