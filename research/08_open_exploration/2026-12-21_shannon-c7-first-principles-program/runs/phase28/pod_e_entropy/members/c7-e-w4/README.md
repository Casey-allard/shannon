# c7-e-w4 — Phase 28: D-trie R2/Rφ; randomized 3D hitting planes in F7^9; no R2/Rφ≤0

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 28; same roster) |
| Target | D-trie prefix DP for uniform K⊥; verify n6 K/K* and n9 direct sums; randomized/structured search for 3D hitting K≤F7^9; seek R2≤0 or Rφ≤0 |
| Status | **No R2≤0 or Rφ≤0 among all evaluated crystals.** Verified n6 K/K* exactly; n9 direct sums (K6⊕line, K*⊕line, line³) positive; **12 random 3D hitting planes found and evaluated: R2 min .13555665, Rφ min .45195440 (plane7); all positive.** R_full is negative on n6 K (−.065347) and on 11/12 random n9 planes (min −.07717714), so R_full positivity is also false at n9; R2/Rφ survive. Lead reports w2 min R2 .0168677 / min Rφ .4326827 (different wider scan; recorded). EOH out of scope; corridor unchanged. |

## 1. D-trie translation-invariant evaluator

For uniform p on linear K⊥, `D=K⊥∩{0,±1}^n`; row
`K_x(x+d)=W_d/Z`, `W_d=u1^{wt(d)}`, `Z=Σ_{d∈D}W_d`, `m=Z/|K⊥|`,
`C_full=Σ_{d∈D}W_{u1²}(d)/(|K⊥|²m²)`, `E[a]=Σ W_d wt(d)/Z`.
Prefix distribution over d has leaf weights `W_d/Z`; collisions `C_i` are
identical for all x; conditional prefix masses from D-trie give
`R2=ΣE[−lnC_i]−target`, `Rφ=ΣEφ(C_i)−target`, `target=E[a]ln(1/u1)`.
`scripts/01_hitting3d_rtrie.py`. `D_size` small: K6 13, K* 11, n9 direct sums
27–39, random planes 33–43. Verified n6 K: `Rfull=−.065347000818`,
`R2=.190253473026`, `Rφ=.328820050559`; K*: `R2=.030747107975`,
`Rφ=.328194578473`, `Rfull=.048171111079`, matching Phase-27 synthesis.

## 2. n9 direct-sum / extension checks (all positive)

| construction | D size | R_full | R2 | Rφ |
|---|---:|---:|---:|---:|
| K6⊕line0/line1 (H line) | 39 | +.015904210 | .271504684 | .481310714 |
| **K\*⊕line0/line1** | 33 | +.129422322 | **.111998319** | **.480685241** |
| 3×line0/line1 (H-like blocks) | 27 | +.243753633 | .243753633 | .457471989 |

All hitting true, m=θ^-9 (uniform K⊥ size117649); K*⊕line gives the lowest
n9 direct-sum R2 (`~.112`) and Rφ (`~.4807`), still far above zero. K* itself
(n6) has the lowest observed R2 `.030747` / Rφ `.328195`; K6 has lower Rφ
`.328195` vs? (K6 .328820); K* minimum R2/Rφ. Lead w2 reports an even lower
R2 `.0168677` and min Rφ `.4326827` from a wider scan (recorded, not
independently recomputed here).

## 3. Random 3D hitting planes K≤F7^9

Representation: 9 nonzero linear forms `l_i∈(F7³)^*`; K={ (l_1(x),…,l_9(x)) }.
Hitting condition = every nonzero x∈F7³ covered by some `l_i(x)∈{3,4}`;
checked explicitly. Randomized set-cover search found **12 distinct hitting
planes in 12 trials** (~22 s) — not exhaustive. For each, basis = columns
`L e_j`, D-trie evaluated:
| plane | D size | R_full | R2 | Rφ |
|---|---:|---:|---:|---:|
| rand1 | 41 | −.059853781 | .342842503 | .695520461 |
| rand2 | 41 | −.026879713 | .262203829 | .643235302 |
| rand3 | 41 | −.026879713 | .232639045 | .577109479 |
| rand4 | 43 | −.077177145 | .529991174 | .731915178 |
| rand5 | 43 | −.077177145 | .396317006 | .625247426 |
| rand6 | 41 | −.026879713 | .277730530 | .617030178 |
| rand7 | 41 | −.026879713 | .135556655 | .451954401 |
| rand8 | 41 | −.026879713 | .317002482 | .667286613 |
| rand9 | 33 | +.067908218 | .504191242 | .760472522 |
| rand10 | 43 | −.077177145 | .410403238 | .698631915 |
| rand11 | 41 | −.059853781 | .335793038 | .653617228 |
| rand12 | 41 | −.026879713 | .232639045 | .577109479 |
All R2>0 (min .135556655 at rand7), Rφ>0 (min .451954401 at rand7).
**11/12 have R_full<0, minimum −.077177145** (rand4/5/10), lower than n6 K;
so R_full positivity is false at n9 too. No R2≤0/Rφ≤0.

## 4. Coverage / status

Searched: 2 n6 crystals, 6 n9 direct-sum variants (K6⊕line, K*⊕line, line³
two line choices each), and 12 randomized hitting 3D planes; D-trie
evaluator exact up to floating; random set-cover search finds hitting planes
readily but not classified/exhaustive (12 distinct only). Lead w2 wider scan
min R2=.0168677 and min Rφ=.4326827 reported; no negative R2/Rφ found in our
independent set. R_full (and R_J on K*) are refuted as universal positivity
targets at u1 face crystals; **R2 and Rφ remain positive at every evaluated
crystal** (`R2≤Rφ≤H−L` valid; min R2 .030747 at n6 K*, min Rφ .328195 at n6
K*; n9 min R2 .135557 / Rφ .451954 among random planes). No unconditional Θ
claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_hitting3d_rtrie.py` → `outputs/hitting3d_rtrie.json`, `.log`
Read-only inputs: Phase-27 K/K* bases and values, prior briefs. Only this
member dir written; no pycache; no git.
