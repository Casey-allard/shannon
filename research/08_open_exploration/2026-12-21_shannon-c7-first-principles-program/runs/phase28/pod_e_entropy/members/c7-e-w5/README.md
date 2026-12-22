# c7-e-w5 — Phase 28: independent D-trie evaluator; n9 direct-sum R2/R_phi positive; H−L=6ln7−9lnθ

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-152`. **Harness PASS 3/3** (`outputs/ptc_phase28_report.json/.txt`).

## Independent D-trie evaluator (verified)
For uniform `p` on linear `K⊥`, `D=K⊥∩{0,±1}^n`, leaf weights `W_d/Z` (`W_d=u1^{wt(d)}`, `Z=ΣW_d`). The trie node masses give conditional collisions `C_i=Σ child mass²/parent mass²`; we compute `E C_i,E[−lnC_i],E[φ(C_i)]`, `Ea=Σp_d wt(d)`, target `Ea ln1/u`, `R2=ΣE[−lnC]−target`, `R_phi=ΣEφ−target`, `R_J=Σ−ln(E C_i)−target`, `C_full=Σp_d²`, `R_full=−lnC_full−target`. `m=Z/|K⊥|` matches `θ^-n` to `<1e−12` for all hitting K; known tensor additivity reproduced.

| K (n) | hitting | D size | R2 | R_phi | R_J | R_full |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: |
| lead K6 | yes | 13 | **.190253473025** | **.328820050559** | .105648766900 | −.065347000819 |
| K* K6 | yes | 11 | **.030747107975** | **.328194578472** | −.020398119960 | .048171111078 |
| H line (n3) | yes | 3 | **.081251211089** | **.152490662954** | .081251211089 | .081251211089 |
| n9 lead K6⊕H line | yes | 39 | **.271504684115** | **.481310713513** | .186899977988 | .015904210271 |
| n9 K*⊕H line | yes | 33 | **.111998319064** | **.480685241426** | .060853091129 | .129422322167 |
| n9 H³ | yes | 27 | **.243753633266** | **.457471988861** | .243753633266 | .243753633266 |

All values match known n6/direct-sum tensor-additive expectations (R2 sums: .190253473+.081251211=.271504684; .030747108+.081251211=.111998319; 3×.081251211=.243753633; R_phi .328820051+.152490663=.481310714; .328194578+.152490663=.480685241; 3×.152490663=.457471989). All hitting, rank correct, `K∩D_n={0}`, `m=θ^-n`.

## H−L at n9
`H(p)−L9=ln(7^6)−9lnθ=6ln7−9lnθ=0.882103906111` positive. `H−L` n6 `.588069270741`, n3 `.294034635370`; direct-sum `R_phi` below H−L. Identity verified.

## Phase-28 member audit
- **w2 `01_n9_hitting_scan.json`:** 5,064 hitting planes from 5,000 greedy attempts; `min_R2=.016867747180` (Hcube39, Ea2.801243956, Lambda.311249328, target1.649547815, C_full.191527553, R_full `.003175785>0`, R_J `−.00031568199<0`, R_phi `.519132699`); `min_R_phi=.432682737`; overall `min_R_full=−.077177145`; **no R2≤0 or R_phi≤0**. R_J negative again at n9 (min −.000315682); R_full negative elsewhere. These do not refute R2/R_phi positivity.
- **w4 `hitting3d_rtrie.json`:** 12 random n9 hitting planes; all R2 positive in `.135556655–.529991174`, R_phi positive in `.451954401–.760472522`; R_full negative on 11/12; `negative_R2=[]`, `negative_Rphi=[]`; D-trie numeric, not exhaustive. Known K6/K6* rows match ours.
- **w1/w3 outputs absent at harness run** (inventory logged; w4 log only besides JSON). No uncorroborated counterexample accepted. No R2/R_phi≤0 found in w2/w4 or our direct sums; no all-n proof of R2/R_phi positivity; R_J/R_full positivity already refuted at n6; no unconditional Θ; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase28_harness.py` (n12 D-trie omitted for speed; n6/n9 in report).
