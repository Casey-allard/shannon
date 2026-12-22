# Phase 36 submission — `c7-s-w1`: n21 7D direct-sum baselines + sampled order scan

**Scope:** Phase 36, Pod S, task-177. Write scope only this directory.
**Verdict:** four distinct n21 7D direct sums verified (|K|=823543, hitting0 bad, K∩B21={0}, D2187–4719, H−L21=2.058242447593166, exact P21). Baselines additive; lowest R2=.050201623218 positive; order samples lower Rphi but not R2; no R2/Rphi≤0. No finite-only Θ claim.

## 1. Baselines

| construction | D | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AB: n9bestR2²⊕L3 | 4563 | 6.366735874 | 3.749259677 | .015127378 | .039606070889 | .093832728623 | 1.185353812532 | .087602780826 |
| C: n12bestR2⊕n9bestR2 | 4719 | 5.932338884 | 3.493552636 | .016682672 | −.015467806188 | .050201623218 | 1.171275675179 | .099518007026 |
| D: n15best⊕n6bestR2 | 4719 | 5.932338884 | 3.493552636 | .016682672 | −.029714103487 | .050201623218 | 1.171275675179 | .099518007026 |
| E: seven_lines | 2187 | 5.349735590 | 3.150155913 | .017493293 | .568758477621 | .568758477621 | 1.067434640676 | .568758477621 |

AB expectation checks: R2=.012581517534+.081251211089=.093832728623; Rphi=1.032863149578+.152490662954=1.185353812532; RJ=−.041645140200+.081251211089=.039606070889; **Rfull=.006351569738+.081251211089=.087602780826** (assignment's .250105203 uses 3×line; direct verified value .087602781). C R2=.043910864451+.006290758767=.050201623218; D R2=.028246190993+.021955432225=.050201623218. E=7×H3 line values. Note (a)=(d) same construction.

## 2. Order scan (sampled, 17 eval/base)

| base | min R2 | min R_phi | min R_J | Rfull |
| :--- | ---: | ---: | ---: | ---: |
| AB | .093832729 | 1.115165026 | .039606071 | .087602781 |
| C | .050201623 | 1.164610847 | −.015467806 | .099518007 |
| D | .050201623 | 1.171275675 | −.029714103 | .099518007 |

Block interleavings+random perms+random swap probes; not exhaustive. No R2 drop, no R2/Rphi≤0; Rphi lowered for AB/C; Rfull/E/target invariant. No finite-only Θ claim.

## 3. Files

`scripts/01_n21_products.py` (~5.6 s), `scripts/02_order_scan.py` (~61 s); outputs `01_n21_products.json`, `02_order_scan.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.
