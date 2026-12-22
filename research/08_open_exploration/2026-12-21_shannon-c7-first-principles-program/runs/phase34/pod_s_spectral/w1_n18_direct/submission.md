# Phase 34 submission — `c7-s-w1`: n18 D-trie direct-sum baselines + order scan

**Scope:** Phase 34, Pod S, task-171. Write scope only this directory.
**Verdict:** 8 n18 6D direct-sum hitting crystals verified (|K|=117649, hitting0 bad, K∩B18={0}, D729–2197, H−L18=1.7642078122227147, exact P18). Baselines additive/matched expected. Sampled order scans lower Rphi but all R2/Rphi positive; no R2/Rphi≤0. No finite-only Θ claim.

## 1. Baselines

| n18 direct sum | D | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| n9bestR2⊕n9bestR2 | 1521 | 5.602487911 | 3.299095630 | .036682804 | −.041645140200 | .012581517534 | 1.032863149578 | .006351569738 |
| n9bestR2⊕n9bestRphi | 1599 | 5.702531814 | 3.358007743 | .036368979 | .181807003038 | .267742246419 | .946114365938 | −.043968657652 |
| n9bestRphi⊕n9bestRphi | 1681 | 5.802575717 | 3.416919857 | .036057840 | .405259146275 | .522902975303 | .859365582298 | −.094288885041 |
| n6bestR2^⊕3 | 1331 | 5.311174673 | 3.127552157 | .037928006 | −.034706746030 | .065866296676 | .982266150585 | .144513333236 |
| n6lead^⊕3 | 2197 | 6.036861567 | 3.554882033 | .034775539 | .316946300698 | .570760419079 | .986460151678 | −.196041002454 |
| n12bestR2⊕n6bestR2 | 1331 | 5.311174673 | 3.127552157 | .037928006 | −.006214151431 | .065866296676 | .982266150585 | .144513333236 |
| n15bestR2⊕line | 1287 | 5.335883476 | 3.142102248 | .037828203 | .063106022945 | .109497402081 | .996344287938 | .132598107036 |
| six_lines | 729 | 4.585487779 | 2.700222282 | .041265456 | .487507266532 | .487507266532 | .914943977722 | .487507266532 |

Validation: double n9best D1521 R2=.012581517534207=2×.006290758767103, Rphi1.032863149578010=2×.516431574789; n6bestR2^3=.065866296676; n12bestR2(order[6,9,7,0,8,3,4,5,2,11,10,1])+n6bestR2=.043910864451+.021955432225=.065866296676; n15bestR2⊕line=.028246190993+.081251211089=.109497402081; six_lines additive H3 values.

## 2. Sampled order/interleaving scan

| base | n_eval | min R2 | min R_phi | min R_J | R_full invariant |
| :--- | ---: | ---: | ---: | ---: | ---: |
| n9bestR2⊕n9bestR2 | 51 | .012581518 | .951903109 | −.041645140 | .006351570 |
| n6bestR2^⊕3 | 25 | .065866297 | .982266151 | −.034706746 | .144513333 |
| n12bestR2⊕n6bestR2 | 25 | .065866297 | .982266151 | −.020460449 | .144513333 |
| n15bestR2⊕line | 25 | .109497402 | .964616144 | .063106023 | .132598107 |

Block interleavings + random full perms + random swap probes; not exhaustive. No R2 below double baseline .012581518; Rphi drops to .951903109 (double) and .964616144 (n15+line) but positive. R_J negative for double n9best, n6bestR2^3, n12+n6; Rfull negative for n9rphi pair/n6lead^3; no R2/Rphi≤0. No finite-only Θ claim.

## 3. Files

`scripts/01_n18_products.py` (~3 s), `scripts/02_order_scan.py` (~30 s); outputs `01_n18_products.json`, `02_order_scan.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.
