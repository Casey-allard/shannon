# Phase 34 / Pod S / worker `c7-s-w1` — n18 D-trie evaluator + direct-sum baselines & order scan

**Write scope:** only `runs/phase34/pod_s_spectral/w1_n18_direct/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Implemented n18 product-box D evaluator and translation-invariant prefix-DP stats; verified **8 n=18 6D direct-sum hitting crystals**. All have |K|=7^6=117649 (117648 nonzero), **hitting {3,4}: 0 bad**, K∩B18={0}, |K⊥|=7^12=13,841,287,201, exact P18; D sizes 729–2197; H−L18=**1.7642078122227147**. Baselines are additive and match all expected values. Sampled order scans lower R_phi but **no R2 or R_phi≤0** found; R_J/Rfull negativity already known recurs. No finite-only Θ claim.

## 1. Baselines (`outputs/01_n18_products.json`, ~3 s)

All hitting checks bad=0, K∩B18 size1; D=K⊥∩{0,±1}^18 built by direct product box (components verified: D9best39,D9rphi41,D6lead13,D6bestR2 11,D6originalK*11,D3line3).

| n18 direct sum | D | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **n9bestR2⊕n9bestR2** | **1521** | 5.602487911 | 3.299095630 | .036682804 | **−.041645140200** | **.012581517534** | **1.032863149578** | **.006351569738** |
| n9bestR2⊕n9bestRphi | 1599 | 5.702531814 | 3.358007743 | .036368979 | .181807003038 | .267742246419 | .946114365938 | −.043968657652 |
| n9bestRphi⊕n9bestRphi | 1681 | 5.802575717 | 3.416919857 | .036057840 | .405259146275 | .522902975303 | .859365582298 | −.094288885041 |
| n6bestR2^⊕3 | 1331 | 5.311174673 | 3.127552157 | .037928006 | −.034706746030 | .065866296676 | .982266150585 | .144513333236 |
| n6lead^⊕3 | 2197 | 6.036861567 | 3.554882033 | .034775539 | .316946300698 | .570760419079 | .986460151678 | −.196041002454 |
| n12bestR2⊕n6bestR2 | 1331 | 5.311174673 | 3.127552157 | .037928006 | −.006214151431 | .065866296676 | .982266150585 | .144513333236 |
| n15bestR2⊕line | 1287 | 5.335883476 | 3.142102248 | .037828203 | .063106022945 | .109497402081 | .996344287938 | .132598107036 |
| six_lines | 729 | 4.585487779 | 2.700222282 | .041265456 | .487507266532 | .487507266532 | .914943977722 | .487507266532 |

**Validation:**
- n9bestR2⊕n9bestR2: R2=.012581517534207=2×.0062907587671028; Rphi1.032863149578010=2×.516431574789; D=39×39=1521; **matches lead expected**.
- n6bestR2 (rows order v1=[0,1,0,1,2,3],v2=[1,2,2,0,5,3]) R2=.021955432225 (×3=.065866296676); n12bestR2⊕n6bestR2 uses Phase29 K*⊕K* R2-min order [6,9,7,0,8,3,4,5,2,11,10,1] (R2=.043910864451 +.021955432225=.065866296676).
- n15bestR2 basis from Phase30 audit (D429) + line: R2=.028246190993+.081251211089=.109497402081; Rphi .843853624984+.152490662954=.996344287938.
- six_lines: 6× H3 line values (.081251211089,.152490662954,.081251211089,.081251211089).
- n9 bestRphi rows from Phase28/32: R2 .261451488, Rphi .429682791149; additive sums match table.

## 2. Sampled order/interleaving scan (`outputs/02_order_scan.json`, ~30 s)

Random block-preserving interleavings + random full coordinate permutations + random swap probes (not exhaustive 18!). Rfull/E[a]/C_full/target invariant under coordinate permutations by construction.

| base | n_eval | min R2 | min R_phi | min R_J (range sampled) | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: |
| n9bestR2⊕n9bestR2 | 51 | **.012581518** (no drop) | **.951903109** (down from1.032863150) | −.041645140 (same min) | .006351570 |
| n6bestR2^⊕3 | 25 | .065866297 (same) | .982266151 (same) | −.034706746 (same) | .144513333 |
| n12bestR2⊕n6bestR2 | 25 | .065866297 (same) | .982266151 (same) | **−.020460449** (lower) | .144513333 |
| n15bestR2⊕line | 25 | .109497402 (same) | **.964616144** (lower) | .063106023 (same) | .132598107 |

- For double n9bestR2, 51 sampled orders (15 block interleavings+15 random+2×20 swap probes) found **no R2 below .012581518**; R_phi improved to .951903109 but remains positive. All R2/Rphi sampled minima positive.
- R_J stays negative for double n9best, n6bestR2^3, n12bestR2⊕n6bestR2 (n12 base −.006214→probe −.020460); R_full is order-invariant and negative for n9rphi pair, n6lead^3 (not scanned but invariant).
- No R2≤0 or Rphi≤0 found; sampled search not exhaustive; no proof of universal positivity. No finite-only `Theta(C7)` claim.

## 3. Files/reproduce

- `scripts/01_n18_products.py` — product-box D, hitting verification, baseline stats (~3 s).
- `scripts/02_order_scan.py` — sampled interleavings/random/swap probes (~30 s).
- `outputs/01_n18_products.json`, `02_order_scan.json`, `summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
