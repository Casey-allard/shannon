# Phase 36 / Pod S / worker `c7-s-w1` — n21 7D direct-sum baselines + sampled order scan

**Write scope:** only `runs/phase36/pod_s_spectral/w1_n21_direct/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Verified four distinct n=21 7D direct-sum constructions (dim=k=7 tight; |K|=7^7=823543, nonzero823542, **hitting {3,4}: 0 bad**, K∩B21={0}, |K⊥|=7^14, exact P21); H−L21=**2.058242447593166**. Baselines additive and match expected R2/Rphi/RJ; D sizes 2187–4719. **Lowest n21 baseline R2 = .050201623218** (n12bestR2⊕n9bestR2 and n15best⊕n6bestR2), still positive and above n9 R2 .006290759. Sampled order scans lower R_phi but leave R2 unchanged at baseline; all R2/Rphi positive. No finite-only `Theta(C7)` claim.

**Rfull arithmetic note:** For n9bestR2²⊕L3, direct computed Rfull=**.087602780826** = n9best² Rfull .006351569738 + one line Rfull .081251211089. The assignment's `.250105203` uses 3×line (.243753633), inconsistent with a single L3 block and with direct evaluation; additive with one line is .087602781. R_J direct = **.039606070889** = −.041645140200 + .081251211089.

## 1. Baselines (`outputs/01_n21_products.json`, ~5.6 s)

Component Ds: D9best39, D6bestR2 11, D6origK*11, D3line3, D12order121, D15best429.

| construction | D | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **AB: n9bestR2⊕n9bestR2⊕L3** | **4563** | 6.366735874 | 3.749259677 | .015127378 | **.039606070889** | **.093832728623** | **1.185353812532** | **.087602780826** |
| **C: n12bestR2⊕n9bestR2** | **4719** | 5.932338884 | 3.493552636 | .016682672 | **−.015467806188** | **.050201623218** | **1.171275675179** | **.099518007026** |
| **D: n15best⊕n6bestR2** | **4719** | 5.932338884 | 3.493552636 | .016682672 | **−.029714103487** | **.050201623218** | **1.171275675179** | **.099518007026** |
| E: seven_lines | 2187 | 5.349735590 | 3.150155913 | .017493293 | .568758477621 | .568758477621 | 1.067434640676 | .568758477621 |

- AB expected matches: R2=.012581517534+.081251211089=**+.093832728623**; Rphi=1.032863149578+.152490662954=**1.185353812532**; RJ=−.041645140200+.081251211089=**+.039606070889**; Rfull=.006351569738+.081251211089=**.087602780826**.
- C expected: R2=.043910864451+.006290758767=**+.050201623218**; Rfull additive; D expected: R2=.028246190993+.021955432225=**+.050201623218** (same R2/Rphi/Rfull values as C).
- E seven lines: 7×H3 line values: R2/RJ/Rfull=7×.081251211089=.568758477621; Rphi=7×.152490662954=1.067434640676.
- Note (a) and (d) in assignment are the same tensor construction (n9bestR2² plus one line) split differently; recorded once as AB and aliased d; direct stats identical.

## 2. Sampled order/interleaving scan (`outputs/02_order_scan.json`, ~61 s)

17 evaluations per lowest base (identity +6 random block-preserving interleavings +6 random full perms + up to2×4 random swap probes from best R2). Not exhaustive 21!. Rfull/E[a]/C_full/target invariant.

| base | n_eval | min R2 | min R_phi | min R_J | R_full invariant |
| :--- | ---: | ---: | ---: | ---: | ---: |
| AB n9bestR2²⊕L3 | 17 | .093832729 (no drop) | **1.115165026** (down from1.185353813) | .039606071 (same min) | .087602781 |
| C n12bestR2⊕n9bestR2 | 17 | .050201623 (no drop) | **1.164610847** (down from1.171275675) | −.015467806 (same min) | .099518007 |
| D n15best⊕n6bestR2 | 17 | .050201623 (no drop) | 1.171275675 (same) | −.029714103 (same min) | .099518007 |

- No R2 below baseline found in sampled orders; no R2≤0 or Rphi≤0. R_J negative for C and D; R_full positive for all n21 direct sums including seven lines. R_phi lowered by interleaving for AB/C but remains positive (~1.1).
- Sampled scan is not exhaustive; no all-order or all-crystal proof. No finite-only `Theta(C7)` claim; corridor unchanged.

## 3. Files/reproduce

- `scripts/01_n21_products.py` — hitting verify all7^7 words, product-box D, baselines (~5.6 s).
- `scripts/02_order_scan.py` — sampled interleavings/random/swap probes (~61 s).
- `outputs/01_n21_products.json`, `02_order_scan.json`, `summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
