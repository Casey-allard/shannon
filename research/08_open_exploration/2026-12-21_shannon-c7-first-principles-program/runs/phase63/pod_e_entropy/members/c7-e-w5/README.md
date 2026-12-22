# c7-e-w5 — Phase 63: independent full tensor-product audit; new n15/n18/n21/n24 Rφ records verified; w3 rank labels flagged

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-248`. **Harness PASS 5/5** (`outputs/ptc_phase63_report.json/.txt`).

## Factors verified independently (exact D-trie/brute hitting)
- **n12 D153 newest:** rank4,bad0/2400,D153,Rφ `.5590882802896195`,R2 `.3340663669789712`,RJ `.25179456745263584`,Rfull `−.14440468029020392`.
- **n3 line L=(1,2,3):** rank1,bad0,D3,Rφ `.1524906629536505`,R2 `.08125121108865302`,RJ `.08125121108865302`,Rfull `.08125121108865302`.
- **n6 Rφ-min** K=`[[1,0,3,4,6,2],[0,1,0,3,2,0]]`: **rank2** (NOT rank3), bad0,D11,Rφ `.29684740434135826`,R2 `.17195478994956326`,RJ `.14589101945006488`,Rfull `.04817111107854677`.
- **n9 C1:** rank3,bad0,D41,Rφ `.4296827911491299`,R2 `.26145148765148063`,RJ `.20262957313767083`,Rfull `−.04714444252055738`.

## Full product records — independent D = D1×D2 leaf-list, exact scalar φ trie, brute hitting all nonzero codewords
| product | rank | D | brute hitting bad | R2 | **Rφ** | RJ | Rfull |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **n15 = D153×line** | 5 | 459 | 0/16806 | .415317578067622 | **.711578943243270** | .333045778541288 | −.063153469201549 |
| **n18 = D153×K6min** | **6** | 1683 | 0/117648 | .506021156928545 | **.855935684630986** | .397685586902668 | −.096233569211657 |
| **n21 = D153×C1** | 7 | 6273 | 0/823542 | .595517854630615 | **.988771071438880** | .454424140589980 | −.191549122810752 |
| **n24 = D153²** | 8 | 23409 | 0/5764800 | .668132733957696 | **1.118176560579063** | .503589134906267 | −.288809360580319 |
| n24 = n15×C1 | 8 | 18819 | 0/5764800 | .676769065718956 | 1.141261734392304 | .535675351679497 | −.110297911722022 |
| n24 = D153×K6min² | 8 | 18513 | 0/5764800 | .677975946877941 | 1.152783088972236 | .543576606353143 | −.048062458133034 |
| n24 = K6min⁴ | 8 | 14641 | 0/5764800 | .687819159798148 | 1.187389617365368 | .583564077800535 | .192684444314247 |

- Additivity exact for contiguous products: R2/Rφ/RJ/Rfull = sums of factor values. **n18 rank = 4+2 = 6, NOT 7 as brief expected** (K6 Rφ-min is rank2); all n24 candidates rank8 (not10/12). D product sizes exact; Z products exact; all hitting brute bad0.
- **New records:** n15 `.711578943243270` beats old `.721743971163` by `.010165027920`; n18 `.855935684630986` beats old `.859365582298` by `.003429897667`; n21 `.988771071438880` beats old absolute `.998936099358` by `.010165027919`; **n24 best additive = D153² `.1.118176560579063`** (beats n15×C1 `.1.141261734392`, D153×K6min² `.1.152783088972`, K6min⁴ `.1.187389617365`). All positive; above n9 `.429682791149`; no Rφ≤0/negative R2.

## Member audit
- **w1 `tensor_products.json`:** valid; explicitly notes K6 rank2 so n18 rank6 not7, n24 options rank8; product Rφ/R2/RJ/Rfull match independent `<1e−10`; improvement summary correct.
- **w2 `01_tensor_products.json`:** valid ranks5,6,7,8, D459,1683,6273,23409; values match `<1e−10`; `hitting_structural` string present; **minor flag:** `additivity` dict is empty `{}` (not populated), no numeric error; timing1.26s.
- **w3 `01_tensor_theory.json`:** theory/additivity main values correct (n15 `.7115789432436`, n18 `.8559356846310`, n21 `.9887710714388`, n24 D153² `1.1181765605792`), **BUT rank labels wrong:** n6 rank3 reported vs actual **2**; n18 rank7 vs actual **6**; n24 n12×K6min² rank10 vs actual **8**; K6min⁴ rank12 vs actual **8**; other n24 alternative ranks also suspect (e.g. n12×K6min²+line2 reported9). **Use w1/w2/w4/w5 ranks; w3 ranks flagged.** Additive Rφ/R2 scalar values are unaffected by rank mislabel.
- **w4 `products.json`:** valid factor ranks D1534,L1,K6min2,C1 3; product ranks5,6,7,8 and n24 alternatives rank8; values match `<1e−10`; w4 did not run full product D-trie (additive theorem/rank/D theory only) — our independent full product D-trie + brute hitting confirms its values; no overclaim.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase63_harness.py`.
