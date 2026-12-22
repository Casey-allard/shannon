# c7-e-w5 — Phase 49: trie extraction across six Rφ minimizers; four support shapes closed, probability-pattern states not four; per-type contributions

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-215`. **Harness PASS 4/4** (`outputs/ptc_phase49_report.json/.txt`).

## Independent trie extraction and minimizer values (verified)
| minimizer | D | nodes | R2 | R_phi | shapes (triple/single/adjacent/gap2) |
| :--- | ---: | ---: | ---: | ---: | :--- |
| n6 Rφ-min | 11 | 46 | .171954789950 | **.296847404346** | 4/40/2/0 |
| n9 C1 Rφ-min | 41 | 243 | .261451487651 | **.429682791149** | 15/218/4/6 |
| n9best (cross-check) | 39 | 185 | .006290758767 | .516431574789 | 9/156/12/8 |
| n12 Rφ-best D141 | 141 | 1,090 | .341589235681 | **.569253308209** | 50/1000/8/32 |
| n15 n6min⊕n9C1 | 451 | 2,719 | .433406277601 | **.726530195485** | 169/2438/46/66 |
| n18 n9C1² | 1,681 | 10,206 | .522902975303 | **.859365582278** | 630/9156/168/252 |
| n21 n9C1²⊕line | 5,043 | 21,973 | .604154186392 | **1.011856245252** | 2311/19242/168/252 |

Values match known to `<5e−12` (Rφ) and `<5e−13` (R2). n9best support census exactly reproduces Phase35: 9 triple/156 singleton/12 adjacent/8 gap2, 185 nodes.

## Support shapes, transitions, closure
Shapes on next-symbol supports: **singleton** size1; **adjacent_pair** {0,±1}-type size2 with gap1; **gap2_pair** {−1,1} size2 gap2; **triple** {−1,0,1}. Every conditional support in all six minimizers is one of these four; **support-shape transition graph is closed** (no new shape); union transitions include: triple→{triple,singleton,adjacent,gap2}; singleton→{singleton,triple,gap2,adjacent}; adjacent→{singleton}; gap2→{singleton} (per-crystal details in report). Closure is largely automatic: any nonempty subset of {−1,0,1} is one of four normalized shapes.

**Important distinction:** four shapes are support shapes only. Exact probability patterns `(assigned probabilities)` are many: distinct per-crystal pattern counts n6 triple4/single3/adj2; n9 C1 triple15/single3/adj2/gap2 5; n12 triple38/single3/adj8/gap2 11; n15 triple19/single3/adj2/gap2 5; n18 triple15/single3/adj2/gap2 5; n21 triple17/single3/adj2/gap2 5. **Four probability states are not closed; w2 finds 30 global pattern states / 75 transitions with observed closure inside that larger union.** No finite four-state probability/KKT closure established.

## Per-type Rφ contributions (Σ mass·φ(C); singleton C=1 contributes 0)
| minimizer | triple | singleton | adjacent_pair | gap2_pair | Eφ total |
| :--- | ---: | ---: | ---: | ---: | ---: |
| n6 | 1.232611 | 0 | .106754 | 0 | 1.339365 |
| n9 C1 | 1.971019 | 0 | .087104 | .080019 | 2.138142 |
| n12 | 2.678312 | 0 | .021327 | .114525 | 2.814164 |
| n15 | 3.203630 | 0 | .193858 | .080019 | 3.477507 |
| n18 | 3.942038 | 0 | .174209 | .160038 | 4.276285 |
| n21 | 4.544566 | 0 | .174209 | .160038 | 4.878813 |

Triple nodes dominate Rφ; singleton contributes zero; target subtraction gives Rφ. (Full per-level/per-shape counts/Eneg/EC are in report JSON.)

## Audit
- **w1 `rphi_trie_extract.json`:** valid; all six Rφ/D/rows_count match independent tries exactly (n6 46, n9 243, n12 1090, n15 2719, n18 10206, n21 21973); depth stats/per-type contributions present. Note w1 n6 K is RREF equivalent to orbit rows; values agree.
- **w2 `01_shapes.json`:** valid; Rφ values match; 30 global `(support, probability)` states, 75 transitions, every transition inside the union; support closure observed. Four support shapes ≠ four probability states; no overclaim.
- **w3 `01_closure_theory.json`:** theory only; defines reachable-state support closure, probability-pattern closure, per-type/cycle accounting; explicitly **no extraction/closure yes-no/numerical claim**; criteria correct; no overclaim.
- **w4 `support_trie.json`:** **partial**: closure_shapes True on available crystals only; explicitly missing n12 D141,n18,n21 and n6 Rφ-min orbit; tested n6 K/K* (Rφ .32882) not the n6 Rφ-min `.296847`; only partial coverage, no full closure claim, no overclaim.
- **No all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.**

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase49_harness.py`.
