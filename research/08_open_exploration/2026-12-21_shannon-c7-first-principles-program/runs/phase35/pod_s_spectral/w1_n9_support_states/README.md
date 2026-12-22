# Phase 35 / Pod S / worker `c7-s-w1` — ALL conditional supports/nodes at n9 R2-shear baseline

**Write scope:** only `runs/phase35/pod_s_spectral/w1_n9_support_states/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Extracted **all 185 conditional trie nodes** of the n9 R2-shear baseline (K rows given, D=39, weights `W_d=u1^{wt}`) across levels i=0..8. Prefix u=d_<i, prefix mass/probability, support `S_i(u)⊂{0,1,6}`, conditional symbol weights/q, collision `C_i(u)`, `Y_i(u)=−ln C_i(u)`, and local gap 0 are saved per node. All per-level EC, μ, variance, κ3 and sums match known Phase32/Phase31/Phase33 values. Distinct support patterns under translation/negation are exactly: **singleton {0}, adjacent pair {−1,0}/{0,1}, gap-2 pair {−1,1}/{0,2}, contiguous triple {−1,0,1}**.

## 1. Node counts and support-class masses

Per-level node counts `[1,3,7,11,23,23,39,39,39]` (total185); match w3 num_prefixes. Actual support subsets observed are subsets of `{0,1,6}`: `{0,1,6}`, `{0,1}`, `{0,6}`, `{1,6}`, `{0}`, `{1}`, `{6}`. Under translation+negation (F7 dihedral) they collapse to 4 patterns above. Support cardinality masses:

| i | nodes | EC | μ | var | κ3 | mass s=1 | mass s=2 | mass s=3 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | .650216817 | .430449407 | 0 | 0 | 0 | 0 | 1 |
| 1 | 3 | .819798773 | .201015804 | .004798711 | .000480695 | 0 | .207041106 | .792958894 |
| 2 | 7 | .610892988 | .510114941 | .029922283 | −.012927570 | .100206040 | .171277985 | .728515975 |
| 3 | 11 | .818746807 | .200706920 | .001457489 | .000012313 | 0 | .463994162 | .536005838 |
| 4 | 23 | 1 | 0 | 0 | 0 | 1 | 0 | 0 |
| 5 | 23 | .735823056 | .313551502 | .012613254 | −.002744899 | .100206040 | .145620540 | .754173420 |
| 6 | 39 | 1 | 0 | 0 | 0 | 1 | 0 | 0 |
| 7 | 39 | 1 | 0 | 0 | 0 | 1 | 0 | 0 |
| 8 | 39 | 1 | 0 | 0 | 0 | 1 | 0 | 0 |

Sums: Σμ=**1.6558385738039127**, Σ−lnEC=1.6287252449370775, Σgaps=**0.0271133288668353**, R_J=**−.0208225700997318**, R2=**+.0062907587671035**; E[a]=2.8012439555457234, target1.6495478150368093, C_full=.1915275531742884, R_full=.0031757848687939. Matches w2/w5 Phase32/33.

## 2. Distinct support patterns and frequencies/masses

Global across all levels (node count, summed node probability mass over levels):

| normalized type | canonical | total count | total mass | levels present (counts) |
| :--- | :--- | ---: | ---: | :--- |
| singleton | {0} | **156** | **4.200412080** | i2(4),i4(23),i5(12),i6(39),i7(39),i8(39) |
| adjacent_pair | {0,1}~{−1,0} | **12** | **.616243729** | i2(2),i3(4),i5(6) |
| gap2_pair | {0,2}~{−1,1} | **8** | **.371690065** | i1(2),i3(6) |
| contiguous_triple | {0,1,2}~{−1,0,1} | **9** | **3.811654127** | i0(1),i1(1),i2(1),i3(1),i5(5) |

Per-level type details (count, mass, conditional mean C; exact C distributions in JSON):

| i | type | count | mass | mean C | C values (mass) |
| ---: | :--- | ---: | ---: | ---: | :--- |
| 0 | contiguous_triple | 1 | 1 | .650216817 | {.650216817:1} |
| 1 | contiguous_triple | 1 | .792958894 | .847369104 | {.847369104:.792958894} |
| 1 | gap2_pair | 2 | .207041106 | .714205544 | {.714205544:.207041106} |
| 2 | contiguous_triple | 1 | .728515975 | .576242440 | {.576242440:.728515975} |
| 2 | adjacent_pair | 2 | .171277985 | .530629349 | {.530629349:.171277985} |
| 2 | singleton | 4 | .100206040 | 1 | {1:.100206040} |
| 3 | contiguous_triple | 1 | .536005838 | .847321711 | {.847321711:.536005838} |
| 3 | adjacent_pair | 4 | .299345204 | .780326806 | {.780326806:.299345204} |
| 3 | gap2_pair | 6 | .164648958 | .795573430 | {.795573430:.164648958} |
| 4 | singleton | 23 | 1 | 1 | {1:1} |
| 5 | contiguous_triple | 5 | .754173420 | .719231803 | {.719231803:.754173420} |
| 5 | adjacent_pair | 6 | .145620540 | .639961283 | {.639961283:.145620540} |
| 5 | singleton | 12 | .100206040 | 1 | {1:.100206040} |
| 6–8 | singleton | 39 each | 1 each | 1 | {1:1} |

Actual (un-normalized) subsets and their counts/masses per level are in `levels[*].actual_supports`; all nodes with prefix u, S, q, C, Y are in `nodes`.

## 3. Interpretation

- All conditional supports are subsets of {0,±1}; no conditional support of size>3; the only size-3 support is the full contiguous triple `{−1,0,1}`. Size-2 supports are either adjacent (`{−1,0}`) or gap-2 (`{−1,1}` ↔ `{0,2}` under translation); no gap-3 pair occurs. Singletons dominate node count (156/185) and total mass across levels (4.20/9).
- Within each normalized type at a fixed level, C is constant (one C value per type in every table; C distribution given); node-level probability mass carries the variability. Deterministic singleton levels i4,i6,i7,i8 have C=1,Y=0. Global Jensen gap arises from mixing type probabilities across nodes; local node gap =0.
- Matches Phase32 w3 support classes/masses and Phase31/33 moments. No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_support_nodes.py` — exhaustive trie node enumeration, support canonicalization/classification, moments/verification (~0.03 s).
- `outputs/01_support_nodes.json` (all 185 nodes + per-level types/moments), `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
