# Phase 35 submission — `c7-s-w1`: ALL n9 conditional support nodes/types

**Scope:** Phase 35, Pod S, task-174. Write scope only this directory.
**Verdict:** All 185 trie nodes / conditional supports extracted for n9 R2 shear baseline (D39). Four normalized support patterns: singleton {0}, adjacent pair {−1,0}, gap2 pair {−1,1}/{0,2}, contiguous triple {−1,0,1}. Moments/EC match known; no finite-only Θ claim.

## 1. Node/moment summary

Node counts per level `[1,3,7,11,23,23,39,39,39]` total185 (matches w3 num_prefixes). Support cardinality masses and EC/μ/var/κ3:

| i | nodes | EC | μ | var | κ3 | mass s1/s2/s3 |
| ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| 0 | 1 | .650216817 | .430449407 | 0 | 0 | 0/0/1 |
| 1 | 3 | .819798773 | .201015804 | .004798711 | .000480695 | 0/.207041106/.792958894 |
| 2 | 7 | .610892988 | .510114941 | .029922283 | −.012927570 | .100206040/.171277985/.728515975 |
| 3 | 11 | .818746807 | .200706920 | .001457489 | .000012313 | 0/.463994162/.536005838 |
| 4 | 23 | 1 | 0 | 0 | 0 | 1/0/0 |
| 5 | 23 | .735823056 | .313551502 | .012613254 | −.002744899 | .100206040/.145620540/.754173420 |
| 6–8 | 39 each | 1 | 0 | 0 | 0 | 1/0/0 |

Σμ=1.6558385738039127; Σgaps=.0271133288668353; R_J=−.0208225700997318; R2=+.0062907587671035; E[a]=2.8012439555457234; target=1.6495478150368093; C_full=.1915275531742884; R_full=.0031757848687939. Matches Phase31/32/33.

## 2. Support patterns (global)

| type | canonical | count | total mass | levels(count) |
| :--- | :--- | ---: | ---: | :--- |
| singleton | {0} | 156 | 4.200412080 | i2(4),i4(23),i5(12),i6(39),i7(39),i8(39) |
| adjacent_pair | {0,1}~{−1,0} | 12 | .616243729 | i2(2),i3(4),i5(6) |
| gap2_pair | {0,2}~{−1,1} | 8 | .371690065 | i1(2),i3(6) |
| contiguous_triple | {0,1,2}~{−1,0,1} | 9 | 3.811654127 | i0(1),i1(1),i2(1),i3(1),i5(5) |

Actual raw support subsets are subsets of {0,1,6}: {0,1,6},{0,1},{0,6},{1,6},{0},{1},{6}; all per-level counts/masses in JSON. Per-level type table: i0 triple C.650216817 mass1; i1 triple C.847369104 mass.792959, gap2 C.714205544 mass.207041; i2 triple C.576242440 mass.728516, adjacent C.530629349 mass.171278, singleton C1 mass.100206; i3 triple C.847321711 mass.536006, adjacent C.780326806 mass.299345, gap2 C.795573430 mass.164649; i4 singleton C1 mass1; i5 triple C.719231803 mass.754173, adjacent C.639961283 mass.145621, singleton mass.100206; i6–8 singleton all. Within each (level,type) C is constant; node-level data contain exact prefix/support/q/C/Y/mass.

## 3. Files

`scripts/01_support_nodes.py` (~0.03 s); outputs `01_support_nodes.json` (185 nodes + levels/types), `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
