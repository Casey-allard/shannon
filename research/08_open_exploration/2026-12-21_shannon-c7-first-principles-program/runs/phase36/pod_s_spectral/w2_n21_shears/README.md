# w2_n21_shears — Phase 36 (complete search outputs; fallback docs)

Worker w2 scripts `01_setup_bench.py`,`02_search_shears.py`; outputs
`search.log`, `02_search_shears.json` (and any 03 files present). Five K18 keys,
926 evaluations total (303+244+107+165+107; sparse support<=2+random+hillclimb;
not exhaustive117649 s/key). Baselines and best values are in top-level
PHASE36_RESULTS.md §2 and `02_search_shears.json`. Global best shear R2
.12126817400090761 (key4 n6bestR2⊕n9bestR2⊕line,s[1,5,0,0,0,0],D4563,Rphi
1.157844119309,RJ.040227680418,Rfull+.067322318160); global best Rphi
1.0539522456709673 (key2 n6bestR2⊕n9bestRphi⊕line,s[0,0,0,0,0,5],D4961,R2
.455361709827). No R2/Rphi<=0; no shear beat direct best R2 .050201623218;
w2 witnesses hitting verified by w2 only. w2 did not write separate
README/submission before wrap; this fallback records results.
