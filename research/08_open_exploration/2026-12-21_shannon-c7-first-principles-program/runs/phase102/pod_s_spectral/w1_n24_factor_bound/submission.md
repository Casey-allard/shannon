# Phase 102 submission — `c7-s-w1`: B=n24new factor decomposition + rigorous rank1 full-gain no-go

**Scope:** Phase 102, Pod S. Write scope only this directory.
**Verdict:** Factor verified D24new=A n21×B n3: first3 y=0 rows7721 coset0, y=± rows7517 each cosets±t*, Z=7.832192218161073+2×1.338640611897765=10.509473441956604; probs .74525068,.12737466. Search coords24 best e13 P1 .4968534945908412; weight2 1656 exhaustive best P1 .49845663482408953 (exact .49845663482408279) still <p* .5260475418008436 by .027590907; random200+SA6000 no higher; best cost coord j13 .9466020152669392 >Effstar .9465846349920455 by1.738e−5. Exact global P1max open; no rigorous global P1 upper <p* claimed; no counterexample. RIGOROUS rank1 full-gain no-go: Pbad_max=.003573815102277495; wt≤5 rows23 forced {0,±1}; basis8 wt≤5 values6561→3213 survive; 4 wt6 bases at most1 bad 513 patterns →30165 survivors; all wt7 49 extensions prune→8431 full-tested; 41 qualified bad≤Pbad_max; max P1 .4968534945908412, min cost .9466020152669392 >Effstar +1.738027489e−5; 5.81s. Exact Decimal coord P1 .49685349459083358648,cost .946602015266929349,Effstar .946584634992051886,diff .000017380274877463. No rank1 map beats gamma; no new record; recurrence-only; no Θ overclaim. Final02 valid1.4KB (intermediate 31-byte state fixed).

## 1. Files

`scripts/{01_search_B24.py,02_forced_rank1_enum.py,03_exact_decimal.py}`; outputs `{01_search_B24.json,02_forced_rank1_enum.json,03_exact_decimal.json,forced_enum.log,summary.json}`; README/submission. No files outside scope; no __pycache__.
