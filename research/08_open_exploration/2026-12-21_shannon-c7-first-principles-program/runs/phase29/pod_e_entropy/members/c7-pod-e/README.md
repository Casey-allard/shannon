# c7-pod-e — Phase 29 lead (n12 4D hitting-plane search: R2/R_phi positive; no n12 improvement; n12 best Rphi .6160714; saved min R2 .0614942)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-155` · **Phase:** 29 (goal round 28)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-155; created phase-29 dir + `PHASE29_BRIEF.md`; reactivated
   same five workers to search 4D hitting K≤F7^12 and compute R2/R_phi via D-trie.
2. w2 expanded scan 712 n12 hitting 4D K (4 direct n6 sums+8 Pod S
   n9shear⊕n3-line+700 greedy covers; Hcube103–171): no R2≤0/no Rphi≤0.
   Saved min R2 `+.061494215949902` at K*⊕K* D121 (R_phi .656389156946,
   R_J −.040796239919, R_full .096342222157); overall **min Rphi
   `+.616071422755` at greedy_334** Hcube123 R2 .27894357714.
3. w4 14 independent random n12 planes R2 .297243044–.737302637, Rphi
   .735546059–1.042555668 all positive; Rfull negative 13/14. Partial shear
   search up to340 shears evaluated, running min R2 `+.0527025402` positive
   (not saved labelled JSON); full n9+n3/n6⊕n6 twists unfinished.
4. w1/w5 direct sums verified additive: K6⊕K6 .380506946/.657640101;
   K*⊕K* .061494216/.656389157; K6⊕K* .221000581/.657014629;
   n9shear⊕L3 .087541970/.668922238; H−L 8ln7−12lnθ=1.176138541482.
   w3 PG(3,7)/twist theory; 1500 random shears K6+K6 min R2 .383634; K6+line+
   line160 shears min .324598; none negative. w5 PTC PASS3/3 docs present.
5. Compared n9 shear baseline R2 .006290758767/Rphi .429682791: **no n12 value
   beats n9**; n12 best R2 .0527025402 (partial)/.06149421595(saved) > .00629;
   n12 best Rphi .616071423 > .429683. R2 margin at n9 tiny .00629, Rphi robust.
6. Synthesized `PHASE29_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase29_summary.json`.

## Outcome

- **n12 search: no R2/Rphi≤0; all positive; R_J/R_full negative relaxations
  only; no n12 improvement; coverage limited; no all-n proof.**
- Missing R2/Rphi≥c n or true gap; no invalid support-E L; no unconditional
  Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase29_summary.json`.
Root: `PHASE29_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE29_BRIEF.md`.
