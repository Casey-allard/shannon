# Phase 94 submission — PARTIAL n30 probes: no lower in262 accepted edits

**Worker:** c7-s-w2 (timeline solve-phase94).

## Correct baseline verified before search
K21 from Phase91 w1 `n21_current_D7721.K_rows`; K9 Kopt A. Factor MITM D21=7721,
D9=47: **D362887,rank10,Z18.922399020411333,Rphi1.3658630973862758,
R2.7463355729893884,RJ.5033783210050415** (assignment1.365863097384830;
1.45e−12 float). **C++ bitset MITM hitmitm full hitting all282,475,248 nonzero:
TOTALBAD0 in0.15s** (baseline). No wrong-seed run this phase.

## Partial completed: block-preserving n21 single-entry
Exhaustive882 in n21 block /1800 all single-entry. Budget52.1s: **262 accepted
(rank7+factor hitting) edits fully evaluated via full factor MITM D21 rebuild+
additive stats; D30 range290977–407443; lower_count0.** NOT exhaustive; loop
stopped mid-set; attempted count not incremented separately.
Best Rphi1.3658630973862749 at D362887 vs baseline1.3658630973862758 (−9e−16
rounding tie, NOT genuine); validated rank10, full K30 hitting TOTALBAD0.
BestR2 .6230408115140917 at D294831,Rphi1.422988614692471,RJ.4177659626678556;
bestRJ .4137057798464274 at D366741,Rphi1.4464071799233273,R2.6546357618229288
(tradeoffs). **Not reached:** rest of882, n9-block162, cross-block756, scales150,
orders435/insertions/SA, shears, gauges/signs, two-entry/block edits.

## Propagation/caveats
No genuine lower/Rphi≤0; no propagation; n30/n51/periodic unchanged; n57
candidate not beat. **Partial coverage only**, not exhaustive. Script52.2s;
compiled hitmitm removed; source retained; no D-slicing.

## Files
- `scripts/01_exhaustive.py`, `scripts/hitmitm.cpp`
- `outputs/01_exhaustive.json`, `02_archive_top.json`, `03_summary.json`,
  `checkpoint.json`, `run.log`
