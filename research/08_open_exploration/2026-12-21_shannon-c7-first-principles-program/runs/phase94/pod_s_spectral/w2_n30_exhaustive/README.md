# Phase 94 / Pod S / c7-s-w2 — PARTIAL corrected n30 exhaustive probes

**Write scope:** this directory only (`runs/phase94/pod_s_spectral/w2_n30_exhaustive/`).
Factor full MITM D21/D9 + full K30 blockdiag; generic C++ bitset MITM exact
hitting checker over all7^10−1=282,475,248 nonzero tuples; no D-slicing.
**HONEST COVERAGE: budget hit during exhaustive n21-block single-entry loop;
only262 accepted edits fully evaluated; most categories NOT reached.**

## Correct seed & verified baseline (correct from start)
K21 loaded from Phase91 w1 `01_factor_audit.json` key `n21_current_D7721.K_rows`;
K9 = Kopt A `[[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],
[0,0,0,0,1,3,5,6,4]]`. Own factor MITM D21=7721,D9=47:
**K30 baseline D=362887, rank10, Z=18.922399020411333,
Rphi=1.3658630973862758, R2=.7463355729893884,
RJ=.5033783210050415, Rfull=−.5926985619743447,
Ea=10.538390093780314, target=6.205663851156547,
Cfull=.00365022930825295.**
(assignment Rphi1.365863097384830186889; diff~1.45e−12 float/phi rounding.)
Baseline full hitting verified by C++ hitmitm: **TOTALBAD0 over all282,475,248
nonzero coefficient tuples in0.15s** (generic exact bitset MITM, not sampling).

## Completed partial category — block-preserving n21 single-entry edits
Exhaustive n21-block single-entry set is7×21×6=882; whole single-entry is
10×30×6=1800. Within52.1s budget:
- **262 accepted edits** (factor rank7 + factor hitting) fully evaluated after
  full factor MITM D21 rebuild + additive stats; **D30 range [290977,407443]**;
  **lower_count=0**. (Accepted count only; attempted-proposal count was not
  separately incremented before budget; loop stopped mid-exhaustive set — NOT
  exhaustive882.)
- **Best Rphi `.3658630973862749`** vs baseline `.3658630973862758`: −9e−16
  pure rounding tie — **NOT genuine lower**; validated full K30 blockdiag:
  D362887, rank10, C++ full hitting TOTALBAD0.
- **Best observed R2 `.6230408115140917`** at D294831, Rphi1.422988614692471,
  RJ.4177659626678556; **best observed RJ `.4137057798464274`** at D366741,
  Rphi1.4464071799233273,R2.6546357618229288 — Rphi tradeoffs, NOT lower.
- **Not reached before wrap:** remaining n21-block single-entry candidates
  (882 total); all n9-block162 single-entry; all cross-block756 (which break
  blockdiag and require generic D30); column scales150; order swaps435/
  insertions/random/SA; shears; rowGL/signs; two-entry/block/coupled edits.

## Propagation / caveats
No genuine lower Rphi, no Rphi≤0; no propagation. n30 stays1.365863097386;
n51/periodic n30+21k unchanged; n57 candidate2.6049770882615118 does not beat
2.581280576387225. Script52.2s budget; compiled `hitmitm` binary removed;
source `hitmitm.cpp` retained. Results are **partial**; not exhaustive coverage.
Initial track() bug (None K_rows) was patched before the saved run; no results
lost/used from failed attempt. No D-slicing.

## Files
- `scripts/01_exhaustive.py`, `scripts/hitmitm.cpp` (source; binary removed)
- `outputs/01_exhaustive.json`, `02_archive_top.json`, `03_summary.json`,
  `checkpoint.json`, `run.log`
