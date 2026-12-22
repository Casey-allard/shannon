# Phase 92 / Pod S / c7-s-w2 — independent exact 2^18 subset DP audit for n18 D2069

**Write scope:** this directory only (`runs/phase92/pod_s_spectral/w2_n18_dp_audit/`).
Own full MITM D2069; independent C++ bottom-up subset DP over **all
2^18=262,144 subsets**; direct Python validation of identity/optimal/secondary
orders; no D-slicing.

## Result: no lower Rphi; identity is exact global order optimum; 9! optimal class

Baseline n18 D2069,rank6,Z5.836946568352741,hitting117648/0bad; own Python
full MITM/direct eval: **Rphi=.8201487036631887, R2=.5210083565050319,
RJ=.37155022607157306, Rfull=−.3661345472349442,
Ea=6.3598434241945165, target=3.745073971007466,
Cfull=.03408358381113028.**
(assignment Rphi .8201487036600299; ~3.2e−12 float/phi rounding.)
**No genuine lower; no Rphi≤0.**

## Independent exact DP (C++ bottom-up over all subsets; 26.6s)
Separate implementation from w1: level-by-level exact projection partitions of
D2069, parent refinement by adding each coordinate; exact costs for all (S,j);
forward/backward subset DP; DP cost rounded φ7 active branch; all N×18 cost
entries.  **Agreement with w1:** this run min ΣEφ = **4.56522267466749** vs w1
`4.56522267466744` (diff ~5e−14).
- **Min Rphi:** implied `dp_Phi − target = 4.56522267466749 − 3.745073971007466
  = .8201487036600241`; Python direct identity `.8201487036631887` (diff
 3e−12, pure φ/rounding tie vs assignment `.8201487036600299`) → **NOT
  genuine lower; identity optimal.**
- **Optimal-path count = 362,880 = 9!** — one equivalence class: **first9
  coordinates exactly [0..8] fixed; last9 coordinates 9..17 may appear in any
  order**.  200 sampled optimal orders all satisfy first9=[0..8], tail any
  permutation; direct eval of samples gives identical Rphi/R2/RJ baseline.
- **Strict improvement Δ=0.**** No propagation: n27/n39/n48/n60 and all
  N18-containing additive records unchanged; n30/n51/n57 unaffected.

## Exact secondary minima (DP → direct Python validation)
Because cost depends only on subsets, DP also gives exact global minima for R2
and RJ (different orders, Rphi tradeoff):
- **Min R2:** order `[3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17]`;
  DP implied R2 `.13508147348255983`; **direct Python R2=.13508147348262112**,
  Rphi=1.033696683945112, RJ=.0392961662479685 — matches DP (~6e−14).
- **Min RJ:** order `[3,10,5,7,1,6,2,13,4,9,11,12,14,0,8,15,16,17]`;
  DP implied RJ `.0331285593284627`; **direct Python RJ=.03312855932843073**,
  Rphi=1.0329532997628075, R2=.16295674200221155 — matches DP (~3e−14).
Both secondary orders have **Rphi≈1.03 > baseline .820** (tradeoffs, NOT Rphi
improvements).  MinR2 direct Rphi1.0336966839; minRJ direct Rphi1.0329532998.

## Method details / files
- `scripts/00_prepare.py` — build D2069 digits+weights from K18 MITM.
- `scripts/dp18.cpp` — independent C++ exact DP (binary `scripts/dp18` removed
  before wrap per hygiene).
- `scripts/01_validate.py` — Python full MITM, direct eval of identity, 5
  sampled optimal orders, minR2/minRJ orders; outputs `01_dp_validation.json`.
- `outputs/dp18_raw.json` (C++ raw), `dp18.log`, `d18_meta.json`,
  `01_dp_validation.json`, `02_summary.json`.
- DP runtime 26.6s; validation ~1s.

## Caveats
DP uses exact projection partitions over all subsets; φ(C) computed by
closed-form active branch in C++ (agreement with Python trie φ/direct and w1
mincost to ~5e−14); flow counting says362880=9! optimal orders and sampled
200 satisfy structural class; exact optimality of count if no tie outside;
all numeric double; no exact rational certificate; no global-min/all-n proof
beyond order; no finite-only Theta(C7) claim.
