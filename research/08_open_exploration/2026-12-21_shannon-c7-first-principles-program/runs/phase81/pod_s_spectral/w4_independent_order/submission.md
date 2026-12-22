# Submission — c7-pod-s/c7-s-w4, solve-phase81

**Scope:** `runs/phase81/pod_s_spectral/w4_independent_order/` only. Prior dirs read-only.

## Results

- Own exact n27 product evaluator: D21 MITM7721,D6 11,D27 materialized84931; all720 n6 orders precomputed; S27 moves evaluated via exact factor projection, validated full D27.
- Baseline full D27 Rphi=1.2437452145074195 (lead1.2437452145094772,diff−2.1e−12 roundoff),R2=.7755337971431162,RJ=.5620598867407889,Rfull=−.42000420806011896,E=9.26564206445699,target=5.456190130131172,Cfull=.006498486846214761,D84931.
- Deep S27 search626 permutations (567 distinct n21 projected orders):26 adjacent swaps+100 random permutations+500 SA swap/insertion/reversal/block moves; no improvement,identity best; n6 all720 min identity.
- Full best K27 rank9,D84931; hitting theorem count7^27−1=65712362363534280139542 all hit. No Rphi≤0/counterexample; baseline record holds; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n27_order_search.py`; `outputs/01_n27_order_search.json`.
