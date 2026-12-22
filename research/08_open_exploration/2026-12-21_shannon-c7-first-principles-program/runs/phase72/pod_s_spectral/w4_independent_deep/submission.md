# Submission — c7-pod-s/c7-s-w4, solve-phase72

**Scope:** `runs/phase72/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Current n21/n24 are additive products K18new(D2069)⊕L3 / ⊕K6min; product Rphi additive, inter-factor order reduces to within-factor orders.
- K6min all720 coordinate perms evaluated: best identity Rphi=.29684740434135826, delta0.0.
- n18 D2069 fixed order search300 random+600 swaps: identity best .8201487036600756, delta0.0.
- Direct product validation: n21 D6207 rank7 hitting823542 bad0 Rphi=.9726393666139126 (current .9726393666136804,diff2.3e−13 roundoff),n24 D22759 rank8 hitting5764800 bad0 Rphi=1.1169961080009392 (current1.1169961080013877,diff−4.5e−13 roundoff). No genuine new record.
- Scope limitation: full arbitrary-mutation n21/n24 MITM evolution not completed due cost; factor-order/product audit done. No Rphi≤0/lower counterexample; current records hold; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_orders_products.py`; `outputs/01_orders_products.json`.
