# Phase 84 / Pod S / c7-s-w2 — exhaustive/SA order search on CURRENT n18 D2069

**Write scope:** this directory only (`runs/phase84/pod_s_spectral/w2_n18_order/`).
Own full MITM split9+9 D rebuild + full hitting117648; order only; no D-slicing.

## Result: identity order remains optimal for Rphi; no lower / no counterexample

K18 exact from Phase79 w2 `01_lifts.json` factors.n18new.K_rows; own full MITM:
**D=2069, rank6, hitting True all117648/0bad, Z=5.836946568352741,
Rphi=.8201487036631887, R2=.5210083565050319,
R_J=.37155022607157306, Rfull=−.3661345472349442,
Ea=6.3598434241945165, target=3.745073971007466,
Cfull=.03408358381113028.**
(assignment Rphi .8201487036600299; ~3.2e−12 float/phi rounding.) **No Rphi≤0;
no order lower than baseline.**

### Clarification on 6!=720
18 coordinates cannot be exhaustively permuted in720 (18! huge); 6! only covers
a six-coordinate slice.  We exhaustively enumerated **all720 permutations of the
last-six block [12..17]** and **all720 permutations of the first-six block
[0..5]**, plus all153 swaps, random perms, and SA.  No lower Rphi in any class.

### Results (`01_order.json`)
- **last6 [12..17] all720:** identity best Rphi `.8201487036631887`, best R2
  `.5210083565050319`, best RJ `.37155022607157306` — all identity.
- **first6 [0..5] all720:** identity best Rphi `.8201487036631887`; best R2
  `.5155842533348691` at perm `[1,2,4,5,0,3,6..17]` with Rphi `.87512019149`
  (tradeoff); best RJ `.3653217026745912` at perm `[2,4,1,0,3,5,6..17]`, Rphi
  `.87836965080` — both Rphi much higher.
- **153 single swaps +100 random full18 permutations +150 SA moves**
  (59 insertions,40 reversals): **unique1806 evals,26.5s total**.
  - **Best Rphi remains identity `.8201487036631887`** (no improvement).
  - **Best R2 `.23515981790812468`** and **best R_J `.13951903089899753`**
    at perm `[0,1,2,3,10,5,6,7,8,9,4,11,12,13,14,15,16,17]` (swap4↔10),
    Rphi `.8976420007754093` (tradeoff).
- **Best order validation:** full MITM D2069, rank6, hitting all117648/0bad,
  Rphi `.8201487036631887`, R2 `.5210083565050319`, RJ `.37155022607157306`,
  Rfull/Ea/target/Cfull unchanged.  (Full ordered rows/EC in JSON via
  `best_order_validated`.)

### Additive propagation
Since no lower n18 Rphi was found, no n36/n39 additive thresholds change:
n36 (n21⊕n18? alt) uses baseline; n39=n21(D7721)⊕n18new remains
1.7670465138314233 (Phase79).  No new record propagated.

## Timings/coverage
26.6s: baseline MITM/hitting; last6 720 in10.9s; first6 720 in10.5s;153 swaps+
100 random+150 SA/insertion/reversal26.5s total.  Exhaustive only over the two
six-coordinate blocks and swaps; not full18!; no multi-entry edits/shears.

## Caveats
No lower Rphi/counterexample. All numeric double; no exact rational certificate;
no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_order.py`
- `outputs/01_order.json`, `02_summary.json`, `run.log`
