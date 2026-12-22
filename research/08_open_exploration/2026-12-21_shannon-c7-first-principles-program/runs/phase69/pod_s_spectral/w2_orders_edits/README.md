# Phase 69 / Pod S / c7-s-w2 — orders/edits/shears on FINAL n15 D563 and n18 D1689

**Write scope:** this directory only (`runs/phase69/pod_s_spectral/w2_orders_edits/`).
No git/installs/pycache/other-pod writes.

## Result: no lower Rphi in our searches; identity orders remain optimal

Final n15 K15 identity rows as assigned: our independent MITM D563, rank5,
hitting16806/0bad, **Rphi=.687484956042697, R2=.4250354480634222,
R_J=.3079638415747965, Rfull=−.27497497505775, Ea=5.228641366336081,
target=3.078951379573974, Cfull=.0605687373390242.**
Final n18=n15final⊕L3 K18 rows ordered (PodV JSON): **D1689, rank6,
hitting117648/0bad, Rphi=.839975618995437, R2=.5062866591521029,
R_J=.3892150526634466, Rfull=−.19372376396909763,
Ea=5.992889329447283, target=3.5289884265796916, Cfull=.035605161609234846.**
(assignment records .6874849560509868 / .8399756190046381; our evaluator
differs ~8e−12–9e−12 float/phi; NOT a new lower result; no Rphi≤0.)

## (a) Orders (D563 n15; D1689 n18)
- **n15:** unique evals2345 =105 swaps +500 random perms +1800 anneal +8
  assumed12+3 block permutations. **Best Rphi identity `.687484956042697`**,
  best perm identity; best R2 order `.17694674916724873` at perm
  `[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14]`, Rphi `.814278686636` (tradeoff).
  Assumed12+3 permutations max ΔRphi .185 (n15final not a block product);
  all worse, identity best.
- **n18:** unique evals894 =153 swaps +150 random full18 +600 anneal +8
  product-preserving interleavings. **Best Rphi identity
  `.839975618995437`**, best perm identity; best R2 order
  `.258197960255929` at perm `[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14,15,16,17]`,
  Rphi `.966769349588` (tradeoff). Product interleaving maxΔRphi 8.88e−16,
  ΔR2 8.88e−16 invariant.
- Exact n15 subset DP not run (stochastic/complete-swap search only); no lower
  order found.

## (b) n15 local edits
- **All450 single-entry edits** of 5×15 matrix:450 rank5 checked, **200 hitting**
  evaluated via independent MITM D15 (7.2s). **Best Rphi edit [0,0,6] tied
  baseline `.6874849560426965`**; no improving edit. Top8 in JSON.
- Two-entry/row replacement/general n15 twists not run before wrap.

## (c)/(d) n18 local edits/twists
- **Single-entry sample36:**36 rank6, **19 hitting** (2.7s) via MITM D18 split9+9;
  best edit [2,2,6] tied baseline `.8399756189954384`; no improvement. Not
  exhaustive over648 entries.
- **Upper twists20 random Φ∈F7^{5×3}** rows=(K15_i|Φ_i)+(0|L): all hitting; best
  Rphi **1.027183976230917** (D2233,R2 .6502514570779128), worse.
- **Lower-left line-row5 random t∈F7^15:** all hitting; best Rphi
  **.8912818093575452** (D2167,R2 .5696392264852865), all worse.
- No n18 two-entry/row replacements/greedy multi-edit before wrap.

## Time/counts
Total47.6s: order34.3s; n15 edits7.2s; n18 edits2.7s; twists2.9s; lower-left
included. Order evals2345/894; n15 edits450/200 hitting; n18 edits36/19;
twists20; lower-left5.

## Caveats
Exact n15 order DP not run; n18 edit sample36 only; n15 two-entry/rows/twists
not run; no global-min/all-n proof; all numeric double; no exact rational
certificate; no finite-only Theta(C7) claim.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
