# Phase 96 / Pod S / c7-s-w2 — POSITIVE strict lower n36/n39/n42 by single-column F2 U=t*

**Write scope:** this directory only (`runs/phase96/pod_s_spectral/w2_n36_n39_n42_multicol_U/`).
Own full MITM factors D15=563,D18=2069,D21=7721; Phase94 w1 full exact n21
coset spectrum all7^7=823543; direct coset-row rebuild for t=0,±t*;
triangular rank/hitting theorem; no D-slicing.

## HEADLINE: genuine strict lowers confirmed for all three
Construction `K=[[U,K21],[Kpartner,0]]` (B-first: partner y first, then K21 x),
with **single-column U[:,j]=t*** (`t*=(0,0,3,0,0,6,0)`, U row2=3,row5=6):
- **n36** (partner n15, j=8): **Rphi=1.6340958666409497** vs current
  `1.6343827662191052`, **Δ=−.0002868995781555**.
- **n39** (partner n18, j=16): **Rphi=1.7667507189301117** vs current
  `1.7670465138281481`, **Δ=−.0002957948980364**.
- **n42** (partner n21, j=10): **Rphi=1.8934998254351576** vs current
  `1.8937956203362383`, **Δ=−.0002957949010807**.
Full Decimal80 audit deltas match these signs/magnitudes robustly (spectrum
values O(1e−15) vs delta2.9e−4).

## Exact validation (validate_n36/n39/n42.json; full K rows saved)
- **Rank:** n36=12, n39=13, n42=14 (`rank_mod` exact).
- **Hitting:** full factor checks K21 bad0/823542, K15 bad0/16806,
  K18 bad0/117648; **triangular theorem:** codeword (a,b) has second block
  a·K21 (hits if a≠0) or first block b·Kpartner (hits if a=0,b≠0); all
  7^rank−1 nonzero hit. No massive full direct scan needed.
- **D size exact via cosets:** y∈Dpartner maps to syndromes 0,±t*:
  * n36: D= **4,262,875**, Z=34.06994524180484, R2=1.04175460757886,
    RJ=.7346399736576712, Rfull=−.8575533580852017, Ea=12.975374019304637,
    target=7.6407125557401265, Cfull=.0011326908456718995, EC len36.
  * n39: D= **15,665,893**, Z=45.71608749047431, R2=1.13813492690874,
    RJ=.798552136271622, Rfull=−.9499149020741324, Ea=14.11437329001483,
    target=8.311426634251184, Cfull=.0006352374244530851, EC len39.
  * n42: D= **58,460,833**, Z=61.343234942222864, R2=1.2207055776007465,
    RJ=.8431707774919972, Rfull=−1.0553020214802276, Ea=15.249780372671426,
    target=8.980025407544613, Cfull=.00036168988445651416, EC len42.
- **Coset rows direct rebuilt** for t=0 (size7721), ±t* (size7517); direct ev
  Rphi agrees Phase94 spectrum: zero diff1.2e−13, ± diff2.26e−12.
- **Full candidate Rphi/R2/RJ/Ea/target** via exact weighted coset additive
  formula over y∈Dpartner: Rphi=Rbase+Σ p_y R21coset(−Uy); R2,RJ additive;
  target additive. **Cfull** via q_y=Σ_{y-group} p_y² and recovered coset
  Cfull: C=Σ q_y Ccoset(t); Rfull=−ln C−target. **EC** = partner EC followed
  by per-level geometric mean over coset ECs weighted p_y (full length36/39/42).
  Coset group weights: n36 p0=.5180882,pplus=pminus=.2409559; n39/n42
  p0=.5031465,pplus=pminus=.2484267.

## Search coverage
Single-column exhaustive U[:,j]=c·t* for all j,c: **30/36/42 candidates below
current** for n36/n39/n42 respectively; best c=1 at j=8/16/10. General U random
+SA restarts (evals n36=7805, n39=4805, n42=3005) **found no multi-column
improvement beyond single-column**: all three best are single-column t*.
Multicol U search covered random starts, column replacements, scalar t* columns,
row/col additions under Ising/SA.

## Propagation (03_propagation.json; exact additive DP lengths≤300)
New primitives n36,n39,n42 added to factors {3,6,9,12,15,18,21,30new}; **89
lengths improved** n=36,39,42,45,48,51,...,300. Key compositions:
n45=[42,3], n48=[39,9], n51=[42,9], n54=[42,12], n57=[42,15], n60=[42,18],
n63=[42,21], n66=[21,3,42], n69=[39,30], n72=[42,30], n75=[21,12,42],
n78=[42,36], n81=[42,39], n84=[42,42], ... All periodic/mixed compositions
using n42 (and n39+n9 etc) lower accordingly. n21 itself unchanged; n30 stays
1.365633219567450054; n27/n18/n9 unchanged. (n48/n51 further improve because
n42new+n9 or n39new+n9 beat Phase94 n48/n51; DP rows give exact new values.)

## Caveats
Finite candidates; no global proof; D arrays up to58M rows not materialized
whole (coset breakdown exact; coset rows direct-rebuilt; additive formula
validated against direct coset ev and Phase94 spectrum); hitting by triangular
theorem + full factor checks; Decimal80 uses float spectrum at O(1e−15) <<
delta; no exact algebraic rational certificate; corridor unchanged.

## Files
- `scripts/01_multiU.py`, `02_validate.py`, `03_propagate.py`
- `outputs/01_multiU.json`, `validate_n36.json`, `validate_n39.json`,
  `validate_n42.json`, `03_propagation.json`, `04_summary.json`,
  `run.log`, `validate.log`; root `submission.json`
