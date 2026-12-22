# Phase 44 submission — n15 non-product search; no drop below semigroup

**Worker:** c7-s-w2 (task-201, tree-6be26c8968d658d3).

## Baseline validated
n12bestR2 D121 R2=.043910864451,Rphi=.654844100371,RJ=.005354763912.
Direct n15 K6bestR2⊕K9bestR2: **D429, R2=.028246190992527342 (=a+b),
Rphi=.8438536249769721, RJ=−.032391485443098667, Rfull=.051346895947340876**
(hitting16806/0 bad, rank5).

## (a) ALL2401 n12bestR2→n15 rank-1 shears
s∈F7^4, φ_i=(s_i,0,0), v=(1,1,6); D15=121+lenS[−s]+lenS[s], sizes363–699;
**2401/2401 scanned, 14.2s**.  s=0 split R2=.125162075539,Rphi=.807334763324.
- **Best R2=.12261103992859734 at s=[2,5,0,0]**, D429,Rphi=.844578598402,
  RJ=.056401997389,Rfull=.038621795066 (sym s=[5,2,0,0]).
- **Best Rphi=.8062623936032183 at s=[6,4,0,5]**, D513,R2=.213208662111,
  RJ=.144281900355,Rfull=−.128665893434.
- Best Rfull −.330750390475 at s=[3,6,4,1],D699 (not target).
Both R2/Rphi improved slightly vs split, but **R2 still far above semigroup
.028246190993**; no R2/Rphi≤0.

## (c) Direct order singles swaps
105 swaps+base (106 evals,0.3s,D429): **no R2 swap improvement**, best R2
.028246190992527342 baseline.  Best Rphi .7962926500708414 at perm
[0,1,11,3,4,5,6,7,8,9,10,2,12,13,14] but R2=.245204613428 (tradeoff).  No drop.

## Witnesses
`03_witnesses.json`: full5×15 rows for direct base, best-Rphi direct perm, best-R2
shear s[2,5,0,0], best-Rphi shear s[6,4,0,5]; all **rank5, hitting True over all
16806 nonzero codewords (bad0)**; full s/Φ/D/values.

## Coverage/caveats
Family(b) block triangular/off-diagonal twists NOT attempted; n6K*⊕n9 other direct
variants not; family(d) only direct coordinate swaps; no mixtures.  Family(a)
exhaustive all2401; direct orders single swaps only.  **No drop below semigroup
.028246190993/n9 .006290758767; no R2/Rphi≤0.**  No global minimum claim; all numeric;
no exact certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_n15_search.py`, `02_witnesses.py`
- `outputs/01_partial.json`, `03_witnesses.json`, `04_summary.json`, logs
