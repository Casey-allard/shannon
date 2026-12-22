# Phase 44 / Pod S / c7-s-w2 — n15 non-product shear/order search

**Write scope:** this directory only (`runs/phase44/pod_s_spectral/w2_n15_nonsemigroup/`).
No git/installs/pycache/other-pod writes.

## Validated baseline / direct semi-group value

n12bestR2 reconstructed K*⊕K* order-min rows: D121, R2=.043910864451,
Rphi=.654844100371, R_J=.005354763912 (validated).
n15 direct `K6bestR2⊕K9bestR2` rows (K6best v1=[0,1,0,1,2,3],v2=[1,2,2,0,5,3];
K9best rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[L]]):
**D429, R2=.028246190992527342 (= a+b), Rphi=.8438536249769721,
R_J=−.032391485443098667, Rfull=.051346895947340876.**
Known n15 best R2 `.028246190993` validated.

## Family (a): ALL 2401 rank-1 shears K12best → n15

K15 rows `(v_i|φ_i) i=1..4` from n12best + `(0_12|L)`, L=(1,2,3); D3∩L⊥={0,±v},
v=(1,1,6) ⇒ effective s_i=φ_i·v∈F7, **s∈F7^4=2401**.  Precomputed syndrome lists
S[t] on 3^12=531441 box vectors (kernel S[0]=121; average221.34).  D15(s)=
[121 base d3=0] + len S[−s]+len S[s] (d3=±v), sizes363–699.  **Scanned all 2401 s
exhaustively** (D-trie eval n15, 14.2s):
- s=0 split: R2=.125162075539, Rphi=.807334763324 (baseline expected
  .043910864451+.081251211089).
- **Best R2=.12261103992859734 at s=[2,5,0,0]**, D429, Rphi=.844578598402,
  R_J=.056401997389, Rfull=.038621795066 (also s=[5,2,0,0] same by symmetry).
  Improves baseline by .002551 but **far above direct a+b=.028246190993**.
- **Best Rphi=.8062623936032183 at s=[6,4,0,5]**, D513, R2=.213208662111,
  R_J=.144281900355, Rfull=−.128665893434.  Slight improvement over split
  .807335 but still far above direct Rphi .843854? (lower Rphi is .806 <.844 but
  R2 explodes; no free R2 drop); no below n9/n6.
- Best Rfull (not target) −.330750390475 at s=[3,6,4,1], D699.
- **No R2≤0/Rphi≤0; no drop below semigroup .028246190993.**

## Family (c): direct K6bestR2⊕K9bestR2 coordinate order single swaps

All105 single swaps + base (106 evals,0.3s) on D429:
- **Best R2 remains .028246190992527342** (no swap lowers R2).
- Best Rphi seen **.7962926500708414** at perm
  `[0,1,11,3,4,5,6,7,8,9,10,2,12,13,14]` (swap positions2↔11), but R2 rises to
  .245204613428 (tradeoff; no drop).  No R2/Rphi≤0.

## Witnesses (`03_witnesses.json`)

Full5×15 rows for direct base, best-Rphi direct permutation, best-R2 shear
s=[2,5,0,0], best-Rphi shear s=[6,4,0,5]; all verified **rank5** and **hitting
True over all7^5−1=16806 nonzero codewords (bad0)**.  Full s/Φ/D/values included.
Direct base also verified hitting all16806.

## Coverage gaps/caveats
- Family (b) block triangular/off-diagonal twists between K6 and K9 blocks **not
  attempted**; no n6K*⊕n9 other direct variants; family (d) only direct coordinate
  swaps, no general local moves/GL5/column replacements.
- No mixtures.  Family (a) exhaustive over its 2401 shears; direct orders only
  single swaps.
- **No value below n15 semigroup .028246190993 or n9 .006290758767 found; no
  R2/Rphi≤0.**  No global minimum/counterexample claim; no finite-only Theta(C7)
  claim; all numeric double; no exact certificate.

## Files
- `scripts/01_n15_search.py`, `02_witnesses.py`
- `outputs/01_partial.json`, `03_witnesses.json`, `04_summary.json`, `run.log`,
  `witnesses.log`
