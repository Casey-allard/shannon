# Phase 34 submission — n18 rank-1 shears of n15 block hitting K15

**Worker:** c7-s-w2 (task-171, tree-6be26c8968d658d3).

## Construction/hitting/s-reduction
K18 rows `(v_i|φ_i)` i=1..5 (K15=K6⊕K9 basis rows) plus `(0_15|L)`, L=(1,2,3).
All shears hitting (t≠0 tL hits last3; t=0 K15 hits); witnesses verified rank6,
hitting True over all7^6−1 nonzero coeffs.  D18 uses d3∈D3∩L⊥={0,±v}, v=(1,1,6),
so **values depend only on s_i=φ_i·v∈F7, s∈F7^5 (16807), not F7^15**; φ_i=(s_i,0,0).
D18 union over d3=0,±v of S6[t6]×S9[t9]; numpy D-trie validated vs generic to ~1e-13.

## Baselines (φ=0)
key1 n6bestR2⊕n9bestR2: D1287,R2=.109497402081,Rphi=.996344287930,RJ=.048859725646,
Rfull=.132598107036,Ea=5.335883476 (matches additive known).
key2 n6bestR2⊕n9bestRphi: D1353,R2=.364658130966,Rphi=.909595504277.
key3 n6lead⊕n9bestR2: D1521,R2=.277795442882,Rphi=.997742288312.
key4 n6lead⊕n9bestRphi: D1599,R2=.532956171766,Rphi=.910993504660.

## Search (sparse support<=2 +600 random s + hillclimb per key; 4064 evals total)
| key | best R2 (s) | best Rphi (s) |
|---|---:|---:|
|n6bestR2⊕n9bestR2|**.040016962912** ([6,2,0,0,0])|.951217313831 ([0,0,2,4,4])|
|n6bestR2⊕n9bestRphi|.295177691796 ([6,2,0,0,0])|**.909595504277** ([0,0,0,0,0])|
|n6lead⊕n9bestR2|.239928773922 ([0,0,0,6,4])|.964863406380 ([0,0,2,5,6])|
|n6lead⊕n9bestRphi|.494356954352 ([0,0,5,5,0])|.910993504660 ([0,0,0,0,0])|

**Global found: R2=.0400169629121061 at key1 s=[6,2,0,0,0]** (Rphi1.005353456356,
RJ−.041023530671, Rfull−.013928892929, Ea5.647011636426, D1521; drop from split
.109497 but > n9 .006290758767 and > direct n9best² .012581517534).
**Best Rphi=.9095955042771373 at key2 s=0** (positive).
**No R2/Rphi<=0; no drop below n9 R2 .00629.** Shears lower R2 vs split up to2.7x;
R_J/R_full negative at some shears (known failures, not R2/Rphi). Other bests incl.
Rfull min −.5572 recorded.

## Witnesses/caveats
`outputs/04_witnesses.json`: full 6×18 rows+Φ+s for best R2/Rphi/Rfull/RJ per key;
all rank6, hitting True, D/values. Search **not exhaustive** all16807 s (sparse≤2,
600 random, hillclimb), no global minimum claim. All numeric; no exact rational
certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_setup_bench.py`, `02_np_eval.py`, `03_search_shears.py`, `04_witnesses.py`
- `outputs/03_search_shears.json`, `04_witnesses.json`, `05_summary.json`, logs
