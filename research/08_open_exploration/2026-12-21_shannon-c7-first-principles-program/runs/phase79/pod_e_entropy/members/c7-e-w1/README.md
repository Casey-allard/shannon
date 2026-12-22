# Phase 79 Pod E w1 — block-diagonal products from current n21 D7721

Worker `c7-pod-e/p79-w1`; pod `pod_e_entropy`; tree `tree-6be26c8968d658d3`.
Write scope: `runs/phase79/pod_e_entropy/members/c7-e-w1/` only.
Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Result first

**All 139/139 checks pass** (`outputs/01_products_verification.json`, 10.24 s wall).
Constructed and verified the six contiguous block-diagonal products
`K = K1 (+) K2` from the pinned brief factors (n21 D7721, n6, n12, n15, n18, line).
For the gap metrics lower is better; `HminusL = ln Z` is additive.

| product | n | rank | D | R_phi float (additive) | R_phi Decimal110 (additive) | R2 | R_J | R_full | HminusL | Ea | target | Z | C_full |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| n24 = n21+line |24|8|23163|1.099388473121793|1.09938847312176953251|0.684830218285|0.497420078380|-0.386924108050|2.352277082964|8.259498469962|4.863709791307|10.509473441957|0.011369900944572|
| n27 = n21+n6 |27|9|84931|1.243745214509502|1.24374521450947723254|0.775533797146|0.562059886742|-0.420004208060|2.646311718334|9.265642064457|5.456190130131|14.101930717569|0.006498486846215|
| n33 = n21+n12 |33|11|1181313|1.505986090457760|1.50598609045773441414|0.937645374176|0.667963434744|-0.612579999429|3.234380989075|11.524287390302|6.786221902200|25.390649823685|0.002083633774018|
| n36 = n21+n15 |36|12|4346923|1.634382766219132|1.63438276621910552787|1.028614455260|0.724132708867|-0.743150294196|3.528415624445|12.723891873187|7.492624123875|34.069945241805|0.001171495865008|
| n39 = n21+n18 |39|13|15974749|1.767046513828171|1.76704651382814737434|1.124587363702|0.787719093363|-0.834309866374|3.822450259816|13.855093931046|8.158746715308|45.716087490474|0.000659230805422|
| n42 = n21+n21 |42|14|59613841|1.893795620336286|1.89379562033623841696|1.207158014393|0.832337734584|-0.936350638277|4.116484895186|14.990501013702|8.827345488602|61.343234942223|0.000374097219058|

(All float metrics above are additive sums/products of independently verified factor stats; Decimal110 is the additive value; full 70-digit Decimals in `outputs/01_products_verification.json`.)

### Comparison with old current records

Old current records in the Phase-75/78 lattice were reconstructed with the same library from the old factor witnesses (verified too): n27 old = n15(D563)+n12(D153), n33 old = n18(D2069)+n15(D563), n36 old = n18^2, n39 old = old-n21 D7633 + n18(D2069), n42 old = D7633^2. Old recorded R_phi references agree with our recomputation to <=1.9e-13.

| product | old R_phi | new R_phi | delta R_phi | delta R2 | delta R_J | delta R_full | R_phi improves? |
|---|---:|---:|---:|---:|---:|---:|---|
| n24 | 1.099388473121793 | 1.099388473121793 | +0 | +0 | +0 | +0 | **same** (itself the current record) |
| n27 | 1.246573236340605 | 1.243745214509502 | **-0.002828021831103** | +0.016431982104 | +0.002301477714 | -0.000624552712 | **YES** |
| n33 | 1.507633659711016 | 1.505986090457760 | **-0.001647569253257** | -0.008398430393 | -0.011550632902 | +0.028529522864 | **YES** |
| n36 | 1.640297407320055 | 1.634382766219132 | **-0.005914641100924** | -0.013402257750 | -0.018967743276 | -0.010881199727 | **YES** |
| n39 | 1.780828435401854 | 1.767046513828171 | **-0.013781921573683** | -0.016260292920 | -0.020065387249 | +0.025968170996 | **YES** |
| n42 | 1.921359463483652 | 1.893795620336286 | **-0.027563843147366** | -0.032520585840 | -0.040130774498 | +0.051936341991 | **YES** |

- **R_phi improves for n27, n33, n36, n39, n42**; n24 is verified as the existing current record (unchanged).
- Other metrics are mixed: n27 regresses R2/RJ but improves Rfull; n33 improves R2/RJ but regresses Rfull; n36 improves R2/RJ/Rfull; n39 improves R2/RJ but regresses Rfull; n42 improves R2/RJ but regresses Rfull.
- Product D and rank: new n27/n33/n36/n39/n42 are exact additive/product constructions, so all products are finite witnesses only. No R_phi <= 0; no negative R2; corridor unchanged; no all-n proof.

## What was verified (exact)

Factors (pinned brief rows; old-reference factor D7633 also audited for old comparisons):

| factor | rank | D | R_phi float | R2 | R_J | R_full | Z | R_phi Decimal110 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| line |1|3|0.152490662953650|0.081251211089|0.081251211089|0.081251211089|1.341830377654|0.15249066295365032403|
| n6 |2|11|0.296847404341358|0.171954789950|0.145891019450|0.048171111079|1.800508762396|0.29684740434135802405|
| n12 |4|153|0.559088280289616|0.334066366979|0.251794567453|-0.144404680290|3.241831803465|0.55908828028961520566|
| n15 |5|563|0.687484956050989|0.425035448063|0.307963841575|-0.274974975058|4.349988393135|0.68748495605098631939|
| n18 |6|2069|0.820148703660028|0.521008356505|0.371550226072|-0.366134547235|5.836946568353|0.82014870366002816585|
| n21 D7721 |7|7721|0.946897810168143|0.603579007197|0.416168867292|-0.468175319139|7.832192218161|0.94689781016811920848|
| oldref D7633 (old n21) |7|7633|0.960679731741826|0.619839300117|0.436234254541|-0.494143490134|7.832192218161|n/a (float only)|

- **Rank/RREF:** every input factor is canonical RREF rank/pivots as pinned; every block-diagonal product is canonical RREF with rank = sum ranks and pivots = concatenated shifted factor pivots.
- **Hitting:** every factor brute-forced over **all** nonzero coefficient vectors in F_7^rank: line 0/6, n6 0/48, n12 0/2400, n15 0/16806, n18 0/117648, n21 0/823542 (and oldref 0/823542). Products via exact product formula `bad_nonzero=(bad1+1)(bad2+1)-1=0`; n24 also directly brute-forced over all **5,764,800** nonzero codewords (bad 0, 1.13 s, hit_min 1), and n27 direct brute was not needed because exact product already proves it.
- **D:** for every factor, full-kernel RREF free-variable enumeration over all 3^(n-rank) assignments (n21: 3^14=4,782,969) and independent MITM over split coordinate halves give identical sets and per-row weights; all rows are in the kernel, symbols in {0,+-1}, distinct, weights consistent, negation-closed. For products, D = D1 x D2 is exact by block decoupling and its weight histogram equals the convolution of verified factor histograms. For n24 and n27, an independent direct MITM on the 24x/27x product matrix reproduces the Cartesian D set exactly (**symdiff 0**, sizes 23163 and 84931).
- **Metrics:** two independent float trie implementations (vectorized + dict group-splitting) on every factor agree to <=8.7e-13; `HminusL == ln Z` to <=1.7e-14 float and <=1.3e-107 in Decimal110; Decimal110 vs float agree to <=1.4e-14. For n24 and n27, direct trie stats on the full Cartesian product D agree with the additive construction to <=5.8e-13; one random block interleaving per product agrees to <=6.0e-13.

### n24 current-record identity / recorded range

`n24 = n21 D7721 (+) line(1,2,3)` gives rank 8, D=23163, pivots [0,1,2,3,4,7,11,21], direct brute hitting bad 0/5,764,800, direct MITM D = Cartesian D (symdiff 0). Exact Decimal110 additive `R_phi = 1.099388473121769532518200084849...`; additive float 1.099388473121793; direct block-order trie float 1.099388473121839. The recorded Phase-77 float range `1.0993884731214152-1.099388473121775` is consistent with this within float summation noise (~3.6e-13); the Decimal additive value is authoritative.

## Caveats / honest limits

- Finite witnesses only; no proof of theta(C7), no R_phi <= 0, no negative R2; certified corridor unchanged (`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`).
- For n33, n36, n39, n42 (large products) metrics are exact additive/product values from the block-product theorem using independently full-kernel/MITM-verified factors; D is the exact Cartesian product with weight histogram convolution (no giant set materialization). Direct full-trie and direct-MITM cross-checks were performed for n24/n27 only. This is exact for products because every block-decoupled constraint and every prefix-trie conditional collision probability splits per factor; no floating or heuristic step enters the D-set/rank/hitting claims.
- Float values carry the usual ~1e-13 summation/order noise; Decimal110 additive values are the authoritative numerics.

## Files / reproduce

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase79/pod_e_entropy/members/c7-e-w1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_products.py
```

- `scripts/w1_lib.py` — independent library (GF7 RREF, hitting brute/staged, full-kernel/MITM D, Cartesian, float/Decimal trie, phi).
- `scripts/01_verify_products.py` — full verification (139 checks, 10.24 s).
- `outputs/00_summary.json` — concise product table.
- `outputs/01_products_verification.json` — all factors/products, K rows, checks, Decimals, old comparisons.
- `outputs/01_products_verification.log` — full PASS log.
- `outputs/02_factor_levels.json` — factor EC/EL/EP/EH level arrays.
- `submission.json` — machine-readable summary.
