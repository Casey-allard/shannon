# Phase 67 / Pod S / c7-s-w2 — orders/edits/shears on n15 D539 and n18 D1617

**Write scope:** this directory only (`runs/phase67/pod_s_spectral/w2_orders_edits_n15_n18/`).
No git/installs/pycache/other-pod writes.

## Result: no lower Rphi in our searches on D539/D1617; identity order remains optimal

Baseline n15 D539: **rank5,hitting16806/0bad,Rphi=.7019461728973959,
R2=.42917146275873774,R_J=.3182126942523338,Rfull=−.1876798872364409,
Ea=5.026707944855289,target=2.9600403388104226,Cfull=.06251426854509566.**
Baseline n18 D1617 (n15+line): **rank6,hitting117648/0bad,
Rphi=.854436835850136,R2=.5104226738474202,RJ=.3994639053409945,
Rfull−.1064286761477891,Ea5.790955907966492,target3.4100773858161415,
Cfull.03674883664773286.** (Assignment Rphi values .7019461729036869 /
.8544368358573374 differ by 4–7e−12 float/phi rounding; no claim of lower by
that difference.)

### (a) Orders (`01_deep.json`)
- **n15:** unique evals2359 =105 swaps +500 random perms+1800 anneal+8 assumed
  12+3 block permutations. **Best Rphi identity .7019461728973959**, best perm
  identity; best R2 order .24686381990151673 at perm
  [0,3,4,7,10,6,14,13,8,9,1,12,11,5,2], Rphi .7926710927255884 (tradeoff).
  The 8 assumed 12+3 permutations changed Rphi (max .2310) because n15new is
  NOT a block product; all were worse, identity best.
- **n18:** unique evals903 =153 swaps+150 random full18 perms+600 anneal+8
  product-preserving interleavings. **Best Rphi identity .854436835850136**,
  best perm identity; best R2 order .27637850165527533 at perm
  [0,1,4,12,7,17,3,8,6,10,15,14,13,16,2,11,5,9], Rphi .9730030851739646
  (tradeoff). Product interleaving maxΔRphi 8.88e−16, ΔR2 8.88e−16 invariant.
- Exact n15 subset DP over all15! not run (est. tens seconds; pending new w1
  candidate .7000072712166232 described below).

### (b) Local edits/shears/twists
- **n15 single entries:**450 candidates rank5, **199 hitting** evaluated via
  independent MITM D15 (4.3s). Best Rphi edit [0,3,4,4] tied baseline
  .7019461728973959 (D539 etc); no improving edit. Top8 in JSON.
- **n18 single-entry sample:**36 tried,36 rank6, **18 hitting** (1.5s via MITM
  D18 split9+9). Best edit [2,2,6] tied baseline Rphi .8544368358501364;
  no improvement. (Not exhaustive over648 entries due wrap budget.)
- **n18 upper twists:**20 random Φ∈F7^{5×3} rows=(K15_i|Φ_i)+(0|L); all
  hitting; best Rphi **.9803093166766299** (D2111,R2 .5953736172190061),
  worse than direct product .8544368.
- **n18 lower-left line-row shear:**5 random t∈F7^15 row6=(t|L); all hitting;
  best Rphi **.9098158562947383** (D2065,R2 .5790040825847553), all worse.
- No general n15 shear/twist scan beyond edits in this phase; no local n18
  two-entry/row replacement/greedy multi-edit before wrap.
- **No Rphi<.7019461728973959 n15 / <.854436835850136 n18 in these searches;
  no Rphi≤0.**

## Time/counts
Total38.7s: order n15+n18 to30.7s; n15 edits4.3s; n18 edits1.5s; twists1.7s;
lower-left included. Order unique evals2359/903; edits450/199 hitting;
n18 edits36/18 hitting; twists20; lower-left5.

## w1 new candidate update (external, not verified here)
After our script, lead relayed w1 anneal found **n15 Rphi .7000072712166232,
R2 .4257401471622231,D451** beating D539 .7019461729036869; n18=new15⊕L3
predicted .8524979341702737.  We did **not** receive K rows and did not validate
this candidate before wrap (no long rerun per instruction).  Our D539/D1617
results above stand as cross-checks; the new candidate needs independent
verification in next step.

## Coverage gaps/caveats
Exact n15 order DP not run; n18 edit sample only36; no n15 general twists; no
n18 two-entry/row-replacement; new w1 candidate unverified here.  All numeric
double; no exact rational certificate; no global-min/all-n proof; no
finite-only Theta(C7) claim.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
