# Phase 75 / Pod S / c7-s-w2 — N(D7633) additive variants: NEW n24 record 1.113170394694

**Write scope:** this directory only (`runs/phase75/pod_s_spectral/w2_additive_lattice/`).
Full-kernel MITM for N; direct compact eval n24; additive/direct-sum theorem
where huge. No D-slicing.

## N = n21new(D7633) factor — independently verified
K21 rows as assigned; own full MITM split10+11: **rank7, hitting True all823542/
0bad (full enumeration), D=7633, Z=7.832192218161073,
Rphi=.9606797317417337, R2=.6198393001169062,
R_J=.43623425454108755, Rfull=−.4941434901343822? (JSON),
Ea=7.539485984017253, target=4.43972136265206,
Cfull=.01934003706397179.**
Assignment Rphi .9606797317418057; diff ~7e−14 float. Full metrics/EC in JSON.

## n24 = N⊕L3 — NEW n24 RECORD (direct compact eval verified)
K24 rows first7 N padded3 zeros + row8 [0_21|1,2,3].
- **rank8, D=22899, Z=7.832192218161073*1.3418303776543588≈10.509473...,
  hitting expected all5764800/0bad by direct-sum theorem (N hitting full
  checked; L3 8-line family hitting; full5.76M enumeration not run).**
- **Direct compact evaluator on D=N×Dline (22899): Rphi=1.1131703946941842,
  R2=.7010905112046713, R_J=.51748546562954,
  Rfull=−.412892279045729, Ea=8.303733947128453,
  target=4.8897584096577775, Cfull=.011368986302899894.**
- Additivity diff Rphi −2.79e−13 (matches factor sums).
- **Beats previous n24 record 1.1169961080013877 by .003825713307.**
  (Assignment expected Rphi1.1131703946954562; our evaluator1.1131703946941842
  ~1.3e−12 float.)

## Other additive variants from N (none beat current)
- **n27=N⊕K6min:** D=83963, additive **Rphi=1.2575271360882292,
  R2=.7917940900664697, RJ=.5821252739911515,
  Rfull=−.4459723790558363, Ea=9.309877541623132,
  target=5.482238748482337, Cfull=.35532512642382247** — worse than current
  n27 1.2465732363406032 (n15final+n12new).
- **n30=N⊕n9C1:** D=312953, **Rphi=1.3903625228806569,
  R2=.8812907877683867, RJ=.6388638276787562,
  Rfull=−.5412879326549407, Ea=10.44077384227096,
  target=6.148181290928061, Cfull=.20922905649151388** — worse than current
  n30 1.3749699121019736 (n15final²).
- n33=N⊕n12new: D=1167849, Rphi1.5197680120313501; (lattice min n33 is
  n18new+n15final1.5076336597110167).
- n36=N⊕n15final: D=4297379, Rphi1.6481646877927205; (lattice min n36 is
  n18new²1.6402974073200598).
- n42=N²: D=58262689, **Rphi=1.9213594634834674,
  R2=1.2396786002338125, RJ=.8724685090821751,
  Rfull=−.9882869802687662, Ea=15.078971968034507,
  target=8.879442725304122, Cfull=.03868007412794359.**
  (No current n33/36/42 references given; additive lattice minima listed.)

## All8 hitting lines in F7³ equal
[1,2,3],[1,2,4],[1,3,2],[1,3,5],[1,4,2],[1,4,5],[1,5,3],[1,5,4]: all
D3, Rphi=.1524906629527299,R2=.08125121108865302,
RJ=.08125121108865235,Rfull=.08125121108865258.  Partner line choice no effect.

## Additive lattice DP (n15..42, factors L3,K6min,n9C1,n12new,n15final,n18new,N)
| n | additive min Rphi | combo | status |
|---:|---:|---|---|
|15|.6874849560509868|n15final|current|
|18|.8201487036600299|n18new|current|
|21|.9606797317417337|N|current|
|**24**|**1.1131703946941842**|**N+L3**|**NEW record**|
|27|1.2465732363406032|n15final+n12new|current; N+K6min1.257527 worse|
|30|1.3749699121019736|n15final²|current; N+n9C11.390363 worse|
|33|1.5076336597110167|n18new+n15final|additive min (no ref)|
|36|1.6402974073200598|n18new²|additive min|
|39|1.7808284354017636|N+n18new|additive min|
|42|1.9213594634834674|N²|additive min|

No other additive variant beats current records; only n24 improves. Script total
2.5s (N full MITM2.1s; n24 direct compact eval; lattice DP).

## Caveats
n24/n27/n30/n33/n36/n42 hitting counts by direct-sum theorem/factor checks
(full n24 5.76M not enumerated); n24 direct compact eval done, huge n27/n30+
variants additive only; no order optimization of new n24; all numeric double;
no exact rational certificate; no global-min/all-n proof; no finite-only
Theta(C7) claim.

## Files
- `scripts/01_products_lattice.py`
- `outputs/01_products_lattice.json`, `02_summary.json`, `run.log`
