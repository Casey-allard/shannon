# Pod S / W3 Phase 71 — structure/theory/guidance for deep search from n18 D2069 .820148703660: EC/Elog/Ephi/gap/h, sign orbit, local probe, bounds

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase71, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase71/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-71 complete; D2069 reproduced via PodE n18_lib: D2069,rank6,pivots[0,1,2,3,5,9],hitting117648 bad0; per-level EC/Elog/Ephi/gap/h computed; sign stabilizer2 orbit131072; b* margin .767503866191>0; local60:28 valid,2 equal,26 worse Rphi, none lower; no Rphi≤0; no all-n proof |

## 0. Final n18 D2069 canonical / structure

K18 RREF identity rows as given; pivots [0,1,2,3,5,9], free columns [4,6,7,8,10,11,12,13,14,15,16,17] (12 free; RREF degrees6×12=72). rank6; **rank first9=5, last9=6 ⇒ MI(9|9)=(5+6−6)ln7=5ln7**; zero columns0; column nonzero counts [1,1,1,1,1,1,2,1,1,1,1,3,2,2,2,3,1,2]; hitting117648 bad0.
Reproduced with PodE `n18_lib` (MITM buildD+stats): **D=2069**, Z=5.836946568352741, E[a]=6.359843424194515, target=3.7450739710074648, Cfull=.03408358381113028, **Rphi=.8201487036600299**, **R2=.5210083565049737**, RJ=.3715502260715797, Rfull=−.3661345472349429; **gap=.299140347155056**. hist `{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,13:412,14:414,15:262,16:104,17:24,18:2}`.

## 1. Per-level EC/Elog/Ephi/gap/h (computed)

* EC=[.509417932,.559178685,.557999590,.538863998,.601471869,.540486078,.898046463,.740662561,.880067353,1,1,1,1,1,1,1,1,1]: levels1–9 nondegenerate, **levels10–18 deterministic (9 levels)**; near-det levels7 .898046,9 .880067,8 .740663.
* Elog(=E[−ln C])=[.67448652,.58358176,.58377864,.61854899,.52250640,.62347958,.13941330,.35524458,.16504257,0…] sum=4.266082327512.
* Ephi=[.68369946,.63221798,.63388032,.65370865,.59472385,.67065717,.14837829,.37107138,.17688557,0…] sum=4.565222674667.
* gap Eφ−E(−lnC)=[.00921294,.04863623,.05010168,.03515967,.07221745,.04717759,.00896499,.01582680,.01184300,0…] sum=.299140347155.
* Epnz per level=[.32404482,.28077108,.28077108,.29667512,.38613105,.30270102,.33924146,.46642920,.42583533,.25474932,.39088153,.25474932,.38613105,.33924146,.46944025,.25474932,.49685349,.41044752].
* h=Eφ−Epnz L=[.49288158,.46688239,.46854473,.47900777,.36734571,.49240785,**−.05138832**,.09640867,**−.07387293,−.15001235,−.23017551,−.15001235,−.22737814,−.19976661,−.27643581,−.15001235,−.29257844,−.24169719**]; sum=.820148703660=Rphi. Negative levels7,9–18 (nondeg7,9 + deterministic10–18); positive1–6,8 offset.
* Per-symbol .820148703660/18=**.045563816870** (best factor); Iq=**17.841640005434**=12ln7−lnZ−target; ratio **21.754152540646** (highest known; no universal C proof).

## 2. Symmetry / order

* Sign flips ±1 group2^18=262144 preserve hitting/D/weights/conditionals/Rphi,R2,RJ,Rfull fixed order. Stabilizer computed exactly: only identity and global −1 ⇒ stabilizer2, **sign orbit=131072**. Canonicalize RREF+sign normalize; quotient≤131072. Column scaling only±1; row GL6 invariance; RREF degrees72.
* n18new came from deep direct search plus **coordinate order polish** (Phase69 w2/w8); identity order is the final record order. Product/order theory: interleavings preserving internal factor order invariant; arbitrary coordinate permutations reordering 18 coordinates can change Rphi/R2; order search was material in discovering .820148703660 (order polish improved same D2069).
* No new order sample run here; coordinate order remains a search variable: target/D/Rfull permutation invariant; Rphi/R2 order-dependent; identity current best verified.

## 3. Local single-entry probe on D2069

60 random single-entry changes in free entries rows0..5 ([4,6,7,8,10,11,12,13,14,15,16,17]), new value≠old; hitting via n18_lib 117648:
* **28/60 hitting-valid (46.7%)**, 32 invalid; valid D range2033–2323; includes same D2069 (several).
* **None lowers Rphi below .820148703660.** 2 valid symmetry/equal to record (D2069, same Rphi/R2): trial2 `[3,10]3→4`, trial6 `[0,8]4→3`; remaining26 strictly worse Rphi **.826276–1.134215**.
  * Best distinct **.826276095287** at trial40/51 `[4,11]0→2`, D2069, R2 .530369066774, Rfull−.413839882202; next .833286548 at `[4,4]0→5`,D2085,R2 .534131224539; next .839441825 at `[0,15]1→3`,D2069,R2 .501433793 (R2 lower).
* Min local **R2 .480268427** at trial20 `[2,15]0→1`,D2113, but Rphi .914493117; local moves trade Rphi for R2.
* Immediate single-entry neighborhood has no lower; multi-entry/anneal/uphill/order needed. Hitting-valid rate ~47%, many valid worse.

## 4. Bounds / Rphi≤0 / limits

* Rigorous **Rphi≥R2**; N gap .299140347155>0; equality iff every conditional law uniform on support C=1/m a.s.; nonuniform EC levels/near-det ⇒strict.
* **Phase54 b* lower-bound margin computed for N: .767503866191>0** (using EC/E[C²] above; formula β0*18+β1 sumln+β2 sumEC+β3 sumEC2−target, sumln=−4.266082327512; β from Phase54). Strong positive; additive products margins positive: n21 N+L .767503866+.152485126=.919988992; n24 N+F etc. No universal/all-n lower proof.
* Iq N=17.841640005434, ratio21.754152540646 (new max); products weighted averages; no universal Iq≤C Rphi proof.
* Rphi≤0 would need average h≤0; N negatives7,9–18 offset positives1–6,8; Rphi .820149>0; no candidate; Rphi≤0⇒R2≤0; no all-n positivity.
* n18 below n9 absolute .429682791149 needs **.390465912511 (47.61%)** cut; per-symbol N .045563817 already slightly below n9 .047742532 but absolute n larger; no theorem forbids/no evidence.
* N is best per-symbol factor .045563817 < B .045832330 < A .046590690 < C .047742532 < F .049474567 < L .050830221; products: n18 N .8201487; n21 N+L .972639366614 new record; n24 N+F1.116996108001 new record; n27 B+A1.246573236 >N+C1.249831495; n30 B²1.374969912>N+A1.379236984. No no-go theorem; finite evidence only.

## 5. Guidance for w1/w2/w4

1. **Deep search from D2069** as best factor: multi-entry edits, row/sparse-row adds, column swaps/shears, crossover/re-RREF, hitting repair/SA; single-entry valid moves mostly raise Rphi (26/28), so accept uphill/anneal; hitting117648 cost, D2069 MITM fast (~0.04s build; stats quick).
2. Target near-det/EC reshaping: nondeg1–9, near-det7 .898046,9 .880067,8 .740663; deterministic10–18; h negative7,9–18, positive1–6,8. Aim target gain > Ephi gain; N already beat old via target+.216086 vs Ephi+.196259 while R2 worsened+.014722/gap −.034549.
3. **Order polish:** crucial in N discovery; continue coordinate order SA/hillclimb/DP; target/D/Rfull invariant; product order interleavings invariant; arbitrary factor reorder changes Rphi/R2.
4. Product lattice: N best; n21 N+L .972639366614, n24 N+F1.116996108001 new records; n27/n30 current B+A/B² still beat N+C/N+A; partner quality matters; nonproduct 21D/24D shears/twists untested may lower below additive; N+lattice search.
5. Bounds/track: Rphi≥R2 strict .299140; b* margin N .767504 positive; Iq ratio21.754153 new max; no universal/all-n; no Rphi≤0. No finite-only Θ claim.

## 6. Files

* `scripts/01_n18_probe.py` → `outputs/01_n18_probe.json` — PodE n18_lib reproduction, per-level EC/Elog/Ephi/EC2/Epnz/gap/h, b* margin/Iq, exact sign stabilizer/orbit,60 local single-entry probe results (28 valid).

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Verified/computed:** D2069 rank6,pivots[0,1,2,3,5,9],rankA9=5,last9=6,MI5ln7,hitting117648 bad0,D2069,Z5.836946568352741,Rphi .8201487036600299,R2 .5210083565049737,RJ .3715502260715797,Rfull−.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,gap.299140347155; EC/Elog/Ephi/gap/h; b* margin.767503866191;Iq ratio21.754152540646; sign stabilizer2/orbit131072. **Local60:**28 valid,2 equal,26 worse Rphi, none lower; best distinct .826276095287; minR2 .480268427 at Rphi .914493117. **Limits:** no lower found; no theorem forbids lower; multi-entry/anneal/order/nonproduct untested; no Rphi≤0/all-n. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
