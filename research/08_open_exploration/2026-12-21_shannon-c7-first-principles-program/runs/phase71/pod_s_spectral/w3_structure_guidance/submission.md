# W3 Phase-71 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase71, tree-6be26c8968d658d3). **Scope:** only `runs/phase71/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. D2069 reproduced + per-level stats

K18 RREF identity rows given; pivots[0,1,2,3,5,9],free[4,6,7,8,10,11,12,13,14,15,16,17] (12 free;RREF degrees72). rank6; **rankA9=5,rankB9=6⇒MI(9|9)=5ln7**; zero cols0; col counts [1,1,1,1,1,1,2,1,1,1,1,3,2,2,2,3,1,2]; hitting117648 bad0.
PodE n18_lib reproduction: **D=2069**,Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,**Rphi.8201487036600299**,**R2.5210083565049737**,RJ.3715502260715797,Rfull−.3661345472349429; **gap.299140347155**; hist given.
**EC=[.509417932,.559178685,.557999590,.538863998,.601471869,.540486078,.898046463,.740662561,.880067353,1×9]**: nondeg1–9, **deterministic10–18 (9 levels)**; near-det7 .898046,9 .880067,8 .740663.
**Elog**=[.67448652,.58358176,.58377864,.61854899,.52250640,.62347958,.13941330,.35524458,.16504257,0…] sum4.266082327512.
**Ephi**=[.68369946,.63221798,.63388032,.65370865,.59472385,.67065717,.14837829,.37107138,.17688557,0…] sum4.565222674667.
**gap**=[.00921294,.04863623,.05010168,.03515967,.07221745,.04717759,.00896499,.01582680,.01184300,0…] sum.299140347155.
**Epnz**=[.32404482,.28077108,.28077108,.29667512,.38613105,.30270102,.33924146,.46642920,.42583533,.25474932,.39088153,.25474932,.38613105,.33924146,.46944025,.25474932,.49685349,.41044752].
**h**=[.49288158,.46688239,.46854473,.47900777,.36734571,.49240785,**−.05138832**,.09640867,**−.07387293,−.15001235,−.23017551,−.15001235,−.22737814,−.19976661,−.27643581,−.15001235,−.29257844,−.24169719**]; sum=.820148703660=Rphi; negatives7,9–18; positives1–6,8 offset.
per-symbol.045563816870; Iq17.841640005434=12ln7−lnZ−target; ratio21.754152540646 highest known.

## 2. Symmetry/order

Sign flips±1 group2^18=262144 preserve hitting/D/weights/conditionals/Rphi/R2/RJ/Rfull fixed order. **Exact stabilizer=2** (identity and global−1) ⇒ **orbit=131072**; canonicalize RREF+sign; quotient≤131072. Row GL6 invariance; column scaling only±1. n18new discovered by deep direct search plus **coordinate order polish** (Phase69 w2/w8); identity is final record order. Interleavings preserving internal factor order invariant; arbitrary full18 reorders change Rphi/R2; order remains search variable (target/D/Rfull invariant).

## 3. Local single-entry probe (D2069)

60 random single-entry changes in free columns, rows0..5, new≠old; hitting n18_lib117648:
- **28/60 hitting-valid (46.7%)**,32 invalid; valid D2033–2323 incl many D2069.
- **None lowers Rphi below .820148703660.** 2 valid symmetry/equal (D2069,same Rphi/R2): [3,10]3→4 and [0,8]4→3; remaining26 worse Rphi **.826276–1.134215**.
- Best distinct **.826276095287** at [4,11]0→2(D2069,R2.530369066774,Rfull−.413839882202), trial40/51; next .833286548 at [4,4]0→5,D2085,R2.534131224539; next .839441825 at [0,15]1→3,D2069,R2.501433793.
- Min local **R2 .480268427** at [2,15]0→1,D2113,Rphi.914493117; local moves trade Rphi for R2.
- Immediate single-entry neighborhood no lower; multi-entry/anneal/uphill/order needed.

## 4. Bounds/Rphi≤0/limits

Rphi≥R2 strict; N gap.299140347155; equality iff every conditional law uniform on support C=1/m; nonuniform ⇒strict.
**Phase54 b* margin N=.767503866191>0** (computed using EC/E[C²]; sumln−4.266082327512; β from Phase54); additive products positive (n21 N+L .919988992; n24 N+F positive). No universal/all-n proof.
Iq N17.841640005434,ratio21.754152540646(new max); products weighted averages; no universal Iq≤C Rphi proof.
Rphi≤0 needs avg h≤0; N negatives7,9–18 offset positives1–6,8; Rphi.820149>0; no candidate; Rphi≤0⇒R2≤0; no all-n.
n18 below n9 .429682791149 needs **.390465912511(47.61%)** cut; per-symbol N.045563817 below n9.047742532 but n larger; no theorem/no evidence.
N best per-symbol .045563817<B.045832330<A.046590690<C.047742532<F.049474567<L.050830221; products n18 N.8201487,n21 N+L.972639366614 new record,n24 N+F1.116996108001 new record,n27 B+A1.246573236>N+C1.249831495,n30 B²1.374969912>N+A1.379236984. No no-go theorem; finite evidence only.

## 5. Guidance

1. Deep search from D2069 as best factor: multi-entry edits,row/sparse-row adds,column swaps/shears,crossover/re-RREF,hitting repair/SA; single-entry valid mostly raise Rphi (26/28), accept uphill/anneal; hitting117648 cost, D2069 MITM fast (~0.04s build).
2. Target near-det/EC reshaping: nondeg1–9,near-det7 .898046,9 .880067,8 .740663,deterministic10–18; h negative7,9–18,positive1–6,8. Aim target gain>Ephi gain; N beat old via target+.216086 vs Ephi+.196259 while R2+.014722/gap−.034549.
3. **Order polish:** crucial in N discovery; continue coordinate order SA/hillclimb/DP; target/D/Rfull invariant; product interleavings invariant; arbitrary reorder changes.
4. Product lattice: N best; n21 N+L .972639366614,n24 N+F1.116996108001 new records; n27/n30 current B+A/B² still beat N+C/N+A; partner quality matters; nonproduct21D/24D shears/twists untested; N+lattice search.
5. Track Rphi≥R2 strict.299140,b* marginN.767504 positive,Iq ratio21.754153 new max; no universal/all-n;no Rphi≤0. No finite-only Θ claim.

## Files

- `scripts/01_n18_probe.py` → `outputs/01_n18_probe.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** D2069 rank6,pivots[0,1,2,3,5,9],rankA9=5,last9=6,MI5ln7,hitting117648 bad0,D2069,Z5.836946568352741,Rphi.8201487036600299,R2.5210083565049737,RJ.3715502260715797,Rfull−.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,gap.299140347155; EC/Elog/Ephi/gap/h;b* margin.767503866191;Iq ratio21.754152540646;sign stabilizer2/orbit131072. **Local60:**28 valid,2 equal,26 worse Rphi,none lower;best distinct.826276095287;minR2.480268427 at Rphi.914493117. **Limits:** no lower found;no theorem forbids;multi-entry/anneal/order/nonproduct untested;no Rphi≤0/all-n. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
