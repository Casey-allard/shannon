# W3 Phase-84 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase84, tree-6be26c8968d658d3). **Scope:** only `runs/phase84/pod_s_spectral/w3_n18_gauge_theory/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D; no D-slicing.

## Structure/baseline
K18 from Phase79 w2 n18new; canonical pivots[0,1,2,3,5,9],free[4,6,7,8,10,11,12,13,14,15,16,17],degrees72,rank6,hitting117648 bad0,signstab2/orbit131072. MI cuts k|18−k:9(5,6)5ln7;3(3,6)3ln7;6(5,6)5ln7;12(6,6)6ln7;15(6,3)3ln7—**all positive, nonproduct standalone; no direct-sum factor**.
Full D2069,Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,**Rphi.8201487036600299,R2.5210083565049737,RJ.3715502260715797,Rfull−.3661345472349429,gap.2991403471550562,per.045563816870,b* margin.767503866191205,Iq17.84164000543358,ratio21.754152540646263.** EC nondeg1–9,det10–18; arrays JSON.

## Gauge/probes (full D MITM+full hit117648)
- rowGL4/4 valid D2069,Rphi exact tie .8201487036600299; sign2/2 valid D2069 exact tie — no lower.
- Order: **all153 swaps no lower**; best Rphi tied base swaps[9,10]/[9,11]/[9,12]; minR2 swap[4,10] R2.235159817908 at Rphi.897642000774 (R2 huge lower at Rphi cost), swap[4,13] R2.338562685731 at Rphi.885206577717. Identity single-swap Rphi local optimum. 30 random full perms minRphi.938558626473 all worse.
- non± scalings6:0/6 valid (bad22,2,48,22,6,4).
- replace1 30: **1 valid/29 invalid(3.3%)** col15,D2339,Rphi.951590472563,R2.626449108095 worse.
- replace2 15:0/15 valid.
- shears30: **12 valid/18 invalid(40%)**, D2069–2261; best Rphi**.878482428505**(dst13/src16/c4,D2139,R2.583129273059); then .900093,.903895,.909625(dst9/src13/c2,D2069,R2.491740487279,RJ.352226<base),.913474,.932344,.951,.966853,.967706,.986310,1.063518,1.081131. **No shear lower Rphi.** Min shear R2.491740<base at Rphi.909625 higher; R2/RJ cost trade.
- **No lower Rphi candidate** in full probes.

## Additive thresholds for N improvement Δ
Enumeration known factors:
- n33 current M+A1.5059860904577356; best N-alt N+B1.5076336597110167 → need **Δ>.001647569253** (N≤.818501134406749).
- n36 current M+B1.634382766219106; best N-alt N²1.6402974073200598 → need **Δ>.002957320550** per N (N≤.817191383109553).
- n39 current N+M1.767046513828149 already contains N → **any Δ>0 lowers by Δ**.
- n45 current M²+L2.0462862832898887; best N-alt N+M+F2.063893918169507 → need **Δ>.017607634880** (N≤.802541068780412).
- n48 current M²+F2.190643024677596; best N-alt N+B+B2.1951186157620035 → need **Δ>.004475591084** (N≤.815673112575623).
Factor per-symbol current: M21 .045090373 best, N .045563817 second, B .045832330, A .046590690,C .047742532,F .049474567,L .050830221. N improvement propagates n18/n39 directly; thresholds for n33/n36/n48/n45.

## Bounds/guidance
Rphi≥R2 strict gap.299140347155; b* margin.767503866191>0; Iq ratio21.754152540646; no Rphi≤0; below n9 .429682791149 needs.390465912511(~47.61%) cut; no theorem/no evidence/no all-n; no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
Only structural edits outside rowGL/sign/perm can lower Rphi; hitting harsh (non±0/6,replace1 1/30,replace2 0/15,shears12/30); valid structural Rphi≥.878482>base, no lower; seek structured shears/replacements/multi-entry/anneal/row adds/crossover; D2069 nonproduct all MI cuts positive; N thresholds as above for additive propagation.

## Files
README.md,submission.md/json,scripts/01_n18_gauge.py,outputs/01_n18_gauge.json.
