# W3 Phase-86 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase86, tree-6be26c8968d658d3). **Scope:** only `runs/phase86/pod_s_spectral/w3_n12_gauge_theory/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D; no D-slicing.

## Structure/baseline
K12 exact rows given/Phase79 w4 n12_current; canonical pivots[0,1,2,3],free[4,5,6,7,8,9,10,11],degrees32,rank4,hitting2400 bad0,signstab2/orbit2048. MI cuts k|12−k:3(3,4)3ln7;4(4,4)4ln7;6(4,4)4ln7;8(4,4)4ln7;9(4,3)3ln7—**all positive, nonproduct standalone; no direct-sum factor**.
Full D153,Z3.241831803464918,Ea4.029036883450888,target2.3725491578988067,Cfull.10772813676838937,**Rphi.5590882802896155,R2.33406636697896497,RJ.25179456745264783,Rfull−.14440468029020348,gap.22502191331065058,per.0465906900241346,b* margin.5387593617989981,Iq12.018593493061891,ratio21.496772364529072.** EC/Elog/Ephi arrays JSON.

## Gauge/probes (full D MITM6+6/full hit2400)
- rowGL8/8 valid D153 exact ties; sign4/4 valid D153 exact ties — no lower.
- Order: **all66 single swaps** no lower Rphi; many tied base .5590882802896151; **minR2 swap[2,9] R2.134423450457 atRphi.624879261513,RJ.083429303343**; Rfull invariant. 50 random full perms bestRphi.599069974911 all worse.
- non± scalings10:0/10 valid.
- replace1 100: **13 valid/87 invalid(13%)**,D127–193,bestRphi**.6038948188625723**(col8,D127,R2.386312112756) >base; min validR2.386312>base.
- replace2 50:0/50 valid; replace3 consecutive-block20:0/20 valid.
- shears100: **50 valid/50 invalid(50%)**,D123–161; **best Rphi ties base .5590882802896155** at trial41 dst3/src10/c6,D153 and trial68 dst1/src11/c3,D153 (R2/RJ equal base); remaining valid .571124–>base (next dst6/src10/c6,D153,.571124,R2.342256; dst2/src4/c1,D149,.574028; ...); **no shear lower Rphi or R2** (minR2 equals base at ties; next D123 shear59 Rphi.601193,R2.334770>base).
- **No lower Rphi candidate** found.

## Additive threshold for A=n12 improvement Δ
- **n33=M21⊕A current Rphi1.5059860904577356** (=.9468978101681191+.5590882802896155; task1.5059860904577516/7344 rounding),rank11,D7721×153=1,181,313,Z=7.832192218161073×3.241831803464918,R2/RJ/Rfull additive. **Any Δ>0 lowers n33 by Δ exactly** (new n33=1.5059860904577356−Δ,D=7721×Dnew,Z/target/Ea/Cfull product,rank11). No threshold barrier; A current partner in n33.
- Other current records n42=M²,n45=M²+L,n48=M²+F,n39=M+N,n24=M+L,n36=M+B,n30=B² do not contain A; unaffected unless A enters alternatives.
Factor per-symbol: M21 .045090373 best,N .045563817,B .045832330,A .046590690,C .047742532,F .049474567,L .050830221. A improvement high-leverage for n33 only current.

## Bounds/guidance
Rphi≥R2 strict gap.225021913311;b* margin.538759361799>0;Iq ratio21.496772364529;no Rphi≤0; below n9 .429682791149 needs.129405488860(~23.1%) cut; no theorem/no evidence/no all-n; no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
Only structural edits outside rowGL/sign/perm can lower Rphi; hitting filter harsh; structural D123–193,best replacementRphi.603895>base,shears best tie base/no lower; seek structured shears/replacements/multi-entry/anneal/row adds/crossover; D153 nonproduct all cuts positive; A improvement lowers n33 directly.

## Files
README.md,submission.md/json,scripts/01_n12_gauge.py,outputs/01_n12_gauge.json.
