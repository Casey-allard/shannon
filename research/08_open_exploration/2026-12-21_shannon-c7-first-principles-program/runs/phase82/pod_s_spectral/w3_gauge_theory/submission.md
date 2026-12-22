# W3 Phase-82 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase82, tree-6be26c8968d658d3). **Scope:** only `runs/phase82/pod_s_spectral/w3_gauge_theory/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D rebuild always; no D-slicing.

## Baseline
K24 current n24; canonical pivots[0,1,2,3,4,7,11,21],free16,degrees128,rank8,hitting5764800 bad0,signstab4/orbit4194304,MI21|3=0. Full D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571838,**Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull−.3869241080500121,gap.414558254836425,per.045807853880,b* margin1.047266532893792>0,Iq23.91857551061478,ratio21.756254586422.**

## Gauge classification
- **rowGL8 (K→AK, A∈GL8(F7)): exact gauge.** Same rowspace/hitting/D/weights; all metrics invariant. 3 random A full MITM: D23163 all; Rphi1.0993884731217696–.1217713,R2.6848302182853443–.3450,RJ.4974200783805314–.5376,Rfull−.386924108050013–.0121 (e−15 numerical); no lower.
- **column sign flips ±1: exact gauge** ({3,4}→{3,4}; D sign-flipped, weights/conditionals same); 2 random sign full MITM D23163,Rphi1.0993884731217696/.1217687,R2.6848302182853452; no lower.
- **column permutations: order-only gauge**: D/rank/hitting/target/Ea/Cfull/Rfull invariant, **Rphi/R2/RJ change**. 2 random full perms Rphi1.619383670102(R2 1.085346162804,RJ.824057149310),1.537474722587(R2 1.025895713596,RJ.777570744694), both >base; hitting preserved by permutation.
- **non± column scalings a∈{2,3,4,5}: NOT hitting gauge.** 0/4 valid: col14×3 bad6,col7×5 bad46,col4×4 bad116,col23×2 bad2. Only ±1 preserve hitting universally.
- **column replacements/shears: structural moves** changing D/code/hitting; random valid subsets none lower Rphi in sample.

## Full-kernel probes (total16.8s)
- rowGL3/3 valid D23163 exact ties no lower; sign2/2 valid exact; perm2 order raise Rphi; non± scale0/4 valid.
- **replace line-block cols21–23 (10):2 valid/8 invalid(20%)**. valid col21,D35021,Rphi1.507285563930,R2.965064435272,RJ.695509496948,Rfull−.912629305012; col21,D29817,Rphi1.335470809213,R2.779676546651,RJ.569003735434,Rfull−.825473861711; both >base.
- **replace n21 cols0–20 (10):1 valid/9 invalid(10%)**: col16,D33849,Rphi1.535272132974,R2 1.017567190906,RJ.733593945324,Rfull−.741877449926; >base.
- **shears K[:,j]+=cK[:,k] (10):5 valid/5 invalid(50%)**: valid:
  dst21/src9/c3,D24273,Rphi1.323870305895,R2.811653563009;
  dst3/src22/c6,D27171,Rphi**1.107303851049**(closest,+0.007915),R2.694234427500,RJ.478584290208,Rfull−.533929121208;
  dst7/src12/c5,D24375,Rphi1.223923085507,R2.781320715892;
  dst21/src17/c1,D28473,Rphi1.204331456202,R2**.647358183214**,RJ**.440550310599**,Rfull−.621932876050 (R2/RJ lower than base at Rphi cost);
  dst11/src20/c4,D25545,Rphi1.360910167114,R2.869249604280.
  **No shear lower Rphi in10.**

## Guidance/bounds
Only structural moves outside rowGL/sign/permutation can lower Rphi. Hitting filter: line20%,n21 10%,shears50%,non±0/4; full hit5764800 required. Closest shear1.107304(+.007915) with D27171/R2 higher; shear trial6 trades R2/RJ down for Rphi up. Seek structured n21↔line shears/multi-column hitting-preserving edits/nonproduct twists, or improve n21 M (best per-symbol .045090373) to propagate n24; L weakest .050830221/all hitting lines equal; order changes Rphi/R2/RJ but random reorder raises Rphi; block9↔11 R2-only.
Rphi≥R2 strict gap.414558254836; b* margin1.047266532893792>0; Iq ratio21.756254586422; no Rphi≤0; below n9 needs.669705681972(~60.9%) cut; no theorem/no evidence/no all-n; no finite-only Θ; corridor unchanged`3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## Files
- `scripts/01_gauge.py` → `outputs/01_gauge.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict
Verified baseline/invariants; rowGL/sign exact gauges no lower; perm order changes raise Rphi; non± scalings invalid; random line/n21 replacements/shears valid rates20/10/50%, none lower Rphi; best distinct shear Rphi1.107303851049>base; shear trial6 lowers R2 .647358/RJ .440550 at Rphi1.204331. No lower candidate found in27 full-kernel structural/gauge evals+order probes. Small samples; no exhaustive search; no Rphi≤0/all-n; no finite-only Θ.
