# W3 Phase-61 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-243, tree-6be26c8968d658d3). **Scope:** only `runs/phase61/pod_s_spectral/w3_D153_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. D153 reproduced

K rows [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]. Direct D12: **D153,Z3.241831803464918**, hist `{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}`,Ea4.034708077850,target2.375888712211,Cfull.107709740021,Rfull−.147573449896.

Identity order: **Rphi=.565016543052443**, **R2=.343297148990817**,RJ.257369186785598,gap=.221719394062. (w2 .5650165430592486 vs w5/ours .565016543052443 diff~6.8e−12 rounding.)

rank4; **rank first9=4,last3=3,MI=3ln7** (same D141); zero columns0; column nonzero counts [1,1,1,1,2,1,3,3,3,1,1,2].
EC=[.556706434,.591846535,.541617478,.924832076,.547904652,.794501522,1,1,1,1,1,1]; levels7–12 deterministic, first6 nondeg; level4 near-det .9248.
Elog=[.585717227,.528095228,.613840686,.100601434,.612388232,.278543054,0...] sum2.719185861201; Ephi=[.635317067,.597294029,.650823382,.106713220,.661535468,.289222088,0...] sum2.940905255263; gap=[.049599841,.069198802,.036982696,.006111786,.049147236,.010679034,0...] sum.221719394.
h=[.469981475,.369915891,.477425260,**−.043299129**,.483911589,.021136903,**−.150012349,−.228943355,−.150012349,−.199766608,−.225945477,−.259375308**]; sum=Rphi. Deterministic tail7–12 negative h offset by positive1,2,3,5,6.

## 2. D153 vs D141perm

| qty | D141perm | D153 | delta |
|---|---:|---:|---:|
| D |141|153|+12|
| Ea |3.812281432|4.034708078|+.222426646|
| target |2.244909978|2.375888712|+.130978734|
| Cfull |.111068503|.107709740|−.003358763|
| Elog sum |2.586499213|2.719185861|+.132686648|
| Ephi sum |2.814163286|2.940905255|+.126741969|
| R2 |.341589236|.343297149|+.001707913|
| **Rphi** |.569253308|**.565016543**|**−.004236765**|
| gap |.227664073|.221719394|−.005944679|
| RJ |.268343231|.257369187|−.010974044|
| Rfull |−.047301849|−.147573450|−.100271601|

**Why lower Rphi despite larger D/higher R2:** Rphi=Ephi−target. D153 target gain .130979 > Ephi gain .126742 ⇒ Rphi −.004237. R2=Elog−target: Elog gain .132687 slightly > target gain ⇒ R2 +.001708. D153 first6 EC sum3.957409<D141perm4.053815; EC reshaped with near-det level4 .9248 and .548/.795; both have exactly6 deterministic tail levels7–12. D size/hist not monotone driver; target vs entropy tradeoff.

## 3. Order / lineage

300 random order perms: identity R2.343297149/Rphi.565016543 far better than best random Rphi **.580359823** (perm[8,0,2,4,9,3,6,5,1,10,7,11],R2.342411181); none lower Rphi. Min random R2 **.219402578** at perm[0,9,1,2,3,4,10,11,5,8,6,7],Rphi.630713379,RJ.154216110. Not exhaustive12!.

Lineage (Phase60 w2): seed K6r² block diag K6r rows [[0,2,0,6,4,0],[2,2,6,0,2,4]] repeated: D121,Rphi.593695,R2.34391. Anneal2 single-entry/column-swap hitting-rejection SA reached .56640757 then .565016543 D153; R2 stays~.3433; identity order from lineage.

## 4. Bounds/equality/Rphi≤0

Rphi≥R2 rigorous; D153 strict gap.221719; equality iff all conditional laws uniform on support C=1/m a.s. Phase54 b*(C)=−.942052342−.978519909lnC+2.885712484C−1.943660142C²≤φ gives D153 margin **.462336563>0** (below D141 .526230, above global min .416841). No universal lower bound/all-n proof.
Rphi≤0 needs average h≤0 (Phase49); D153 negative deterministic tail offset by positive levels1,2,3,5,6; weighted Rphi .565>0; Rphi≤0⇒R2≤0; no candidate; D149 negative-R2 Rphi.658>0.

## 5. Can n12 Rphi<.429682791149?/next moves

Need reduce **.13533375191 (23.95%)** from .565016543; per-symbol below .035806899 vs D153 .047084712 (D141 .047437776,n9 .047742532). D153 new slight per-level best; beating n9 absolute requires further~24% cut; no theorem impossible; D153 already6 deterministic levels/gap.222; no global lower bound.

Moves: continue w2 anneal from D153/K6r²/D141/Kstar²/D149/D171; single-entry/column-swap hitting-rejection; RREF first4 pivots; order optimization (identity good; coordinate swaps/hillclimb; min random R2 .2194 at Rphi .6307); keep MI3ln7 profile, move near-det level4/exact deterministic tail; local entries in last8 columns/column swaps with hitting repair; other block tensors/GL/sign canonicalization.

## Files

- `scripts/01_d153_structure.py` → `outputs/01_d153_structure.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Reproduced D153:** rank4,D153,Z3.2418318035,Rphi.565016543052443,R2.343297148991,RJ.257369186786,Rfull−.147573449896,Ea4.034708078,target2.375888712; rankA9=4,last3=3,MI3ln7; EC/Elog/Ephi/h. **Mechanism:** target gain .130979>Ephi gain .126742 ⇒Rphi−.004237; Elog gain .132687>target ⇒R2+.001708; gap−.005945. **Orders:** identity best; random bestRphi.58036,minR2.21940. **Bounds:** Rphi≥R2;b* margin.462337; no Rphi≤0; no all-n proof; no n12 below n9.42968. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
