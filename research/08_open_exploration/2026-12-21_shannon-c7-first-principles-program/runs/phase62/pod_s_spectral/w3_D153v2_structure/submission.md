# W3 Phase-62 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-246, tree-6be26c8968d658d3). **Scope:** only `runs/phase62/pod_s_spectral/w3_D153v2_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. D153v2 reproduced

K rows [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]. Direct D12: **D153,Z3.2418318034649185**, hist `{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}`,Ea4.029036883450887,target2.372549157898806,Cfull.107728136768389,Rfull−.144404680290203.

Identity order: **Rphi=.559088280289616**, **R2=.334066366978966**,RJ.251794567452630,gap=.225021913311. rank4; **first9=4,last3=3,MI3ln7**; zero columns0; column nonzero counts [1,1,1,1,1,2,3,2,3,1,1,1].
EC=[.541818704,.556821183,.592125826,.550606318,.780160965,.974934587,1,.968896465,1,1,1,1]: levels1–6,8 nondeg; levels7,9–12 deterministic; **near-deterministic levels6 .9749346 and8 .9688965**.
Elog=[.612823828,.585664409,.527967371,.605092252,.300636481,.032800042,0,.041631142,0,0,0,0] sum2.706615524878; Ephi=[.650725118,.635161723,.596885097,.655298229,.312842554,.036573213,0,.044151505,0,0,0,0] sum2.931637438188; gap=[.037901290,.049497314,.068917727,.050205976,.012206073,.003773172,0,.002520363,0,0,0,0] sum.225021913311.
h=[.477686246,.469826130,.446872748,.482059988,.046571195,**−.188853132,−.150012349,−.183226634,−.150012349,−.224778999,−.267277956,−.199766608**]; sum=Rphi. Levels6–12 negative (near-det6,8 + det7,9–12), positive1–5 dominate.

## 2. New vs oldD153 vs D141perm

| qty | D141perm | oldD153 | **new D153v2** | new−old |
|---|---:|---:|---:|---:|
| D |141|153|153|0|
| Ea |3.812281432|4.034708078|4.029036883|−.005671194|
| target |2.244909978|2.375888712|2.372549158|−.003339554|
| Cfull |.111068503|.107709740|.107728137|+.000018397|
| Elog sum |2.586499213|2.719185861|2.706615525|−.012570336|
| Ephi sum |2.814163286|2.940905255|2.931637438|−.009267817|
| R2 |.341589236|.343297149|**.334066367**|−.009230782|
| **Rphi** |.569253308|.565016543|**.559088280**|**−.005928263**|
| gap |.227664073|.221719394|.225021913|+.003302519|
| RJ |.268343231|.257369187|.251794567|−.005574619|
| Rfull |−.047301849|−.147573450|−.144404680|+.003168770|

**Why lower .005928:** Rphi=Ephi−target; Ephi sum drops .009267817 while target drops only .003339554 ⇒Rphi−.005928263. R2=Elog−target; Elog drops .012570336 > target drop ⇒R2−.009230782. New has slightly lower Ea, but reshaped EC reduces entropy far more: old near-det level4 .9248 φ.1067 +6 exact det; new two near-det levels6 .9749346 (φ.036573) and8 .9688965 (φ.044152) +5 exact det. Nondeg EC sum4.965364+5 vs old3.957409+6 (total9.965364 vs9.957409 slightly higher) but φ near C→1 tiny, lowering Ephi sum. D same153, hist shifts to7–10. Gap increases .003303.

## 3. Order/lineage

Task: identity order **exact DP optimal**. Our300 random perms all worse: best random Rphi **.589432069** (perm[1,8,3,0,7,4,5,2,6,10,11,9],R2.336278066); min random R2 **.193736287** at Rphi.628604731 (perm[3,1,0,4,11,5,8,10,7,9,2,6]); no lower Rphi in sample.

Lineage: K6r² block-tensor seed (K6r rows [[0,2,0,6,4,0],[2,2,6,0,2,4]] repeated) → oldD153 .565016543 (Phase60 anneal2) → **new D153v2 .559088280** (mutation/annealing hitting subspaces, identity retained). R2 also drops .343297→.334066.

## 4. Bounds/equality/Rphi≤0

Rphi≥R2 rigorous; new strict gap.225021913. Equality iff all conditional laws uniform on support C=1/m a.s.; nonuniform ⇒strict. Phase54 b* gives new margin **.458254768>0** (old .462337,D141 .526230,known min .416841). No universal/all-n proof.
Rphi≤0 needs average h≤0; new negative levels6–12 offset by positive1–5; Rphi .559088>0; Rphi≤0⇒R2≤0; no candidate; negative-R2 D149 Rphi.658>0.

## 5. Can n12 Rphi<.429682791149? / guidance

Need cut **.129405489140 (23.15%)** from .559088280290; per-symbol must drop below .035806899 vs new **.046590690** (old .047084712,D141 .047437776,n9 .047742532). New per-symbol ~1.05% better than oldD153, ~2.4% below n9; still far from absolute n9. No theorem forbids; D153v2 has5 exact deterministic +2 near-det, Ephi lowered via φ near1; longer/reshaped could continue; no global lower.

Guidance w1/w2/w4: continue mutation/anneal from D153v2 and K6r²→oldD153→new lineage; single-entry/column-swap hitting-rejection; seeds new,old,D141,K6r²,Kstar²,D149,D171; RREF first4 pivots; explore keeping/making near-det levels6/8 exact1 or adding near-det levels with small target loss; order DP optimal identity (min random R2 .1937 at Rphi.6286); local column entries/swaps; other K6 tensors/D141/D149/D171 basins; global hitting repair/CP-SAT; track b* margin/gap.

## Files

- `scripts/01_d153v2_structure.py` → `outputs/01_d153v2_structure.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Reproduced D153v2:** rank4,D153,Z3.2418318035,Rphi.559088280290,R2.334066366979,RJ.251794567453,Rfull−.144404680290,Ea4.029036883451,target2.372549157899; rankA9=4,last3=3,MI3ln7; EC/Elog/Ephi/h/gap. **Mechanism:** Ephi−.009268>target−.003340⇒Rphi−.005928; Elog−.012570>target⇒R2−.009231; near-det levels6/8 small φ; gap+.003303. **Bounds:** Rphi≥R2;b* margin.458255; no Rphi≤0; no all-n; n12 below n9 needs23.15% cut. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
