# Pod S / W3 Phase 62 — structure of new D153v2 record .559088280290 vs old D153 .565016543 and D141 .569253

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-246, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase62/pod_s_spectral/w3_D153v2_structure/` only |
| status | phase-62 complete; D153v2 reproduced: D153,Z3.241831803465,rank4,first9=4,last3=3,MI3ln7,Rphi **.559088280290**,R2 **.334066366979**; two near-deterministic levels6/8 plus deterministic tail; lower than oldD153 by .005928 via Ephi drop > target drop; b* margin .458255>0; no Rphi≤0; no all-n proof |

## 0. D153v2 reproduced / profile

K rows:
r0=(1,0,0,0,2,2,0,0,0,3,0,0), r1=(0,1,0,0,0,0,2,5,4,0,0,4), r2=(0,0,1,0,0,0,4,0,5,0,0,0), r3=(0,0,0,1,0,4,6,5,6,0,2,0).

Direct D12 enumeration: **D=153**, Z=3.2418318034649185, hist `{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}`. Identity order:
* **Rphi=.559088280289616**, **R2=.334066366978966**, RJ=.251794567452630, Rfull=−.144404680290203
* E[a]=4.029036883450887, target=2.372549157898806, Cfull=.107728136768389, gap Rphi−R2=**.225021913311**.
* rank4; **rank first9=4, last3=3, MI=(4+3−4)ln7=3ln7**; no zero columns; column nonzero counts [1,1,1,1,1,2,3,2,3,1,1,1].
* EC=[.541818704,.556821183,.592125826,.550606318,.780160965,.974934587,1,.968896465,1,1,1,1]: levels1–6 and8 nondegenerate; levels7,9–12 deterministic1; **two near-deterministic levels6 (.9749346) and8 (.9688965)** plus deterministic tail.
* Elog=[.612823828,.585664409,.527967371,.605092252,.300636481,.032800042,0,.041631142,0,0,0,0] sum=2.706615524878 (R2+target).
* Ephi=[.650725118,.635161723,.596885097,.655298229,.312842554,.036573213,0,.044151505,0,0,0,0] sum=2.931637438188 (Rphi+target).
* Per-level gap Eφ−E(−lnC)=[.037901290,.049497314,.068917727,.050205976,.012206073,.003773172,0,.002520363,0,0,0,0], sum=.225021913311.
* h=Eφ−Epnz L=[.477686246,.469826130,.446872748,.482059988,.046571195,**−.188853132,−.150012349,−.183226634,−.150012349,−.224778999,−.267277956,−.199766608**]; sum=Rphi. Levels6–12 negative h (near-deterministic6,8 and deterministic7,9–12), offset by positive levels1–5.

## 1. New vs old D153 vs D141perm

| quantity | D141perm | old D153 | **new D153v2** | new−old |
|---|---:|---:|---:|---:|
| D |141|153|**153**|0|
| E[a] |3.812281432|4.034708078|**4.029036883**|−.005671194|
| target |2.244909978|2.375888712|**2.372549158**|−.003339554|
| Cfull |.111068503|.107709740|**.107728137**|+.000018397|
| Elog sum |2.586499213|2.719185861|**2.706615525**|−.012570336|
| Ephi sum |2.814163286|2.940905255|**2.931637438**|−.009267817|
| **R2** |.341589236|.343297149|**.334066367**|−.009230782|
| **Rphi** |.569253308|.565016543|**.559088280**|**−.005928263**|
| gap Rphi−R2 |.227664073|.221719394|**.225021913**|+.003302519|
| RJ |.268343231|.257369187|**.251794567**|−.005574619|
| Rfull |−.047301849|−.147573450|**−.144404680**|+.003168770|

**Why new lower Rphi by .005928:** Rphi=Ephi−target. Ephi sum drops .009267817 while target drops only .003339554 ⇒ Rphi drops .005928263. R2=Elog−target: Elog sum drops .012570336 > target drop .003339554 ⇒ R2 drops .009230782. New has lower E[a] slightly (−.00567), but reshaped EC profile reduces entropy far more: old had near-det level4 .9248 (φ .1067) +6 exact deterministic; new has **two near-deterministic levels6 .9749346 (φ .036573) and8 .9688965 (φ .044152)** +5 exact deterministic. Sum EC rises slightly (new nondeg EC sum4.965364 +5 vs old first6 sum3.957409+6; total9.965364 vs9.957409) but φ near C→1 is tiny, so Ephi sum lower; D size same153; hist shifts mass to levels7–10. Gap increases .003303 (new less R2-gap-efficient than old) but both Ephi/Elog sums fall enough.

## 2. Order sensitivity / lineage

* Task states identity order is **exact DP optimal**; our 300 random coordinate permutations all worse: best random Rphi **.589432069** (perm [1,8,3,0,7,4,5,2,6,10,11,9],R2 .336278066); min random R2 **.193736287** at Rphi .628604731 (perm [3,1,0,4,11,5,8,10,7,9,2,6]). No lower Rphi in sample; identity strong; order search/DP remains relevant for Rphi/R2 tradeoff.
* **Lineage:** Phase60 K6r² block-tensor seed (K6r rows [[0,2,0,6,4,0],[2,2,6,0,2,4]] repeated) → old D153 .565016543 (anneal2) → **new D153v2 .559088280** (mutation/annealing on hitting subspaces, identity order retained). R2 also drops .343297→.334066; old D141 .569253.

## 3. Bounds / equality / Rphi≤0

* Rigorous **Rphi≥R2** (φ(C)≥−lnC); new strict gap .225021913. Equality iff all conditional laws uniform on support C_i∈{1/m} a.s.; new EC nonreciprocal/nonuniform (near-det6/8 not uniform) ⇒strict.
* Phase54 lower bound b*(C)=−.942052342−.978519909lnC+2.885712484C−1.943660142C²≤φ gives D153v2 margin **.458254768>0** (oldD153 .462337,D141 .526230,global known min .416841). All known positive; no universal proof.
* Rphi≤0 would need average h≤0 (Phase49); new has negative-h levels6–12 but positive levels1–5 dominate; weighted Rphi .559088>0. Rphi≤0⇒R2≤0; no Rphi≤0 candidate; negative-R2 D149 Rphi .658>0; no all-n positivity.

## 4. Can n12 Rphi<.429682791149? / guidance

Need cut **.129405489140 (23.15%)** from .559088280290 to beat n9 best; per-symbol must drop below .035806899 vs new **.046590690** (oldD153 .047084712,D141 .047437776,n9 .047742532). New improves per-symbol ~1.05% vs oldD153, now ~2.4% below n9; still far from absolute n9. No theorem forbids; D153v2 has5 exact deterministic +2 near-deterministic levels and lower Ephi via φ near1; longer/reshaped planes could continue; no global lower bound/all-n.

Guidance for w1/w2/w4:
1. Continue mutation/anneal from **D153v2** and lineage K6r²→oldD153→new; single-entry/column-swap hitting-rejection; seeds new,old D141,K6r²,Kstar²,D149,D171; keep RREF first4 pivots.
2. Target: near-deterministic levels6/8 are productive (reduce Ephi with small target loss); test converting them to exact1 or adding more near-det levels while preserving target/hitting; inspect EC/Elog/Ephi/h per level; D153 fixed153.
3. Order: identity exact DP optimal; coordinate/order search for Rphi/R2 tradeoff (min random R2 .1937 at Rphi .6286); target/D/Rfull permutation-invariant; sign flips symmetry.
4. Explore local column entries/swaps, other K6 block tensors and D141/D149/D171 basins; global hitting repair/CP-SAT; track Phase54 b* margin and gap.
5. No Rphi≤0; no n12 below n9; no all-n proof; no finite-only Θ claim.

## 5. Files

* `scripts/01_d153v2_structure.py` → `outputs/01_d153v2_structure.json` — direct D/trie metrics, EC/Elog/Ephi/EC2/h/gap, ranks/columns, b* margin,300-order sample, hist.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Reproduced:** D153v2 rank4,D153,Z3.2418318035,Rphi .559088280290,R2 .334066366979,RJ .251794567453,Rfull −.144404680290,Ea4.029036883451,target2.372549157899; rankA9=4,last3=3,MI3ln7,zero cols0; EC/Elog/Ephi/h/gap. **Mechanism:** Ephi sum −.009268 > target −.003340 ⇒ Rphi −.005928; Elog sum −.012570 > target ⇒ R2 −.009231; near-det levels6 .97493,8 .96890 φ values small; gap increases .003303. **Orders:** identity exact DP optimal; random300 bestRphi .58943,minR2 .19374. **Bounds:** Rphi≥R2; b* margin .458255; no Rphi≤0; no all-n proof; n12 below n9 needs23.15% cut. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
