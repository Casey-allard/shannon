# Pod S / W3 Phase 61 — structure of new D153 n12 Rphi record vs D141; search/order guidance and bounds

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-243, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase61/pod_s_spectral/w3_D153_structure/` only |
| status | phase-61 complete; D153 reproduced: rank4,hitting? direct D153,Z3.2418318035,Rphi .565016543052443,R2 .343297148991; same MI3ln7 as D141, same first9=4/last3=3; lower Rphi than D141 via target↑>.Ephi↑; order identity best in300 random; b* margin .462337>0; no Rphi≤0; no all-n proof |

## 0. D153 reproduced / profile

K rows (RREF/systematic first4 pivots):
r0=(1,0,0,0,4,0,3,2,3,0,0,1), r1=(0,1,0,0,2,0,3,1,6,2,0,4), r2=(0,0,1,0,0,2,0,2,0,0,3,0), r3=(0,0,0,1,0,0,5,0,3,0,0,0).

Direct D12 enumeration: **D=153**, Z=3.241831803464918, weight hist `{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}`, E[a]=4.034708077850,target=2.375888712211,Cfull=.107709740021,Rfull=−.147573449896. Identity order:
**Rphi=.565016543052443**, **R2=.343297148990817**, RJ=.257369186785598, gap=Rphi−R2=**.221719394062**. (w2 reported .5650165430592486, w5/our direct .565016543052443, diff~6.8e−12 rounding.)

* rank4; **rank first9=4, last3=3, MI=(4+3−4)ln7=3ln7** (same as D141 perm/ordered); no zero columns; column nonzero counts [1,1,1,1,2,1,3,3,3,1,1,2].
* EC=[.556706434,.591846535,.541617478,.924832076,.547904652,.794501521,1,1,1,1,1,1]; levels7–12 deterministic (=1), first6 nondegenerate; level4 near-deterministic .9248.
* Elog=[.585717227,.528095228,.613840686,.100601434,.612388232,.278543054,0,...] sum=2.719185861201 (R2+target); Ephi=[.635317067,.597294029,.650823382,.106713220,.661535468,.289222088,0,...] sum=2.940905255263 (Rphi+target); per-level gap Eφ−E(−lnC)=[.049599841,.069198802,.036982696,.006111786,.049147236,.010679034,0,...] sum=.221719394.
* h=Eφ−Epnz L=[.469981475,.369915891,.477425260,**−.043299129**,.483911589,.021136903,**−.150012349,−.228943355,−.150012349,−.199766608,−.225945477,−.259375308**]; sum=Rphi. Deterministic forced-nonzero tail levels7–12 all negative h, offset by positive levels1,2,3,5,6 (level4 also slightly negative but EC nondegenerate).

## 1. D153 vs D141 (identity/perm)

| quantity | D141 perm | D153 | D153−D141perm |
|---|---:|---:|---:|
| D |141|**153**|+12|
| E[a] |3.812281432|**4.034708078**|+.222426646|
| target |2.244909978|**2.375888712**|+.130978734|
| Cfull |.111068503|.107709740|−.003358763|
| Elog sum |2.586499213|**2.719185861**|+.132686648|
| Ephi sum |2.814163286|**2.940905255**|+.126741969|
| **R2** |.341589236|**.343297149**|+.001707913|
| **Rphi** |.569253308|**.565016543**|**−.004236765**|
| gap Rphi−R2 |.227664073|**.221719394**|−.005944679|
| RJ |.268343231|.257369187|−.010974044|
| Rfull |−.047301849|−.147573450|−.100271601|

**Why D153 lower Rphi despite larger D and higher R2:** Rphi=Ephi sum−target. D153 raises target by .130979 (E[a]+.22243) more than it raises Ephi sum by .126742, so Rphi drops .004237; R2=Elog sum−target, Elog sum rises .132687 slightly more than target, so R2 rises .001708. Collision/gap profile: D153 sum EC first6=3.957409 vs D141perm4.053815 (lower collision), EC distribution reshaped with near-deterministic level4 .9248 and levels5/6 .548/.795; both have exactly6 deterministic tail levels7–12. D size/hist not monotone driver (D141 hist `{0:1,3:4,4:2,5:6,6:10,7:14,8:32,9:32,10:22,11:14,12:4}` vs D153 hist above); Rphi tradeoff driven by target vs entropy distribution.

## 2. Order sensitivity / lineage

300 random coordinate permutations of D153:
* original/identity order R2=.343297149,Rphi=.565016543 is far better than best random Rphi **.580359823** (perm [8,0,2,4,9,3,6,5,1,10,7,11],R2 .342411181); no lower Rphi in300 sample.
* min random R2 **.219402578** at perm [0,9,1,2,3,4,10,11,5,8,6,7],Rphi=.630713379,RJ=.154216110; Rphi/R2 tradeoff; order not exhaustive12!.

**Lineage (Phase60 w2):** seed K6r² = block diag K6r rows [[0,2,0,6,4,0],[2,2,6,0,2,4]] repeated; D121,Rphi .593695,R2 .34391. Anneal2 single-entry/column-swap hitting-rejection SA reached .56640757 then **.565016543 D153** (R2≈.3433 stays near seed); identity order inherited from anneal path; random perms worse.

## 3. Bounds/equality/Rphi≤0

* Rigorous **Rphi≥R2** (φ(C)≥−lnC); D153 strict gap .221719. Equality Rphi=R2 iff every conditional law uniform on support C_i∈{1/m} a.s.; D153 EC nonreciprocal nonuniform → strict.
* Phase54 explicit lower bound b*(C)=−.942052342−.978519909lnC+2.885712484C−1.943660142C²≤φ gives D153 margin **.462336563>0** (positive; below D141's .526230 but above global min .416841); all known crystals positive. No universal lower bound/all-n proof.
* Rphi≤0 would require average h≤0 (Phase49); D153 has six negative-h deterministic tail levels but positive levels1,2,3,5,6 dominate; weighted Rphi .565>0. Rphi≤0 would imply R2≤0; no Rphi≤0 candidate; negative-R2 D149 n12 has Rphi .658>0; no all-n positivity proof.

## 4. Can n12 Rphi<.429682791149? / candidate next moves

Need reduce **.13533375191 (23.95%)** from .565016543 to beat n9 best; per-symbol must drop below .035806899 vs D153 .047084712 (D141 .047437776,n9 .047742532). D153 is a new per-level best (slightly), but beating n9 absolute requires a further ~24% cut, not observed; no theorem impossible (longer n could make more deterministic levels/higher target), but D153 already has6 deterministic levels and gap .222; no global lower bound.

Search guidance for w1/w2/w4:
1. Continue evolutionary/anneal from **D153 and its K6r² lineage**; single-entry/column-swap SA with hitting-rejection; seeds D153,D141,K6r²,Kstar²,D149,D171; mutation schedules around RREF systematic first4 pivots; hitting check2400.
2. **Order optimization:** identity currently very good in random sample; exhaustive/coordinate-swap/hillclimb could lower Rphi while R2 changes (min random R2 .2194 at Rphi .6307); target/Rfull/D invariant; coordinate permutation and sign-flip symmetries.
3. Target profile: keep MI3ln7/first9=4,last3=3; try moving near-deterministic level4 to exact1 or reorder deterministic tail to maximize target vs Ephi; local entry mutations in last8 columns; column swaps; hitting repair.
4. Other seeds/families: D141, D149/D171, n9bestRphi extensions; K6r² block tensors; GL4 RREF/sign canonicalization (Phase60); systematic [I4|A].
5. Lower-bound diagnostic: track Rphi−R2 gap and EC/Elog/Ephi profile; b* margin positive; no all-n claim.

## 5. Files

* `scripts/01_d153_structure.py` → `outputs/01_d153_structure.json` — direct D/trie identity metrics, EC/Elog/Ephi/h/gap, ranks/columns, b* margin,300-order sample, hist, lineage note.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Reproduced:** D153 rank4,hitting? direct D153,Z3.2418318035,Rphi .565016543052443,R2 .343297148991,RJ .257369186786,Rfull −.147573449896,Ea4.034708078,target2.375888712; rankA9=4,last3=3,MI3ln7; zero columns0; EC/Elog/Ephi/h. **Mechanism vs D141:** target gain .130979 exceeds Ephi gain .126742 ⇒ Rphi lower .004237; Elog gain .132687 slightly exceeds target ⇒ R2 higher .001708; gap falls .005945. **Orders:** identity best vs random300 best .58036; min random R2 .21940 at Rphi .63071. **Bounds:** Rphi≥R2; b* margin .462337; no Rphi≤0; no all-n proof; no n12 below n9 .42968. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
