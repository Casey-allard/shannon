# Pod S / W3 Phase 80 — CURRENT n24 D23163 = n21(D7721)⊕line(1,2,3): structure, full-kernel local probe, all276 swaps, bounds

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase80, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase80/pod_s_spectral/w3_n24_structure/` only |
| status | phase-80 complete; current n24 D23163 reproduced full-kernel; rank8,pivots[0,1,2,3,4,7,11,21],free16,degrees128; full EC/Elog/Ephi/h; sign stab4/orbit4194304; local60:44 valid,0 equal,44 worse Rphi,none lower; minR2 .666560 below base; all276 swaps no lower (best[9,10] tied); current single-swap local optimum; b* margin1.047266532894>0; Iq ratio21.756254586422; no Rphi≤0; no all-n proof |

## 0. Current n24 reproduced / canonical structure

K24 = current n21(D7721) 7 rows padded3 zeros + row [0^21|1,2,3]; canonical RREF **pivots [0,1,2,3,4,7,11,21]**, free columns [5,6,8,9,10,12,13,14,15,16,17,18,19,20,22,23] (16 free; RREF degrees8×16=**128**); rank8; hitting5764800 bad0. Sign stabilizer exact **4** (M block ±I21 × L block ±I3) ⇒ orbit2^24/4=**4194304**; canonicalize RREF+sign.

Rank/MI profile alternatives: matrices first k cols rankA, last24−k rankB, MI=(rA+rB−8)ln7:
* k=21 (natural M|L): rankA7,rankB1 ⇒ **MI(21|3)=0 product**.
* k=3: rA3,rB8 MI3ln7; k=6:5,8 MI5ln7; k=9:6,8 MI6ln7; k=12:7,8 MI7ln7; k=15:7,7 MI6ln7; k=16:7,6 MI5ln7; k=18:7,4 MI3ln7. Only natural21|3 factorization is product; other cuts have positive MI.

Full-kernel D direct: D=D21×D3 size **23163**, wt hist `[1,0,0,4,6,12,24,56,88,180,346,500,826,1214,1702,2466,2868,2974,3258,3100,2144,1022,312,56,4]`; generic lexsort trie stats (full D23163, no slicing):
* **D=23163**, Z=10.509473441956604, E[a]=8.259498469962313, target=4.863709791306613, Cfull=.011369900944571838; **Rphi=1.0993884731217713**, **R2=.6848302182853461**, RJ=.4974200783805376, Rfull=−.3869241080500121; **gap=.414558254836425**; per-symbol **.045807853880**.
* Additive checks vs n21+L: Rphi 1.0993884731217713 vs .9468978101681191+.15249066295365005=1.0993884731217692 (diff~2e−15); R2 .6848302182853461 vs .6035790071966929+.08125121108865258=.6848302182853455; Rfull −.3869241080500121 vs −.46817531913866617+.08125121108865258; Cfull .019341592981391726×.5878471827791364=.011369900944571838. Exact additive within print precision. **Arbitrary coordinate reorder or non-additive free-entry edit breaks the product block and changes D (local probe D values 19491–29201); only interleavings preserving internal factor orders are invariant.**
* EC=[.50941793,.55917868,.53311510,.55904501,.54118775,.60383271,.89797453,.80501961,.54958568,.78442377,.93424452,.98889928,1,1,1,1,1,1,1,1,1,.58784718,1,1]: nondeg levels1–12 and level22 (L); deterministic13–21 (9) and23–24; near-det7 .897975,11 .934245,12 .988899.
* Elog=[.67448652,.58358176,.63006727,.58313946,.61437394,.52086683,.13952908,.26552312,.60723336,.29239569,.09119675,.01485798,0…,level22 .53128826,0,0] sum=5.017251751497589+.5312882580943702=5.548540009591959 (level arrays in JSON exact).
* Ephi= n21 Ephi21 + L [.602527710,0,0]; gap per-level = n21 gap12+[.071239452,0,0]; sum gap=.414558254836425; h=Eφ−Epnz L=n21 h21+[.452515361,−.150012349,−.150012349]; sum=1.099388473121771=Rphi. Negative h levels7,11–21,23,24; positives1–6,8–10,22.
* **b* margin=1.047266532893792>0** (additive N .8947814065939035 + L .15248512629986516; direct EC/EC2 formula). **Iq=23.91857551061478** (order-invariant), ratio **21.756254586422**.

## 1. Local single-entry probe on FULL K24 (no D-slicing)

60 random single-entry changes in canonical free cols [5,6,8,9,10,12,13,14,15,16,17,18,19,20,22,23], rows0..7, new value≠old; **full-kernel MITM D rebuild (12+12 signed halves) and full hitting over all5,764,800 rank8 coefficient vectors per candidate**:
* **44/60 hitting-valid (73.3%)**, 16 invalid; valid D range19491–29201 (base23163).
* **None lowers Rphi below 1.099388473122; none equals base Rphi (0 equal).** All44 are strictly worse Rphi **1.110225090792–1.390165873788**.
  * best distinct trial46 `[7,12]0→2`, **D28815**, Rphi **1.11022509079217**, R2 .6977051335052584, Rfull−.5671011581899421;
  * trial57/41 `[7,18]0→5`/`0→2`,D28701,Rphi1.111393439877168–.877169,R2 .699093241480842;
  * trial39 `[7,20]0→5`,D28875,Rphi1.112622731280779,R2 .700553754630187;
  * trial19/45 `[4,16]6→1`,D22695,Rphi1.113906952699856,R2 .7040587052258482;
* **Min local R2 .6665601714245533** at trial49 `[0,17]0→2`,D23163,Rphi1.117566458087305,Rfull−.38778773698834357 — **R2 lower than base .6848302182853461 by −.018270046861**, but Rphi higher by +.018177984966. Other R2-down moves: trial50 `[2,23]0→5`,D23103,Rphi1.176070430574556,R2 .6692544988370939; trial42 `[1,23]0→2`,D23745,Rphi1.2796004211855845,R2 .6708634394544131. Local moves trade Rphi for R2 (trial49 near-base D).
* Full-kernel probe confirms immediate single-entry neighborhood cannot lower Rphi; unlike product-only sample, nonproduct entries are covered.

## 2. All276 single swaps from current order (full D)

All276 transpositions of 24 coordinates evaluated exactly with full D23163/trie:
* **Best swap [9,10] gives Rphi=1.0993884731217713,R2=.6848302182853461 — exactly equal current (symmetry/equivalence), no lower.** Current order is strict/tied local optimum vs all276 single swaps.
* Greedy multi-step swap hillclimb from current: step0 best `[9,10]` tied current, no improving swap, chain stops immediately; no multi-step gain from single-swap descent.
* Random10 full order permutations min Rphi **1.369704798334**, all much worse.
* w2/w4 suggested swap[9,11] is among our276 and not better than identity; n21 order perturbation block9↔11 propagated as n24 swap positions9↔11 does not lower.
* Next order moves: two-swap/insertion/reversal/block moves or uphill SA; current single-swap neighborhood tied-only at best. **Order changes Rphi/R2/RJ only; target/Ea/Rfull/D? Rfull= -ln Cfull - target; Cfull order-invariant because r(d) depends wt only; D same; so Rfull/target/Ea/Cfull/D invariant, EC/Elog/Ephi/Rphi/R2/RJ order-dependent.** Direct non-additive edits can change D (as local probe shows).

## 3. Bounds / Rphi≤0 / limits

* Rigorous **Rphi≥R2**; current gap .414558254836>0 strict; equality iff every conditional law uniform on support C=1/m; nonuniform EC/near-det ⇒strict.
* **b* margin current 1.047266532894>0**; all factors positive; no universal/all-n proof.
* Iq=23.91857551061478,ratio **21.756254586422**; no universal Iq≤C Rphi proof.
* Rphi≤0 no candidate; current negatives7,11–21,23,24 offset positives1–6,8–10,22; Rphi1.099388>0; Rphi≤0⇒R2≤0; no all-n.
* n24 below n9 absolute .429682791149 needs **.669705681972 (~60.9%)** cut from current1.099388473122; no theorem forbids/no evidence. Per-symbol .045807853880 vs n21 M .045090372865 vs n18 N .045563816870 vs n9 .047742532; absolute n24 larger/no evidence.
* No all-n proof; finite evidence only.

## 4. Guidance for w1/w2/w4

1. Current n24 is product n21(D7721)⊕L3; current order identity is **strict/tied local optimum over all276 single swaps** and all60 full-kernel single-entry edits (no lower Rphi). Continue two-swap/insertion/reversal/block order moves/uphill SA; random orders far worse (min1.3697). Propagating n21 order/permutation changes to n24 may break product invariance unless interleavings preserve internal order; order affects Rphi/R2/RJ/EC only.
2. Deep multi-entry/anneal/row adds/crossover from full K24; non-additive edits can change D (local probe D19491–29201) and sometimes lower R2 (trial49 .666560 vs base .684830) at Rphi cost; seek simultaneous Rphi/R2 reduction. Product additive baseline strong.
3. Factor lever: n21 M D7721 per-symbol .045090373 best; improving M propagates to n24=M+L and n45/n42/n48; line L3 weakest per .050830221; all hitting F7^3 lines equal .152490663, so partner improvement unlikely via L; nonproduct 24D coupling/shears could beat additive.
4. Target/EC reshaping: nondeg1–12,22; near-det7 .897975,11 .934245,12 .988899; h negatives7,11–21,23,24; positives1–6,8–10,22; aim target/Ephi reduction or EC alignment.
5. Track Rphi≥R2 strict gap .414558255; b* margin1.047266533 positive; Iq ratio21.756254586; no Rphi≤0/all-n; no finite-only Θ claim.

## 5. Files

* `scripts/01_n24_probe.py` → `outputs/01_n24_probe.json` — current K24 RREF/ranks/partitions/sign; full D23163 EC/Elog/Ephi/Epnz/h/gap/margin/Iq; generic rank8 MITM12+12 D rebuild; full hitting all5,764,800;60 local probes (44 valid); all276 swaps+greedy chain; random10 orders.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Verified/computed:** current n24 rank8,pivots[0,1,2,3,4,7,11,21],free16,rank profile/MI natural21|3=0,other cuts positive; sign stab4/orbit4194304; D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571838,Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull−.3869241080500121,gap.414558254836425,per.045807853880,b* margin1.047266532894,Iq23.91857551061478,ratio21.756254586422; full EC/Elog/Ephi/h; direct/additive checks ~2e−15; arbitrary reorder/non-additive edits change D. **Local60 full kernel:**44 valid,0 equal,44 worse Rphi,none lower; best distinct.1.110225090792; minR2.666560171425 at Rphi1.117566458087 (R2 lower by.018270, Rphi higher by.018178). **All276 swaps:** no lower (best[9,10] tied current); greedy chain stops step0; random10 min1.369704798334; current single-swap local optimum. **Limits:** no two-swap/deeper order/anneal/shear yet; no Rphi≤0/all-n; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
