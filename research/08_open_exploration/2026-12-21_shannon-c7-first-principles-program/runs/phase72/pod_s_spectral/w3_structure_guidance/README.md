# Pod S / W3 Phase 72 — structure/theory/guidance for CURRENT n21 D6207 .972639366614 and n24 D22759 1.116996108001: factor EC/Elog/Ephi/h, symmetry, local factor probes, bounds

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase72, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase72/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-72 complete; n21=N⊕L3 D6207 .972639366614, n24=N⊕K6min D22759 1.116996108001 reproduced; full concatenated EC/Elog/Ephi/h; sign orbits expected; local probes: all8 hitting F7^3 lines same .152490663 (no line gain), 72 K6 single-entry mutations25 hitting none below .296847404; N local probe inherited none lower; full random order samples much worse; b* margins positive; no Rphi≤0; no all-n proof |

## 0. Structures / ranks / symmetry

**N=n18new D2069:** K18 canonical RREF pivots[0,1,2,3,5,9], rank6, MI(9|9)=5ln7; D2069,Rphi .8201487036600299,R2 .5210083565049737, gap .299140347155056, b* margin .767503866191, Iq17.841640005434,ratio21.754152541. EC/Elog/Ephi/h from Phase71 (18 levels; nondeg1–9, deterministic10–18).

**n21 = N⊕L3, D6207:** K21=[K18 padded last3 zeros; row (0^18|1,2,3)]; rank7; **pivots [0,1,2,3,5,9,18]**, free cols [4,6,7,8,10,11,12,13,14,15,16,17,19,20], RREF degrees7×14=**98**; partition18|3: rankA=6, rankB=1,k7 ⇒ **MI(18|3)=0 product**; zero columns0 (K18 nonzero cols + L all nonzero). Sign stabilizer: N block stabs {±I18} (2) × L-line stabs {±I3} (2) ⇒ **stab4**, orbit 2^21/4=**524288** (product-block reasoning; not exhaustive full orbit enumeration).
* Reproduced D=**6207**,Z=7.8321922181610715,rank7,hitting823542 bad0; **Rphi=.9726393666136804**, **R2=.6022595675936267**, RJ=.4528014371602320, Rfull=−.2848833361462903, Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516; **gap=.370379799020054**; per-symbol .046316160315.
* EC=EC_N (18) + [.587847183,1,1]; Elog=Elog_N+[.531288258,0,0]; Ephi=Ephi_N+[.602527710,0,0]; h=h_N+[.452515361,−.150012349,−.150012349]; gap levels additive sum=.370379799020. Full arrays in JSON. Negative h N levels7,9–18 plus L levels20,21; positive1–6,8 and L level19.
* Iq=17.841640005434+3.147748615735=**20.989388621169**, ratio **21.579826338147**.

**n24 = N⊕K6min, D22759:** K24=[K18 padded last6 zeros; K6min 2×6 padded18 zeros], K6min rows [[0,2,0,6,4,0],[2,2,6,0,2,4]]; rank8; **pivots [0,1,2,3,5,9,18,19]**, free cols [4,6,7,8,10,11,12,13,14,15,16,17,20,21,22,23], RREF degrees8×16=**128**; partition18|6: rankA=6, rankB=2,k8 ⇒ **MI(18|6)=0 product**; zero cols0. Sign stabilizer: N block2 × K6 block **2** (computed exact; K6 orbit2^6/2=32) ⇒ **stab4**, orbit2^24/4=**4194304** (block product reasoning).
* Reproduced D=**22759**,Z=10.509473441956603,rank8,hitting5764800 bad0; **Rphi=1.1169961080013877**, **R2=.6929631464545368**, RJ=.5174412455216435,Rfull=−.31796343615639613,Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486567; **gap=.424032961547**; per-symbol .046541504500.
* EC=EC_N + [.556706434,.591846535,.924794925,1,1,1]; Elog=Elog_N+[.585717227,.528095228,.100601434,0,0,0]; Ephi=Ephi_N+[.635317067,.597294029,.106713220,0,0,0]; h=h_N+[.469981475,.447282? .447281? ,−.093012914,−.150012349,−.150012349,−.227378138] see JSON exact; negative N levels7,9–18 and F level21; positive1–6,8,19,20.
* Iq=17.841640005434+6.153053939650=**23.994693945084**, ratio **21.481448120725**.
* b* margins additive: n21=.767503866191+.152485126292=**.919988992483>0**; n24=.767503866191+.296565517517=**1.064069383709>0** (F margin computed from F EC/E[C²]). Products positive; no universal/all-n proof.

## 1. Local factor probes / order

* **n21 line/partner probe:** all projective lines with first coord1 (49 lines, i.e. any line with nonzero first coord) tested for hitting in F7^3; only **8 hitting lines**, **all have identical Rphi=.152490662954, R2=.081251211089, D3**; current L=[1,2,3] is best/tied. Single-entry line-row free changes cannot lower partner Rphi; need nonproduct shear/twist or N improvement.
* **n24 K6 partner probe:** all 72 single-entry changes to K6min rows (2×6 entries each6 new values) checked; **25 hitting-valid**, best Rphi equals baseline **.2968474043413578**, none lower; base K6 factor is local optimum for single-entry; no improvement to n24 from K6 single-entry. D changes among valid; R2 etc no lower Rphi.
* **N factor single-entry:** Phase71 probe 60 random N free entries: 28 hitting,2 equal,26 worse Rphi, **none lower**; since N hitting changes preserve product hitting, no single-entry N factor move lowers n21/n24 Rphi.
* **Full n21/n24 random coordinate orders:** identity is current canonical order N-first; random full permutations (6 n21,4 n24) all much worse:
  * n21 random Rphi min **1.319635**, max1.577739 (identity .972639); min random R2 .847392.
  * n24 random Rphi min **1.496413**, max1.772402 (identity1.116996); min random R2 .930086.
  * Interleavings preserving internal order of each factor keep Rphi/R2 (product conditional union invariant); arbitrary reorderings within N/K6 change Rphi/R2 and generally raise Rphi; identity strongly favorable. Product order still a search variable; small local swap/hillclimb around identity could be tried, random global reorder likely worse.
* **Shears/twists:** not exhaustively probed here; nonproduct coupling (line row with first18 entries / K6-block shear into N / rank7-8 shears) could go below additive sums. Product additivity exact; only nonproduct coupling beats sums.

## 2. What moves can lower / guidance w1,w2,w4

1. **Improve N factor** (best lever): N per-symbol .045563817 best < B .045832330 < A .046590690 < C .047742532 < F .049474567 < L .050830221. N local single-entry none lower; deeper multi-entry/anneal/hitting repair/row adds/crossover from D2069; N improvements propagate additively to n18,n21,n24. N EC near-det levels7 .898,8 .741,9 .880; h negatives7,9–18; reshape target/Ephi; phase69 order polish was crucial in N discovery.
2. **Partner limits:** n21 L3 is worst per-symbol factor .050830; all hitting F7^3 lines equal Rphi .152491 — no partner improvement via line entry changes; to lower n21 must improve N or couple N/L nonproduct. n24 K6 per-symbol .0494746 second-weakest; local K6 single-entry no lower; improve via global K6 search or replace partner (current N+F best n24; B+C1.117168 close; A²1.118177).
3. **Order polish:** identity currently best sampled for products; N identity order was optimized; continue local order swaps/insertions/DP around identity; random far reorder raises Rphi strongly. Target/D/Rfull invariant; Rphi/R2 order-dependent.
4. **Nonproduct shears/twists:** 21D/24D rank7/8 planes with line/K6 block sheared into N, or entirely different rank7/8 hitting spaces; hitting checks823542/5764800 expensive; factor D construction fast; product structure likely best additive baseline. Crossovers N with B/A etc.
5. **Bounds/track:** Rphi≥R2 strict; n21 gap .370380,n24 gap .424033; b* margins positive .919989/1.064069; Iq ratios21.58/21.48; no universal Iq≤C Rphi. Rphi≤0 would need avg h≤0; products have negative N levels offset positive N levels + partner positive; n21/n24 positive .972639/1.116996; no candidate; Rphi≤0⇒R2≤0.
6. **n9 absolute:** n21 below .429682791149 needs **.542956575465 (55.82%)** cut; n24 needs **.687313316852 (61.53%)** cut; n21/n24 absolute larger with n; per-symbol .046316/.046542 > N .0455638 but < n9 .0477425; no theorem forbids lower/no evidence.

## 3. Files

* `scripts/01_products_probe.py` → `outputs/01_products_probe.json` — product K21/K24; generic overflow-free lexsort stats; n21/n24 EC/Elog/Ephi/Epnz/h/gap; sign stabilizers expected/orbits; line/K6 factor probes; random order samples; b* margins/Iq.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 4. Verdict / gaps

**Verified/computed:** n21=N⊕L3 rank7,pivots[0,1,2,3,5,9,18],free14,degrees98,MI0,D6207,Z7.8321922181610715,Rphi .9726393666136804,R2 .6022595675936267,RJ .4528014371602320,Rfull−.2848833361462903,Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516,gap.370379799020,per.046316160315,b* margin.919988992483,Iq20.989388621169,ratio21.579826338147; full EC/Elog/Ephi/h concatenated; sign stab4/orbit524288 expected. **n24:** rank8,pivots[0,1,2,3,5,9,18,19],free16,degrees128,MI0,D22759,Rphi1.1169961080013877,R2 .6929631464545368,RJ.5174412455216435,Rfull−.31796343615639613,Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486567,gap.424032961547,per.046541504500,b* margin1.064069383709,Iq23.994693945084,ratio21.481448120725; sign stab4/orbit4194304 expected. **Probes:** all8 hitting lines identical .152490663; K6 72 mutations25 hitting none below .296847404; N probe none lower; random orders much worse. **Limits:** no full-matrix n21/n24 single-entry/shear exhaustive; no lower found; no theorem forbids; no Rphi≤0/all-n. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
