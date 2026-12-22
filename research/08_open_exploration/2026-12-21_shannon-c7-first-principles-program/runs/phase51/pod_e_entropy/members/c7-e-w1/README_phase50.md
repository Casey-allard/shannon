# c7-e-w1 — Phase 50: all343 rank-1 shears from six n9 hitting bases + best-shear order swaps

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 50 (`task-218`) |
| Target | Locate/verify 343-shear construction; n9 Rphi-min C1 base; scan all343 shears and order variants with rank4/hitting2400/D-trie/R2/Rphi/RJ/Rfull; seek below n9 `.429682791149` or improve n12 `.569253308209` |
| Status | **343-shear construction located/verified from Phase44 w1 and scanned exactly.** Six bases ×343 = **2058 shears**, all **rank4 and hitting bad0/2400**. Best Rphi among shears **`.582173454103`** at C1 s=(0,0,0) (D123, R2 `.342702698740`; direct product n9C1⊕L3); no order swap improves it (same value; all66 tested). **No Rphi below n9 `.429682791149`; no improvement of n12 `.569253308209`; no Rphi≤0/R2≤0 in these shears.** Best shear R2 overall `.040428933615` at n9bestgap s=(3,5,5), D149 (known D149 witness); best order variant R2 `.019390791170` at order `[0,1,2,4,3,5,...]`, Rphi `.647015195134`. Total wall `22.25 s`. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase49.md](README_phase49.md), [README_phase48.md](README_phase48.md).
Natural logs.

---

## 0. Shear construction (located/verified; explicit definition)

Prior **Phase44 w1** `01_n12_shear_scan.py` gives the **343** rank-1 shear
extensions of a 3×9 n9 base K9; this is distinct from the full
Phase29 `u∈F7^9` shear family (117649 per base modulo rowspace K9). With
`L=(1,2,3)`, `v=(1,1,6)` (so `L·v=1+2+18=21≡0 mod7`), and
`w=3^{-1}v=(5,5,2)` (so `w·v=1`):

```
K12(s) rows:
  row i (i=0,1,2): [ K9_row_i | φ_i ],  φ_i = s_i * w ∈ F7^3
  row 3:            [   0_9   |   L   ]
for s=(s_0,s_1,s_2) ∈ F7^3  (343 shears).
```
Then `φ_i·v=s_i`; only the three dot products `s_i` affect the offset set
`D12=K12⊥∩{0,±1}^12`, consistent with Phase44's statement "D12 depends only
on s_i=phi_i.v". D12 code form: `d9` with syndrome `0` and `d3=0`; or
`d9` syndrome `−s` and `d3=v`; or `d9` syndrome `s` and `d3=−v`
(`L·(±v)=0`). Reconstructed D ranges reproduce Phase44 values exactly
(C1 D∈[119,169], n9bestR2 [117,169], orbit6 [117,175], orbit5 [99,169],
n9bestgap [99,163]).

**Discrepancy recorded:** the earlier Phase29 w2 code shears the line row by
arbitrary `u∈F7^9` (`K9×0 + span(u,L)`), 117649 shears per base; the
343-shear family here is Phase44's rank-1 extension where each of the three
n9 rows receives a last3-block vector `φ_i` (3 parameters `s_i`). Both are
explicit and verified; this w1 scans all343 of the Phase44 family.

---

## 1. Bases scanned (all six from Phase44 + explicit C1 RREF)

| label | K9 rows (3×9) |
|---|---|
| **C1_Rphimin** | `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` |
| n9bestR2 | `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]` |
| n9bestRphi_ordered | `[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]` |
| orbit6_lead_split | `[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]]` |
| orbit5_Kstar_split | `[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]]` |
| n9bestgap | `[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]` |

Each shear verified `rank_mod7(K12)=4` and hitting all `7^4−1=2400`
nonzero coefficient words: **rankfail0, hitfail0, feasible343 for every
base** (2058 total). D-trie values L,R2,Rphi,RJ,Rfull,H−L computed with
`trie21.trie_eval` (MITM D-trie) for every shear.

---

## 2. Shear scan results (all343 per base)

| base | wall | D range | best Rphi (s;D;R2) | best R2 (s;D;Rphi) |
|---|---:|---:|---|---|
| **C1_Rphimin** | 2.42s | 119–169 | **`.582173454103`** at s=(0,0,0), D123, R2 `.342702698740` | `.278329658040` at s=(1,2,5), D145, Rphi `.668320757086` |
| n9bestR2 | 3.76s | 117–169 | `.616756646360` at s=(1,6,6), D157, R2 `.227861134815` | `.049675300895` at s=(0,1,3), D151, Rphi `.656772267922` |
| n9bestRphi_ordered | 4.13s | 119–169 | `.582173454103` at s=(0,0,0), D123, R2 `.342702698740` | `.278329658040` at s=(1,4,5), D145, Rphi `.668320757086` |
| orbit6_lead_split | 1.95s | 117–175 | `.625667454901` at s=(0,0,2), D143, R2 `.362208262976` | `.352755895203` at s=(0,0,0), D117, Rphi `.633801376467` |
| orbit5_Kstar_split | 2.17s | 99–169 | `.625041982814` at s=(0,0,2), D121, R2 `.202701897925` | `.174836667606` at s=(0,2,0), D117, Rphi `.671855171700` |
| n9bestgap | 2.38s | 99–163 | `.609059909037` at s=(2,3,3), D151, R2 `.200699885389` | `.040428933615` at s=(3,5,5), D149, Rphi `.661998980405` |

- **Best Rphi overall among all2058 shears:** C1_Rphimin (and its ordered
  version) at **s=(0,0,0)**: Rphi **`.5821734541027803`**, D123,
  R2 `.3427026987401338`. This is direct product n9C1⊕L3
  (Rphi n9 `.429682791149` + line `.152490662954`).
- **Best shear R2 overall:** n9bestgap s=(3,5,5): **`.0404289336148249`**,
  D149, Rphi `.661998980405` (the known D149 non-product witness; phase44
  recorded equivalent s=(4,2,2) under its coordinate/phi convention).
- Other bases' best Rphi `.616756646360,.582173454103,.625667454901,
  .625041982814,.609059909037`; all > n9 `.429682791149`.
- **No shear produced Rphi≤0 or below n9 .429682791149; no shear produced
  R2≤0; no shear improved n12 record .569253308209.** (Best shear Rphi
  .582173454 > .569253308209 and > n9 .429682791149.)

---

## 3. Order variants (all66 single coordinate swaps on best shear candidates)

For each base, all66 swaps of its best-Rphi shear and best-R2 shear were
evaluated with permuted D offsets/trie DP:

| base | best‑Rphi shear → best swap Rphi (order;R2;D) | best‑R2 shear → best swap R2 (order;Rphi;D) |
|---|---|---|
| C1_Rphimin | `.582173454103` (order [0,1,2,3,5,4,6,7,8,9,10,11]; R2 `.342702698740`; D123; no improvement) | `.167694365242` (order [0,1,5,3,4,2,6,7,8,9,10,11]; Rphi `.675020657022`; D145) |
| n9bestR2 | `.603103203850` (order [0,1,2,9,4,5,6,7,8,3,10,11]; R2 `.222263743603`; D157) | `.035287439294` (order [0,1,2,4,3,5,6,7,8,9,10,11]; Rphi `.656143764307`; D151) |
| n9bestRphi_ordered | `.582173454103` (same tie; R2 `.342702698740`; D123) | `.167694365242` (order [0,1,5,3,4,2,6,7,8,9,10,11]; Rphi `.675020657022`; D145) |
| orbit6_lead_split | `.624174623276` (order [0,1,4,3,2,5,...]; R2 `.377781020360`; D143) | `.222227487694` (order [1,0,2,3,4,5,...]; Rphi `.640121622944`; D117) |
| orbit5_Kstar_split | `.609010513787` (order [6,1,2,3,4,5,0,7,8,9,10,11]; R2 `.342989842603`; D121) | `.085920592006` (order [0,1,2,3,4,5,6,8,7,9,10,11]; Rphi `.663334875509`; D117) |
| n9bestgap | `.601825678276` (order [0,1,2,3,6,5,4,7,8,9,10,11]; R2 `.212811311695`; D151) | **`.019390791170`** (order [0,1,2,4,3,5,6,7,8,9,10,11]; Rphi `.647015195134`; D149) |

- C1 best-Rphi shear s=0 is unchanged by all66 swaps (value tie; no
  improvement below `.582173454103`).
- Best overall swap Rphi among these is `.582173454103` (still > n12
  record `.569253308209` and > n9 `.429682791149`); best overall swap R2
  `.019390791170` at n9bestgap order above (the Phase45 D149 R2 record;
  no negative R2 here).
- Full per-shear rows (D,R2,Rphi,RJ,Rfull,H−L,s,K12 rows) and swap records
  saved.

---

## 4. Artifacts / reproduction

- `scripts/n12_shear_scan.py`: construction, rank/hitting checks, all343
  scans ×6 bases, D-trie eval, all66 swaps on best Rphi/R2 per base.
- `outputs/n12_shear_scan.json`: full rows for every base, best values,
  D ranges, rank/hit counts, order-variant records.
- Uses copied `trie21.py`, `phi_collision.py`, `entropy_lib.py`.
TOTAL wall `22.25 s`; no pycache/network/installs/git; writes only this
member directory.

**Not done:** full117649 Phase29 `u∈F7^9` shears (only343 rank-1 family
requested/verified here); broader multi-swap order hillclimb/SA; no proof;
no below-n9 Rphi, no improvement over n12 `.569253308209`, no Rphi≤0;
no unconditional Theta claim; EOH out of scope.

---

## 5. Handoff to lead

- Located verified343 shear family Phase44 w1:
  `K12=[[K9_i|s_i w];[0|L]]`, `w=(5,5,2)`, `v=(1,1,6)`, `L=(1,2,3)`,
  `s∈F7^3`. Distinct from Phase29 full117649 `u∈F7^9`; both explicit.
- Scanned all343×6=2058 shears; rank4/hitting bad0 all; best Rphi
  **`.582173454103`** at C1 s=(0,0,0),D123,R2`.342702698740`; best R2
  `.040428933615` at n9bestgap s=(3,5,5),D149 (known witness). No below
  n9 `.429682791149`, no improvement of `.569253308209`, no ≤0.
- All66 swaps per best shear: best swap Rphi tie `.582173454103` (C1);
  best swap R2 `.019390791170` at n9bestgap order
  `[0,1,2,4,3,5,6,7,8,9,10,11]`, Rphi `.647015195134`. Total wall22.25s.
- No proof; no unconditional Theta claim.
