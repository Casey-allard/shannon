# c7-e-w4 — Phase 53: n21 shear sampling from n9C1² base; full117649 NOT completed; no drop

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 53; same roster) |
| Target | full117649 F7^6 shears extending n18 bases to n21; exact rank7/hitting823542/D-trie/Rφ/R2; seek below n21 record `1.011856245252` / n9 `.429682791149` / ≤0 |
| Status | **PARTIAL: only 5/117649 shears evaluated (base n18=n9C1², syzygy line L123,w=(5,5,2)); run killed at deadline.** s=0 product verified D5043, R2 `.604154186392`, Rφ **`1.011864730004`** (grid; exact additive target record `1.011856245252`, diff ~8.5e−6 from φ grid) — **no drop below record**. Unit shear samples D5289–6437, R2 `.655–.823`, Rφ `1.120–1.249`, all higher than record; no negative. Base2 n18 shear-best/D1551 NOT scanned. EOH out of scope; corridor unchanged. |

## 1. Construction

n18 Base1 = n9C1² (rows direct sum C1,C1; D1681, Rφ .859365582298).
n21 rank7 extension: rows `[K18_i | s_i w]` i=1..6 plus `[0^18|L123]`,
`w=(5,5,2)=3^{-1}V`, `s∈F7^6` (117649 effective); s=0 product
K18⊕L; block form preserves rank7/hitting over all823542 nonzero words.
MITM split10+11 exact D-trie; φ grid10001; `scripts/01_n21_shear.py`,
`outputs/n21_shear.json`.

## 2. Evaluated samples

| s | D | R2 | Rφ |
|---|---:|---:|---:|
| **s=0 product** | **5043** | **.604154186392** | **1.011864730004** |
| (1,0,0,0,0,0) | 5289 | .760415230547 | 1.223122971726 |
| (0,1,0,0,0,0) | 5453 | .823491962616 | 1.248883389752 |
| (0,0,1,0,0,0) | 6437 | .655040746863 | 1.120329719605 |
| (0,0,0,1,0,0) | 5289 | .760415230547 | 1.223122971726 |

s=0 product matches known n21 2×n9C1+line record within φ-grid error:
R2 exact additive .522902975303+.081251211089=.604154186392; Rφ additive
.859365582298+.152490662954=1.011856245252 (our grid .1.01186473).
All unit shears have Rφ/R2 above s0; no below n21 record/n9; no Rφ≤0.
No Base2 (n18 D1551 shear best .866100712550) scan; no order/local search.

## 3. Coverage / status

Evaluated **5/117649 shears** (s=0 + 4 unit vectors); per eval ~2–7s
(MITM10+11 + trie); killed at deadline. No full-scan or global-min claim;
no below-record/n9/negative claim. n21 record `1.011856245252` remains
current. No uniform proof; no unconditional Θ claim; EOH out of scope;
corridor unchanged.

## 4. Artifacts

* `scripts/01_n21_shear.py` → `outputs/n21_shear.json`, `.log` (partial log)
Read-only inputs: n9C1 rows, n18/n21 records. Only this member dir written;
no pycache; no git.
