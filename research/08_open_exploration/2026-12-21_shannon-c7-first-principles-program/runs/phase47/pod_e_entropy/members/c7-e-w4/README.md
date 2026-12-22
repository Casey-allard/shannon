# c7-e-w4 — Phase 47: Rφ optimization around n12 negative-R2 witnesses A/B; no below n9, no new n12 record

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 47; same roster) |
| Target | aggressive combined order/edit/shear/local/SA search optimizing Rφ around Witness A/B and nearby n12 crystals; seek Rφ below n9 `.429682791149` or ≤0 |
| Status | **No Rφ≤0 and no Rφ below n9.** Witnesses verified: A (D171, rank4, bad0/2400): R2 −.091654324888, Rφ +.631184163588; B (D149, rank4, bad0): R2 −.012314902275, Rφ +.658238102603. All66 swaps and all288 edits from each evaluated; hit counts82/81. Best Rφ found **`.587187057784612`** by greedy hillclimb from both A and B (A: swap(4,8)→swap(2,3); B: swap(4,6)→edit(3,7,5→0)→swap(2,3)). This is **above prior n12 Rφ best `.573899143626`** and above n9 `.429682791149`; no new record. EOH out of scope; corridor unchanged. |

## 1. Witness verification and all swaps/edits

Correct D-trie evaluator (D=K⊥∩{0,±1}^12 via MITM6+6; rank4/hitting2400;
φ grid lookup). Evaluated original witnesses:
- A rows as brief: D171, E[a]=4.128111492897, rank4, hitting bad0/2400,
  R2 −.09165432488816139, Rφ .6311841635879785, R_J −.154220326134,
  R_full −.200704186987.
- B rows as brief: D149, E[a]=3.931516899692, rank4, bad0/2400,
  R2 −.01231490227476595, Rφ .6582381026025552, R_J −.053207557049,
  R_full −.096185111771.
`scripts/01_Rphi_search.py`, `outputs/Rphi_search.json`.

| witness | swaps min Rφ (swap; R2) | edits evaluated / min Rφ (edit; R2) |
|---|---|---|
| A | **.595788035312** at swap(4,8); R2 .082276316 | 82 hits / .631184163588 at edit[1,2,4→3]; R2 −.091654325 |
| B | **.608158040706** at swap(4,6); R2 .082925689 | 81 hits / **.626008878362** at edit[1,10,0→6]; **R2 .000929010348** |

All swaps preserve D/rank/hitting; edits rankfail0, hitting failures206
(A) /207 (B) among288. No Rφ≤0; no negative Rφ. Several edits keep R2
negative (A edit[1,2,4→3] same R2 as A; B edits etc. recorded).

## 2. Greedy combined hillclimb / SA

Neighbors: all66 swaps + all valid single-entry edits; greedy best Rφ
improvement repeatedly (up to8 iterations), from A and independently from B:
- From A: swap(4,8) → .595788035312; swap(2,3) → **.587187057784612**; stops.
- From B: swap(4,6) → .608158040706; edit(3,7,5→0) → .595788035312; swap(2,3)
  → **.587187057784612**; stops. Both reach same Rφ local minimum.
- No Rφ≤0; Rφ .587187 > prior n12 best `.573899143626` and > n9 `.429682791`.
Random SA (6 restarts ×350 swap/edit proposals per witness, temp .03→.001)
best Rφ: A `.602677921060`, B `.606524858619` (worse than hillclimb).
No shear/generator multi-entry moves beyond single edits were tested.

## 3. Coverage/status

All66 swaps + all288 single-entry edits for each A/B (82/81 hitting);
greedy hillclimb both; 6×350 SA each; total ~44.8s. No Rφ≤0; no Rφ below
n9; best Rφ `.587187` does not beat prior n12 `.573899`; R2 negativity at
witnesses retained but R2 aside. No uniform proof; no unconditional Θ
claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_Rphi_search.py` → `outputs/Rphi_search.json`, `.log`
Read-only inputs: Phase46 witness rows/brief. Only this member dir written;
no pycache; no git.
