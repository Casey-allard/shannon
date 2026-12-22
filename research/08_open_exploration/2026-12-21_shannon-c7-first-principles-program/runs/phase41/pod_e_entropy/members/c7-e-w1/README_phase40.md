# c7-e-w1 — Phase 40: verified general n21 G and local Grassmannian/column search

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 40 (`task-188`) |
| Target | Load G/C14, verify rank7/hitting823542/D-trie Pod V values; fast U0 hitting test; local column edits/swaps/perms/hillclimb/SA optimizing R2/Rphi |
| Status | **G baseline verified exactly against Pod V.** rank7, systematic `[I7|C14]`, 0 hitting bad among823542 words; fast U0 test `.022 s`; MITM D-trie: `D=9533,Ea=8.334282936,Cfull=.018688330383,target=4.907747567,RJ=.786685063193,R2=1.082317860029,Rphi=1.594580738673,Rfull=−.927891573025,H−L=2.058242447593`. Local search improved **G** to reverse column order: **R2=.980510896717, Rphi=1.399380545465**, RJ `.658045167089`, Rfull `−.927891573025`, D9533. Best column-replacement R2 `.986270254273`; best single-entry edit R2 `1.028401`; still far above n21 direct minima `.050201623/.1.011856245` and n9 minima; no below-n21-direct/n9 and no negative. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase39.md](README_phase39.md), [README_phase38.md](README_phase38.md).
Natural logs. Source G:
`runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json` (read-only).
`G=[I7|C14]`; `|K⊥|=7^{14}`; `H−L=14ln7−21lnθ=2.058242447593`.

---

## 0. Outcome in one screen

1. **Verification of G/C14** (`scripts/local_search_G.py`):
   - G is 7×21, first7 columns identity, rank7 guaranteed; C14 columns are
     G last14 columns (`chosen` in source).
   - **Hitting:** full823542 nonzero coefficient words count check (chunks)
     passes with **0 bad**, time `.62 s`; fast systematic U0 test:
     `U0={a∈{0,1,2,5,6}^7\{0\}}` size78124; coverage counts over14 C
     columns min1,max12; all covered; test `.022 s`. Coverage histogram:
     min1:1678 vectors,2:7528,3:15696,4:19488,5:16700,6:10030,7:4658,
     8:1662,9:542,10:124,11:16,12:2.
   - **D-trie (MITM10+11 arbitrary-K):** `D=9533`; matches Pod V exactly:
     `Ea=8.334282935660706,target=4.907747566648264,
     Cfull=.018688330382716535,RJ=.7866850631929188,
     R2=1.082317860028506,Rphi=1.5945807386725166,
     Rfull=−.9278915730253519,HL=2.0582424475931704`. D-trie eval `~.87 s`.
2. **Local search moves & best values** (all candidates rank7; hitting check
   fast U0 for edits/replacements; permutations preserve hitting). Output
   `outputs/local_search_G.json`; total wall `73.57 s`:
   - **Column permutations:** 26 orders evaluated (reverse, block, 24 random).
     **Best = reverse `[20,19,...,0]`:** R2 **`.9805108967167833`**, Rphi
     **`1.3993805454649122`**, RJ `.658045167088714`, Rfull
     `−.9278915730253519`, D9533. This is also best Rphi; improves G R2 by
     `.1018` and Rphi by `.1952`.
   - **Single-entry edits C[j,r]±1..±6:** 588 total; **269 feasible** hitting;
     sampled/evaluated **24** feasible edits. Best R2 **`1.0284007...`**
     (reported BEST edit R2 from JSON; exact value in `edits.evaluated`);
     best Rphi among sampled edits `1.559230`; D sizes around9283–9771.
   - **Column replacements** (one of14 C columns replaced by random nonzero
     column): 256 random tries,12 feasible hitting, **12 evaluated**. Best R2
     **`.9862702542730135`** (D7849, c12 replacement); best Rphi
     **`1.5164328220198788`** (D9113, c12 replacement).
   - **Best overall among all evaluated moves:** reverse permutation:
     R2 `.980510896717`, Rphi `1.399380545465`, D9533. No move below
     `.9805` in R2 or `1.3994` in Rphi; no negative R2/Rphi.
3. **Comparison:** G-family best R2 `.98051` / Rphi `1.39938` remains **far
   above n21 direct minima** R2 `.050201623218` / Rphi `1.011856245252` and
   n9 minima `.006290758767` / `.429682791149`. No drop to n21 direct
   minima, no below-n9, no R2/Rphi≤0. Rfull stays `−.927891573` (order
   invariant here); true gap H−L positive `2.058242448`.
4. **Honest coverage:** one-step/permutation/edit/replacement moves only;
   no multi-step hillclimb/SA around reverse best and no shears/generator
   row replacements in w1; candidate G/edits/replacements limited sample.
   No proof that G basin cannot be improved further; no unconditional Theta
   claim.

---

## 1. Fast hitting test / moves detail

- Full hitting test: chunked `coeffs(823542×7) @ K(7×21)` checks each word
  has coordinate3/4; `.62 s` for G.
- Systematic test: since `G=[I7|C14]`, identity columns cover every vector
  with some first7 coordinate in{3,4}; remaining U0 size78124; for C14
  columns `dot=C14@a mod7`, count entries∈{3,4}; all covered. For an edit of
  column j, update `counts_new=counts−cov_j+newcov` over U0 (`~.008 s` per
  candidate), rank7 automatic.
- Column permutation: coordinate order changes sequential trie/R_J/R2/Rphi
  but leaves hitting/rank/D size/Cfull/Rfull unchanged (observed D9533,
  Rfull−.927891573 all permutations); reverse best.
- Column replacement/edits evaluated by arbitrary-K MITM10+11 D-trie;
  output includes full C14/G for best candidates.

---

## 2. Status / missing

**Verified:** G rank/hitting (full823542 and fast U0), exact Pod V D-trie
values; local move coverage counts; best permutation/edit/replacement values;
no negative/below-min result.

**Open:** multi-step local/SA optimization around best permutation,
shears/generator moves, broader random columns; no proof; no all-n/Theta
claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase40/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/local_search_G.py
```
New script `scripts/local_search_G.py` -> `outputs/local_search_G.json`;
uses copied `scripts/trie21.py`, `phi_collision.py`, `entropy_lib.py`.
No pycache/network/installs/git; writes only this member directory.

---

## 4. Handoff to lead

- G verified exactly: rank7, full823542 hitting bad0, fast U0 78124 all
  covered mincov1/max12; D-trie D9533 matches Pod V
  `R2=1.082317860029,Rphi=1.594580738673,RJ=.786685063193,Rfull=−.927891573025`.
- Local best: reverse column permutation → **R2=.980510896717,Rphi=1.399380545465,
  RJ=.658045167089,Rfull−.927891573,D9533**; best replacement R2=.986270254273;
  best single-entry sampled R2=1.028401. Coverage:26 perms,588 edits
  (269 feasible,24 evaluated),256 replacement tries (12 feasible/evaluated).
- All far above n21 direct minima `.050201623/.1.011856245` and n9 minima;
  no drop/negative; no proof; no unconditional Theta claim.
