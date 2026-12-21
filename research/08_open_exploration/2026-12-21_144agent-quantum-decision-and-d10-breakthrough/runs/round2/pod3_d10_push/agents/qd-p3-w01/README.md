# qd-p3-w01 — Round 2: d=5 Gao-gadget theory & obstructions

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Pod / seat:** Pod 3 (`pod3_d10_push`), seat **d10** (Round 2, all 24 on d=10)
- **Agent:** `qd-p3-w01`; write scope `runs/round2/pod3_d10_push/agents/qd-p3-w01/` only. Round-1 artifacts read-only.
- **Status:** complete exact analysis — **no new witness, no M>134753, no baseline beat, no new record**. No fresh K5-Bragg polishing was run.
- **Task:** characterise feasible d=5 Gao gadgets: private-pair census/upper bounds for any 367-code, feasible (t,s) tradeoff, private-pair geometry constraints, enumerate all 21 known prior d=5 M=367 codes for t, derive exact ceilings/small proofs, target the missing object `alternate d5 367-code with >=21 compatible private pairs`.

## 1. Commands (pinned Python, CUDA hidden)

```bash
CAMP="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MY="$CAMP/runs/round2/pod3_d10_push/agents/qd-p3-w01"
cd "$MY"

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d5_private_census.py \
  | tee d5_private_census_stdout.txt                 # ~0.8 s

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_gadget_theory.py \
  | tee gao_gadget_theory_stdout.txt                 # a few s
```

Inputs (read-only, round-1 w09): `runs/round1/pod3_lower_bound/agents/qd-p3-w09/prior_codes_census.json` (21 distinct valid d=5 M=367 point sets, with private pairs), `code_gadget_analysis.json`, and `orientation_counts.json`. No other pod outputs were modified or written.

## 2. Exact private-pair census and compatibility for all 21 prior d=5 M=367 codes

Script `d5_private_census.py` -> `d5_private_census_21.json` (machine-readable per-code details). Method (all exact integer):
- separable cyclic `Z7^5` box sums give the blocker count `c(v)=|N[v]∩I|` for all 16,807 vertices;
- verified **all 21 codes independent** (`c(r)=1` for every `r∈I`) and **maximal** (`n_0=0`, no uncovered vertex);
- private pairs `(r,q)` (`q∉I`, `c(q)=1`, unique `r∈I` in `N[q]`) recomputed from scratch: **all 21 private-pair sets and counts exactly match w09**;
- compatibility enumeration over all `2^T` subsets (`T≤12`) reproduces every w09 orientation count exactly (`orientation_total_matches_w09` and `orientation_per_t_matches_w09` true for all 21).

| # | hash (w09) | T_raw | distinct centres | centre mult | Q edges | Q triangles | Q bipartite | t_compat | valid orientations | max c |
|---:|---|---:|---:|---|---:|---:|---|---:|---:|---:|
| 0 | `26172bddbfb2` | 12 | 10 | {1:8, 2:2} | 22 | 18 | False | 8 | 7922 | 10 |
| 1 | `09358577e9e3` | 10 | 10 | {1:10} | 5 | 0 | True | 10 | 16806 | 11 |
| 2 | `35974b09b640` | 10 | 10 | {1:10} | 10 | 5 | False | 8 | 7244 | 10 |
| 3 | `3fb6d49d4e3f` | 8 | 8 | {1:8} | 4 | 1 | False | 7 | 2456 | 10 |
| 4 | `9b8fbefbf5e6` | 8 | 8 | {1:8} | 3 | 0 | True | 8 | 3086 | 10 |
| 5 | `dab0c61cb0b2` | 8 | 8 | {1:8} | 4 | 1 | False | 7 | 2456 | 10 |
| 6 | `efdb0aa9613f` | 8 | 8 | {1:8} | 3 | 0 | True | 8 | 3086 | 11 |
| 7 | `128fd88d9756` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 10 |
| 8 | `4075b5b8c086` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 11 |
| 9 | `443976371bd9` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 10 |
| 10 | `4759ce022f76` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 10 |
| 11 | `4960395ac908` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 10 |
| 12 | `8831876cfc50` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 10 |
| 13 | `b1c0a6327482` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 10 |
| 14 | `b9d82ce69a1a` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 10 |
| 15 | `e7a3b9843b43` | 7 | 7 | {1:7} | 2 | 0 | True | 7 | 1322 | 10 |
| 16 | `0fddd236206e` | 6 | 6 | {1:6} | 1 | 0 | True | 6 | 566 | 10 |
| 17 | `62ac91392bba` | 6 | 6 | {1:6} | 1 | 0 | True | 6 | 566 | 10 |
| 18 | `ba9ff30f4cde` | 6 | 6 | {1:6} | 1 | 0 | True | 6 | 566 | 10 |
| 19 | `d15147c69ff3` | 6 | 6 | {1:6} | 1 | 0 | True | 6 | 566 | 10 |
| 20 | `144e54b0d9e8` | 5 | 5 | {1:5} | 0 | 0 | True | 5 | 242 | 10 |

**Exact summary over the 21-code library:**
- `T_raw` histogram: `{5:1, 6:4, 7:9, 8:4, 10:2, 12:1}`; **max raw private pairs = 12**.
- max distinct private-pair centres = **10** (code 0 has 12 raw pairs on only 10 centres: two centres each have 2 private neighbours; all other 20 codes have multiplicity 1).
- **max compatible selected pairs `t_compat` = 10** (only the `X5` code `09358577e9e3`; histogram `{5:1, 6:4, 7:11, 8:4, 10:1}`).
- 4 of 21 codes have non-bipartite full Q-conflict graphs (`{0,2,3,5}`), which strictly reduces compatible t below raw T (e.g. code 0: T=12 -> t=8 because the Q graph has 22 edges and 18 triangles; code 1 X5: T=10 -> t=10, Q graph 5 edges bipartite).
- displacement weights `k` of all 156 raw private pairs across the library: `{1:61, 2:83, 3:8, 4:4}` (no k=5). Corresponding diamond sizes `|N(r)∩N(q)| = 2^k 3^(5−k)` range over `{162,108,72,48}`; per-code min/max in JSON (e.g. code 0 min48 max162; X5 all 108).

## 3. Exact structural lemmas (small proofs, verified on the library)

**Lemma 1 (compatibility = bipartite Q-conflict graph).** Fix a 367-code `I` and a set of endpoint-disjoint private pairs `(r_i,q_i)`, so the centres `r_i` are distinct. Since `I` is independent, `R={r_i}` is independent. Since `q_i` has unique blocker `r_i`, there is no conflict edge between `q_i` and any `r_j` with `j≠i`, nor between any two centres. Hence independent complementary transversals `P^H,P^V` (one endpoint of each pair in each) exist iff the Q-conflict graph on `{q_i}` (edge `q_i~q_j` iff cyclic `L∞≤1`) is bipartite: each proper 2-colouring puts one colour class of Q with the opposite centres into `P^H` and the other into `P^V`. For a bipartite graph with `c` components there are exactly `2^c` orientations. This is what the exhaustive enumeration in `d5_private_census.py` checks; it reproduces all 21 w09 orientation totals and per-t counts.

**Lemma 2 (universal admissible X of size 367−t).** For any valid orientation of `t` selected pairs put `R={r_i}`, `Q={q_i}`, `B=I\R`, `Z=N(P^H)∩N(P^V)`. Then `R∪Q ⊆ Z`, and every `b∈B` satisfies `b∉N(P^H)∪N(P^V)`: `b` is not adjacent/equal to any centre (I independent) and not adjacent/equal to any `q_i` (unique blocker of `q_i` is `r_i≠b`). Therefore `B` is independent, disjoint from `Z`, lies in `X0`, and is an admissible `X` of size `s=367−t`. (Verified for all 644 orientations of one maximum compatible selection per code in `gao_gadget_theory.json`: `all_orientations_verified_lemma_RQ_in_Z_and_B_disjoint_from_N_transversals=true`.)

**Lemma 3 (diamond lower bound on the forbidden region Z).** For a private pair `(r,q)` let `k` be the number of coordinates where `q−r` is nonzero (`q−r∈{-1,0,1}^5\{0}`, so `1≤k≤5` and the all-zero case is excluded). Coordinate-wise cyclic neighbourhood intersections have size 3 for equal coordinates and 2 for `±1` coordinates, hence `|N(r)∩N(q)| = 2^k 3^{5−k} ∈ {162,108,72,48,32}`. Since `Z⊇N(r_i)∩N(q_i)` for every selected pair, `|Z| ≥ max_i 2^{k_i}3^{5−k_i} ≥ 32`. In the library, over all orientations of one maximum compatible selection per code, exact bitset computation gives `|Z|` between **658 and 1268** (always ≥ the max diamond); values are in `gao_gadget_theory.json` (`private_pair_geometry_Z_statistics`).

**Blocker-cover identities.** Let `c(v)=|N[v]∩I|`. All 21 codes have `c(v)≥1` (maximal), `c(r)=1` for `r∈I`, `Σ_{v∉I}c(v)=242·367=88,814`, `n_1=T_raw`, and `Σ_{v∉I} C(c(v),2)=C2` (per-code values in census; e.g. code0 C2=214,314, X5 C2=214,195; max blocker count 10 or 11). A crude universal ceiling for *any* 367-code follows from `c(v)≤32` (max independent set in the `3^5` closed-neighbourhood box):
`88814 = Σ k n_k ≤ n_1 + 32(16440−n_0−n_1)` ⇒ `n_1 ≤ floor((32·16440−88814)/31) = 14105`.
This is valid but far too weak for the target; **no universal bound `T_raw≤20` for an arbitrary 367-code was proved**.

## 4. Exact (t,s) tradeoff for the binary Gao product

For two identical d=5 profiles with `a=367` and selected private-pair count `t`, auxiliary size `s=|X|`:

`M(t,s) = (367−t)^2 + 2·t·s = 367^2 + t^2 + 2t(s−367)`.

The d=10 baseline threshold is `135093 = 367^2+404`. Exact `s_min(t)` (minimum s needed to reach 135093) and exact `M` at `s=367` / at the prior theta ceiling `s≤401`:

| t | s_min for 135093 | M at s=367 | M at s=401 | beats at s=367? | beats at s=401? |
|---:|---:|---:|---:|---|---|
| 5 | 405 | 134714 | 135054 | no | no |
| 6 | 398 | 134725 | 135133 | no | no |
| 7 | 393 | 134738 | 135214 | no | no |
| 8 | 389 | 134753 | 135297 | no | no |
| 9 | 385 | 134770 | 135382 | no | no |
| 10 | 383 | 134789 | 135469 | no | no |
| 11 | 380 | 134810 | 135558 | no | no |
| 12 | 378 | 134833 | 135649 | no | no |
| 13 | 377 | 134858 | 135742 | no | no |
| 14 | 375 | 134885 | 135837 | no | no |
| 15 | 373 | 134914 | 135934 | no | no |
| 16 | 372 | 134945 | 136033 | no | no |
| 17 | 371 | 134978 | 136134 | no | no |
| 18 | 370 | 135013 | 136237 | no | no |
| 19 | 369 | 135050 | 136342 | no | no |
| 20 | 368 | 135089 | 136449 | no | no |
| **21** | **367** | **135130** | 136558 | **yes** | yes |
| 22 | 366 | 135173 | 136669 | yes | yes |

Exact consequences:
- At `s=367`, a baseline beat needs **t≥21** (equivalently `t1·t2≥404` for two layers); `t≤20` gives max `367^2+20^2=135089 < 135093` (short 4).
- Under the prior certified theta ceiling `s≤401` (`alpha(C7^5)≤floor(theta(C7^5))=401`), at least **t≥6** is necessary; `t≤5` cannot beat the baseline even with `s=401` (`135054 < 135093`).
- Achieved profiles from w09's exact translation/orientation enumeration of the 21 codes (`gao_gadget_theory.json`): best own-code-translation auxiliary size by t is `s=367` for t=1..5, then `366,364,360,359,358` for t=6..10; full `s=367` own-code profiles occur only for t≤5 (`{1:21,2:21,3:17,4:10,5:3}` code-orientation counts). The cross-code canonical PS gadget `I5` + `X5` reaches `t=8, s=367`.

## 5. Library ceilings and the canonical PS cross-gadget (exact)

- **Symmetric two-identical-gadget ceiling with s≤367 from the 21-code library:**
  - using raw `T≤12`: `M≤367^2+12^2 = 134833` (short **260**);
  - using compatible `t≤10`: `M≤367^2+10^2 = 134789` (short **304**).
- **Asymmetric two-layer library ceiling with s_i≤367:**
  - distinct codes, raw `T1·T2 ≤12·10=120`: `M≤134809` (short 284);
  - reuse allowed, raw `12·12=144`: `M≤134833`;
  - compatible distinct codes `10·8=80`: `M≤134769`.
- **Theta caveat (honest limitation):** if s is allowed up to the theta ceiling 401, raw `T≤12` yields `M≤367^2+12^2+2·12·34 = 135649 >135093`. Thus the library census alone does **not** exclude a hypothetical s>367 auxiliary (even though no s>367 d5 code is known); it does exclude every gadget with s≤367 built from the 21 known 367-codes.
- **Canonical Polak–Schrijver cross-code gadget independently re-verified** (`gao_gadget_theory.py`): `I` = canonical PS code hash `efdb0aa9613f…`, `X` = `X5` code hash `09358577e9e3…` (both from the read-only 21-code census), `t=8`. Exactly **32** of the `2^8` endpoint orientations give independent `P^H,P^V`; exactly **2** of those have `X∩Z=∅`, giving profiles `(367,8,367,322,26,19)` and its H/V swap. `M=359^2+2·8·367 = 134753`, which is +48 over the 134705 seed, still **short 340** of 135093. Example orientation: `Z_size=956`.
- w09's best own-code-translation gadget: `t=5,s=367`, profile `(367,5,367,344,14,9)` on code `26172bddbfb2` -> `M=134714`; top-5 rows in `gao_gadget_theory.json`.

## 6. Missing object / honest blockers

- **No 367-code with ≥21 raw or compatible private pairs was found among the 21 prior codes; max raw T=12, max compatible t=10.** To reach the baseline via binary Gao with `s=367` one needs a genuinely new d=5 367-code with `t≥21` (or asymmetric `t1·t2≥404`); the 21-code library caps at `10·8=80` compatible (`12·12=144` raw). The missing object is still missing.
- No universal proof of `T_raw≤20` for arbitrary 367-codes is claimed; only the exact library ceilings above and the weak universal incidence bound `T≤14105` are proved. A global MILP over all 16,807 vertices maximizing private pairs was not solved; no K5-Bragg local polishing was run (kill-list respected).
- No new witness, no `M>134753`, no baseline-beating witness. Best d=10 object remains the existing verified M=134753 (not produced in this round by this worker).

## 7. Files

`d5_private_census.py`, `d5_private_census_21.json`, `d5_private_census_stdout.txt`;
`gao_gadget_theory.py`, `gao_gadget_theory.json`, `gao_gadget_theory_stdout.txt`;
`README.md`, `submission.json`, `hashes.txt`.
