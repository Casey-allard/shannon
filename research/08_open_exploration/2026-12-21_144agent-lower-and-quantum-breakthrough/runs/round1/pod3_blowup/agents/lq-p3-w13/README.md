# lq-p3-w13 — C5-catalyst composition / cross-power lifts for C7 (Stage21C1 mechanism)

Pod 3 (`pod3_blowup`), Round 1, agent `lq-p3-w13`. Timeline tree `tree-cf3b9aaf4be9b9c1`,
tasks `lq-pod3`, shared task `task-24`.

**Everything below is exact integer computation** (no floats for any claim; floats are
printed only as decimal roots for orientation). Environment used for every run:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
```

**Hard-sync state:** the pod lead ordered an immediate stop of computation. The files
listed under "On disk" are complete and were produced by the runnable scripts listed
there. `finalize_results.py` (materialise the lifts, re-verify, write WITNESS_FORMAT JSON)
is written and was **not run** before the stop; the lift sizes for D=7..12 below are the
exact weighted sums of exact independent sets `U` saved on disk, and are labelled
**candidates pending the final witness materialisation**.

## 1. Exact small C5-power codes (`step1_c5_codes.py`, `results_step1_c5codes.json`)

Exact maximum independent sets of `C5^k` (vertices `Z5^k`, adjacency = differ and every
coordinate difference in `{0,±1}` mod 5), solved as binary MILP with SciPy/HiGHS
(`mip_rel_gap=0`, status `0` = optimal) and independently checked pairwise for
independence:

| k | alpha(C5^k) | MILP status | explicit code (coordinates in Z5) |
|---:|---:|---|---|
| 1 | 2 | optimal | `{0,3}` (any non-adjacent pair) |
| 2 | 5 | optimal | the 5 Shannon words `{(x,2x mod 5)} = {(0,2),(1,0),(2,3),(3,1),(4,4)}` == `{(x,2x)}` after coordinate order (x,2x): (0,0),(1,2),(2,4),(3,1),(4,3); the stored code is an equivalent coordinate-swapped labelling |
| 3 | 10 | optimal | `(0,0,0),(1,1,3),(1,2,1),(2,0,0),(2,3,4),(2,4,2),(3,1,2),(4,2,4),(4,3,1),(4,4,3)` |

`shannon_words_C5_sq` in the JSON is the canonical linear code `{(0,0),(1,2),(2,4),(3,1),(4,3)}`
(verified independent). `alpha(C5^2)=5` also follows from `theta(C5)^2=5`.

## 2. Stage21C1 lift mechanism (re-derived from public read-only Lean sources)

Public sources read (read-only): `ShannonC7/Stage21Records.lean`,
`ShannonC7/TandonDataLower.lean`, `ShannonC7/TandonLower.lean`, `ShannonC7/TrieVerifier.lean`,
`ShannonC7/Defs.lean`, `ShannonC7/SmallPowers.lean`.

**General fibre-sum theorem** (`fiber_self_compl_quad_lift`, `Stage21Records.lean`
lines 663–704): for any graph `H`, any anti-isomorphism `psi : H ≃ H^c` (here
`H = Paley5 ≅ C5`), any independent set `U ⊆ H ⊠ G1` and `V ⊆ H ⊠ G2`:
`sum_x |U_x| * |V_{psi.symm x}| <= alpha(G1 ⊠ G2)`.

**Stage21C1 instance** (`c5_baseR5_het_lift`, lines 2292–2337):
`H = Paley5` on `ZMod 5` (adjacency: difference is a square mod 5, i.e. `±1`; Paley5 ≅ C5).
`paleyGraphSelfCompl 5 ... 3 2` gives `psi(x) = 3x`, hence `psi.symm(x) = 2x = tau(x)`.
`V = baseR5Fibers : ZMod 5 → Finset (Fin 5 → ZMod 7)` with
`V_0 = B (359), V_1 = H (8), V_2 = A ∪ N (341), V_3 = D (26), V_4 = V (8)`
(`baseR5Fibers` lines 2224–2229, sizes from `baseR5_w` line 296 and `baseR5.A ∪ N = 19+322 = 341`).
Lift rule: for any independent set `U ⊆ C5 ⊠ C7^d` with fibre counts `|U_x|`,

```
  M(U) = sum_{x in Z5} |U_x| * |V_{tau(x)}| ,   tau(x) = 2x mod 5
       = 359|U_0| + 341|U_1| + 8|U_2| + 8|U_3| + 26|U_4|
  M(U) <= alpha(C7^{d+5}),  realised explicitly by S = union_x U_x x V_{tau(x)} ⊂ C7^{d+5}.
```

`tau(h)=2h` (equivalently `psi(h)=3h`) is an **anti-automorphism** of C5: adjacent C5
positions `x ~ x'` map to non-adjacent positions, and vice versa. That is exactly what
lets one factor's `Sep` requirement supply the other factor's independence in
`G1 ⊠ G2` (see the block-lemma verification in `c5lib.check_c5_independent`).

**Verification of the mechanism on the seed d=8 M=12143** (`parse_baseR5.py`,
`step2_lift_and_seed.py`, `results_step2_lift_seed.json`):
- parsed the 7 radix-7 tries `tB5,tS5,tPH5,tPV5,tX05,tXH5,tXV5` from
  `ShannonC7/TandonDataLower.lean`; recovered `baseR5Fibers` sizes `[359,8,341,26,8]`,
  total 742 vertices, and checked exactly (direct pairwise) that `V` is an independent
  set in `C5 ⊠ C7^5` (0 conflicts);
- recovered the 70-vertex witness `w8F = [28,5,10,22,5]` of `C5 ⊠ C7^3` verbatim from
  `Stage21Records.lean` lines 2486–2506; exact direct check: independent in `C5 ⊠ C7^3`;
- built the explicit lift `S = union_x w8F_x x V_{2x} ⊂ Z7^8`;
  **`S == seeds/d8_M12143.txt` as sets (12143/12143 identical points)**;
- seed `d8_M12143.txt` sha256 = `79e5decb5fe82755…` (matches `seeds/README.md`);
  **two exact verification methods pass**: (i) packed base-7 `7^8` bitset closed-
  neighbourhood count, max count 1, 0 violations; (ii) direct cyclic-coordinate
  Chebyshev pairwise loop, 0 conflicts. `12143^(1/8) = 3.2399682128 < B`.

## 3. Generalisation: tau variants, exact MILP bounds, heuristic lifts

**Valid multipliers.** For affine `tau(x)=cx+b mod 5`, `tau` is an anti-automorphism of
C5 iff `c ∈ {2,3}` (the quadratic non-residues mod 5); `c=0` is not a bijection and
`c∈{1,4}` are automorphisms. All 10 valid `(c,b)` are related by precomposition with
the D5 automorphism group `x ↦ ±x+b` of the C5 factor, so the maximum weighted sum over
`U` is identical for all of them. Explicit falsifiers for `c=1,4`: take `U_0={(0)},U_2={(0)}`
(independent in `C5⊠C7`, non-adjacent fibres) and `V_0={(0)},V_2={(1)}` (independent in
`C5⊠C7`); the `tau=id` product contains `(0,0)` and `(0,1)`, a conflict in `C7^2` (both
coords cyclic distance ≤1). So `tau=id` fails the lift; `c=2,3` are the only valid maps.

**Weighted independent-set problem on `C5 ⊠ C7^d`** with weights
`w = (359,341,8,8,26)` on `U_0..U_4` (equivalently `w_{2x}`):
`M(U) = weighted sum`, and the lift above gives an explicit independent set in
`C7^{d+5}` of size `M(U)`.

Results (`step3_weighted_milp.py`, `step4_weighted_search.py`, JSON on disk):

| D=d+5 | d | M (weighted sum) | fibre sizes of U | source | M^(1/D) | vs B | threshold to beat B |
|---:|---:|---:|---|---|---:|---|---:|
| 6 | 1 | **1109** | [1,2,1,1,2] | **exact MILP optimum** (HiGHS optimal, 1.4 s) | 3.217278 | below | 1198 |
| 7 | 2 | 3662 | [10,0,5,4,0] | `search_d2.json` (SA heuristic; MILP hit 20 s time limit at 3660, optimality not certified) | 3.229257 | below | 3904 |
| 8 | 3 | 11002 | [28,2,17,10,2] | `search_d3.json` (SA heuristic) | 3.200250 | below | 12721 |
| 8 | 3 | **12143** | w8 [28,5,10,22,5] | public w8 catalyst (seed reconstruction; exact verified) | 3.239968 | below | 12721 |
| 9 | 4 | 39412 | [108,0,40,40,0] | `U_greedy_d4.json` (seed in heavy fibre + uniform greedy) | 3.240600 | below | 41455 |
| 10 | 5 | 133633 | [367,0,113,122,0] | `U_greedy_d5.json` | 3.255303 | below | 135093 |
| 11 | 6 | 406938 | [1118,0,346,351,0] | `U_greedy_d6.json` | 3.235617 | below | 440246 |
| 12 | 7 | 1339674 | [3686,0,1017,1033,0] | `U_greedy_d7.json` | 3.240285 | below | 1434689 |

Exact baseline test used: `M * 10^(16D) > 32588407547461085^D`; all rows are **False**.
No baseR5-catalyst lift constructed here beats the certified baseline
`B = 3.2588407547461085` or the seed's own rate at d=8 (12143). The D=1 exact MILP row
(1109) was obtained with `step3_weighted_milp.solve_weighted(1, tau)` (HiGHS status 0,
optimal); the D=2 MILP was terminated by a 20 s time limit at objective 3660, so the
D=7 entry is a heuristic lower bound only. **Caveat:** the D=9..12 rows' `U` sets were
constructed by an exact integer incremental conflict-count local search (a point is added
only when `c[p]==0`, i.e. no selected point in its closed neighbourhood, so independence
is by construction) but the post-hoc independent re-verification + witness JSON
materialisation script `finalize_results.py` had not been run before the hard sync.

## 4. Why the lift does not directly beat the baseline (structural findings)

1. **Heavy–heavy conflict.** The two large `baseR5` weights are `w_0=359` and `w_2=341`
   (non-adjacent in `C5`, as required for `V`'s big fibres). Under the anti-automorphism
   pairing `tau=2x`, these land on `U_0` and `U_1`, which are **adjacent** in C5 and hence
   must be separated in `C7^d`. So one cannot simultaneously fill both heavy fibres; the
   best pure single-fibre term is `359·alpha(C7^d)` (for d=1..7: 1077, 3590, 11847,
   38772, 131753, 401362, 1323274), and the remaining fibres can only recover the deficit
   by sacrificing points in the heavy fibre.
2. **Exact d=1 optimum 1109 < 1198** proves the baseR5 lift cannot reach the baseline at
   D=6. d=3 exact MILP was not completed; the public w8 witness (12143) is better than the
   heuristic SA result (11002) and still below the D=8 threshold 12721.
3. **Greedy single-fibre seeds** (putting the best known C7^d set in heavy fibre 0 and
   filling the rest greedily) give the D=9..12 rows above; fibre 1 stays empty because the
   full heavy-fibre set blocks all of C7^d, and only the light fibres 2,3 contribute.
4. **`tau` multipliers 1 and 4 fail** (explicit conflict pair above); only 2 and 3 are
   anti-automorphisms, and all valid translations are equivalent by D5 relabelling.

## 5. On-disk artifacts

Scripts (all runnable with the pinned Python):
- `parse_baseR5.py` — parse `ShannonC7/TandonDataLower.lean` tries → `baseR5_fibers.json`; checks catalyst independence (0 conflicts, 742 vertices).
- `c5lib.py` — exact verifiers (packed-7^d bitset closed-neighbourhood count; direct cyclic Chebyshev pairwise; anti-automorphism check), lift materialiser, baseline test; self-tests pass.
- `step1_c5_codes.py` → `results_step1_c5codes.json` (exact C5, C5^2, C5^3 codes).
- `step2_lift_and_seed.py` → `results_step2_lift_seed.json` (lift reconstruction == seed; seed two-method exact verification).
- `step3_weighted_milp.py` — exact weighted IS MILP (d=1 optimal 1109; d=2 lifted instance hits time limit).
- `step4_weighted_search.py` — SA / greedy weighted IS heuristic.
- `finalize_results.py` — NOT RUN before hard sync; builds/verifies lifts D=6..12, writes WITNESS_FORMAT witnesses, falsifier records, `results_final.json`.
- `baseR5_fibers.json` — parsed catalyst fibres + checks.
- `search_d2.json`, `search_d3.json`, `U_greedy_d4..d7.json` — saved U sets (fibre coordinates in C7^d) with weighted objectives.
- `results_step1_c5codes.json`, `results_step2_lift_seed.json`.

## 6. Limitations / Round-2 notes

- No certified record improvement; all constructed lifts are below baseline.
- Heuristic rows D=7..12 are not optimality-certified; D=9..12 lifts still need the
  independent post-hoc verification and WITNESS_FORMAT materialisation (`finalize_results.py`),
  which was interrupted by the hard sync.
- `baseR5` is the only catalyst fully parsed; C5^j (j=2) and other catalysts were not
  constructed before the stop. The general fibre-sum theorem (`fiber_self_compl_quad_lift`)
  applies to any self-complementary `H` and any `psi`, so C5^2 catalysis would need an
  independent set in `(C5^2)^c ⊠ C7^k` plus an automorphism pairing; not attempted.
- Best next step: exact weighted-IS solve for d=2,3 (HiGHS too symmetric; add symmetry
  breaking / a dedicated branch-and-bound) and a multi-fibre LNS that explicitly trades
  `U_0` against `U_1`; also parse/optimise the `d=2` lift to see if D=7 can approach 3904.
