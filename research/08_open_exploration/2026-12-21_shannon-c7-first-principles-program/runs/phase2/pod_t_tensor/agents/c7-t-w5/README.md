# c7-t-w5 — Phase 2: audit, corrected lower bounds, obstruction

Phase-2 worker of Pod T (`c7-pod-t`, task-59).  Writes only here; Phase-0/1 read-only.
Pinned Python 3.15 (`-B -W error`, `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`);
no installs/git/network/pycache/binaries/.npy/.npz.

## Deliverables

- `OBSTRUCTION_P2.md` — Phase-2 obstruction/audit report (errata, theorems, audit details).
- `CLAIM_LEDGER_P2.md` — updated claim ledger.
- `submission.json` — machine-readable claims/status/evidence.
- `scripts/verify_stratum_dominance.py`, `scripts/audit_O7_and_escape.py`,
  `lib_exact.py`.
- `outputs/stratum_dominance_exact.json`, `audit_O7_escape_krawczyk.json`, logs.

## Headline results after Phase 2

1. **Corrections/retractions.**
   - `im(L_T) ⊆ im(J_maps)` (equivalently `rank([L_T|J])=rank(J)`) is only a *first-order
     necessary* condition for dominance, NOT sufficient.  The earlier Phase-2 draft claim
     `generic_on_stratum_proved: true` is **retracted** in `stratum_dominance_exact.json`
     (`generic_on_stratum_proved:false`, `first_order_necessary_containment...:true` for all 16
     exact points; maps-only ranks 40–56 < 64).  Valid Phase-1 full-77 generic dominance via
     maps-only rank 64 is unchanged.
   - w3's O34 Krawczyk certificate is **incomplete**: it validates a 36×36 square subsystem
     (36 selected rows of 64; 20 of 56 symmetric vars fixed), while under the mode-swap
     symmetry `A=B` the 64 rows give 40 distinct equations; selected rows cover 36 distinct
     orbits, leaving 4 distinct unenforced equations (lists in `OBSTRUCTION_P2.md` §0.2).
     Pod V's audit shows unselected residual ~1e-6; O34 remains **numeric-only**.
   - Phase-1 errata restated: full twin-partition maximality was fixed (final Phase-1 JSON
     `maximal:true`); maps-only vs combined Jacobian; O34 numeric-only; S30 scope.

2. **All 16 exact `D4<=T` certificates verified exactly over Q** (w3 p1_d4_certificates 13 +
   p1_extend77 3 extraheavy), with exact Fraction ranks maps-only/`L_T`/combined stored
   (`outputs/stratum_dominance_exact.json`).  All 16 are exact points with `Q(T)>=4`, hence
   `H(T)>=4` for every (M1)–(M3) `H`.

3. **New all-`T` sparse lower-bound theorem:** exactly 11 of the 16 certificate supports are
   **coordinate-sealed**: there is a 4-subset `W` with no non-diagonal support triple inside
   `W^3`; then coordinate projection onto `W` (with one mode row-scaled) gives `D4<=T` for
   **every** tensor in that support stratum with nonzero diagonal, hence `Q(T)>=4` for all of
   them.  The 11: `T_w4_rank4_P3`, `T_sparse_edge01`, `T_sparse_p3_extra14`,
   `T_sparse_random_P3_8`, `T_sparse_random_P3_12`, `T_sparse_random_77_S357_20`,
   `T_sparse_random_77_S367_20`, `T_cover`, `T_O20_extraheavy_allones_357/367/567`.
   In particular the entire `T_cover=<4>` support stratum (4-clique block-diagonal) has
   `Q(T)>=4` for all `T`; verified (`coordinate_W=[0,2,4,6]`).  The other 5 supports have only
   block-ansatz point certificates (no all-`T` claim).

4. **O7 audit (lead Phase-2 object), exact:** `O7` (7 triples) blocks all 35 coordinate
   4-subsets W; independently MILP min coordinate-blocking set = 7; O7 is inclusion-minimal;
   it contains no P3 or F357 monomial hyperedge (escape support); lead block ansatz
   `A=B` blocks `[[0,1,2,5],[3],[4],[6]]`, C rows `[0,1/2,0,0,0,0,0],[0,-1,1,0,0,0,0],
   [0,0,0,0,1,0,0],[1,-1/2,0,0,0,0,0]` gives exact `(A⊗B⊗C)T=D4` over Q (verified).
   So coordinate-W certificates are not necessary.

5. **w4 Phase-2 audit:** 31 77-escape MILP supports (sizes 31–34) independently verified all
   escape-free (vs 3752 F357 hyperedges) and inclusion-maximal; reported rank distribution
   16×(7,7,7), 11×(7,7,6), 4×(7,7,5); 15/31 escape coordinate+`A=B` block ansätze (four
   rank-5, eight rank-6, three rank-7).  P3: 60 random greedy maximal escape supports
   (sizes 15–20); 7 rank-(7,6,7) + 4 rank-(7,7,7) have neither coordinate nor block cert
   (reported; not re-enumerated).  Koszul border-rank LBs reported: T_Q4 7, O20 8, O34 9,
   O7 8, new rank5/rank6 8 (not re-derived here).

6. **Rigorous lower bounds now:** Phase-1 generic Q>=4 on full 77-support spaces (maps-only
   rank 64 witnesses); all-`T` Q>=4 on the 11 coordinate-sealed support strata; exact points
   for all 16 tensors; T_Q4 has Q=Q~=4; Phase-0 sparse class theorems (size-7 orbits etc.).
   **No** `Q~(T)>=7/2` theorem; **no** `Q(T)=3` witness; **no** `Q~<theta`/`H<theta`.
   O34 all-ones remain numeric-only.  Remaining hard candidates: O34, P3 hard rank-drop
   supports, 77 rank-drop supports not covered by coordinate/block ansätze.

7. **ML-P2 blocker:** exact `D4<=T` certificate (or repaired certified existence proof / structural
   `Q>=4` argument) for the remaining sparse escape supports, especially O34 and the hard
   rank-drop P3/77 supports; or exhibit sound `T` with `Q(T)=3` and spectral point `H(T)<theta`
   (equiv. `Q~(T)<theta`).  Sealing all sparse supports at `Q>=4` closes the tensor route at
   `H>=4>theta`.

Reproduce:
```bash
cd runs/phase2/pod_t_tensor/agents/c7-t-w5
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/verify_stratum_dominance.py > outputs/verify_stratum_dominance.log 2>&1
$PY -B -W error scripts/audit_O7_and_escape.py > outputs/audit_O7_escape_krawczyk.log 2>&1
```
