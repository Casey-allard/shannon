# qd-p3-w05 — Targeted cavity-MILP along the d=10 Gao stitching interface

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Pod:** `pod3_lower_bound` (lower-bound assault), **seat:** `d10` (5/12)
- **Agent:** `qd-p3-w05`, direct worker of lead `qd-pod3`
- **Write scope:** this directory only. No git, no installs, no agents spawned.
- **Environment:** `CUDA_VISIBLE_DEVICES=""` and
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (numpy 2.5.4, scipy 1.18.1 / HiGHS).
- **Status:** `completed — no improved witness` (computer-assisted exact negative
  structural results; no baseline-beating or improved discrete witness produced).

## Headline result

**No witness with M > 134705 was produced; no corridor movement.**

The d=10 Gao seed `seeds/d10_M134705.json` (sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`,
prior Gao binary product of the d=5 gadget) is **maximal: the single-point
addable set in Z7^10 is empty (0 points)**. Therefore the requested pure-add
0-1 MILP over "candidates z that individually do not conflict with the seed"
has **zero variables and optimum 0 additions**; it cannot improve 134705.
The task's stated expectation that the single-point-addable cavity is nonempty
is false for this seed.

Because the seed is maximal, any improvement must be a **swap / re-optimisation**.
We solved the following exact sub-problems exhaustively (all negative):

| exact sub-problem | scope | result |
|---|---|---|
| single-point add | all Z7^10 | 0 addable (maximal) |
| single-centre swap (drop 1 seed point) | all 134705 centres | no gain: private sets per centre are cliques |
| 2-centre swaps | all 151,919 blocker pairs | 0 positive; gain ∈ {−1, 0} |
| 3-centre swaps | all 1,030,460 blocker triples | 0 positive; gain ∈ {−2, −1, 0} |
| whole-coset refill, small cosets | all 371 cosets with allowed ≤ 13 | exact α = current seed size, gain 0 |
| whole-coset refill, large cosets | 367 cosets (allowed 14566–15867) | not solved to optimality; no improving refill found |

A full exact optimum over *all* addable candidates is 134705 trivially (no
addable candidates). A full global optimum of α(C7^⊠10) is **not** claimed.

## 1. Independent verification of maximality (`explore.py`)

Exact Python-int bitset computation over the 16,807 first-layer cosets
Z7^5 × Z7^5: for each first-layer point u we compute
`V_u = N[S_u]` (closed cyclic-L∞ ball in Z7^5), then for each u'
`forbidden(u') = OR_{u in N[u']} V_u`; addable points are the complement.

```text
cd <this dir>
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error explore.py
```

Result (`explore_stdout.txt`):

```text
seed loaded 134705
distinct first halves 738 distinct second halves 738
nonempty first-half groups 738
total single-point addable = 0
candidate rows (u with >=1 addable): 0
```

So there are 0 addable points in all 282,475,249 cells of Z7^10.

## 2. Exact Gao 7-block structure and coverage (`structure.py`)

Loaded prior gadget `lq-p3-w07/gadget.json` (read-only) and rebuilt the seed as
the disjoint union of 7 Cartesian blocks
`B×B, R×X0, PH×XH, PV×XV, X0×R, XH×PV, XV×PH`
with `|I|=367, |R|=4, |PH|=|PV|=4, |X0|=349, |XH|=|XV|=9, |B|=363`.
`rebuilt blocks == seed: True 134705 134705`.

Closed-neighborhood sizes in Z7^5:
`|N[B]|=16799` (missing 8), `|N[R]|=|N[PH]|=940`, `|N[PV]|=936`,
`|N[X0]|=16765` (missing 42), `|N[XH]|=1796`, `|N[XV]|=1834`.
`P = complement N[B]` has 8 points, `Q ⊂ P` (4/4), `P ⊆ N[R], N[PH], N[PV]`,
`P ∩ N[X0] = ∅`.

Partitioning Z7^5 into the 25 atoms of membership in the 7 neighborhood sets,
all 625 atom pairs are covered by at least one block:
**`atom pairs: 625 uncovered cells: 0`** — an independent second proof of
maximality, purely from the block structure.

## 3. Exact blocker-count census of all 7^10 cells (`blocker_hist.py`)

The joint distribution of the 16,807 second-layer coordinates against the seed
has **908 distinct signatures** of the 7 factor-set coverage counts
`m_A(u) = |A ∩ N[u]|`. Weighted over signature pairs this gives the EXACT
blocker-count histogram of all 282,475,249 cells (verified total = 7^10):

```text
c=1: 139598  c=2: 157048  c=3: 1069234  c=4: 2278465  c=5: 2645273
c=6: 3445534 c=7: 2142755 c=8: 2110868 c=9: 2496219 c=10: 1817918 ...
(total 282475249 = 7^10)
```

`c=1` decomposes into **134,705 in-seed cells** (every seed point is its own
unique blocker) plus **4,893 outside private neighbours** on **4,863 centres**.
Per-centre private multiplicity: `1:4834, 2:28, 3:1`; all 28 two-sets and the
one three-set are pairwise-conflicting cliques
(`multi-private centres (m, conflicts): ((2,1),28), ((3,3),1)`), hence
`centres whose private set has alpha>=2: 0` — **no single-centre 1→2 swap exists**.

## 4. Block-pattern census of low-blocker cavity (`analyze3.py`, `build_c3.py`)

For outside cells with blocker count ≤ 3, we attributed every blocker to its
Gao block (0=B1×B2, 1=R1×X02, 2=PH1×XH2, 3=PV1×XV2, 4=X01×R2, 5=XH1×PV2,
6=XV1×PH2). Full tables in `analyze3_stdout.txt` / `analyze3_out.json`.

- c=1 outside (4,893): unique blocker block counts
  `B1xB2:2069, R1xX02:1404, X01xR2:1404, PV1xXV2:8, XV1xPH2:8` (the two 36-pt
  blocks PH1×XH2, XH1×PV2 have no outside private neighbour).
- c=2 outside (157,048): `B1xB2+B1xB2:153892`, `X01xR2+X01xR2:1360`,
  `R1xX02+R1xX02:1360`, then interface pairs
  `X01xR2+XV1xPH2:76`, `R1xX02+PV1xXV2:76`, `B1xB2+PV1xXV2:64`,
  `R1xX02+PH1xXH2:60`, `X01xR2+XH1xPV2:60`, `B1xB2+XH1xPV2:46`,
  `PH1xXH2+XH1xPV2:16`, ... `distinct blocker pairs: 151,919`.
- c=3 outside (1,069,234) materialized as `c3_cells.npz`
  (cells int32 + sorted blocker triple indices), **1,030,460 distinct triples**,
  max 4 cells per triple.

## 5. Exhaustive exact 2-centre swaps (`swap_k2.py`)

For removed set R={s1,s2}, newly addable cells = private neighbours of s1,s2
plus c=2 cells with blocker pair exactly R. For all **151,919** blocker pairs
we computed exact α of the unlocked conflict graph and gain = α − 2:

```text
pairs tested: 151919 gain histogram: {-1: 146662, 0: 5257}
positive-gain pairs: 0
```

(No pair reaches α≥3.)

## 6. Exhaustive exact 3-centre swaps (`swap_k3.py`)

For every one of the **1,030,460** distinct blocker triples R, the unlocked
set = private neighbours of the 3 centres + c=2 cells on any of the 3 pairs +
c=3 cells with blocker triple R; exact α via bitmask branch-and-bound:

```text
triples tested: 1030460 gain histogram: {-2: 835566, -1: 144062, 0: 50832}
positive triples: 0
```

Combined with §5 and single-centre cliques: **no swap removing ≤3 seed points
gains anything**. This is exhaustive over all candidate sets with |R|≤3.

## 7. Per-coset refill (`refill_build.py`, `coset_refill_exact.py`, `coset_allowed.npz`)

The seed uses 738 first-layer cosets with fiber-size histogram
`4:367, 9:4, 358:4, 363:363`. For each used coset u we computed the exact allowed
second-layer set `A_u` after removing the whole fiber S_u
(`A_u = {v : Blk(u,v) ⊆ {u}×S_u}`), independently matching the lead's allowed
counts:

```text
seed size 4   : n=367  allowed min 4     median 8     max 8
seed size 9   : n=4    allowed min 13    median 13    max 13
seed size 358 : n=4    allowed min 14566 median 14566 max 14566
seed size 363 : n=363  allowed min 15401 median 15867 max 15867
```

For **all 371 small cosets** (allowed ≤ 13) exact α of the allowed induced
subgraph C7^5[A_u] was computed by backtracking:

```text
small coset (allowed<=24) count: 371  gain histogram: {0: 371}
```

i.e. α(A_u) = current fiber size for every one — **zero gain from small-coset
refills**. The 367 large cosets (4 with 358 points, 363 with 363 points) have
large allowed sets (14,566–15,867 vertices); they were **not** refilled to
optimality and no improving refill was found (see limits).

## 8. Coupled cavity graph of the c≤2 pool (`cavity_components.py`)

We built the full "profit-MILP" coupling graph for the pool U = all
**161,941** outside cells with blocker count ≤2 (4,893 c=1 + 157,048 c=2):
edge between candidates that conflict in Z7^10 or share a blocker seed point
(blocker variables y_s). Exact counts:

```text
pool size 161941, nonempty first-layer rows 1112
conflict edges 713446 (same-row 185856 + cross-row 527590)
blocker-sharing unions 210964 over 108025 distinct blocker seed points
components: 1332
component size histogram: 1:11, 2:978, 3:326, 16:9, 22:6, 30:1, 158690:1
```

The pool splits into one giant component (158,690 candidates, coupled through
the huge B×B c=2 layer) plus 1,331 small components (sizes ≤30). The exact
profit MILP (`max Σx − Σy`, x_u≤y_s, x_u+x_v≤1) was **not** solved on the
giant component; the exhaustive k≤3 swap results (§5–§6) already settle all
small-|R| exchanges exactly and supersede small-component MILPs. Saved:
`cavity_graph_c2.npz` (component ids, sizes, conflict edges) and
`cavity_pool_c2.npz` (cell ids and blocker indices). This script originally
crashed only at its final serialisation loop; that one-line bug was fixed and
the script re-run cleanly (`EXIT=0`, `cavity_graph_c2.npz` written).

## 9. Mid-run lead artifact and RETRACTION (bug audit)

At ~10:03 the lead reported a "6550-point cavity at unused coset 262" of the
sibling M=134753 canonical-PS witness, with a randomized-greedy extension to
M=135002. I independently recomputed it (`cavity262.py`) and ran an ILS on it
(improvable 249→295). **The lead then retracted that cavity: it was an artifact
of `forbidden[W-1] &= mask_last` indexing row 262 of a 2-D array instead of the
last word column.** My `cavity262.py` had copied the same buggy line, so the
6550-point cavity and all MIS numbers on it are **INVALID** and are NOT a
witness or a result.

Audit trail, kept under `bug_audit_retracted/`:
`cavity262_stdout_WITH_BUG_2d_mask.txt`,
`cavity262_out_WITH_BUG_2d_mask.json`, `cavity_mis_ls_r1_stdout.txt`
(ILS reached 295 on the artifact; invalid). The MIS scripts
`cavity_mis_ls.py`, `cavity_mis_milp.py` were written for that artifact and are
retained only as tooling, **not** as valid evidence.

Fix applied: `forbidden[:, W-1] &= mask_last`. Re-running the corrected
`cavity262.py` on the M=134753 canonical-PS witness
(sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`):

```text
source M 134753
used cosets 710 fiber size histogram [(8,335),(19,3),(26,5),(341,5),(348,3),(359,327),(367,32)]
addable cosets: 0 Fcnt: []
```

**The M=134753 witness is also maximal (0 single-point-addable).** This
independently confirms the lead's corrected value. Output:
`cavity262_corrected_stdout.txt`, `cavity262_out.json`.

Second bug found and quarantined: `refill_search.py` (large-coset LNS) first
used reversed base-7 powers for its neighborhood table, producing a bogus
"2993-point refill"; this was caught immediately because it contradicted the
exhaustive k≤3 result. The POW weights were fixed, but the corrected run
aborted on a scripting error and produced no positive result; nothing from
`refill_search.py` is used. Log in `bug_audit_retracted/` /
`refill_search_358_stderr.txt`. No other script used the faulty 2-D mask; all
maximality/swap/refill results in §§1–8 use Python-int bitsets or explicit
integer coordinate checks.

## 10. Verification and honesty statement

- **No improved witness was produced**, so no new witness JSON was materialized
  and the pinned `checks/verify_lower_and_quantum.py` was not needed for a new
  claim. `witness_path` is `null`.
- All positive claims above are exact integer / bitset computations with
  captured stdout and reproducible scripts. The seed validity and M=134705
  hash are inherited from the prior campaign and re-checked here structurally
  (rebuilt seed from the 7 Gao blocks equals the seed file exactly).
- **Not claimed:** global optimality of α(C7^⊠10); optimality of large-coset
  refills; exact MILP optimum on the giant c≤2 component.
- Best valid d=10 point remains the prior seed **M=134705**, below the
  baseline-beating threshold **135093** (short by 388). The sibling
  M=134753 canonical-PS witness is also below threshold and is outside this
  agent's write scope.

## Files / hashes (see `hashes_final.txt`)

Scripts: `explore.py`, `structure.py`, `blocker_hist.py`, `analyze3.py`,
`build_c3.py`, `swap_k2.py`, `swap_k3.py`, `refill_build.py`,
`coset_refill_exact.py`, `cavity_components.py`, `cavity262.py`.
Retracted-artifact tooling (not valid evidence): `cavity_mis_ls.py`,
`cavity_mis_milp.py`, `refill_search.py`.

Key hashes (sha256):

```text
explore.py                            b64bf397d1a4d42b39dce7ad6ec0e96bbc573a2bf4211371cd7bc6f46894f43b
structure_out.json                    ed747680864f6c0c5dd97b65d99d9b8f06895fb9ba827730b82358a23e0ce98f
blocker_hist_out.json                 3181fea75a4cda04777507b1bc180715042b8167b4ac5382b21d6e4c1e9e748a
analyze3_out.json                     c09ad2b0725348b96fea4f3d2c99d89e96348d904ef028fb82abbac3559bfabd
c3_cells.npz                          2659ddcad02cd9a458a5ac137c2bdb66b09ba463720a6f9c8f0dd580f4ba830a
swap_k2_out.json                      40794fb905896577649585cc4a64c7421de9cc3002d213cc846c6b512062fcb6
swap_k3_out.json                      31d01bce974b8ac349182757bec7b692092b884861e2d103fe19907669a3855e
coset_refill_exact_out.json           611a286d1d5e8573b2c4174e75dbc3fe4776bd602ca86b894cb1d259c366a86e
coset_allowed.npz                     5d5d5d0d3704ed87848507ecf60db23a7520f412bc4ebf85183eec35c6ba7412
cavity_components_summary.json        450d95ba8d3041d9b4fb55b3591b12cf189c8d8a23c512ae1ca39b0ed050748d
cavity_graph_c2.npz                   4f0d978193b94fc98e0cc6df147c07608d9d816f52f8fcc0eae27e93377a7917
cavity262_out.json                    31695c7cfe5aa85567ddc059dc5a8d1f0e3596c46f1d2aa28f81cf5f1f9802fb
```
