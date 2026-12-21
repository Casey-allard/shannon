# qd-p3-w03 — Non-binary (ternary/quaternary/7-ary) outer codes over Z7^5 coset partitions for d=10

**Agent:** `qd-pod3/qd-p3-w03` (worker `qd-p3-w03`, Pod 3 `pod3_lower_bound`, d=10 seat 3/12).
**Status:** `computer-assisted (exact arithmetic)`. **No baseline-beating witness; no new record.**
Best verified discrete d=10 set: **M = 134,753** (recovers the prior BPZ `q2` d10 size
of lq-p3-w08 / public baseR5 data; it is +48 over the campaign seed 134,705 and
**340 short** of the baseline threshold 135,093). Root `3.25802073729324 < B =
3.2588407547461085`; exact baseline inequality is FALSE (see verifier report).
All writes are confined to this directory. No agents spawned, no git, no installs,
no protected/other-pod outputs read (only the campaign briefs, seeds, shared
verifier, and prior read-only sources listed below).

> Recovery note: this run was interrupted and resumed from disk. Files saved before
> the interruption (`z7lib.py`, `struct_d5.*`, `bpz_alphabet.*`) were intact; after
> resume I finished materialisation, shared-verifier verification, the q=2..7
> ceiling table, the translate-augmentation test, and these deliverables.
>
> **Retraction note (cavity extension):** a later whole-coset cavity check
> (requested by the pod lead) initially reported spurious extensions M=135002 and
> M=135036. Both were an artifact of a packed-bitset mask bug in my
> `cavity_check.py`/`cavity_improve.py` (row/column indexing). After the fix the
> true number of single-point-addable points is **0** and my M=134753 witness is
> maximal under whole-coset single-point extension. Both invalid witnesses and
> their outputs are quarantined in `INVALID_bug_mask_cavity/` and are NOT
> records. See section 6b.

## 1. Read-only inputs

- Campaign: `seeds/d5_M367.txt`, `seeds/d10_M134705.json`, `checks/verify_lower_and_quantum.py`
  v1.1.0, `COMMON_BRIEF.md`, `TARGETS.md`, `PRIOR_STATE.md`, `CERTIFICATE_FORMAT.md`.
- Prior campaign `2026-12-21_144agent-lower-and-quantum-breakthrough`:
  - `runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json` (Gao gadget from the
    campaign d5 seed; inner sets `B=363,R=Q=4,X=367,X0=349,XH=XV=9`).
  - `runs/round1/pod3_blowup/agents/lq-p3-w08/base_gadget.json` and `bpz_rules.json`
    (the public `baseR5_data.json` seven-family d5 gadget, decoded and verified by
    lq-p3-w08; seven independent sets `F_B..F_V` of Z7^5:
    `B=359, N=322, A=19, D=26, O=8, H=8, V=8`). This is the richer d5 alphabet used here.
  - `runs/round1/pod3_blowup/POD_REPORT.md`, `.../lq-p3-w07/README.md`, round2 report.

## 2. Formulation used (exact integer block lemma)

View Z7^10 = Z7^5 x Z7^5. An *inner pack alphabet* is a family
`S_1,...,S_q` of independent sets of C7^boxtimes 5. A length-2 outer code over
this alphabet is a set `C` of ordered symbol pairs `(c,d)`; the resulting d10 set is

    W(C) = union_{(c,d) in C} S_c x S_d ,      |W(C)| = sum_{(c,d) in C} |S_c| |S_d| .

Exact independence (block lemma): every `S_c` is independent, and for every two
distinct codewords `(c,d) != (c',d')` at least one coordinate is **cross-independent**:
`S_c perp S_c'` (no `a in S_c, b in S_c'` with `a-b in {0,1,6}^5 mod 7`)
or `S_d perp S_d'`. Cross-independence of nonempty sets implies disjointness
and `|S|+|S'| <= alpha(C7^5)` (empirically 367). Equivalently, the best length-2
outer code over a fixed alphabet is a **maximum-weight clique** in the graph on
ordered pairs `(c,d)` with weight `|S_c||S_d|`, edges as above. It was solved
exactly as a 0/1 MILP with HiGHS via `scipy.optimize.milp` (`mip_rel_gap=0`).

All conflicts are computed on boolean grids over Z7^5 by exact closed-box
dilation (`z7lib.py`), never by float geometry; the only FFT use
(`struct_d5.py` autocorrelation, `translate_augment.py` conflict masks) is
rounded integer convolution and is cross-checked against direct grid checks.

## 3. Structural census of the campaign d5 seed I (M=367)

`struct_d5.py` -> `struct_d5.json`, `struct_d5_stdout.txt`:

- `I` independent, size 367, coordinate range 0..6; closed neighbourhood
  `N(I)=I+{0,1,6}^5` has size **16,807 = |Z7^5|** (I is dominating).
- **Translation compatibility:** for every one of the 16,806 nonzero shifts
  `delta`, `I` and `I+delta` are NOT cross-independent. The number of
  conflicting pairs `c(delta)=#{(a,b) in I^2 : a-b in delta+{0,1,6}^5}` satisfies
  `c(delta) >= 697` for every nonzero delta (histogram in
  `struct_d5.json/conflict_count_hist_small`).
- **Minimum vertex cover / perfect matching:** for the 20 shifts with the
  smallest `c(delta)` (697..~850) and for the Gao shift `(0,0,0,6,0)`
  (c=1338), the bipartite conflict graph between `I` and `I+delta` has maximum
  matching **tau = 367** (a perfect matching on each side). Hence any
  cross-independent pair `S subset I`, `T subset I+delta` must remove a vertex
  cover of size >=367 from 734 vertices, so **|S|+|T| <= 367**. In particular
  no two full translates of I can be paired; and no two subsets of two such
  translates can be cross-independent with total size >367.

`tau=367` was computed for the 21 shifts listed in `struct_d5.json` (the 20
minimum-conflict shifts + `(0,0,0,6,0)`); for all other shifts we only record
`c(delta) >= 697` (not their matching number). This is not a claim about
unbounded ambient alpha.

## 4. Seven-symbol public BPZ alphabet: exact compatibility and global MWC

`bpz_alphabet.py` -> `bpz_alphabet.json`, `bpz_alphabet_stdout.txt`:

- Sizes `B=359, N=322, A=19, D=26, O=8, H=8, V=8`; each family independently
  re-verified independent on exact grids.
- Exact ordered cross-compatible pairs among the seven families (the only
  compatible unordered pairs):
  `B-O, B-H, B-V, N-A, N-D, N-O, N-H, N-V, A-D, A-H, D-V`.
  All other pairs are incompatible (including all pairs involving the large
  sets B/N with an incompatible large set).
- Full saturation verification is in `alphabet_saturation.py` ->
  `alphabet_saturation.json` / `alphabet_saturation_stdout.txt` (see section 5).
- **Published reference:** the S2a rule components for the output family `B`
  (5 words) and `O` (2 words) give 7 blocks whose total is 134,753 and all 21
  block pairs are separated (0 bad pairs). This reproduces the prior BPZ `q2`
  d10 size from `base_gadget.json`.
- **Exact maximum-weight clique over all 49 ordered pairs of the 7 symbols:**
  **M = 134,753**, solver status 0 (Optimal), blocks e.g.
  `(B,B),(N,H),(A,V),(D,H),(H,N),(H,A),(V,D)` with weights
  `128881, 2576, 152, 208, 2576, 152, 208`; all pairs separated (checked).
  Leave-one-out re-solves (excluding each chosen block once) all gave status 0
  and M = 134,753 (or 134,689 when excluding `(B,B)`), so there are multiple
  optima but no larger one. The published S2a `B+O` block set is another optimum.

**Ceiling statement (honest scope):** over this fixed seven-family alphabet —
and any alphabet formed from subsets or unions of these seven symbols — the
exact maximum size of a length-2 outer code is **134,753**. This is an exact
alphabet-specific optimum, NOT a bound for all of Z7^10.

## 5. Ternary / quaternary / q-ary sub-alphabets

`outer_q_families.py` -> `outer_q_families.json`, `outer_q_families_stdout.txt`:

For each q=1..7, all C(7,q) sub-alphabets of size q were solved exactly (MILP
status Optimal in every case):

| q | #subsets | best M | best subset | note |
|---:|---:|---:|---|---|
| 1 | 7 | 128,881 | B | single block `BxB` |
| 2 | 21 | 134,689 | B+O | binary outer code = pure product `(B∪O)×(B∪O)`, the 367-code squared |
| 3 | 35 | 134,689 | B+N+O | ternary: no gain over pure product |
| 4 | 35 | 134,689 | B+N+A+D | quaternary: no gain over pure product |
| 5 | 21 | 134,689 | ... | no gain |
| 6 | 7 | **134,753** | B+N+A+D+H+V | BPZ-level gain appears |
| 7 | 1 | **134,753** | all seven | full non-binary outer code optimum |

Monotone: `[128881, 134689, 134689, 134689, 134689, 134753, 134753]`.
Thus over this alphabet the binary special case is already at its pure-product
ceiling, ternary/quaternary outer codes do not improve it, and the +64 gain of
the non-binary BPZ code needs at least q=6 distinct inner symbols. The full
non-binary optimum 134,753 is exactly the `q=7` maximum.

### Why the alphabet cannot be enlarged by supersets

Exact MILP checks (HiGHS Optimal; `alphabet_saturation.py` ->
`alphabet_saturation.json`, `alphabet_saturation_stdout.txt`) of the
compatibility complements of the two large families:

- `Z7^5 \ N(B)` has **16** points and its induced conflict graph has
  `alpha = 8` (exactly attained by O, H, V and 105 other 8-sets; enumerated in
  the exploratory run). So no independent set compatible with B has >8 points:
  B cannot be extended past 367.
- `Z7^5 \ N(N)` has **104** points and its induced conflict graph has
  `alpha = 45` (attained by A∪D etc.). So no independent set compatible with N
  has >45 points: N cannot be extended past 367 either.

These are the structural reasons the public seven-family alphabet is
saturated: the only symbols cross-compatible with the big sets B (359) and N (322)
are small (≤8 and ≤45), and all pairwise cross-compatibilities between them are
already represented in the 49-vertex graph. To obtain new symbols one must use
different independent sets outside this alphabet (other 367-codes/translates/
locally changed sets), which the translate test below addresses only partially.

## 6. Coset / translate augmentation test

`translate_augment.py` -> `translate_augment.json`, `translate_augment_stdout.txt`:

For the optimal outer code
`C0={(B,B),(N,H),(A,V),(D,H),(H,N),(H,A),(V,D)}` (M=134,753) and every ordered
pair of families `(g,h)` and every shift `delta in Z7^5`, we tested whether the
single translated block `(F_g+delta, F_h)` can be added while staying
independent; symmetrically `(F_g, F_h+delta)`. Conflict masks for all
`(F_g+delta, F_h)` were computed by exact integer FFT correlation and
cross-checked against direct grid conflict counts on 120 random shifts.

Result: **0 addable first-coordinate blocks and 0 addable second-coordinate
blocks** (out of `7*7*16807 = 823,543` candidates in each coordinate). So C0
cannot be augmented by any single coset/translate of a base family block.
This is a local maximality statement, not a global ceiling.

## 6b. Whole-coset cavity / maximality check (corrected)

`cavity_check.py` -> `cavity_check.json`, `cavity_check_stdout.txt`;
`cavity_improve.py` -> `cavity_improve.json`, `cavity_improve_stdout.txt`.

Viewing Z7^10 as first-layer coset `c in Z7^5` times second-layer `y in Z7^5`,
for every one of the 16807 first-layer cosets we computed exactly

    F_c = { y : (c,y) does not conflict with any point of the witness }
        = Z7^5 \ union_{c' in N(c)} (S_{c'} + BOX),

with S_{c'} the witness fiber in coset c' and N(c)=c+BOX, using exact packed
bitsets. Corrected result for the valid M=134753 witness: used first-layer
cosets = **710**; fiber-size histogram `{8:335, 26:8, 341:8, 359:327, 367:32}`;
**total single-point-addable points = 0; all 16807 cosets have F_c = 0.**
Hence the witness is maximal under whole-coset single-point extension: there is
no cavity coset and no addable point at all.

**Correction history (honest):** the first version of these two scripts had
`forbidden[W - 1] &= mask_last` which masked **row 262** instead of the last
word column (`forbidden[:, W - 1] &= mask_last`), artificially emptying the
forbidden bits of coset index 262. That produced a fake 6550-point "cavity"
and fake extensions M=135002 (greedy +249) and M=135036 (LNS +283). Both were
retracted once the pod lead identified the same bug in the parallel extension
code. Both invalid witness files, the invalid outputs, and the pinned
verifier's rejection of M=135036 (conflict pair `[46948, 134756]`;
`checked=1, failed=1`) are kept in `INVALID_bug_mask_cavity/` with its own
README; they are not records. The corrected scripts and outputs at top level
are the authoritative ones.

## 7. Best materialised witness and independent verification

- Witness: `qd-p3-w03-discrete-d10-M134753-v1.json` (discrete_z7, d=10,
  claimed_M=134753, explicit integer points in [0,6]^10, sorted).
  SHA-256:
  `18da2fd65d855f1a2b024f12d67ea45a234baed80d47d4138be338cdbfa6019e`
- Construction (`materialize_d10.py`): union of Cartesian blocks
  `(B,B),(N,H),(A,V),(D,H),(H,N),(H,A),(V,D)` over the seven-family alphabet,
  first factor = first d5 coordinate tuple, second factor = second d5 tuple.
  Materialised 134,753 distinct points; all block factor sets independent and
  all 21 block pairs separated (exact grids); 4,000 random point pairs checked
  by direct cyclic L∞>=1 distance (`conf10`) with 0 violations.
- **Pinned shared verifier** (v1.1.0), run from campaign root:

```
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --witness runs/round1/pod3_lower_bound/agents/qd-p3-w03/qd-p3-w03-discrete-d10-M134753-v1.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w03/shared_verifier_report_M134753.json
```

Result (`shared_verifier_report_M134753.json`, also captured in
`shared_verifier_stdout.txt`): top-level `ok=true`, summary
`checked=1, passed=1, failed=0, accepted_as_certificate=1`; witness status
`verified`, accepted true, both independent methods
(`bigint_grid_shifted_union` and `direct_bucketed_cyclic_chebyshev`) report no
conflict; `sha256` matches the witness above. Baseline fields:
`beats_certified_baseline=false`, `minimal_integer_M_to_beat_baseline=135093`,
`root_M="3.25802073729324"`, `meets_or_exceeds_minimal_target=false`.

An initial attempt omitted the verifier-required `source.pod/agent/method`
strings and was rejected on that schema check only; the `source` object was
added (and the witness regenerated; final hash above) and the rerun passed.

**This is a recovery of prior BPZ d10 M=134,753 (lq-p3-w08 / w09), not a new
record;** it is below the certified baseline. No witness >134,753 was found, so
no immediate notification of a new record was warranted.

## 8. Exact commands (pinned Python, CUDA hidden) and outputs

Run from this directory:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error struct_d5.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error bpz_alphabet.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error materialize_d10.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error outer_q_families.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error translate_augment.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error alphabet_saturation.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error cavity_check.py
CAVITY_SECONDS=5 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error cavity_improve.py
```

(The shared-verifier command is in section 7; it is run from the campaign root.)
Captured outputs: `struct_d5_stdout.txt`, `bpz_alphabet_stdout.txt`,
`materialize_d10_stdout.txt`, `outer_q_families_stdout.txt`,
`translate_augment_stdout.txt`, `alphabet_saturation_stdout.txt`,
`cavity_check_stdout.txt`, `cavity_improve_stdout.txt`,
`shared_verifier_stdout.txt` and the JSON outputs/reports. `z7lib.py` is the exact-grid helper module. No `__pycache__`
or `.pyc` was written (`-B` used throughout; checked empty).

## 9. Honest limitations / blockers

1. **No baseline beat:** best M=134,753 < 135,093; root 3.2580207 < B. No
   corridor movement; no new record beyond prior BPZ d10.
2. **Alphabet-specific ceilings only:** 134,753 is exact optimal for length-2
   outer codes over the fixed public seven-family alphabet and its
   subsets/unions. It is NOT a bound on alpha(C7^⊠10). Global optimality of
   d5 M=367 and d10 M=134,753 is not claimed.
3. Only length-2 outer codes over Z7^5 x Z7^5 were searched; longer outer codes
   (e.g. decompositions of d=10 as 2+2+2+2+2 over Z7^2 inner packs or 1+... )
   were not explored in this seat.
4. The valid M=134753 witness is maximal under whole-coset single-point
   extension (0 addable points; section 6b). No larger witness was obtained;
   the earlier M=135002 / M=135036 extensions are retracted invalid artifacts
   kept only under `INVALID_bug_mask_cavity/`.
5. Only the base families, their sub/unions, and single-coordinate translates
   of them were tested as new inner symbols. General new independent sets of
   Z7^5 (different 367-codes, locally modified sets, supersets of small sets,
   nonlinear coset-partition leaders) remain open; exact MWC over such larger
   alphabets could in principle exceed 134,753 (needs ≥ +340 to beat B).
6. The `tau=367` perfect-matching fact was computed for 21 shifts, not all
   16,806 nonzero shifts (all shifts only satisfy conflict count ≥697).
7. `translate_augment` is a single-block augmentation test around one optimal
   C0, not a full re-optimisation over translated symbols; no new record.

## 10. Files (sha256 in `hashes.txt`)

Scripts: `z7lib.py`, `struct_d5.py`, `bpz_alphabet.py`, `materialize_d10.py`,
`outer_q_families.py`, `translate_augment.py`, `alphabet_saturation.py`,
`cavity_check.py`, `cavity_improve.py`.
Data/outputs: `struct_d5.json`, `bpz_alphabet.json`, `materialize_d10.json`,
`outer_q_families.json`, `translate_augment.json`, `alphabet_saturation.json`,
`cavity_check.json`, `cavity_improve.json`,
`shared_verifier_report_M134753.json`, `qd-p3-w03-discrete-d10-M134753-v1.json`,
stdout files, `submission.json`, `hashes.txt`, this README.
Invalid/retracted: `INVALID_bug_mask_cavity/` (own README; never a record).
