# c7-t-w5 — Phase 1: obstruction, dominance audit, sparse lower bounds

Phase-1 worker of Pod T (`c7-pod-t`), task-52.  All writes are confined to this directory;
Phase-0 files are read-only references.  Pinned Python 3.15 (`-B -W error`,
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`); no installs/git/network/pycache/binaries
and no `.npy/.npz` outputs.

## Main results (details and exact statements in `OBSTRUCTION_P1.md`)

1. **Three maximal 77-support families verified independently.**  `{3,5,7}`, `{3,6,7}`,
   `{5,6,7}` (bit encoding `1={12},2={13},4={23}`) each have support 77 = 49 clique + 28
   non-clique triples, are graph-universal `⊠`-sound by the exact Stage-34 Thm 34-T2.1
   twin-partition criterion over all non-diagonal partitions, are inclusion-maximal (adding
   any missing mask fails the full criterion, not merely the singleton intersection), and are
   mode-permutation isomorphic.  (`audit_phase1.json:families_77`; an earlier transient audit
   field using only the singleton test was corrected; final JSON has `maximal: true`.)

2. **Two independent exact dominance witnesses; generic `Q >= 4` on all three 77 families.**
   - w5 witness (`outputs/exact_dominance_witness.json`, family F567): integer `T` (64 nonzero
     entries, 7 nonzero diagonals, LCM denominator 529247470752), integer maps `A,B,C` (4×7),
     `(A⊗B⊗C)T = den·D_4` exactly over Q, **maps-only Jacobian rank 64** mod 1000003 and
     1000033 (hence over Q).
   - Lead witness (`agents/c7-pod-t/outputs/dominance_lift.json`, family F357): independently
     re-verified exact rational `(A⊗B⊗C)T_1 = D_4` over Q (LCM 253562400, 64 nonzero entries,
     diagonals nonzero) and maps-only rank 64 at both primes.
   - By the implicit function theorem, `D_4 <= T` (so `Q(T)>=4`, hence every (M1)–(M3) `H` gives
     `H(T)>=4`) for every `T` in a nonempty Zariski-open dense subset of each 77-support space;
     the `Q<4` locus is contained in a proper Zariski-closed subset.  Mode permutations carry
     the witnesses across all three families.  **Right condition is the maps-only block**
     (64×84); the combined `[δT|maps]` rank is not sufficient.  **Caveat:** sparse singular
     points (`T_cover`, w4's `T_4`, escape supports) have maps-only rank 40 and are not covered;
     the theorem is over C/Q, not small finite fields; it gives `>=4`, not `>=7/2`.

3. **77-support monomial enumeration / hitting-set audit.**  `3864` feasible 4-matchings
   (0 structural defects; diagonal-count hist `{0:2688,1:1064,2:112,3:0,4:0}`);
   `3752` distinct hyperedges `E_D` on the 70 off-diagonal triples,
   sizes `{2:112,3:952,4:2688}`; all 139 representative weight certificates verified; independent
   MILP minimum hitting set **36** (LP/integer status 0), complement `O` size **34** containing
   no `E_D`.  Hence a 77-fitting tensor with `>=35` nonzero off-diagonal triples admits
   coordinate-weight `<4> <=_deg T` (degeneration-monotone spectral points `>=4`); 77-family
   escape supports have `<=34` nonzero off-diagonal triples (support `<=41`).  (Raw 90727
   matchings / 3346 orbit reps / 139 feasible reps from w4 were not re-enumerated; script logic
   read and all listed feasible D + representative certificates audited.)

4. **Audit of w3 coordinate D4 certificates and w4 rank-4 P3 tensor.**  All 8 coordinate
   projections reported by w3 (`T_w4_rank4_P3`, `T_sparse_edge01`, `T_sparse_p3_extra14`,
   `T_sparse_random_P3_8`, `T_sparse_random_P3_12`, `T_sparse_random_77_S357_20`,
   `T_sparse_random_77_S367_20`, `T_cover`) verified exactly: restriction to `W^3` is diagonal
   with nonzero diagonal ⇒ `Q(T)>=4` exactly.  w4's sparse P3 `T_4`: P3-fitting, ranks
   `[7,7,4]`, explicit exact `D_4 <= T_4` via coordinate maps, and flattening rank 4 gives
   `Q~ <= 4`; hence `Q(T_4)=Q~(T_4)=4` exactly.  New hand proof: every tensor supported on the
   true diagonals plus one of the four size-7 "two-coordinates-equal, third adjacent" orbits
   has `Q(T)>=4` over every field.

5. **Rigorous lower bounds now / missing lemma.**  Rigorous: generic `Q>=4` on each 77 family;
   exact `Q>=4` (and `Q=Q~=4` for `T_4`) for the listed sparse tensors; Phase-0 obstruction
   theorems unchanged.  No `Q=3` witness and no `Q~<θ` proof were found.  **ML-P1:** exhibit a
   sound C7-fitting tensor on the sparse escape locus (`P3` ≤20 nonzero off-diagonal triples,
   support ≤27; `77` ≤34 nonzero off-diagonal triples, support ≤41) outside the generic
   `Q>=4` open with `Q~(T)<θ` (equivalently explicit `H(T) in (3.2588407547,3.3176672074)`);
   or prove `Q~(T)>=4` for all sparse `P3`/77 tensors (or at least `Q(T)>=4`).  `Q~>=7/2` on a
   class is not proved.

## Files

| File | Content |
|---|---|
| `OBSTRUCTION_P1.md` | full Phase-1 theorems/proofs/audit statements |
| `CLAIM_LEDGER_P1.md` | Phase-1 claim ledger |
| `submission.json` | machine-readable claims/status/evidence |
| `scripts/search_dominance.py` | random-map search for maps-only rank-64 point |
| `scripts/exact_dominance.py` | exact rational reconstruction + two-prime rank verification |
| `scripts/audit_phase1.py` | 77 claims, lead witness, w4 enum/hitting audit, w3 certs, T_4 |
| `scripts/lib_exact.py` | exact rank helpers |
| `outputs/*.json`, `outputs/*.log` | captured evidence |

Reproduce:

```bash
cd runs/phase1/pod_t_tensor/agents/c7-t-w5
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/exact_dominance.py > outputs/exact_dominance.log 2>&1
$PY -B -W error scripts/audit_phase1.py > outputs/audit_phase1.log 2>&1
```
(`search_dominance.py` is a ~10 min randomized search; its captured result is
`outputs/dominance_points.json`.)
