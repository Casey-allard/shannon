# lq-p3-w23 — asymptotic lift theory, exact lemmas, kill ledger

Pod 3 (composition / blow-up / asymptotic lift engine), task-24,
tree `tree-cf3b9aaf4be9b9c1`. No subagents, no git, write scope only this
directory.

## Deliverables

| file | purpose |
|---|---|
| `LIFT_THEORY.md` | rigorous self-contained lemmas 1–7 and kill ledger |
| `lift_theory_checks.py` | exact deterministic finite checks (integers / `Fraction`) |
| `lift_theory_results.json` | captured exact output of the script |
| `submission.json` | evidence-contract summary |

## Exact commands

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w23
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lift_theory_checks.py
```

The script is deterministic, uses only the standard library plus numpy for
vectorised exact-integer seed checks, writes `lift_theory_results.json`, and
finishes in well under 4 minutes. No caches/`__pycache__`, no installer, no
GPU, no git.

## Key findings

1. **Strong products.** Block lemma proved; all `29²=841` pairs and
   `29³=24389` triples of independent sets of `C7` machine-checked. Exhaustive
   MIS confirms `α(C7^{⊠2})=10 > 9`. All 107 multisets of seeds with `D≤24`
   checked by exact integer inequality: none beats `B`. All five seed files
   independently verified by two exact methods (2^d forward-box disjointness
   and direct cyclic Chebyshev loop); hashes recorded in results.
2. **Twists.** `Aut(C7^{⊠d})` is the wreath product of `x↦±x+b` and coordinate
   permutations; all preserve independence and size. Explicit d5-seed
   falsifiers for `a=2,3,4,5` (and tiny `{0,2,4}` falsifier), shear falsifier,
   invalid factor-wise twist falsifier. **Correction:** `a=6≡-1` is an
   automorphism and does not fail.
3. **Weighted blow-up.** Size formula `W(A)=Σ_{a∈A}∏ w_{a_i}`, exact fiber
   realisation criterion (cross-separation is needed for *adjacent* base
   pairs, and equality in a fiber does not separate), clique/fractional upper
   bounds. `e=1,d=1` exhaustive profile check: 127 cross-separable ordered
   pairs, 1640/16384 realizable profiles (exactly `s_a+s_{a+1}≤3`), max sum 10,
   uniform `w≤1`. Exact kill records for `(5,1,w≥1)`, `(1,2,w=5)`,
   `(1,1,w=2)`, `(2,2,w=2)`. Honest note: crude uniform ceiling
   `((7/2)^d α_e)^{1/(d+e)}→3.5>B` does not universally kill the family.
4. **Torus ↔ discrete.** `floor(2x)` theorem with wrap/boundary proof and
   reverse `x/2` lift; achievable `M` sets coincide, so rational torus
   packings cannot exceed `α(C7^d)`. Verified exhaustively on the d=1 grid
   (539 pairs), exact `Fraction` reverse lifts of seeds d=4,5,6, and explicit
   `d=2` 10-point rational packing.
5. **Circular graphs.** `α(C_{k,n})=⌊n/k⌋` verified for 25 small cases;
   complement hom criterion `C̄_{k',n'}→C̄_{k,n} ⇔ n'/k'≤n/k` brute-forced
   (25 cases); equal-ratio `C7↔C_{4,14}` complement homs explicit. Polak–
   Schrijver 382 set verified independent in `C_{108,382}^5` (min distance
   108), but `382/108>7/2`, its map lands in `C_{2,8}^5`, and mod-7 reduction
   conflicts at `t=0,6`; kill not record.
6. **Bohman–Holzman / Zhu good boxes.** Complement-specific mechanism
   explained; exact small boxes checked (`B(2,3),B(3,3)` not good with max
   skeleton 3<4). `α(C̄7)=2`, `α(C̄7^{⊠2})=4`, `Θ(C̄7)≥17^{1/4}=2.0305`.
   C7 analogue bound `(2^k+1)^{1/k}→2` vacuous.

## Limitations / honesty

- No new record witness was produced; this worker's task is theory + exact
  falsifiers/kill ledger. `α_3=33` is cited from Baumert et al. / Polak–
  Schrijver Table 1 (not recomputed; raw branch-and-bound on 343 vertices was
  too slow and was removed to keep the script fast). Large good box
  `B(3,3,3,3)` is cited from Zhu/BH, not re-searched.
- The crude uniform blow-up ceiling 3.5 exceeds `B`; only exact small
  instances and integrality/clique constraints are claimed as kills.
- `lift_theory_results.json` is the authoritative finite output;
  `LIFT_THEORY.md` contains the written proofs, `submission.json` the summary.
- No closed upper-bound bucket is proposed; work is constructive and avoids
  Buckets 1–37.
