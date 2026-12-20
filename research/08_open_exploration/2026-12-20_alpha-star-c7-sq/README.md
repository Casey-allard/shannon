# 2026-12-20 — Independent audit of alpha*(C7 strong-square) and the Mergen Powers–Størmer claim

| Field | Value |
| :--- | :--- |
| Status | **closed** — audit completed; the public record does not allow independent certification |
| Started | 2026-12-20 |
| Question | Does alpha*(C7 strong-square) equal 10, and is the claimed Powers–Størmer + halved-defect proof sound? |
| Final verdict | **Still open in this independent audit:** `10 <= alpha*(C7^2) <= 11`. No 11-message witness found; no independent proof of 10 obtained. |
| Source verdict | The claimed proof is **unverifiable from the accessible public record**: only a 4-of-25-page preview is public, with no equations, lemma statements, full manuscript, Lean code, or code link. It is **not independently refuted**. |
| Builds on | [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](../../01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md); [`2026-12-20_classical-spectral-point-vs-entanglement`](../2026-12-20_classical-spectral-point-vs-entanglement/README.md) (commit `6952a737`); [`2026-12-20_2026-12-20_curvature-asymmetry`](../2026-12-20_2026-12-20_curvature-asymmetry/README.md) (commit `9805c248`); cycle25–29 NPA/alpha_q notes; Beigi arXiv:1002.2488; Li–Zuiddam arXiv:1810.00744 |
| Assumption it breaks | It does not retry the eight classical spectral engine families. It audits the separate finite entanglement-assisted problem with arbitrary finite-dimensional shared state, non-uniform reduced state, and general POVMs, and distinguishes it explicitly from projective/maximally-entangled alpha_q/NPA parameters. |

> All new material is in this folder. Existing campaign folders, `ShannonC7/`, `papers/`, `RESULTS.md`, stages 1–40, and the master map were not modified. All CPU commands used `CUDA_VISIBLE_DEVICES=""`; no GPU job was touched.

---

## 0. Bottom line

1. **Final verdict on the integer:** `alpha*(C7^{boxtimes2}) in {10,11}`. This campaign did **not** prove 10 and did **not** witness 11. `alpha(C7^2)=10` (classical independent-set code) gives the lower bound; Beigi's `alpha*(G) <= vartheta(G)` and `vartheta(C7)^2 = 11.006915699...` give `alpha*(C7^2) <= 11`. General finite-dimensional shared states and general POVMs remain allowed in this statement.
2. **Mergen proof audit:** the accessible material is only a 4-page preview of a 25-page note. The preview states the claimed theorem and high-level method, but contains **no proof, no lemma statements, no definitions of the intermediate operators, and no equation-level description of the method**; no Lean/code artifact is public. The supplied `...-odd-cycles-review.html` URL is 404; the working page is the `...-odd-cycles.html` page and says *Verified Note Preprint*, Dec 17, updated Dec 19, with the full manuscript pending institutional review. The claim is therefore **unverified from the public record**, not proved and not refuted.
3. **Exact reconstruction of what is missing:** for the `n^2` maximal 2x2 cliques `Q` of `C_n^2`, let `H` be the reduced state (trace 1) and `A_i(Q)=sum_{u in Q} rho_i^u`. Put `R(Q)=H-sum_i A_i(Q)` and `d(Q)=Tr R(Q)`.
   - We proved `0 <= A_i(Q) <= H`, `A_i(Q)A_j(Q)=0` for `i != j`, `d(Q)>=0`, and by double counting `sum_Q d(Q) = n^2 - 4m` for an `m`-message protocol.
   - Hence the claimed bound `alpha*(C_n^2) <= (n^2-9)/4` is **exactly equivalent** to the missing *Gap Lemma* `sum_Q d(Q) >= 9` for odd `n>=7`. At `n=7,9` this is sharp (classical Hales codes have defect 9); at `n=5` the defect is 5 and the claim fails, consistent with `alpha(C5^2)=5`.
   - `R(Q)` is generically indefinite for non-uniform `H` (explicit 2x2 witness in the proof note). The preview's “odd-cycle trace-norm alternation criterion”, “halved clique defect”, and the relation `||R_B||_1 <= d_B ||B||_2` are not defined or stated publicly, so that gap cannot be filled or checked.
4. **Independent NPA cross-check:** the natural degree-2 tracial moment relaxation of the unrestricted PSD-operator definition reduces by `Aut(C7^2) x S_m` to 21 scalar variables and PSD blocks 50 and 49. Its threshold is numerically `vartheta(C7)^2 = 11.006915699...`, and an explicit unreduced 540x540 moment matrix feasible at `m=11` is exhibited. Thus **level 1 cannot exclude m=11**. Degree-3 localizing variables (392 real parameters; 540x540 PSD localizing block) were formulated but not solved; this is a compute blocker, not a no-go theorem. Prior cycle25/27 NPA-(1+AB) values (`alpha_q(C7^2)=10`, fractional blow-up limit ~10.302) concern projective quantum independence and do not upper-bound the unrestricted alpha*.
5. **Independent m=11 POVM search:** no witness found in local dimensions 3–6 under the exact arbitrary-state POVM condition. This is a nonconvex local search, not an exclusion: best zero-error residual `F_o=0.312592` (warm-started r=4), with values 0.44/0.31/0.48/0.40 by r=3..6. No claim about dimensions >6 or global nonexistence.
6. **Extension to C7^3:** the preview's higher-power theorem requires `k>=3` and odd `n>=6k`; `(n,k)=(7,3)` has `7<18`, so it does not apply. Formal substitution with the same constant gives `theta7^3 - (6/25)*7/8 = 36.307283269... > 36`; a same-shape constant would need `c>0.591180879...` (2.46x larger). The phrase “single-coordinate trace-norm alternation fails at C7^3” appears only in the mission prompt, not in the accessible paper/literature found. No 2-coordinate extension is proved. The clean sufficient product route would require `alpha_*^frac(C7^2) < 72/7 = 10.285714...`; the preview only proves the integer `alpha*(C7^2)=10`, which does not imply this fractional bound. Known: `alpha(C7^3)=33`, `alpha*(C7^3)<=floor(theta7^3)=36`, so `<36` means excluding 36.

---

## 1. Source status and exact public record

Full details and hashes: [`notes/source_status.md`](notes/source_status.md), `sources/paper_page.html`, `sources/paper_preview.pdf`, `sources/paper_preview.txt`.

- Working page: https://www.gokhanmergen.com/agentic-information-theory/papers/entanglement-assisted-zero-error-odd-cycles.html
- Title: *Entanglement-Assisted Zero-Error Capacity of Odd-Cycle Strong Products and State-Weighted Orthogonal Packings*.
- Page metadata: **Verified Note Preprint**, Dec 17, 2026, 3 review rounds, updated Dec 19, 2026. It says main results were validated by Lean 4 proofs or certified computation and independent AI referees, no separate human review; full manuscripts are pending institutional review.
- The supplied URL ending `...-odd-cycles-review.html` returns **HTTP 404** in every tested variant. No review page exists in the sitemap or public website repository.
- The linked PDF is explicitly **“the first 4 of 25 pages”** (5 PDF pages including cover/preview banner). It contains the abstract, introduction and contribution list only.
- The public GitHub website repo `gokhanmergen/gokhanmergen.github.io` contains only the HTML and this preview PDF for this paper; the PDF was first added in commit `730aad273225e9278f7422efe0c2d0be762786ee` as a preview. No earlier/full PDF, TeX, Lean, zip, or code link was found. The author's public repos expose no artifact. arXiv API queries by title/author/phrase found no record. Web archive CDX had no captures.
- Therefore the claimed date “Dec 16” or any “review” contents in the mission prompt are not verifiable; the only public status is the Dec 17/updated Dec 19 page above. `sources/paper_preview.pdf` SHA-256 is `e2eb9e02ebf84805fa54539c089f46b8b35e159d0b5b57d8bd3d50fa6a7dee35`.

The preview states Theorem 1(b) `alpha*(C_n^2) <= (n^2-9)/4` for odd `n>=7`, evaluates n=7 to 10 and n=9 to 18, and Theorem 1(c) `alpha*(C_n^k) <= theta(C_n)^k - (6/25)n^{k-2}/2^k` for `k>=3` and odd `n>=6k`. It also lists nine certified exclusions none of which is `C7^3`. It names “unitary Cauchy–Schwarz”, “Powers–Størmer for generically indefinite clique remainders”, a “Hamming-distance decomposition of the Lovász Gram slack retaining within-clique cross terms”, and “odd-cycle trace-norm alternation” but gives no formula for any.

---

## 2. Exact alpha*, the Beigi bound, and the missing gap

The unrestricted CLMW/Li–Zuiddam definition: alpha*(G) is the largest `m` such that for some finite dimension `d`, PSD `H` and PSD `rho_i^u` (`i in [m]`, `u in V(G)`) with `Tr H=1`,

```
sum_{u in V(G)} rho_i^u = H  for every i,
rho_i^u rho_j^v = 0          for every i != j and u ≃_G v (u=v or u~v).
```

For `G=C7^2`, `n=7`; `alpha*(C7^2)` is an integer. A projective code (`H=I/d` and projectors) is a special case, so `alpha_q <= alpha*`; hence the known `alpha_q(C7^2)=10` does **not** upper-bound alpha*. The classical code gives 10; Beigi's theorem (arXiv:1002.2488) gives alpha*<=theta=11.0069, hence <=11. No stronger currently published bound was located.

`notes/proof_reconstruction.md` reconstructs Beigi's proof in the arbitrary-state, general-POVM form (including the twisted inner product) and then proves the exact defect identity. For each of the `n^2` maximal 2x2 cliques `Q` in the strong square and `m` messages, the four facts are:

```
0 <= A_i(Q) <= H,   A_i(Q)A_j(Q)=0 (i≠j),
d(Q):=Tr(H−Σ_i A_i(Q)) >= 0,
Σ_Q d(Q) = n^2 − 4m.
```

The nonnegativity proof uses orthogonal support projections `P_i`: `A_i=P_iA_iP_i <= P_iHP_i`, and `Σ_i P_i <= I`; the double count uses that every vertex lies in four 2x2 cliques. This is exact and was independently rechecked. Consequently:

```
m <= (n^2−9)/4  <=>  Σ_Q d(Q) >= 9.
```

This is the cleanest exact reformulation of the claimed theorem. It also explains the constant 9: a classical Hales code of size `alpha=floor(n(n-1)/4)` gives `Σ_Q d(Q)=n^2−4alpha`, equal to 9 at n=7 and n=9. The missing estimate is a genuinely protocol-dependent lower bound; it is strictly stronger than theta (which permits defect 5 at n=7). `R(Q)` need not be PSD: the explicit 2x2 example in the proof note gives `H−A1−A2` eigenvalues `12/25` and `−3/25`. Any norm estimate must respect this indefiniteness.

The preview gives no proof of the missing estimate; no analytic error was found because the analytic text is not public. Therefore the correct status is **claimed, unverifiable from accessible materials** — not proved and not refuted.

---

## 3. What was independently verified

See [`notes/operator_lemmas.md`](notes/operator_lemmas.md), [`notes/proof_reconstruction.md`](notes/proof_reconstruction.md), and [`notes/npa_audit.md`](notes/npa_audit.md).

- **Powers–Størmer:** exact PSD statement `||A^{1/2}−B^{1/2}||_2^2 <= ||A−B||_1` proved via the sign/D decomposition; no factor 2/1/2; homogeneous degree 1. 1,325 random PSD/density/rank-deficient/pure pairs audited; max lhs/rhs 0.999872; equivalent-form residual 3.34e-13. Wrong forms refuted (L1-squared, reversed, factor-2, non-Hermitian principal root, Hermitian indefinite).
- **Unitary/HS/twisted/block Cauchy–Schwarz** proved/audited; missing dimension factor and indefinite-weight versions explicitly refuted.
- **Remainder ambiguity:** `R_B,d_B,B` are not defined in the preview, so `||R_B||_1 <= d_B||B||_2` is untestable as stated. Repairs were proved conditionally (`−B<=R_B<=B` gives `||R_B||_1<=TrB<=sqrt(d_B)||B||_2`; rank/Frobenius hypothesis gives the bound sharply). Unrelated `R_B,B` fails ratio 707.1. None of these is shown to be the manuscript's relation.
- **Theta dual and Hamming decomposition:** explicit dual certificate on `C_n^2` with side/diagonal weights verified PSD through n=13; exact Hamming-distance-1/2 decomposition and 2x2 clique bookkeeping verified n=5,7,9 (residuals <=4.6e-14). The exact Lovász/“halved defect” expression used by the missing proof is unavailable; the factor-1/2 recovery identity is concrete, but no proof-specific inequality follows.
- **Operator test outcome:** 25 checks, 23 passed, 0 failed, 2 unavailable (the two proof-specific items). Script exits 0 under the mandated command.
- **Independent-audit correction applied:** the first written derivation of Powers–Størmer in the operator note inferred `|D|<=S` from `-S<=D<=S`; that implication is false for noncommuting matrices. The independent auditor supplied an explicit counterexample and a valid eigenbasis argument, and the note was corrected. The theorem, numerical tests, and all verdicts are unchanged. Minor arithmetic wording (defect interval, floor 25/4) and POVM transpose/orthogonality wording were also corrected.
- **NPA:** level-1 result is exactly theta(C7)^2; no m=11 exclusion. Explicit feasible 540x540 moment matrix at m=11. Degree-3 localizing level not solved; exact parameter/block counts recorded. Do not confuse the prior projective NPA numbers with alpha*.
- **POVM search:** no m=11 witness in d=3..6; nonconvex numeric only. Commuting / basis-diagonal beta strategies provably have m<=alpha=10 in any dimension; this does not cover noncommuting POVMs.

---

## 4. Reproduction

From the repository root:

```bash
cd research/08_open_exploration/2026-12-20_alpha-star-c7-sq
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/operator_inequalities.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/npa_probe.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/povm_search.py --json results/povm_search.json --steps 700 --seeds 2
```

The scripts write `results/operator_inequalities.json`, `results/npa_probe.json`, and `results/povm_search.json` (the existing results are already in the tree). No GPU was used. The NPA probe takes a few seconds; POVM search about 18 s; operator tests are deterministic and exit 0. The degree-3 NPA solver is not included as a runnable certificate because it was not solved; its exact counts are in the NPA note.

The independent audit [`notes/independent_audit.md`](notes/independent_audit.md) reruns all three scripts and audits the verdicts and arithmetic.

---

## 5. Claims ledger

| Claim | Status | Evidence / independent check |
| :--- | :--- | :--- |
| `alpha*(C7^2) in {10,11}` after this audit | **open / verified bracket** | 10 classical; Beigi theta `<=11`; no stronger sound bound obtained. NPA level1 only gives theta². |
| Accessible source is a 4-of-25-page preview; supplied review URL is 404 | verified source fact | `notes/source_status.md`, URL checks, GitHub tree/commit history, archive checks. |
| Mergen claims `alpha*(C7^2)=10`, `alpha*(C9^2)=18` and high-power bounds | **claim recorded, not independently verified** | Abstract/contributions only; no proof, Lean/code, or equations public. Not refuted. |
| Exact defect identity `Σ_Q d(Q)=n²−4m`, `d(Q)>=0`; target ⇔ gap `Σd>=9` | proved here | `proof_reconstruction.md` F3–F5; independently rechecked by operator-tester (residual 0 / 7e-15) and result-auditor. |
| `R(Q)` generically indefinite; explicit 2x2 witness | proved / exact | eigenvalues of R: -0.12,+0.48; operator note §8. |
| Powers–Størmer and standard CS lemmas correct in stated PSD forms | proved / numerically audited | `operator_lemmas.md`; 25-test script; wrong forms explicit counterexamples. |
| `||R_B||_1<=d_B||B||_2` in Mergen proof | **unverifiable as stated** | R_B,d_B,B undefined in preview; no relation derived. |
| NPA level1 does not exclude m=11; threshold theta² and explicit m=11 moment matrix | verified numeric/exact | `npa_audit.md`, result JSON; two solvers; explicit PSD margin. |
| No m=11 witness in local d=3..6 search | numerical only | `povm_search.md`, result JSON; best Fo=0.312592, no certified exclusion. |
| C7^3 upper bound from preview theorem | **not applicable / no bound** | n=7<18=6k; formal RHS 36.307>36; needs c>0.59118 or 2-coordinate/fractional extension. |
| Any proof below 36 for C7^3 via product reduction | conditional only | would require `alpha_*^frac(C7^2)<72/7`; alpha*<=alpha_*frac, converse not known. |
| alpha_q/NPA projective results are alpha* upper bounds | **refuted as inference** | alpha_q<=alpha*, wrong direction; cycle25/27 values are not alpha* bounds; per note. |

---

## 6. Closing summary and next steps

No classical, entanglement-assisted, or theorem status was moved to `proved 10` or `witnessed 11`. The main positive outcome is a precise, reproducible formulation of the missing Gap Lemma `Σ_Q d(Q)>=9` and the exact map of what the public record does and does not contain. The hypothesis "full proof is sound" remains unverified, not disproved.

To actually settle the integer, a next attempt must do one of:

1. **Prove or refute the Gap Lemma** `Σ_Q d(Q)>=9` for all finite-dimensional protocols on `C_n^2`, odd n>=7, using protocol structure beyond theta. The block/clique remainder reconstruction gives the exact target; no proof-specific trace-norm inequality is available.
2. **Solve a sound level-1.5/degree-3 localizing SDP** with the symmetry reduction recorded in `notes/npa_audit.md`; if it yields a dual certificate below 11, that would independently settle alpha*<=10 (or identify a different relaxation threshold). A level-1 feasible moment matrix is not a code and does not prove 11.
3. **Find a certified m=11 POVM witness** with non-uniform state/nonprojective POVMs, or prove none exists. Current search is negative numerical evidence only (d=3..6).
4. Obtain the full 25-page manuscript or its Lean/source artifact from the author (not publicly available on 2026-12-20); then audit the literal missing lemma and constants. The public page currently supports only the abstract-level claim.

A Lean 4 skeleton conditional on `GapLemma` is included in `proof_reconstruction.md` §7; it is not a proof of the gap.
