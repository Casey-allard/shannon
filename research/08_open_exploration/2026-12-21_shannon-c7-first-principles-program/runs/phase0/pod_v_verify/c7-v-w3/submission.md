# c7-v-w3 — independent adversarial audit of Pod T

**Auditor:** `c7-pod-v/c7-v-w3` (direct worker of Pod V) · **tree** `tree-6be26c8968d658d3` · **task** `task-51`
**Target:** `runs/phase0/pod_t_tensor/` (lead `c7-pod-t`, workers `c7-t-w1..w5`)
**Write scope:** `runs/phase0/pod_v_verify/c7-v-w3/` only.
**Machine-readable ledger:** [`submission.json`](submission.json) (13 candidate entries, 9 errata entries).
**Pinned interpreter:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

> **Overall verdict.** Pod T delivered **no** valid tensor spectral point `H` with
> `H(T) < theta(C7)=3.3176672073940954`; **no corridor movement**. Its positive
> value is a set of exact obstruction/narrowing fragments, the strongest being
> the computer-assisted **monomial-degeneration seal at `>=4` for every
> P3-star-fitting tensor with `>=21` nonzero off-diagonal entries**
> (8470 matchings, min hitting set 36, independently reproduced here), which
> leaves only sparse supports with `<=20` nonzero off-diagonal entries open for
> the asymptotic subrank `Q~`. Several wording overclaims/errata are recorded
> below; none changes the negative outcome.

## 1. Deliverables audited (Pod T)

- Root: `OBJECT.md` (12:57 rev), `CALIBRATION.md` (12:57 rev), `BLOCKER.md`, `LEDGER.md`, `ADDENDUM_T_FITTING.md`, `COMMON_BRIEF.md`, `paper_text.txt` (*Arithmetic tensor geometry*).
- Lead: `agents/c7-pod-t/{README.md,scripts/*,outputs/*}`.
- Workers: `agents/c7-t-w1..w5/{scripts,outputs}` (incl. w1 `candidates.json`, w4 `p3_degeneration_matchings.json`, `final_catalog.json`, w5 `verify_obstruction.json`, `audit_w4_escapes.log`, `adapted_certificates.json`).
- At audit time there was **no** `POD_REPORT.md/json` or root `submission.json` yet; the Pod V lead asked for this audit of OBJECT/CALIBRATION/BLOCKER/LEDGER plus worker receipts. (Poll log: `outputs/pod_t_poll.log`.)

## 2. My independent calibrations and checkers

All in `scripts/`, stdout/JSON captured in `outputs/`.

| Checker | What it certifies | Receipts |
|---|---|---|
| `auditlib_w3.py` | exact `Fraction` brackets for `sqrt5`, `theta(C7)` (root of `x^3+7x^2-49x+49` in `(3,4)`, unique); C5/C7/G27 graphs; strong products; HiGHS alpha; rank over Q; SDP theta diagnostic; fitting predicates; sparse tensor ops | imported by all scripts |
| `calibrate.py` | exact intervals, `alpha`, G27 SRG + Haemers rank, SDP diagnostics | `outputs/calibration_w3.{out,json}` |
| `lawcheck.py` | spectral-point axiom suite (normalization, simple tensor =1, restriction monotonicity, direct-sum additivity, tensor multiplicativity, homogeneity, submult square) + negative controls | `outputs/lawcheck_selftest.{out,json}` |
| `fitting_implication.py` | fitting support/diagonal; explicit `T^{⊗n}|_{I}` diagonal checks; `phi(T^{⊗n})>=alpha` & multiplicativity on powers | `outputs/fitting_selftest.{out,json}` |
| `addendum_audit.py` | P3/K3 supports; soundness on random P3 tensor; all sound 3-mode families; S30 certificate arithmetic; minrank; T_cover | `outputs/addendum_audit.{out,json}` |
| `verify_extra_claims.py` | find_degen4 certificates; matching histogram; universal no-go; witness-overclaim counterexample; hitting set | `outputs/verify_extra_claims.{out,json}` |
| independent enumerations | 8470 matchings reproduced exactly; 7952 hyperedges; min hitting set = 36 | `outputs/verify_matching_enum.out`, `outputs/min_hitting_set.out` |
| independent w5/w2 checks | T_clique F2 `D4<=T` certificate exact; F2 symmetric rank-tuple distribution; rank-(4,4,4) = seven covers | `outputs/verify_w5_Tclique_f2.out`, `outputs/indep_w2_rank_loci.out` |

**Exact facts independently re-derived here:** `alpha(C5)=2`, `alpha(C5^2)=5`, `alpha(C5^3)=10`;
`alpha(C7)=3`, `alpha(C7^2)=10` (HiGHS optimal, witnesses verified); `alpha(G27)=6`;
`rank_Q(I-A_G27)=7`; `theta(G27)=9` (SDP diagnostic `9.0000000009`);
`theta(C7)` exact rational bracket; `minrank_F(C7)=4` over every field
(`block diag([[1,1],[1,1]]^3,[1])` upper; `ceil(H_f(C7))=4` lower).
Caveats: my 30 s MILP for `C7^3` returned only incumbent `>=32` (exact 33 is
prior record); `C5^4` incumbent `>=21`. Both are only used as lower bounds.

## 3. Per-candidate verdicts (summary; full text in `submission.json`)

| id | claim | verdict |
|---|---|---|
| T-A1/C1/C2 | clique `T_clique` sealed `>=4` (S30-3C.1); `T_cover` GL-equiv `<4>` ⇒ every additive spectral point =4 | **VALID FRAGMENT**; erratum: S30 certificate uses 3 non-true-diagonal selected tuples, so it seals all-ones `T_clique`, not literally every sparse clique-fitting T |
| T-A2/ADDENDUM | sound pattern-fitting class (P3 63 support) + capacity implication; "unique maximal ⊠-closed support" | **VALID FRAGMENT** (soundness+capacity); **QUALIFIED/OVERCLAIM** on maximality; scope deviation from literal DIAGNOSIS class |
| T-A3/A4/A5 | capacity implication; integer-valued `H>=4`; winner non-integer in `(3.25884,3.31767)` | **VALID / PROVED FRAGMENT** (uses imported `Theta(C7)>3.25884`; `H` multiplicative/spectral units, not the paper's additive log `H`) |
| T-B1/B2 | cut ranks `>=4`; Gaussian cut integral monotone+multiplicative normalized, `>=4` | **VALID FRAGMENT** with caveats: not additive; `w_i>0` only non-collinear; Thm A.1 exact only for code tensors |
| T-B3/B4/B9 | arithmetic systems not evaluable; exterior powers dormant; `∃H<θ ⇔ Q~<θ` | **CONDITIONAL**: duality part valid; interval/connectedness part uses external Vrana–Zuiddam 2026 |
| T-B5/B6/B7/D8 | Stage-34 Thm 34-T2.2 seals `F_theta, rho^theta, sr~ >=3.5`, ranks `>=4` on every sound family | **VALID / PROVED FRAGMENT** (prior theorem statement read; numerical entropy LBs consistent; `T_cover` exact 4) |
| T-C5/D5/D6 | every P3-fitting T with `>=21` nonzero off-diagonal triples has `<4> <=_deg T`; min hitting set 36 | **VALID / COMPUTER-ASSISTED EXACT**; independently reproduced 8470 matchings, 7952 hyperedges, min 36, simple weights valid; applies to degeneration-monotone points |
| T-D7/C7 | escape locus `<=20` nonzero off-diagonal; lead minimal example +7 diag has ranks (7,7,7); no H below θ | **VALID NARROWING FRAGMENT**; `Q~` unknown; w4 `p3_hitting_set.json` is stale/buggy (Z=56), lead's corrected 36-min solution used |
| T-D3 | S30 certificate fails on P3 at `(3,3,2)→(4,5,3)` exp −1; D7 orbit = 14 extra | **VALID FRAGMENT** (unique for fixed centre; six across all 3 centres; 3 non-true-diagonal selected tuples flagged) |
| T-D4 | no universal true-diagonal monomial `<4>` degeneration | **VALID / PROVED FRAGMENT** (within 4-term coordinate-weight diagonal class; analytic no-go + 2401/2401 LP infeasible + no 4-diagonal matching) |
| w4/lead numerics | D4-restriction LS residuals ~1e-8; symmetric rank≤4 search "sols 0"; probes diag only 2 vertices | **VALID NEGATIVE DIAGNOSTICS only**; not proofs; no `Q=3` witness |
| w1 candidates | cut integral, directional chain, convex envelope U, entropy filter | **VALID NEGATIVE DIAGNOSTICS**; U fails M2 (supermultiplicative), entropy fails monotonicity; none below θ; `F_{1/3}(T_clique)≈7` |
| w5 certificates | T_clique F2 `D4<=T`; adapted P3/K3 certs; T_cover pinned 4 | **VALID / EXACT COMPUTER-ASSISTED**; T_clique F2 independently verified; `alpha(C7^2)` cover bound 14 is weaker than exact 10 |

## 4. Key adversarial findings (details and receipts)

### 4.1 ADDENDUM class change and P3 maximality

- **Soundness/capacity are correct.** For a connected pattern graph `T` on the
  modes, if `Tfit^{⊗n}(x_1..x_s) != 0`, then along every pattern edge the
  coordinates are closed-adjacent in the strong product; an independent set
  forces equality along each edge; connectedness gives `x_1=...=x_s`.
  Restriction to an independent set `S` is diagonal with nonzero entries; hence
  `Theta(C7) <= H(T)`. My explicit check on a random 63-support P3 tensor: 0 bad
  off-diagonal entries on 24 (`C7`) and 990 (`C7^2`) non-diagonal triples.
  **Governance caveat:** `DIAGNOSIS.md` (lines 23–28) and the w3 assignment
  define C7-fitting as *zero outside cliques*; P3-featuring tensors are nonzero
  on 14 non-clique triples. The broader class is a legitimate sound class but is
  a different object; the root/Pod V lead should ratify or reject the redefinition.
- **Maximality is qualified.** gen1 Thm 3(3) maximality is for entrywise-relation
  support classes **closed under strong products** (bitwise AND). Under the
  broader *graph-universal sound* notion (the one the Pod itself states and
  Stage-34 Thm T2.1 characterizes) I enumerated all 128 truth tables on 3 modes:
  7 sound subsets containing `K3`, and **3 inclusion-maximal families**, masks
  `{3,5,7},{3,6,7},{5,6,7}`, each with **support size 77** (`K3` + two P3
  patterns). The 63-support P3-principal family is **not maximal**. These
  77-support families are sound and are covered by the Stage-34 seals for
  slice/partition/quantum functionals, but they remain in the unsealed `Q~`
  frontier; a P3-only search can miss them.

### 4.2 The main structural claim is correct (and was reproduced)

`p3_degeneration_matchings.py` enumerates coordinate-weight 4-matchings
`D` (unique zero-weight set of `w(a,b,c)=alpha_a+beta_b+gamma_c` over the P3
support). My fresh implementation gives the same **8470 distinct D** (set
equality, 0 missing / 0 extra), histogram of true-diagonal entries
`{0:5278,1:2800,2:378,3:14}` (so no `D` uses 4 true diagonals). The 7952
distinct nonempty hyperedges `E_D=D\diag` give an independent HiGHS MILP minimum
hitting set of **36** (status 0; LP relaxation 35). Therefore any P3-fitting `T`
with `<=35` zero off-diagonal entries (`>=21` nonzero) has some `E_D` inside its
nonzero support; since true diagonal entries of any fitting tensor are nonzero,
the weight limit is a nonzero 4-diagonal tensor and `⟨4⟩ <=_deg T`. The simple
certificate `alpha=(0,-2,-4,-6,2,10,10)`, `beta=gamma=(0,1,2,3,4,4,5)` indexed
`(6,0,1,2,3,4,5)` was verified: exactly the four stated minimizers have exponent
0, all 63 P3 triples have exponent `>=0`, all other 59 have exponent `>=1`.

**Scope/assumptions:** (i) the implication to `H(T)>=4` needs the spectral
point to be **degeneration-monotone/lsc** (true for ordinary Strassen spectral
points and for `Q~`; not for an arbitrary M1–M3 capacity functional). The 12:57
`OBJECT.md` revision now states this hypothesis. (ii) Only the P3-star centre
and 4-minimizer coordinate weights are covered; no enumeration for the 77-support
sound families, P4/P5, or non-monomial degenerations. (iii) `OBJECT.md` §3.4's
"for every clique-fitting `T`" bullet about S30-3C.1 is an overclaim — the S30
certificate is for all-ones `T_clique` and relies on three non-true-diagonal
selected entries.

### 4.3 No universal true-diagonal monomial seal

Verified w5's analytic argument + the matching histogram + lead's exhaustive
`7^4=2401` LP infeasibility: a 4-term true-diagonal monomial degeneration would
need `A=B=C=(u_0,..,u_3)` with 4 distinct vertices; `alpha(C7)=3` forces an
adjacent pair `u_i~u_j`; the P3-allowed mixed triples `(u_i,u_i,u_j)` and
`(u_j,u_j,u_i)` have exponents `alpha_i-alpha_j` and `alpha_j-alpha_i` (sum 0),
so cannot both be `>=1`. Repeats are impossible too. This is valid **within the
4-term coordinate-weight diagonal class** only.

### 4.4 Escape locus and remaining gap

Minimum escape support = 7 true diagonal triples + 20 nonzero off-diagonal
triples. Lead's `minimal_hitting.json` `O` (20 triples) was independently
checked: `diag+O` all-ones tensor is P3-fitting, 27 nnz, flattening ranks
`(7,7,7)` over Q and primes `2,3,5,7,11,13,17,101,1000003`; its complement size
36 hits all 7952 hyperedges. **w4's `p3_hitting_set.json` is stale/buggy**:
greedy produced `Z=all 56 offdiagonal, O=[]`; root docs correctly used the
lead's 36-min solution (w5's `audit_w4_escapes.log` also flags this).
No bound `Q~(T)<theta` (or `<3.5`) is proved for any sparse escape tensor; lower
bound is only `>=Theta(C7)` (`>=3.25884`); available upper bounds
(`F_theta`, slice/support) are provably `>=3.5`, hence useless for `<theta`.

### 4.5 Other overclaims/errata in Pod T documents

1. **OBJECT §1.2**: "(For `s>=4` the clique pattern has support only on the
   diagonal...)" — false. Closed-neighbourhood K_s clique pattern on
   triangle-free C7 allows tuples using at most two adjacent vertices; support
   is `7(2^s-1)` (`s=4:105`, `s=5:217`), as the Pod's own CALIBRATION table
   says. Delete/rewrite.
2. **OBJECT §3.4 / §1.1**: S30-3C.1 "for every clique-fitting T" — restrict to
   all-ones `T_clique` (or dense tensors with the 3 selected non-diagonal clique
   entries nonzero); w5 itself logs `diag_P3_not_true_diag`.
3. **OBJECT §1.2 / LEDGER T-A2**: "P3-star is the unique inclusion-maximal
   ⊠-closed 3-mode support family" — only among AND-closed / single connected
   pattern classes. Under graph-universal soundness there are three maximal
   77-support families (see 4.1).
4. **OBJECT §3.1**: `w_i>0` holds only for non-collinear placements; collinear
   middle point weight is 0. `w_i>=0`, sum 1, and `phi_cut>=4` remain valid.
5. **w4 `p3_universal_witness.py` docstring**: "explicit monomial degeneration
   of EVERY non-diagonal P3-star-fitting tensor" — false as worded. Counterexample:
   for `e=(0,0,1)` the witness `D={(0,0,1),(1,2,2),(2,3,3),(3,4,4)}` contains no
   true diagonal triple; the sparse P3-fitting tensor `T=diag(1)+single entry e`
   degenerates under this certificate only to a tensor supported on 1 entry
   (not `<4>`). Valid only for tensors nonzero on all four entries of `D`
   (hist `{0:47,1:9}`); dense/all-ones qualify.
6. **w5 `verify_obstruction.json`** records `upper_bound_from_cover:14` next to
   `alpha_C7sq_certificate`/`ilp_status:0`; a clique cover only gives
   `alpha(C7^2)<=14`. Exact `alpha(C7^2)=10` was certified by our independent
   HiGHS MILP. Do not quote 14 as exact.
7. **w4 `p3_hitting_set.json`** stale greedy `Z=56, O=[]` (superseded).
8. **Dormant, not refuted:** arithmetic-geometry compatible systems (B3) and
   scored exterior powers (B4) are unevaluated; "not evaluable below the cut
   integral" is a statement of current knowledge, not a proved impossibility
   for all such systems.
9. **External/conditional:** B9's interval statement `[Q~(T),R~(T)]` and the
   Mergen collapse preprint are external (Vrana–Zuiddam 2026 / Mergen 2026);
   the in-repo Stage-34 theorem supersedes Mergen for the sealed functionals,
   and the duality `min_phi phi(T)=Q~(T)` already gives the `∃H<θ ⇔ Q~<θ`
   existence equivalence without connectedness.

## 5. Bottom line for Pod V / root

- **No proof of `Theta(C7) < theta(C7)` and no positive algebraic candidate
  exists in Pod T.** All claimed inequalities are obstruction/floor statements.
- **Recommended accepted fragments:** sound pattern-fitting capacity
  implication (with scope note), Facts A/B (with additive/log caveat), Stage-34
  seals application, the P3 `>=21` nonzero-offdiag monomial seal (reproduced),
  the universal true-diagonal no-go, the S30 P3 failure, the exact calibration
  table, and the sparse escape-locus narrowing.
- **Recommended corrections before quoting Pod T:** items 1–8 in §4.5, the
  77-support family caveat, and root ratification of the broader fitting class.
- **Next live mathematical object:** asymptotic subrank `Q~` on a sparse
  `<=20`-offdiag P3-fitting tensor, or a proof that `Q~>=7/2` for all sound
  fitting tensors; nothing in the current deliverables settles either.
