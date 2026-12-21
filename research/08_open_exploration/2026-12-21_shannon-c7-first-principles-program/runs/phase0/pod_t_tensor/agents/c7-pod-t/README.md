# c7-pod-t — Pod T lead (tensor geometry / non-product C7-fitting tensors)

**Role.** Lead of Pod T (tree `tree-6be26c8968d658d3`, shared task `task-47`).
Direct workers: `c7-t-w1` (arithmetic-tensor-geometry transfer), `c7-t-w2`
(classification + exact ranks), `c7-t-w3` (real-valued tensor spectral points),
`c7-t-w4` (constructive non-product fitting families), `c7-t-w5` (obstruction +
audit). Total 6 this phase.

**Work done by the lead (scripts in `scripts/`, outputs in `outputs/`).**
- `scripts/lead_checks.py` — exact checks of C7 clique/P3 support sizes, independent
  sets, flattening ranks of named tensors over 8 primes/Q, random fitting-rank
  distribution, T_cover block structure.
- `scripts/probe_subrank.py`, `probe_subrank_sparse.py` — numerical (least-squares)
  diagnostics on whether D_4 is a restriction of C7-fitting tensors (diagnostic only).
- `scripts/find_degen.py`, `find_degen2.py`, `find_degen3.py`, `find_degen4.py` —
  monomial-degeneration (border-subrank) certificate searches: universal vs generic
  P3-fitting tensors, K3 sanity control. Result: no universal true-diagonal
  certificate (2401/2401 infeasible); a conditioned search found an adapted
  certificate sealing generic P3 tensors at ≥4.
- `scripts/p3_circulant_scan.py` — all 256 Boolean D7-circulant P3 tensors have
  flattening ranks (7,7,7).
- `scripts/circulant_escape_scan.py` — sampling scan over circulant zero-patterns
  (unreliable for dense supports; superseded by w4's exact matching enumeration).
- `scripts/minimal_hitting.py` — independent ILP recomputation of the minimum
  hitting set of w4's P3 monomial-degeneration hyperedges: size 36; produces an
  unsealed support with 20 nonzero off-diagonal triples, whose all-ones tensor has
  flattening ranks (7,7,7).

**Key lead findings** (see `OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`):
1. Scope: the live class is sound pattern-fitting tensors (`P3`-star 63 support;
   `P4` 189); clique-fitting 49 is the closed/solved sub-case.
2. Facts A/B: every monotone multiplicative H with H(<m>)≥m satisfies H(T)≥Θ(C7)>3.25884;
   every cut flattening rank of a sound C7-fitting tensor is ≥4 (prior Stage-34 rank
   floor minrank_F(C7)=4); hence all cut-rank/geometric-cut functionals ≥4>θ.
3. Prior Stage-34 seals slice/partition/support/CVZ quantum functionals ≥H_f(C7)=3.5
   for every sound family; all additive known families are above θ.
4. Adapted monomial degeneration seals every support with ≥21 nonzero off-diagonal
   P3 triples at ≥4; escape needs ≥36 zero off-diagonals (≤20 nonzero off-diagonal
   triples). No universal true-diagonal certificate exists.
5. Only remaining escape is the non-additive degeneration-monotone asymptotic
   subrank Q̃ (or a non-slice-rank spectral point) on sparse P3 tensors; missing
   lemma stated in `BLOCKER.md`.
