# Seat 9 (`lq-p4u-w09`) — prior art + independent baseline audit

**Status:** audit complete. **Claim type:** exact structural re-derivation + numerical
reproduction + literature/provenance audit. No new upper bound on
`α*(C7⊠C7)` is claimed; the established bracket remains `10 ≤ α*(C7⊠C7) ≤ 11`.

## Deliverables

- [`baseline_audit.py`](baseline_audit.py) — self-contained independent re-derivation
  and solver run (own graph/D4/orbit/parameter/block construction; no imports from old
  campaign scripts; old JSON read-only for consistency checks).
- [`outputs/baseline_audit.json`](outputs/baseline_audit.json) — machine-readable
  results (all counts, exact ranks, validation residuals, own SDP runs, old-campaign
  audit, verification addendum).
- [`outputs/baseline_audit.log`](outputs/baseline_audit.log) — captured stdout.
- [`prior_art.md`](prior_art.md) — precise citations, established vs claimed.
- [`submission.json`](submission.json) — submission manifest.

Reproduce:
```bash
cd .../upper/agents/lq-p4u-w09
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
baseline_audit.py
```

## 1. Independent re-derivation of the degree-3 baseline (all PASS)

Normalization: `τ(X)=Tr(X)/d`, `τ(1)=1`; `p=τ(A_a)`, `Np=τ(H)=1/d≤1`.
`τ(HX)=τ(X)` is **not** assumed; `S=τ(A_a H)=Σ_d n_d a_d=Σ_d n_d b_d` is a separate
variable. `A_a A_b=0` for different messages and confusable vertices.

| Item | Independent result |
|---|---|
| Graph | `C7⊠C7`: 49 vertices, 196 edges, closed neighbourhood size 9, exactly 49 maximal 4-cliques = the 2×2 squares, each vertex in 4 squares |
| Aut | generated order **392** (=49·8), all automorphisms, transitive; stabilizer of 0 order **8** (brute-force candidates on N(0): 8) |
| D4 vertex irreps | multiplicities `(A1,A2,B1,B2,E) = (10,3,6,6,12)` by character and explicit bases; `10+3+6+6+2·12=49` |
| Pair orbits | 10; relative counts `[1,4,4,4,4,8,8,4,8,4]` (ordered-pair counts ×49); closed orbits `(0,0),(0,1),(1,1)` cover 9 |
| Triple orbits | ordered under Aut **325**; under Aut×C3 **109**; reversal-fixed **37** in each of same/two/dist families; zero-product orbits **117** (two) and **55** (dist) |
| Slots | third-moment real params `109 + 208 + 54 = 371`; level-1 `1+10+10=21`; total **392** (m=3,10,11); 389 free after 3 closed `b` zeros; m=2 has 338 |
| Exact equality ranks | 25 nonzero named complex rows → 50 real rows incl. 18 zero parts; exact `Fraction` rank **24** (level-2 `S_a=S_b` + 23 third-moment sum identities); +3 `b_closed` rows → rank **27**; nullity **365**; breakdown `3+1+23` |
| Localizing blocks | sizes `[21,10,6,3,12,6,12,6,24,12]` (A1_triv,A1_std,…,E_std), sum 112; isotypic multiplicity check `1+49·11=540`; M2 blocks **50, 49** |
| Full-vs-reduced validation | random moment points in equality nullspace: Q orthogonality ≤4.2e-15; block-diagonal residual `7.3e-15` (m=3), `9.96e-14` (m=10), `1.21e-13` (m=11); M2 residual ≤3.6e-15; L Hermiticity error 0 |
| Old-implementation equivalence | with an explicit orbit/sign variable map, spectra of all 10 localizing + 2 M2 blocks agree with old code to ≤1.42e-13 at random m=10 x (basis differs by a unitary inside degenerate isotypic spaces) |

## 2. m=10 feasibility and m=11 near-feasibility (numerical; honest labels)

- **m=10 feasible.** Old JSON: CLARABEL `optimal_inaccurate`, `p=0.02040816326787014`
  (=1/49 +2.6e-12), `S-p=7.55e-11`, equality residual 6.34e-13, all blocks ≥−1e-8.
  My independent reduction: **SCS max-p** diagnostic `p=0.0204081632653038`
  (1/49 to 2.6e-15), min block eig `−1.21e-13`, equality residual `4.85e-12`.
  Exact feasibility is guaranteed by the classical Hales 10-code (d=1, `p=1/49`), but
  the old JSON stores no x-vector/rational point for m=10.
- **m=11 not certified excluded.** Old: CLARABEL `SolverError`/`NumericalError` (solver
  failure, not a certificate); SCS fixed `p=0.0005`: min block eig `−1.920e-9`,
  equality residual `3.82e-13`, all blocks within 1e-8. My independent reduction with
  SCS `p=0.0005`: status optimal, min block eig `−1.7098e-9` (E_triv-type), min
  `a_d=−2.34e-12`, min `b_d=−1.94e-13`, equality residual `4.99e-13`;
  full L min eig `−1.7098e-9`, full M min eig `−2.17e-12`. SCS `p=0.001` gives worse
  `−2.02e-8` (outside 1e-8), matching old pattern. This is a **tolerance-level
  pseudo-moment, not exact feasibility, not an operator tuple, and not a code**.
- **Conditioning fragility found:** CLARABEL on my independently ordered/conditioned
  reduction returned `SolverError`/`NumericalError` even at m=10 (26.8 s), while the
  old script (rerun from a temp copy under the mandated env) reproduced
  `optimal_inaccurate p=0.02040816326787014` plus the old m=11 numbers exactly
  (exit 0, 488.7 s current host; old README ~36 s). Unscaled degree-3 CLARABEL results
  are basis/ordering-sensitive; only reported statuses/residuals from the stored runs
  are safe to cite.

## 3. Old campaign consistency audit (README/notes vs results JSON)

**52/52 automated checks PASS; no substantive numeric contradiction.** Reproduced:
392 = 21+371; 371=109+208+54; 325/109; 37; 117/55; D4 mults; block list sum 112; M2
50/49; rank 24 (50 rows) + 3 = 27; m=10 p≈1/49; m=11 p=0.0005 min eig −1.92e-9;
witness full L/M minima −1.92e-9/−1.66e-12; verifier 38/38 PASS;
gap_probe 174/15000 `||R||_1>2d` violations and stored worst witness
(d≈0.0028016, ||R||_1≈0.0475355, ratio≈16.967) re-derived from its matrices;
maximally-entangled dictionary passed=1.

**Discrepancies / fragilities (wording/provenance, not math errors):**

1. Notes §2.3 "50 equality rows rank 24" vs README "rank 27" — both correct only if
   the 3 separate `b_closed` rows are added; total rank 27 = 3+1+23. State which matrix.
2. `npa2_sdp.json` stores **no m=10 x-vector**; its m=10 residuals cannot be
   re-evaluated from JSON alone (needs script rerun). Stored m=11 x-vector is only the
   SCS p=0.0005 (392 floats).
3. CLARABEL m=11 details: JSON stores only generic `SolverError` wrapper warning; the
   "NumericalError at iteration 15" is from a verbose run not preserved in JSON.
4. `optimal_inaccurate` at m=10: SDP point is not an exact rational certificate;
   feasibility is exact only via the classical Hales code, not stored in old JSON.
5. Near-feasible `−1.92e-9` at m=11 does **not** prove the degree-3 relaxation is
   feasible at m=11 (nor infeasible); downstream citations must not read it as
   "m=11 is feasible". (Old README/notes state this correctly.)
6. Old README "~36 s" vs 489 s rerun under current host load: timing only.

## 4. Clique localizers and the next level

- **Degree-3 redundancy confirmed structurally.** For a 2×2 clique `Q` and
  `B=A_i(Q)=Σ_{u∈Q}A_i^u`:
  `L_B[b,c]=Σ_{u∈Q}τ(A_b A_i^u A_c)` = sum of site localizers (all sites are in one
  `S_m×Aut` orbit, so one representative block implies every site block PSD);
  `L_{H−B}` = sum over `u∉Q`; `A_i(Q)A_j(Q)=Σ_{u,v∈Q}A_i^u A_j^v=0` for `i≠j` is a sum
  of already imposed zero products (Q is a clique). No new independent PSD constraint
  at degree 3.
- **Degree 4 is the right minimal next level** because new constraints require
  fourth moments: squared clique localizers `L_{A_i(Q)^2}[w,w']=τ(w* A_i(Q)^2 w')`
  (and `L_{(H−A_i(Q))^2}`, `L_{H^2}`, cross `H–A_i(Q)` blocks) contain cross-site
  `τ(A_b A_i^u A_i^v A_c)` (`u≠v∈Q`) and H-coupled moments absent from degree 3.
  Keep `L_{R_Q}` out: `V_Q≰H` for non-uniform H (explicit m=2 full-protocol
  counterexample in `w06`). Cost: 33,784 nonzero cyclic fourth-moment orbits at m=11
  (`w03`). A degree-4 **proof** needs a positive-margin CLARABEL dual/eigenvalue
  receipt (or exact/interval certificate) excluding m=11; feasibility alone would
  only show degree 4 is still too weak.

## 5. Prior-art verdict (details in `prior_art.md`)

Strongest **established** upper bound: `α*(C7⊠C7) ≤ ϑ(C7)^2 = 11.0069156990181…`
→ integer `≤11` (Beigi arXiv:1002.2488v2; also Duan–Severini–Winter; Schrijver variant
collapses to ϑ on odd cycles). Classical lower bound `≥10` (Hales). Projective
`α_q(C7⊠C7)=10` (Roberson/Mančinska–Roberson; Hales) is **not** an upper bound on α*.
Mergen's claim `α*(C7⊠C7)=10` (author-site Note Preprint, 4-of-25-page preview, no
public proof/Lean/code found) is **unverified, not refuted**. No published degree-4
NPA calculation for `α*(C7⊠C7)` was located.
