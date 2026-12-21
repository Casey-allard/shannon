# Phase 26 / W4 — equality/crystals for R_J, P_n exclusion, arbitrary-p counterexample

**Worker:** `c7-pod-s/c7-s-w4` (task-147, tree-6be26c8968d658d3)
**Write scope:** `runs/phase26/pod_s_spectral/w4_equality_theory/` only.

## 0. Bottom line

- **Crystal equality family proved/verified:** any probability p with support on
  an independent set of `C7^⊠n` (no adjacent support pair) has deterministic
  rows `K_x=δ_x`, `C_i=1`, `E=0`, `R_J=0`; every slice/restriction still has
  independent support, so all slice `R_J=0`; weighted-slice equality holds for
  arbitrary positive weights. Verified n=1 sets `[0],[0,2],[0,2,4]` with
  arbitrary weights and n=2 code `{(0,0),(2,2),(4,4)}` (R_J=0, EC=[1,1], E=0).
- **Crystals are excluded from P_n:** if p∈P_n then `Wp=θ^-n 1` has strictly
  positive value on every vertex; independent support gives `Wp` supported only
  on S and zero outside, contradiction. Hence the crystal equality family never
  lies in the face; P_n must have strict surplus (all known P_n points do).
- **n=1:** `R_J(p)=−ln(EC_1)−E ln(1/u1)`. Numeric random search min near 0 only
  at independent-support/crystal distributions; uniform `.703599`; evidence
  `R_J≥0` n1 with equality iff `E=0` (independent support), not proved for all
  p. No positive-gap equality found.
- **Arbitrary p (outside P_n) can violate both R_J≥0 and the slicing
  inequality:** explicit random n2 p gives `R_J=-.000276158`,
  weighted slices `+.000001503`, surplus `D=-.000277661` (EC≈.9982/.99999,
  E=.0035328). So P_n restriction is essential; the arbitrary-p inequality is
  false. (p saved `outputs/arbitrary_p_negative_example.npy`; regenerated in
  Phase26 search seed3.) Other arbitrary equality families/negative directions
  not classified.
- All known P_n points have positive R_J and positive slice surplus (Phase25):
  H `.081251211` (slices R_J=0 nonface), p1² `.41`/surplus `.205`, p1³ `.615`/
  `.205`, uniform2 `1.407199`/`.703599`, H×H `.16250242`/`.08125121`, S62_u1
  `.173802`/`.067947`. No proof of universal positive surplus; no counterexample
  inside P_n; no finite-only Θ(C7) claim.

## 1. Equality analysis

For independent support S, `W_SS=I`, so `Wp|_S=p_S`, rows deterministic,
`C_i=1`, `E=E_q[a]=0` (diagonal has a=0 only), `target=0`, `R_J=0`. Slices of
an independent code remain independent codes (with zero weights omitted), so
their `R_J=0` and weighted sum0=D0. This proves equality for all weights on any
independent-support code, including products.

Equality conditions in the chain of inequalities `R_J≤R2≤Rφ≤H−L` require Jensen
equalities; crystals satisfy all (`K_x` deterministic). The question whether
equality in `R_J(p)≥Σ wR_J(p_a)` forces `E=0` and `R_J=0` is not proved for
arbitrary p; numerically arbitrary p already makes D negative, and no
positive-gap equality point was found in n1/n2 random tests. For P_n, crystals
are excluded, so equality cannot be a crystal; no equality inside P_n found.

## 2. n=1 and crystals

n1 independent sets are nonadjacent subsets of C7; any weights on them give
`R_J=0`. Uniform n1 `.703599`; random search (50k) min `~3e-12` at near-delta
configurations. No evidence of positive-gap equality.

## 3. P_n quantitative landscape / proof gap

Crystals excluded as above; all known P_n points have positive surplus with
minimum observed `.067947` (S62_u1) and H `.081251` where slice R_J sum0
(nonface). A proof of `R_J(p)≥ΣwR_J(p_a)` on P_n remains open; naive face
induction fails because slices of H/p2/S62 are nonface (Phase25 w2). Need a
boundary/potential correction for nonface slices or a different global
inequality; arbitrary-p counterexample shows no universal inequality.

## 4. Files

- [scripts/01_equality_theory.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase26/pod_s_spectral/w4_equality_theory/scripts/01_equality_theory.py>)
- [outputs/01_equality_theory.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase26/pod_s_spectral/w4_equality_theory/outputs/01_equality_theory.json>)
- [outputs/arbitrary_p_negative_example.npy](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase26/pod_s_spectral/w4_equality_theory/outputs/arbitrary_p_negative_example.npy>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase26/pod_s_spectral/w4_equality_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
