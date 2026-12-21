# Quick assessment — "Arithmetic tensor geometry" (OpenAI, Dec 9 2026, 104 pp)

**Assessor:** `qd-pod4` (Round 2, bounded read; source `/Users/casey.allard/Downloads/paper.pdf`).
**Extracted text:** `paper_text.txt` (pypdf 6.21.1; 104 pages, 362,975 chars; local copy for grep only).
**Question:** does any theorem/construction plausibly yield a new upper-bound method for
`Theta(C7)`, `alpha(C7^2)` / `C7^2`, or our degree-4 / V_Q localizer SDP bottleneck?

## Verdict (short)

**No direct applicability found.** The preprint is a theory of *lower bounds* on the cost/rank of
tensor restrictions via planar wire geometry and arithmetic (two-error) robustness; it treats
complex tensors over fields at fixed planar placements, not graphs, independent sets, strong
products, Shannon capacity, Lovasz theta, or SDP/moment localizers. It neither constructs a
submultiplicative upper-bound spectral point nor a new PSD/moment inequality for our models.
Preserve only as a **remote follow-up lead** on the asymptotic spectrum of tensors (possible
inspiration for new *tensor lower-bound* spectral points), not as a candidate upper-bound method
for `Theta(C7)` / `C7^2` / degree-4 localizers.

## What the paper actually does (evidence)

- Abstract p.1 and §1.1–1.3 (pp.1–6): places tensor factors at points of an auxiliary Euclidean
  plane; a shared index on subset `I` has cost `Delta(I) * log2 d` (half the perimeter of
  `conv(I)`); a wire is the two-point case (cost = distance * log d). Cost adds under tensor
  product. Theorem 1.1 (pp.2–3) / §8: if `Y^{⊗n} = Z_n + G_n + L_n` with `Z_n` dyadic (`2^{-b}`),
  `G_n` entrywise divisible by `2^q`, `L_n` small in relative Frobenius norm, and `b/q -> 0`,
  then some summand in a sum of `2^{o(n)}` tensor restrictions of wire products has weighted wire
  length at least `n w(Y) - o(n)`. Corollary 1.2: lower bound per copy.
- §2 (pp.6–7): Theorem 2.1 — stability of flattening rank under one norm error and one
  divisibility error: `R >= (1-eps^2) r (q - log2(1+eps sqrt(r/s)))/(q+b)`. A **rank lower bound**.
- §3.1–3.2 (pp.7–9): spectral point `phi` = restriction-monotone semiring homomorphism;
  `1 <= phi(T) <= R_F(T)`, `H = a log2 phi`; spectral functionals are logarithmic measures that
  **cannot increase under tensor restriction**; `H(D_I(d)) = Delta(I) log d`; spectral spaces are
  CAT(0) (Theorem 3.4).
- §4–§15 (pp.9–75): copying an index within Euclidean regions, modular comparison/Euclidean
  flats, two-error bounds for products of shared indices, compression of internal wires,
  permutation routing, iteration and recovery — all in service of the two-error wire-length
  lower bound.
- §16 (pp.75–85): Diophantine approximation / field trace transfer across places (Theorem 16.4);
  §17 (pp.85–91): spectral bounds for matrix products / polynomial certificates from a circuit
  (target is lower-bounding the geometric functional / matrix-multiplication exponent context,
  cf. cited 9/4 tripod lower bound in §1.1). Appendices A–B: Gaussian cut formula, spectral values
  of scored exterior powers.

## Keyword scan of extracted full text (case-insensitive)

`C7` 0; `slice rank` 0; `subrank` 0; `partition rank` 0; `quantum functional` 0; `Haemers` 0;
`localizer` 0; `semidefinite` 0; `SDP` 0; `strong product` 0; `independent set` 0; `odd cycle` 0;
`zero-error` 0; `confusab` 0. `Shannon` 1 hit — Shannon **entropy** `h(p)` of error fractions in
Theorem 8.1 (p.26), not Shannon capacity. `Lovász` 1 hit — Lovász **extension** of a submodular
cut function in the projection-order identity (§16, p.96), not Lovász theta. `theta` 1 raw hit — a
substring of "thetagged" (p.50), not the math symbol Theta. `graph` 73 hits mostly "graph of a function/record", not
C7; `cycle` 6 hits (Hamiltonian-cycle/permutation-routing context); `entropy` 13 hits (error-
count/modular-approximation bookkeeping). The only graph-tensor connection is a citation:
[12] Christandl–Vrana–Zuiddam, *Asymptotic tensor rank of graph tensors: beyond matrix
multiplication*, cited as background; [44] Wigderson–Zuiddam asymptotic-spectra survey likewise.

## Why it does not transfer to our bottleneck

1. **Wrong direction of inequality.** Every quantitative claim is a lower bound on tensor
   rank / flattening rank / weighted wire length (a restriction-monotone measure bounded above
   by `R_F`). An upper bound on `Theta(C7)` (or `alpha*(C7⊠2) <= 10`) needs a *submultiplicative
   upper-bound* functional: theta/theta', fractional Haemers, quantum functionals, or a PSD
   moment/localizer certificate. Rank lower bounds do not upper-bound independent-set sizes or
   capacity; they can only certify that a tensor is not a small restriction of wires.
2. **No graph/independence/strong-product structure.** The objects are tensors at planar points
   with local linear restrictions and diagonal wire factors `D_I(d)`; there is no graph `C7`,
   no strong power `C7^{⊠n}`, no confusability/zero-product structure, no independent sets, no
   `Z7^2` vertex set, no `tau(A_i^u ...)` moment hierarchy.
3. **No PSD/SDP/moment content.** The degree-4 `K`-lift, `K_V` Gram localizer and `M3` are
   primal PSD moment relaxations with exact rational/algebraic coefficients. The preprint has
   no semidefinite/moment/localizer machinery; its "spectral functionals" are logarithms of
   algebraic spectral points of tensor restriction, not SDP dual variables or localizing matrices.
4. **Two-error robustness is arithmetic/tensor-restriction stability**, not numerical stability of
   our SDP solver/certificate. It does not supply interval/rational bounds for the V_Q SDP, nor
   a way to extract a rational Farkas dual.
5. **Only conceivable remote links (weak, follow-up only):**
   (a) the fixed-placement "geometric spectral functional" construction might be evaluated on
   graph tensors `T_{C7^n}` to seek new *tensor* spectral points — but those are lower-bound
   objects (`phi <= R_F`), so at best they sharpen tensor rank/wire-cost lower bounds, not upper
   bounds on `Theta(C7)`;
   (b) the compatible-system/CAT(0) framework could be a source of new asymptotic-spectrum
   functionals if adapted to graph-tensor subrank; no such adaptation is present and the
   direction for capacity upper bounds remains opposite;
   (c) the Lovasz-extension identity is a submodular-cut integration tool, unrelated to
   Lovasz theta / complement duality.

## Recommendation

- **Not directly applicable; no new upper-bound method for `Theta(C7)`, `C7^2`, or the degree-4 /
  V_Q localizer bottleneck.** Do not divert Round-3 upper-bound effort to it.
- Keep as a **follow-up reading lead** only for the asymptotic spectrum of tensors / geometric
  spectral functionals (e.g. if the campaign later explores tensor-restriction lower bounds or
  new tensor spectral points on graph tensors), and as a citation resource ([12],[44]).
- Search/provenance artifacts: `paper_text.txt`, `keyword_scan.json` in this directory.
